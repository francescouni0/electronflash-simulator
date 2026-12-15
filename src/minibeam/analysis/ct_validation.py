"""Geometry plots and dose profiles for mouse validation; no transport is launched."""
import numpy as np
import SimpleITK as sitk
from scipy.ndimage import map_coordinates

from minibeam.simulation.ct_geometry import DIRECTIONS, read_image_geometry


# slice axis, horizontal axis, vertical axis in image-index xyz coordinates.
VIEWS = ((2, 0, 1), (1, 0, 2), (0, 1, 2))


def physical_bounds(image):
    size = image.GetSize()
    corners = [image.TransformContinuousIndexToPhysicalPoint((x, y, z))
               for x in (-.5, size[0]-.5) for y in (-.5, size[1]-.5)
               for z in (-.5, size[2]-.5)]
    return np.array([np.min(corners, axis=0), np.max(corners, axis=0)])


def aligned_dose(ct, dose):
    """Resample matching physical coverage onto the CT grid for display only."""
    if not np.allclose(ct.GetDirection(), dose.GetDirection()) or not np.allclose(
            physical_bounds(ct), physical_bounds(dose), atol=1e-5):
        raise ValueError("CT and dose must share physical bounds and direction")
    return sitk.Resample(dose, ct, sitk.Transform(), sitk.sitkLinear, 0., sitk.sitkFloat32)


def square_view(ax):
    """Use equally sized panels without stretching physical lengths."""
    x, y = ax.get_xlim(), ax.get_ylim()
    half = max(abs(x[1] - x[0]), abs(y[1] - y[0])) / 2
    ax.set_xlim(np.mean(x) + half * np.sign(x[1] - x[0]) * np.array([-1, 1]))
    ax.set_ylim(np.mean(y) + half * np.sign(y[1] - y[0]) * np.array([-1, 1]))
    ax.set_aspect('equal', adjustable='box')


def applicator_projection(plan, target, size_mm, diameter_mm):
    """Points on the nominal parallel aperture swept through the CT bounding box."""
    frame = np.asarray(plan['ct_rotation'])
    direction = frame[2]
    midpoint = -target @ direction
    half_length = np.abs(direction) @ size_mm / 2
    angle = np.linspace(0, 2 * np.pi, 64, endpoint=False)
    rim = diameter_mm / 2 * (np.cos(angle)[:, None] * frame[0] + np.sin(angle)[:, None] * frame[1])
    return np.concatenate([target + rim + distance * direction
                           for distance in (midpoint - half_length, midpoint + half_length)])


def slice_panels(figure, indices, key, *, stacked=False, preserve_view=False):
    """Reuse unchanged orthogonal views while the grid and display settings match."""
    limits = {ax.get_gid(): (ax.get_xlim(), ax.get_ylim()) for ax in figure.axes
              if preserve_view and ax.get_gid() in ('ct-0', 'ct-1', 'ct-2')}
    state = getattr(figure, '_slice_state', None)
    if state and state[0][:3] != key[:3]:
        limits = {}
    if (state and preserve_view and len(limits) == 3 and state[0] == key
            and tuple(map(id, figure.axes[:3])) == state[2]):
        axes = figure.axes[:3]
        changed = set(np.flatnonzero(indices != state[1]))
        for ax, (axis, _, _) in zip(axes, VIEWS):
            if axis in changed:
                ax.clear()
    else:
        figure.clear()
        axes = figure.subplots(3, 1) if stacked else figure.subplots(1, 3)
        changed = None
    # Invalidate during rendering so a failed draw always gets a clean retry.
    figure._slice_state = None
    return axes, changed, limits


def plot_geometry(image, plan, diameter_mm=10., indices=None, figure=None, dose=None,
                  structures=None, window_hu=(-1000,1500), show_beam=True,
                  view_radius_mm=None, stacked=False, *, viewport=None, preserve_view=False):
    """Three linked slices with a nominal parallel field, not a predicted dose edge.

    `dose`, when supplied, is already resampled onto the CT grid. Axis coordinates
    are distances along image axes from their center, including for oblique CTs.
    A missing plan shows anatomy without any field or isocentre annotation.
    """
    from matplotlib.figure import Figure
    from .dose_colors import dose_colormap, DOSE_PERCENT_MAX
    if not np.isfinite(diameter_mm) or diameter_mm <= 0:
        raise ValueError("Preview diameter must be finite and positive")
    native = read_image_geometry(image)
    size, spacing = native["size"], native["spacing"]
    anatomy_only = plan is None
    if anatomy_only:
        show_beam = False
        plan = {}
    target_index = (size-1)/2 if anatomy_only else np.asarray(plan["target_index_xyz"])
    indices = np.clip(np.rint(target_index if indices is None else indices), 0, size-1).astype(int)
    target = (target_index - (size-1)/2) * spacing
    direction = np.zeros(3) if anatomy_only else native["direction"].T @ plan.get(
        "beam_native_physical_direction", DIRECTIONS[plan["beam_direction"]])
    volume = sitk.GetArrayViewFromImage(image)
    dose_array = sitk.GetArrayViewFromImage(dose) if dose is not None else None
    figure = Figure(figsize=(12, 4), layout="constrained") if figure is None else figure
    key = ('anatomy', id(image), id(dose), tuple(target_index), tuple(direction), diameter_mm,
           tuple(window_hu), show_beam, view_radius_mm, stacked, bool(viewport),
           tuple((entry['name'], id(entry['image']), str(entry['color'])) for entry in structures or ()),
           tuple(str(plan.get(k)) for k in ('jaw_positions_mm', 'slit_pattern', 'collimator_angle_deg',
                                            'clip_jaws_to_applicator', 'body_entry_native_mm')),
           id(plan.get('enclosure_preview')), tuple(map(id, plan.get('enclosure_water_masks', ()))))
    axes, changed, limits = slice_panels(figure, indices, key, stacked=stacked,
                                         preserve_view=preserve_view)
    if viewport:
        figure.set_facecolor(viewport['surround'])
    beam_color = viewport['beam'] if viewport else 'cyan'
    canonical_axes = viewport and np.allclose(np.abs(native['direction']), np.eye(3))
    enclosure = plan.get('enclosure_preview')
    water_masks = plan.get('enclosure_water_masks', ())
    projection = applicator_projection(plan, target, size * spacing, diameter_mm) if viewport and show_beam else None
    for ax, (s, h, v) in zip(axes, VIEWS):
        if changed is not None and s not in changed:
            continue
        plane = np.moveaxis(volume, 2-s, 0)[indices[s]]
        extent = [-size[h]*spacing[h]/2, size[h]*spacing[h]/2,
                  -size[v]*spacing[v]/2, size[v]*spacing[v]/2]
        ax.imshow(plane, origin="lower", extent=extent, cmap="gray", vmin=window_hu[0], vmax=window_hu[1])
        if projection is not None:
            from matplotlib.patches import Polygon
            from matplotlib.path import Path
            from matplotlib.transforms import Bbox
            from scipy.spatial import ConvexHull
            xy = projection[:, [h, v]]
            hull = xy[ConvexHull(xy).vertices]
            bounds = Bbox.from_extents(extent[0], extent[2], extent[1], extent[3])
            for outline in Path(np.vstack((hull, hull[0])), closed=True).clip_to_bbox(bounds).to_polygons():
                ax.add_patch(Polygon(outline, facecolor='none', edgecolor=beam_color, linestyle='--',
                                     linewidth=1., zorder=4, label='Projected applicator'))
        x = (np.arange(size[h]) - (size[h]-1)/2)*spacing[h] - target[h]
        y = (np.arange(size[v]) - (size[v]-1)/2)*spacing[v] - target[v]
        fixed = (indices[s] - target_index[s])*spacing[s]
        along = x[None, :]*direction[h] + y[:, None]*direction[v] + fixed*direction[s]
        radial = np.maximum(0., x[None, :]**2 + y[:, None]**2 + fixed**2 - along**2)
        jaw_limits=plan.get("jaw_positions_mm")
        pattern=plan.get('slit_pattern')
        shaped=jaw_limits is not None or pattern is not None
        if shaped:
            from minibeam.simulation.ct_geometry import get_ct_rotation
            frame=get_ct_rotation(plan["beam_direction"],native["direction"],plan.get("beam_native_physical_direction"))
            u=frame[0,h]*x[None,:]+frame[0,v]*y[:,None]+frame[0,s]*fixed
            w=frame[1,h]*x[None,:]+frame[1,v]*y[:,None]+frame[1,s]*fixed
            angle=np.radians(plan.get("collimator_angle_deg",0))
            a,b=np.cos(angle)*u+np.sin(angle)*w,-np.sin(angle)*u+np.cos(angle)*w
            if jaw_limits is not None:
                inside=(a>=jaw_limits[0])&(a<=jaw_limits[1])&(b>=jaw_limits[2])&(b<=jaw_limits[3])
                if plan.get('clip_jaws_to_applicator'):
                    inside &= radial <= (diameter_mm/2)**2
            else:
                centres=(np.arange(pattern['count'])-(pattern['count']-1)/2)*pattern['pitch_mm']
                inside=np.zeros_like(radial,dtype=bool)
                for centre in centres:
                    inside |= (np.abs(a-centre)<=pattern['width_mm']/2)&(np.abs(b)<=pattern['length_mm']/2)
                inside &= radial<=(diameter_mm/2)**2
        else:
            inside = radial <= (diameter_mm/2)**2
        if show_beam:
            ax.imshow(np.ma.masked_where(~inside, inside), origin="lower", extent=extent,
                      cmap="winter", alpha=.18, vmin=0, vmax=1, interpolation="nearest")
            if min(inside.shape) > 1 and inside.any() and not inside.all():
                ax.contour(x + target[h], y + target[v], inside.astype(float) if shaped else radial,
                           levels=[.5 if shaped else (diameter_mm/2)**2], colors=[beam_color], linewidths=.8)
        if show_beam and plan.get('body_entry_native_mm') is not None:
            entry_index=np.asarray(image.TransformPhysicalPointToContinuousIndex(plan['body_entry_native_mm']))
            entry=(entry_index-(size-1)/2)*spacing
            if abs(entry_index[s]-indices[s])<=1:
                ax.plot(entry[h],entry[v],'rx',ms=7,label='Body entry')
                legend = ax.legend(loc='upper right', fontsize=7)
                if viewport:
                    legend.get_frame().set_facecolor(viewport['background'])
                    for label in legend.get_texts():
                        label.set_color(viewport['text'])
        if not anatomy_only:
            ax.axvline(target[h], color=beam_color, linewidth=.6, linestyle="--")
            ax.axhline(target[v], color=beam_color, linewidth=.6, linestyle="--")
        if np.hypot(direction[h], direction[v]) > 1e-8:
            length = min(size[h]*spacing[h], size[v]*spacing[v])*.2
            ax.annotate("", xy=(target[h]+direction[h]*length, target[v]+direction[v]*length),
                        xytext=(target[h], target[v]), arrowprops=dict(arrowstyle="->", color=beam_color))
        if dose_array is not None:
            dose_plane = np.take(dose_array, indices[s], axis=2-s)
            ax.imshow(np.ma.masked_less_equal(dose_plane, .02*dose_array.max()), origin="lower",
                      extent=extent, cmap=dose_colormap(), alpha=.45, vmin=0,
                      vmax=DOSE_PERCENT_MAX/100*dose_array.max())
        for entry in structures or []:
            from minibeam.simulation.ct_geometry import aligned_mask
            aligned_mask(image,entry['image'],entry['name'])
            mask=sitk.GetArrayViewFromImage(entry['image'])
            contour = np.moveaxis(mask, 2-s, 0)[indices[s]] > 0
            if min(contour.shape) > 1 and contour.any() and not contour.all():
                ax.contour(contour,levels=[.5],origin='lower',extent=extent,colors=[entry['color']],linewidths=1.2)
        display_extent = extent
        if enclosure:
            from minibeam.simulation.egg_enclosure import acrylic_at, cavity_at
            cad, fit = enclosure
            start = np.minimum(0, np.floor(fit['lower'] / spacing).astype(int) - 1)
            stop = np.maximum(size, np.ceil(fit['upper'] / spacing).astype(int) + 2)
            across = np.arange(start[h], stop[h]) * spacing[h]
            up = np.arange(start[v], stop[v]) * spacing[v]
            xyz = [None, None, None]
            xyz[h], xyz[v], xyz[s] = across[None, :], up[:, None], indices[s] * spacing[s]
            acrylic = acrylic_at(cad, fit, *xyz)
            offset = (size - 1) / 2 * spacing
            if water_masks:
                water = cavity_at(cad, fit, *xyz) & ~acrylic
                window = (slice(-start[v], size[v] - start[v]), slice(-start[h], size[h] - start[h]))
                for mask in water_masks:
                    water[window] &= np.take(sitk.GetArrayViewFromImage(mask), indices[s], axis=2-s) == 0
                water_color = viewport['water'] if viewport else '#3b82f6'
                ax.contourf(across - offset[h], up - offset[v], water,
                            levels=[.5, 1.5], colors=[water_color], alpha=.35)
            acrylic_color = viewport['acrylic'] if viewport else '#c084fc'
            ax.contourf(across - offset[h], up - offset[v], acrylic,
                        levels=[.5, 1.5], colors=[acrylic_color], alpha=.55)
            display_extent = [across[0] - offset[h], across[-1] - offset[h],
                              up[0] - offset[v], up[-1] - offset[v]]
        ax.set(xlim=display_extent[:2], ylim=display_extent[2:])
        if viewport:
            ax.set_facecolor(viewport['background'])
            name = ('Sagittal', 'Coronal', 'Axial')[s] if canonical_axes else f'Image {"XYZ"[s]}'
            ax.set_title(f'{name}  /  {"XYZ"[s]} {indices[s]+1}', loc='left', color=viewport['text'], fontsize=9)
            ax.set_xlabel(f'{"XYZ"[h]} (mm)', color=viewport['text'], fontsize=8)
            ax.set_ylabel(f'{"XYZ"[v]} (mm)', color=viewport['text'], fontsize=8)
            ax.tick_params(colors=viewport['text'], labelsize=7, length=3)
            for spine in ax.spines.values():
                spine.set_color(viewport['beam'] if s == 2 else viewport['border'])
        else:
            ax.set(title=f"Image {'xyz'[s]} slice {indices[s]}",
                   xlabel=f"Image {'xyz'[h]} (mm from center)", ylabel=f"Image {'xyz'[v]} (mm from center)")
        if view_radius_mm is not None:
            ax.set_xlim(max(display_extent[0],target[h]-view_radius_mm),min(display_extent[1],target[h]+view_radius_mm))
            ax.set_ylim(max(display_extent[2],target[v]-view_radius_mm),min(display_extent[3],target[v]+view_radius_mm))
        if h==1:ax.invert_xaxis()
        if v==1:ax.invert_yaxis()
        ax.set_gid(f'ct-{s}')
        if viewport:
            square_view(ax)
    for ax, (s, _, _) in zip(axes, VIEWS):
        if ax.get_gid() in limits and (changed is None or s in changed):
            ax.set(xlim=limits[ax.get_gid()][0], ylim=limits[ax.get_gid()][1])
    description = 'CT' if anatomy_only else f"Beam {plan['beam_direction']}"
    if not anatomy_only:
        vector=plan.get("beam_native_physical_direction",DIRECTIONS[plan["beam_direction"]])
        if not np.allclose(vector,DIRECTIONS[plan["beam_direction"]]):
            description="Beam vector "+", ".join(f"{v:.3g}" for v in vector)
    opening=(f"jaw opening {plan['jaw_positions_mm']} mm" if plan.get("jaw_positions_mm") is not None
             else f"{plan['slit_pattern']['count']} slits · {plan['slit_pattern']['width_mm']:g} mm width" if plan.get('slit_pattern')
             else f"nominal {diameter_mm:g} mm parallel field")
    enclosure_name = 'water-filled acrylic enclosure' if water_masks else 'acrylic enclosure'
    title = (description+" · "+opening if show_beam else description+" · anatomy and structures") + (
        f" · {enclosure_name} · tip seated {enclosure[1]['insertion']:.2f} mm" if enclosure else ""
    ) + (" · dose overlay (Gy)" if dose is not None else "")
    figure._geometry_title = title
    if changed is None:
        if viewport:
            figure.suptitle(title, color=viewport['text'], fontsize=9)
        else:
            figure.suptitle(title)
    else:
        # Calling suptitle again resets its position after constrained layout.
        figure._suptitle.set_text(title)
    figure._slice_state = (key, indices.copy(), tuple(map(id, axes)))
    return figure, axes


def line_profile(image, target_mm, direction, step_mm=None):
    """Sample a physical line through a dose image, with no extrapolation."""
    native = read_image_geometry(image)
    target = np.asarray(image.TransformPhysicalPointToContinuousIndex(tuple(target_mm)))
    direction = np.asarray(direction, dtype=float)
    if not np.isfinite(direction).all() or np.linalg.norm(direction) == 0:
        raise ValueError("Profile direction must be finite and nonzero")
    direction = direction / np.linalg.norm(direction)
    velocity = native["direction"].T @ direction / native["spacing"]
    lo, hi = -np.inf, np.inf
    for t, v, n in zip(target, velocity, native["size"]):
        if abs(v) < 1e-12:
            if not 0 <= t <= n-1:
                raise ValueError("Profile line misses the scored image")
        else:
            ends = sorted((-t/v, (n-1-t)/v))
            lo, hi = max(lo, ends[0]), min(hi, ends[1])
    if lo >= hi:
        raise ValueError("Profile line misses the scored image")
    step = float(native["spacing"].min() if step_mm is None else step_mm)
    if not np.isfinite(step) or step <= 0:
        raise ValueError("Profile step must be finite and positive")
    distance = np.linspace(lo, hi, int(np.ceil((hi-lo)/step))+1)
    coordinates = target[:, None] + velocity[:, None]*distance
    coordinates = np.clip(coordinates, 0, (native["size"]-1)[:, None])
    values = map_coordinates(sitk.GetArrayViewFromImage(image), coordinates[::-1], order=1, mode="nearest")
    return distance, values
