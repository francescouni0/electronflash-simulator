"""ROI-selected profiles and depth dose for an axis-aligned water box."""
import numpy as np
import SimpleITK as sitk


def roi_weights(interval, centers, step, label):
    interval = np.asarray(interval, dtype=float)
    if (interval.shape != (2,) or not np.isfinite(interval).all() or interval[0] >= interval[1]
            or interval[0] < centers[0]-step/2-1e-8 or interval[1] > centers[-1]+step/2+1e-8):
        raise ValueError(f"{label} ROI must be increasing and inside the scored box")
    overlap = np.maximum(0., np.minimum(centers+step/2, interval[1])-np.maximum(centers-step/2, interval[0]))
    if overlap.sum() <= 0:
        raise ValueError(f"{label} ROI contains no scored volume")
    return overlap/overlap.sum()


def depth_sample(centers, depth_mm, indices):
    """Describe an exact scored slice or a linear estimate between two centres."""
    available = centers[indices]
    if depth_mm < available[0]-1e-8 or depth_mm > available[-1]+1e-8:
        raise ValueError(f"Depth {depth_mm:g} mm is outside scored centres {available[0]:g}–{available[-1]:g} mm "
                         "inside DEPTH_ROI_MM; depth extrapolation is disabled")
    nearest = int(np.argmin(abs(available-depth_mm)))
    if np.isclose(depth_mm, available[nearest], rtol=0., atol=1e-8):
        source = [int(indices[nearest])]
        weights = [1.]
        depth = float(available[nearest])
        method, label = "scored slice", f"Scored at {depth:g} mm"
    else:
        upper = int(np.searchsorted(available, depth_mm))
        lower = upper-1
        weight = float((depth_mm-available[lower])/(available[upper]-available[lower]))
        source = [int(indices[lower]), int(indices[upper])]
        weights = [1.-weight, weight]
        depth = float(depth_mm)
        method, label = "linear interpolation", f"Interpolated at {depth:g} mm"
    return dict(depth_mm=depth, method=method, label=label, source_indices=source,
                source_centers_mm=centers[source].tolist(), weights=weights)


def sample_map(dose, sample):
    """Combine raw dose maps before profile extraction, normalization or PVDR."""
    if len(sample["source_indices"]) == 1:
        return dose[sample["source_indices"][0]]
    plane = np.zeros(dose.shape[1:], dtype=float)
    for index, weight in zip(sample["source_indices"], sample["weights"]):
        plane += np.asarray(dose[index], dtype=float)*weight
    return plane


def analyze(image, depths_mm, x_roi_mm, y_roi_mm, axis_x_roi_mm, axis_y_roi_mm, depth_roi_mm=None,
            slice_index=None):
    """Interpolate requested depths, or select an exact slice; weight x/y ROIs physically."""
    if image.GetDimension() != 3 or not np.allclose(image.GetDirection(), np.eye(3).ravel()):
        raise ValueError("Select a 3D axis-aligned water-box dose image")
    dose = sitk.GetArrayViewFromImage(image)
    spacing = np.asarray(image.GetSpacing(), dtype=float)
    if not np.isfinite(dose).all() or np.any(dose < 0) or not np.isfinite(spacing).all() or np.any(spacing <= 0):
        raise ValueError("Dose must be finite and nonnegative, with positive voxel spacing")
    nx, ny, nz = image.GetSize()
    sx, sy, sz = spacing
    x = (np.arange(nx) - (nx - 1)/2)*sx
    y = (np.arange(ny) - (ny - 1)/2)*sy
    z = (np.arange(nz) + .5)*sz

    wx_field = roi_weights(x_roi_mm, x, sx, "Profile x")
    wy = roi_weights(y_roi_mm, y, sy, "Profile y")
    wx_axis = roi_weights(axis_x_roi_mm, x, sx, "Depth-dose x")
    wy_axis = roi_weights(axis_y_roi_mm, y, sy, "Depth-dose y")
    for axis_roi, field_roi in ((axis_x_roi_mm, x_roi_mm), (axis_y_roi_mm, y_roi_mm)):
        if axis_roi[0] < field_roi[0] or axis_roi[1] > field_roi[1]:
            raise ValueError("The depth-dose ROI must be inside the selected x/y analysis field")
    depth_roi = (0., nz*sz) if depth_roi_mm is None else tuple(depth_roi_mm)
    roi_weights(depth_roi, z, sz, "Depth")
    if slice_index is not None:
        if (isinstance(slice_index, (bool, np.bool_)) or not isinstance(slice_index, (int, np.integer))
                or not 0 <= slice_index < nz):
            raise ValueError(f"SLICE_INDEX must be an integer from 0 to {nz-1}, or None")
        depths_mm = [z[slice_index]]
    depths = np.atleast_1d(np.asarray(depths_mm, dtype=float))
    if (depths.ndim != 1 or depths.size == 0 or not np.isfinite(depths).all()
            or np.any(depths < depth_roi[0]) or np.any(depths > depth_roi[1])):
        raise ValueError("Requested profile depths must lie inside the selected depth ROI (mm from entrance)")
    ix = np.flatnonzero((x >= x_roi_mm[0]) & (x <= x_roi_mm[1]))
    iy = np.flatnonzero((y >= y_roi_mm[0]) & (y <= y_roi_mm[1]))
    iz = np.flatnonzero((z >= depth_roi[0]) & (z <= depth_roi[1]))
    if ix.size < 3 or iy.size < 1 or iz.size < 1:
        raise ValueError("Select ROIs containing at least three x centres, one y centre and one depth centre")
    samples = [depth_sample(z, value, iz) for value in depths]
    profiles, maps = [], []
    for sample in samples:
        plane = sample_map(dose, sample)
        profiles.append(np.einsum("yx,y->x", plane, wy)[ix])
        maps.append(plane[np.ix_(iy, ix)].copy())
    depth_dose = np.einsum("zyx,y,x->z", dose, wy_axis, wx_axis, optimize=True)[iz]
    field_depth_dose = np.einsum("zyx,y,x->z", dose, wy, wx_field, optimize=True)[iz]
    return dict(x_mm=x[ix], y_mm=y[iy], depth_mm=z[iz], depth_dose_Gy=depth_dose,
                field_depth_dose_Gy=field_depth_dose,
                profiles_Gy=np.stack(profiles), maps_Gy=np.stack(maps), depth_samples=samples,
                requested_depths_mm=depths.tolist(), sampled_depths_mm=[s["depth_mm"] for s in samples],
                depth_indices=[s["source_indices"][0] if len(s["source_indices"]) == 1 else None for s in samples],
                depth_roi_mm=list(depth_roi),
                profile_selection="slice index" if slice_index is not None else "linear depth interpolation; exact centres use scored slices",
                spacing_mm=spacing.tolist(),
                profile_y_rows=int(np.count_nonzero(wy)),
                axis_xy_voxels=int(np.count_nonzero(wx_axis)*np.count_nonzero(wy_axis)))


def plot_setup(run, figure=None, show_head=True, stacked=False, *, large_3d=False):
    """Show the downstream geometry in 3D, from the side and at the water entrance."""
    from matplotlib.figure import Figure
    from matplotlib.patches import Circle, Rectangle, Polygon
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    g = run["geometry"]
    target_present = g.get("target_present", True)
    is_ct = run.get("kind") in ("ct_replay", "ct_direct")
    components = run.get("components", {})
    sx, sy, sz = g["phantom_size_mm"]
    entrance = g["phantom_z_mm"] - sz/2
    end = entrance + sz
    beam_x, beam_y = g.get("beam_center_xy_mm", [0., 0.])
    source_z = ((components.get("applicator_settings") or {}).get("exit_z_mm", 42.5)
                if components.get("source_model") == "full-machine" else g["source_z_mm"])
    radius = (components.get("applicator_settings") or {}).get("radius_mm") or g.get("source_radius_mm")
    collimator = components.get("collimator_present", bool(g.get("collimator_size_mm")))
    figure = Figure(figsize=(14, 5), layout="constrained") if figure is None else figure
    figure.clear()
    if large_3d and not stacked:
        grid = figure.add_gridspec(2, 2, width_ratios=(1.55, 1))
        view_3d, side_view, front_view = grid[:, 0], grid[0, 1], grid[1, 1]
    else:
        grid = figure.add_gridspec(3, 1) if stacked else figure.add_gridspec(1, 3, width_ratios=[1.25, 1.2, 1])
        view_3d, side_view, front_view = grid[0], grid[1], grid[2]
    ax3 = figure.add_subplot(view_3d, projection="3d")
    side = figure.add_subplot(side_view)
    front = figure.add_subplot(front_view)

    def prism(size, z_center, color, alpha, x_center=0., y_center=0., rotation=None):
        x, y, z = np.asarray(size)/2
        vertices = np.array([[-x, -y, -z], [x, -y, -z], [x, y, -z], [-x, y, -z],
                             [-x, -y, z], [x, -y, z], [x, y, z], [-x, y, z]])
        if rotation is not None:
            vertices=vertices@rotation.T
        vertices += [x_center, y_center, z_center]
        faces = [[vertices[i] for i in ids] for ids in
                 ((0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (2, 3, 7, 6), (0, 3, 7, 4), (1, 2, 6, 5))]
        ax3.add_collection3d(Poly3DCollection(faces, facecolor=color, edgecolor=color, alpha=alpha, linewidth=.7))

    if target_present:
        if is_ct:
            from scipy.spatial import ConvexHull
            center=np.asarray(g['ct_center_mm']);rotation=np.asarray(g['ct_rotation'])
            prism(g['ct_extent_mm'],center[2],'tab:blue',.12,center[0],center[1],rotation)
            corners=np.array([[a,b,c] for a in (-sx/2,sx/2) for b in (-sy/2,sy/2) for c in (-sz/2,sz/2)])@rotation.T+center
            for axis,indices in ((side,[2,0]),(front,[0,1])):
                projected=corners[:,indices];hull=ConvexHull(projected)
                axis.add_patch(Polygon(projected[hull.vertices],facecolor='tab:blue',alpha=.12,edgecolor='tab:blue',label='CT image bounds'))
            lower,upper=np.asarray(g['ct_world_bounds_mm']);entrance=lower[2];end=upper[2]
            side.axhline(0,color='tab:red',lw=.5)
        else:
            center=g.get('phantom_center_world_mm',[0,0,g['phantom_z_mm']])
            rotation=np.asarray(g.get('phantom_rotation',np.eye(3)))
            prism((sx, sy, sz),center[2],'tab:blue',.13,x_center=center[0],y_center=center[1],rotation=rotation)
            if g.get('water_world_bounds_mm'):
                lower,upper=np.asarray(g['water_world_bounds_mm'])
                side.add_patch(Rectangle((lower[2],lower[0]),upper[2]-lower[2],upper[0]-lower[0],fill=False,edgecolor='tab:blue',linestyle='--',label='Water bounds'))
                front.add_patch(Rectangle(lower[:2],*(upper-lower)[:2],fill=False,edgecolor='tab:blue',linestyle='--'))
            else:
                side.add_patch(Rectangle((entrance, -sx/2), sz, sx, facecolor='tab:blue', alpha=.12, edgecolor='tab:blue'))
                front.add_patch(Rectangle((-sx/2, -sy/2), sx, sy, facecolor='tab:blue', alpha=.1, edgecolor='tab:blue'))
    else:
        end=g['phase_plane_z_mm']+5
    head_radius=0.
    if show_head and g.get('head_layers'):
        offset=g['head_offset_mm'];source_z=g['head_start_z_mm']
        colors={}
        for layer in g['head_layers']:
            z0=offset+layer['z_min_mm'];z1=offset+layer['z_max_mm']
            for region in layer['regions']:
                material=region['material']
                if material.upper().startswith('AIR') or material.upper()=='VACUUM':continue
                color='tab:green' if 'teca' in material.lower() else 'tab:gray' if 'al' in material.lower() else 'tab:orange'
                colors[material]=color
                r0,r1=region['rmax1_mm'],region['rmax2_mm'];i0,i1=region['rmin1_mm'],region['rmin2_mm']
                head_radius=max(head_radius,r0,r1)
                angles=np.linspace(0,2*np.pi,17)
                rings=[np.column_stack((beam_x+r*np.cos(angles),beam_y+r*np.sin(angles),np.full_like(angles,z))) for r,z in ((r0,z0),(r1,z1),(i0,z0),(i1,z1))]
                faces=[]
                for a,b in ((0,1),(2,3),(0,2),(1,3)):
                    for k in range(len(angles)-1):faces.append([rings[a][k],rings[a][k+1],rings[b][k+1],rings[b][k]])
                ax3.add_collection3d(Poly3DCollection(faces,facecolor=color,alpha=.18,linewidth=0))
                for sign in (-1,1):
                    side.add_patch(Polygon([[z0,beam_x+sign*i0],[z0,beam_x+sign*r0],
                        [z1,beam_x+sign*r1],[z1,beam_x+sign*i1]],facecolor=color,alpha=.35))
        for name,color in colors.items():side.plot([],[],color=color,label=name)
    if radius:
        theta = np.linspace(0, 2*np.pi, 100)
        exit_z=(components.get("applicator_settings") or {}).get("exit_z_mm",source_z)
        ax3.plot(beam_x+radius*np.cos(theta), beam_y+radius*np.sin(theta), exit_z, color="tab:orange")
        front.add_patch(Circle((beam_x, beam_y), radius, fill=False, edgecolor="tab:orange", linestyle="--", label="Nominal applicator footprint"))
    jaws=components.get("jaw_settings")
    if collimator and jaws:
        angle=np.radians(jaws["rotation_deg"])
        rotation=np.array([[np.cos(angle),-np.sin(angle),0],[np.sin(angle),np.cos(angle),0],[0,0,1]])
        limits=jaws["positions_mm"]
        for pair in jaws["pairs"]:
            axis=0 if pair["axis"]=="x" else 1
            lo,hi=limits[2*axis:2*axis+2]
            edge=pair["half_width_mm"]
            for left,right in ((-edge,lo),(hi,edge)):
                size=[2*edge,2*edge,pair["z_max_mm"]-pair["z_min_mm"]]
                size[axis]=right-left
                center=np.zeros(3);center[axis]=(left+right)/2;center=rotation@center
                z=jaws["z_anchor_mm"]+(pair["z_min_mm"]+pair["z_max_mm"])/2
                prism(size,z,"dimgray",.35,x_center=beam_x+center[0],y_center=beam_y+center[1],rotation=rotation)
        corners=np.array([[limits[0],limits[2],0],[limits[1],limits[2],0],
                          [limits[1],limits[3],0],[limits[0],limits[3],0],[limits[0],limits[2],0]])@rotation.T
        front.plot(beam_x+corners[:,0],beam_y+corners[:,1],color="dimgray",label="Nominal rectangular opening")
        side.axvspan(jaws["z_anchor_mm"],jaws["z_anchor_mm"]+max(p['z_max_mm'] for p in jaws['pairs']),
                    color="dimgray",alpha=.2,label="Two jaw pairs")
    if collimator and not jaws:
        angle=np.radians(components.get('collimator_settings',{}).get('rotation_deg',0.))
        rotation=np.array([[np.cos(angle),-np.sin(angle),0],[np.sin(angle),np.cos(angle),0],[0,0,1]])
        def template_prism(size,z,color,alpha,x=0.,y=0.):
            center=rotation@np.array([x,y,0.])
            prism(size,z,color,alpha,beam_x+center[0],beam_y+center[1],rotation)
        def front_rectangle(x,y,width,height,**style):
            vertices=np.array([[x,y,0],[x+width,y,0],[x+width,y+height,0],[x,y+height,0]])@rotation.T
            front.add_patch(Polygon(vertices[:,:2]+[beam_x,beam_y],**style))
        bx, by, bz = g["collimator_size_mm"]
        block_z = g["collimator_z_mm"]
        projected_width=abs(np.cos(angle))*bx+abs(np.sin(angle))*by
        side.add_patch(Rectangle((block_z-bz/2,beam_x-projected_width/2),bz,projected_width,color="dimgray",alpha=.4))
        front_rectangle(-bx/2,-by/2,bx,by,facecolor="dimgray",alpha=.15)
        centers = (np.arange(g["slits"])-(g["slits"]-1)/2)*g["pitch_mm"]
        edges = [-bx/2, *np.column_stack((centers-g["slit_width_mm"]/2, centers+g["slit_width_mm"]/2)).ravel(), bx/2]
        for left, right in zip(edges[::2], edges[1::2]):
            template_prism((right-left,g["slit_length_mm"],bz),block_z,"dimgray",.4,x=(left+right)/2)
        end_width = (by-g["slit_length_mm"])/2
        for sign in (-1, 1):
            template_prism((bx,end_width,bz),block_z,"dimgray",.4,y=sign*(g["slit_length_mm"]+end_width)/2)
        for x in centers:
            if np.isclose(np.sin(angle),0):side.add_patch(Rectangle((block_z-bz/2,beam_x+np.cos(angle)*x-g["slit_width_mm"]/2),bz,g["slit_width_mm"],color="white"))
            front_rectangle(x-g["slit_width_mm"]/2,-g["slit_length_mm"]/2,g["slit_width_mm"],g["slit_length_mm"],facecolor="white",edgecolor="dimgray",linewidth=.7)
    ax3.plot([beam_x, beam_x], [beam_y, beam_y], [source_z, end], color="tab:red", linestyle="--", linewidth=1)
    side.annotate("", xy=(end, beam_x), xytext=(source_z, beam_x), arrowprops=dict(arrowstyle="->", color="tab:red", linestyle="--"))
    side.axvline(g["phase_plane_z_mm"], color="tab:green", linestyle=":", label="Phase-space plane" if g.get("phase_plane_recorded",True) else "Final beam recording reference")
    extra_planes = g.get('phase_space_planes', [])[1:]
    axial_planes = [plane for plane in extra_planes if 'z_mm' in plane]
    side_planes = [plane for plane in extra_planes if plane.get('axis') in ('x', 'y')]
    for index, plane in enumerate(axial_planes):
        side.axvline(plane['z_mm'], color='tab:purple', linestyle=':',
                     label='Additional Z planes' if index == 0 else None)
    if axial_planes:
        end = max(end, max(plane['z_mm'] for plane in axial_planes))
    if side_planes:
        end = max(end, max(plane['z_start_mm'] for plane in side_planes) + 25.)
    if target_present:side.axvline(entrance, color="tab:blue", linewidth=1)
    transverse = max(2*head_radius, sx if target_present else 0, sy if target_present else 0, (g.get("collimator_size_mm") or [0])[0], 2*(radius or 0)) * .58 + max(abs(beam_x), abs(beam_y))
    if is_ct:
        transverse=max(transverse,float(np.max(np.abs(np.asarray(g['ct_world_bounds_mm'])[:,:2])))*1.1)
    if side_planes:
        transverse = max(transverse, 1.1 * max(abs(plane['position_mm']) for plane in side_planes))
    shown_axes = set()
    for plane in side_planes:
        normal, position, start = plane['axis'], plane['position_mm'], plane['z_start_mm']
        is_x = normal == 'x'
        color = 'tab:purple' if is_x else 'tab:pink'
        label = f'{normal.upper()} side planes' if normal not in shown_axes else None
        stop, reach = end, transverse
        if 'size_mm' in plane:
            stop = min(stop, plane['center_mm'][2] + plane['size_mm'][2] / 2)
            reach = min(reach, plane['size_mm'][1 if is_x else 0] / 2)
        if is_x:
            front.plot([position, position], [-reach, reach], ':', color=color, label=label)
            side.hlines(position, start, stop, colors=color, linestyles=':', label=label)
            face = [(position, a, z) for a, z in ((-reach, start), (reach, start), (reach, stop), (-reach, stop))]
        else:
            front.plot([-reach, reach], [position, position], ':', color=color, label=label)
            face = [(a, position, z) for a, z in ((-reach, start), (reach, start), (reach, stop), (-reach, stop))]
        ax3.add_collection3d(Poly3DCollection([face], facecolor=color, edgecolor=color, alpha=.12))
        shown_axes.add(normal)
    side.set(title="Side view · beam travels left to right", xlabel="World z along beam (mm)", ylabel="World x (mm)")
    side.legend(loc="upper right", fontsize=8)
    z_start = min([source_z, entrance, *(plane['z_mm'] for plane in axial_planes)]) - max((end-source_z)*.05, 1.)
    side.set(xlim=(z_start, end+max(sz*.05, 1)), ylim=(-transverse, transverse))
    front.set(title="Entrance view · looking along +z", xlabel="World x (mm)", ylabel="World y (mm)",
              xlim=(-transverse, transverse), ylim=(-transverse, transverse), aspect="equal")
    if radius or side_planes:
        front.legend(loc="upper right", fontsize=8)
    ax3.set(xlim=(-transverse, transverse), ylim=(-transverse, transverse), zlim=(z_start, end+1),
            xlabel="x (mm)", ylabel="y (mm)", zlabel="World z (mm)", title="Complete beamline and target" if show_head else "Downstream geometry")
    ax3.set_box_aspect((1,1,1.5))
    material = run.get('target_material', {}).get('label', 'Water')
    name='CT image bounds' if is_ct else f'{material} box' if run.get('kind')=='water_box' else 'Target-free beam'
    note=' · upstream geometry shown for provenance; only particles are replayed' if components.get('source_model')=='phase-space' else ''
    figure.suptitle((f'{name} · {sx:g} × {sy:g} × {sz:g} mm' if target_present else name)+note)
    return figure


def overview_maps(image, depth_index, profile_y_roi_mm, axis_x_roi_mm):
    """Accept a slice index or sampling record; preserve the whole water extent."""
    dose = sitk.GetArrayViewFromImage(image)
    nx, ny, nz = image.GetSize()
    sx, sy, sz = image.GetSpacing()
    x = (np.arange(nx)-(nx-1)/2)*sx
    y = (np.arange(ny)-(ny-1)/2)*sy
    wy = roi_weights(profile_y_roi_mm, y, sy, "Profile y")
    wx = roi_weights(axis_x_roi_mm, x, sx, "Depth-dose x")
    plane = sample_map(dose, depth_index) if isinstance(depth_index, dict) else dose[depth_index]
    return dict(xy_Gy=plane.copy(), xz_Gy=np.einsum("zyx,y->zx", dose, wy),
                yz_Gy=np.einsum("zyx,x->zy", dose, wx),
                bounds_mm=[-nx*sx/2, nx*sx/2, -ny*sy/2, ny*sy/2, 0., nz*sz])


def plot_overview(image, result, x_roi_mm, y_roi_mm, axis_x_roi_mm, axis_y_roi_mm):
    """Transverse and longitudinal dose views, with physical aspect and ROI outlines."""
    from matplotlib.figure import Figure
    from matplotlib.patches import Rectangle
    data = overview_maps(image, result["depth_samples"][0], y_roi_mm, axis_x_roi_mm)
    xmin, xmax, ymin, ymax, zmin, zmax = data["bounds_mm"]
    figure = Figure(figsize=(14, 5), layout="constrained")
    axes = figure.subplots(1, 3)
    vmax = max(float(data[key].max()) for key in ("xy_Gy", "xz_Gy", "yz_Gy")) or 1.
    views = (("xy_Gy", [xmin, xmax, ymin, ymax], "lower", "x (mm)", "y (mm)",
              f"Transverse · {result['depth_samples'][0]['label']}"),
             ("xz_Gy", [xmin, xmax, zmax, zmin], "upper", "x (mm)", "Depth from entrance (mm)",
              f"Longitudinal · mean over y={tuple(y_roi_mm)} mm"),
             ("yz_Gy", [ymin, ymax, zmax, zmin], "upper", "y (mm)", "Depth from entrance (mm)",
              f"Longitudinal · mean over x={tuple(axis_x_roi_mm)} mm"))
    for ax, (key, extent, origin, xlabel, ylabel, title) in zip(axes, views):
        artist = ax.imshow(data[key], origin=origin, extent=extent, cmap="magma", vmin=0, vmax=vmax, aspect="equal")
        ax.set(title=title, xlabel=xlabel, ylabel=ylabel)
    axes[0].add_patch(Rectangle((x_roi_mm[0], y_roi_mm[0]), np.diff(x_roi_mm)[0], np.diff(y_roi_mm)[0],
                               fill=False, edgecolor="white", linestyle="--", label="Profile averaging band"))
    axes[0].add_patch(Rectangle((axis_x_roi_mm[0], axis_y_roi_mm[0]), np.diff(axis_x_roi_mm)[0], np.diff(axis_y_roi_mm)[0],
                               fill=False, edgecolor="cyan", label="Depth-dose ROI"))
    axes[0].legend(fontsize=8, loc="upper right")
    for ax in axes[1:]:
        for depth in result["sampled_depths_mm"]:
            ax.axhline(depth, color="white", alpha=.5, linestyle=":", linewidth=.8)
    figure.colorbar(artist, ax=axes, label="Accumulated dose (Gy)", shrink=.75)
    figure.suptitle("Dose throughout the water box · dotted lines mark sampled profile depths")
    return figure


def plot_depth_maps(image, result, x_roi_mm, y_roi_mm, axis_x_roi_mm, axis_y_roi_mm):
    """Show full transverse fields, independently of the narrow profile band."""
    from matplotlib.figure import Figure
    from matplotlib.patches import Rectangle
    count = len(result["depth_samples"])
    columns = min(2, count)
    figure = Figure(figsize=(6*columns, 5*int(np.ceil(count/columns))), layout="constrained")
    axes = figure.subplots(int(np.ceil(count/columns)), columns, squeeze=False)
    dose = sitk.GetArrayViewFromImage(image)
    nx, ny, _ = image.GetSize()
    sx, sy, _ = image.GetSpacing()
    extent = [-nx*sx/2, nx*sx/2, -ny*sy/2, ny*sy/2]
    vmax = max(float(sample_map(dose, sample).max()) for sample in result["depth_samples"]) or 1.
    visible = []
    for i, ax in enumerate(axes.flat):
        if i >= count:
            ax.set_visible(False)
            continue
        visible.append(ax)
        artist = ax.imshow(sample_map(dose, result["depth_samples"][i]), origin="lower", extent=extent,
                           cmap="magma", vmin=0, vmax=vmax, aspect="equal")
        ax.add_patch(Rectangle((x_roi_mm[0], y_roi_mm[0]), np.diff(x_roi_mm)[0], np.diff(y_roi_mm)[0],
                               fill=False, edgecolor="white", linestyle="--"))
        ax.add_patch(Rectangle((axis_x_roi_mm[0], axis_y_roi_mm[0]), np.diff(axis_x_roi_mm)[0], np.diff(axis_y_roi_mm)[0],
                               fill=False, edgecolor="cyan"))
        ax.set(title=result["depth_samples"][i]["label"],
               xlabel="x from box centre (mm)", ylabel="y from box centre (mm)")
    figure.colorbar(artist, ax=visible, label="Accumulated dose (Gy)", shrink=.8)
    figure.suptitle("Full transverse dose maps · white: profile band · cyan: depth-dose ROI")
    return figure
