"""Explicit physical-mm ROIs for PDDs and transverse article profiles."""
import numpy as np
import SimpleITK as sitk
from scipy.ndimage import map_coordinates


def physical_roi_mask(image, roi):
    bounds = np.asarray(roi, dtype=float)
    if bounds.shape != (2, 3) or not np.isfinite(bounds).all() or np.any(bounds[0] >= bounds[1]):
        raise ValueError("analysis_roi_mm must be [[xmin,ymin,zmin],[xmax,ymax,zmax]] in physical coordinates")
    z, y, x = np.ogrid[:image.GetSize()[2], :image.GetSize()[1], :image.GetSize()[0]]
    direction = np.asarray(image.GetDirection()).reshape(3, 3)
    spacing = image.GetSpacing()
    selected = np.ones(image.GetSize()[::-1], dtype=bool)
    for axis in range(3):
        coordinate = image.GetOrigin()[axis]+direction[axis, 0]*spacing[0]*x+direction[axis, 1]*spacing[1]*y+direction[axis, 2]*spacing[2]*z
        selected &= (coordinate >= bounds[0, axis]-1e-8) & (coordinate <= bounds[1, axis]+1e-8)
    if not selected.any():
        raise ValueError("Physical analysis ROI contains no CT voxel centres")
    return selected


def distal_range(depth_mm, dose, fraction):
    """First distal crossing beyond the PDD maximum; None means a truncated range."""
    depth_mm, dose = np.asarray(depth_mm), np.asarray(dose)
    if dose.size < 2 or dose.max() <= 0:
        return None
    maximum = int(np.argmax(dose))
    threshold = fraction*dose[maximum]
    for i in range(maximum, dose.size-1):
        if dose[i] >= threshold and dose[i+1] < threshold:
            return float(np.interp(threshold, [dose[i+1], dose[i]], [depth_mm[i+1], depth_mm[i]]))
    return None


def lateral_coverage(position_mm, dose, fraction):
    position_mm, dose = np.asarray(position_mm), np.asarray(dose)
    if dose.size < 3 or dose.max() <= 0:
        return dict(left_mm=None, right_mm=None, width_mm=None)
    peak = int(np.argmax(dose))
    threshold = fraction*dose[peak]
    left = next((float(np.interp(threshold, [dose[i-1], dose[i]], [position_mm[i-1], position_mm[i]]))
                 for i in range(peak, 0, -1) if dose[i-1] < threshold <= dose[i]), None)
    right = next((float(np.interp(threshold, [dose[i+1], dose[i]], [position_mm[i+1], position_mm[i]]))
                  for i in range(peak, dose.size-1) if dose[i+1] < threshold <= dose[i]), None)
    return dict(left_mm=left, right_mm=right, width_mm=right-left if left is not None and right is not None else None)


def sample_beam(image, settings, analysis_roi_mm=None):
    """Sample physical planes with an explicitly recorded uniform quadrature grid.

    Interpolate scored voxels; this does not add spatial information below their
    resolution. Centres inside disk/annulus/rectangle ROIs are equally weighted.
    """
    origin = np.asarray(settings["origin_mm"], dtype=float)
    direction = np.asarray(settings["direction"], dtype=float)
    u = np.asarray(settings["u_direction"], dtype=float)
    if any(a.shape != (3,) or not np.isfinite(a).all() for a in (origin, direction, u)):
        raise ValueError("Beam origin/direction/u_direction need three finite physical coordinates")
    if not np.isclose(np.linalg.norm(direction), 1) or not np.isclose(np.linalg.norm(u), 1) or not np.isclose(direction@u, 0):
        raise ValueError("Beam direction and u_direction must be orthogonal unit vectors")
    v = np.cross(direction, u)
    step = float(settings.get("sampling_step_mm", min(image.GetSpacing())))
    if not np.isfinite(step) or step <= 0:
        raise ValueError("ROI sampling step must be finite and positive")
    region = settings["pdd_roi"]
    shape = region["shape"]
    center = np.asarray(region.get("center_uv_mm", [0., 0.]), dtype=float)
    if center.shape != (2,) or not np.isfinite(center).all():
        raise ValueError("PDD centre needs two finite beam-transverse coordinates")
    if shape in ("disk", "annulus"):
        outer = float(region["radius_mm"] if shape == "disk" else region["outer_radius_mm"])
        inner = 0. if shape == "disk" else float(region["inner_radius_mm"])
        if not np.isfinite([inner, outer]).all() or not 0 <= inner < outer:
            raise ValueError("Circular ROI requires 0 <= inner radius < outer radius")
        offsets = np.arange(-int(np.ceil(outer/step)), int(np.ceil(outer/step))+1)*step
        uu, vv = np.meshgrid(offsets, offsets)
        radius2 = uu**2+vv**2
        keep = (radius2 <= outer**2+1e-9) & (radius2 >= inner**2-1e-9)
        pdd_uv = np.array([uu[keep]+center[0], vv[keep]+center[1]])
    elif shape == "rectangle":
        ranges = np.asarray([region["u_mm"], region["v_mm"]], dtype=float)
        if ranges.shape != (2, 2) or not np.isfinite(ranges).all() or np.any(ranges[:, 0] >= ranges[:, 1]):
            raise ValueError("Rectangle ROI needs increasing u_mm and v_mm bounds")
        us = np.linspace(*ranges[0], max(2, int(np.ceil(np.diff(ranges[0])[0]/step))+1))
        vs = np.linspace(*ranges[1], max(2, int(np.ceil(np.diff(ranges[1])[0]/step))+1))
        uu, vv = np.meshgrid(us, vs)
        pdd_uv = np.array([uu.ravel()+center[0], vv.ravel()+center[1]])
    else:
        raise ValueError("PDD ROI shape must be disk, annulus or rectangle")
    if not pdd_uv.shape[1]:
        raise ValueError("PDD ROI sampling grid is empty; reduce sampling_step_mm")
    depth_range = np.asarray(settings["depth_range_mm"], dtype=float)
    if depth_range.shape != (2,) or not np.isfinite(depth_range).all() or depth_range[0] >= depth_range[1]:
        raise ValueError("Depth range needs two increasing finite distances from the beam origin")
    depth_step = float(settings.get("depth_step_mm", step))
    if not np.isfinite(depth_step) or depth_step <= 0:
        raise ValueError("Depth step must be finite and positive")
    depths = np.linspace(*depth_range, max(2, int(np.ceil(np.diff(depth_range)[0]/depth_step))+1))
    inverse = np.asarray(image.GetDirection()).reshape(3, 3).T
    image_origin = np.asarray(image.GetOrigin())[:, None]
    spacing = np.asarray(image.GetSpacing())[:, None]
    size = np.asarray(image.GetSize())[:, None]
    data = sitk.GetArrayViewFromImage(image)
    roi = None if analysis_roi_mm is None else np.asarray(analysis_roi_mm)

    def sample(depth, uv):
        points = origin[:, None]+direction[:, None]*depth+u[:, None]*uv[0]+v[:, None]*uv[1]
        if roi is not None and (np.any(points < roi[0, :, None]-1e-8) or np.any(points > roi[1, :, None]+1e-8)):
            raise ValueError("Beam sampling points extend outside analysis_roi_mm")
        indices = (inverse@(points-image_origin))/spacing
        if np.any(indices < -.5-1e-8) or np.any(indices > size-.5+1e-8):
            raise ValueError("Beam ROI extends outside scored dose support; no profile extrapolation is allowed")
        return map_coordinates(data, indices[::-1], order=1, mode="nearest")

    pdd = np.array([sample(d, pdd_uv).mean(dtype=np.float64) for d in depths])
    profiles = []
    positions_range = np.asarray(settings.get("profile_range_mm", [-10., 10.]), dtype=float)
    if positions_range.shape != (2,) or not np.isfinite(positions_range).all() or positions_range[0] >= positions_range[1]:
        raise ValueError("Profile range needs increasing finite beam-transverse positions")
    positions = np.linspace(*positions_range, max(3, int(np.ceil(np.diff(positions_range)[0]/step))+1))
    band = float(settings.get("profile_band_mm", 0.))
    if not np.isfinite(band) or band < 0:
        raise ValueError("Transverse-profile band must be finite and nonnegative")
    offsets = np.array([0.]) if band == 0 else np.linspace(-band/2, band/2, max(2, int(np.ceil(band/step))+1))
    uu, vv = np.meshgrid(positions, offsets+center[1])
    for requested in settings.get("profile_depths_mm", []):
        if not np.isfinite(requested) or not depth_range[0] <= requested <= depth_range[1]:
            raise ValueError("Profile depth must lie inside the selected depth range")
        values = sample(requested, np.array([uu.ravel(), vv.ravel()])).reshape(uu.shape).mean(axis=0)
        profiles.append(dict(requested_depth_mm=float(requested), sampled_depth_mm=float(requested),
                             sampling="linear interpolation at requested physical plane", dose_Gy=values,
                             coverage_90=lateral_coverage(positions, values, .9),
                             coverage_80=lateral_coverage(positions, values, .8)))
    return dict(depth_mm=depths, dose_Gy=pdd, R90_mm=distal_range(depths, pdd, .9),
                R80_mm=distal_range(depths, pdd, .8), profile_position_mm=positions, profiles=profiles,
                sampling_step_mm=step, pdd_sample_count=int(pdd_uv.shape[1]),
                roi_quadrature="uniform physical-mm point quadrature; no extrapolation", settings=settings)
