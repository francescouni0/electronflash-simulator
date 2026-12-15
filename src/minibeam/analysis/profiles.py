"""Transverse dose profiles from a depth slice or a physical depth projection."""
import numpy as np
import SimpleITK as sitk

AXIS = {"x": 2, "y": 1, "z": 0}


def project_depth(image, beam="z", entry="start", depth_range_mm=None, reduction="mean"):
    """Reduce depth using voxel-overlap lengths, not an unweighted dose sum.

    Mean returns a length-weighted dose (Gy), equivalent to a mass average for
    a homogeneous slab. Integral returns dose × length (Gy mm). Partial-voxel
    intervals assume constant dose within each scored voxel, not finer scoring.
    Depths are measured from the selected image entrance face.
    """
    if beam not in AXIS or entry not in ("start", "end") or reduction not in ("mean", "integral"):
        raise ValueError("Choose a valid beam axis, entrance side and depth reduction")
    dose = sitk.GetArrayFromImage(image).astype(float)
    if dose.ndim != 3 or not np.isfinite(dose).all() or np.any(dose < 0):
        raise ValueError("Dose must be a finite, nonnegative 3D image")
    spacing = np.asarray(image.GetSpacing())[::-1]
    if not np.isfinite(spacing).all() or np.any(spacing <= 0):
        raise ValueError("Image spacing must be finite and positive")
    axis = AXIS[beam]
    dz = float(spacing[axis])
    thickness = dose.shape[axis]*dz
    interval = (0., thickness) if depth_range_mm is None else tuple(depth_range_mm)
    if len(interval) != 2 or not np.isfinite(interval).all():
        raise ValueError("Depth interval must contain two finite positions")
    lo, hi = map(float, interval)
    if not 0 <= lo < hi <= thickness:
        raise ValueError(f"Depth interval must lie within 0 to {thickness:g} mm from the entrance face")
    starts = np.arange(dose.shape[axis])*dz
    weights = np.maximum(0., np.minimum(starts+dz, hi)-np.maximum(starts, lo))
    if entry == "end":
        weights = weights[::-1]
    projection = np.tensordot(weights, dose, axes=(0, axis))
    if reduction == "mean":
        projection /= hi-lo
    report = dict(depth_reduction=reduction, depth_range_mm=[lo, hi],
        integrated_thickness_mm=hi-lo, depth_voxel_spacing_mm=dz,
        contributing_slice_indices=np.flatnonzero(weights > 0).tolist(),
        slice_overlap_lengths_mm=weights.tolist(),
        partial_voxel_overlap=bool(np.any((weights > 1e-10) & (weights < dz-1e-10))),
        units="Gy" if reduction == "mean" else "Gy mm",
        depth_weighting="physical overlap lengths; piecewise constant dose inside scored voxels",
        mass_average_equivalence="homogeneous density only")
    return projection, report


def extract(image, lateral="x", beam="z", entry="start", depth_mm=1., surface_mm=0., band_mm=4.,
            depth_reduction="slice", depth_range_mm=None):
    # surface_mm is measured from the input image's ENTRY FACE. It is never
    # guessed from dose, which would move with statistics and tissue composition.
    if lateral not in AXIS or beam not in AXIS or entry not in ("start", "end"):
        raise ValueError("Invalid profile axis or entrance side")
    if lateral == beam:
        raise ValueError("Lateral and beam axes must differ")
    if not all(np.isfinite([depth_mm, surface_mm, band_mm])) or min(depth_mm, surface_mm, band_mm) < 0:
        raise ValueError("Depth, surface offset and band width must be finite and nonnegative")
    dose = sitk.GetArrayFromImage(image).astype(float)
    if dose.ndim != 3 or not np.isfinite(dose).all() or np.any(dose < 0):
        raise ValueError("Dose must be a finite, nonnegative 3D image")
    spacing = np.asarray(image.GetSpacing())[::-1]
    lat, bm = AXIS[lateral], AXIS[beam]
    third = ({0, 1, 2} - {lat, bm}).pop()
    projection_info = {}
    centers = (np.arange(dose.shape[bm]) + .5) * spacing[bm]
    if depth_reduction == "slice":
        if depth_range_mm is not None:
            raise ValueError("A depth interval requires mean or integral reduction")
        offset = surface_mm + depth_mm
        if offset > dose.shape[bm] * spacing[bm]:
            raise ValueError("Requested depth is outside the image")
        idx_from_entry = int(np.argmin(abs(centers - offset)))
        idx = idx_from_entry if entry == "start" else dose.shape[bm] - 1 - idx_from_entry
        slab = np.take(dose, idx, axis=bm)
    elif depth_reduction in ("mean", "integral"):
        if surface_mm != 0:
            raise ValueError("For projections, specify the depth interval from the image entrance face; surface offset must be zero")
        slab, projection_info = project_depth(image, beam, entry, depth_range_mm, depth_reduction)
        idx = idx_from_entry = None
    else:
        raise ValueError("Depth reduction must be slice, mean or integral")
    remaining = [a for a in range(3) if a != bm]
    if band_mm > 0:
        tpos = (np.arange(dose.shape[third]) - (dose.shape[third] - 1) / 2) * spacing[third]
        ids = np.flatnonzero(abs(tpos) <= band_mm / 2 + 1e-10)
        if len(ids) == 0:
            raise ValueError("Band width contains no voxel centres")
        slab = np.take(slab, ids, axis=remaining.index(third))
    profile = slab.mean(axis=remaining.index(third))
    # Coordinates are signed distances along the local image lateral axis;
    # record the full origin/direction separately for mapping back to world.
    x = (np.arange(profile.size) - (profile.size - 1) / 2) * spacing[lat]
    meta = dict(beam_axis=beam, lateral_axis=lateral, entry=entry,
                requested_depth_mm=depth_mm if depth_reduction == "slice" else None, surface_offset_mm=surface_mm,
                sampled_depth_mm=float(centers[idx_from_entry] - surface_mm) if idx_from_entry is not None else None,
                slice_index=idx, band_mm=band_mm, reduction="mean", units="Gy",
                origin=image.GetOrigin(), direction=image.GetDirection(), spacing=image.GetSpacing())
    meta["depth_reduction"] = depth_reduction
    meta.update(projection_info)
    return x, profile, meta


def main(args):
    import json
    image = sitk.ReadImage(str(args.input))
    x, y, meta = extract(image, args.lateral, args.beam, args.entry, args.depth_mm,
                         args.surface_mm, args.band_mm,
                         getattr(args, "depth_reduction", "slice"), getattr(args, "depth_range_mm", None))
    if args.normalize:
        if y.max() <= 0:
            raise ValueError("Cannot normalize an empty dose profile")
        y = y / y.max()
        meta["units"] = "relative dose"
    args.output.parent.mkdir(parents=True, exist_ok=True)
    dose_header = "dose_relative" if args.normalize else ("dose_Gy_mm" if meta["units"] == "Gy mm" else "dose_Gy")
    np.savetxt(args.output, np.column_stack([x, y]), delimiter=",",
               header="position_mm," + dose_header, comments="")
    args.output.with_suffix(".json").write_text(json.dumps(meta, indent=2) + "\n")
