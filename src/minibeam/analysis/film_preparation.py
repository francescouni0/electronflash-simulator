"""Calibrate GAF scans, straighten parallel minibeams and export physical profiles."""
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.optimize import minimize_scalar

from .film import Calibration, average_scans
from ..io.runs import fingerprint, prepare_output


def physical_grid(shape, spacing):
    """Pixel-centre positions relative to the scan centre, in millimetres."""
    height, width = shape
    sx, sy = spacing
    return (np.arange(width) - (width-1)/2)*sx, (np.arange(height) - (height-1)/2)*sy


def sample_rotated(image, spacing, angle_deg, x_mm, y_mm):
    """Inverse-map a physical rotation with bilinear interpolation.

    Positive angles rotate counterclockwise in an origin='lower' dose plot.
    Missing pixels and rotated corners stay missing; they never become zero dose.
    Requiring full interpolation support avoids blending valid dose with holes.
    """
    theta = np.deg2rad(angle_deg)
    x_input = np.cos(theta)*x_mm + np.sin(theta)*y_mm
    y_input = -np.sin(theta)*x_mm + np.cos(theta)*y_mm
    height, width = image.shape
    coords = np.array([y_input/spacing[1] + (height-1)/2,
                       x_input/spacing[0] + (width-1)/2])
    valid = np.isfinite(image)
    values = map_coordinates(np.where(valid, image, 0.), coords, order=1,
                             mode="constant", cval=0., prefilter=False)
    support = map_coordinates(valid.astype(float), coords, order=1,
                              mode="constant", cval=0., prefilter=False)
    return np.where(support >= 1-1e-6, values, np.nan)


def projection_score(image, lateral):
    axis = 1 if lateral == "y" else 0
    count = np.isfinite(image).sum(axis=axis)
    profile = np.divide(np.nansum(image, axis=axis), count,
        out=np.full(count.shape, np.nan, dtype=float), where=count > 0)
    usable = (count >= .75*image.shape[axis]) & np.isfinite(profile)
    if usable.sum() < 10 or profile[usable].mean() <= 0:
        return -np.inf
    # Aligned stripes produce a sharper transverse projection. Dividing by
    # squared mean prevents a brighter crop from winning solely on total dose.
    return float(np.var(profile[usable]) / np.mean(profile[usable])**2)


def estimate_angle(dose, spacing, lateral="auto", limit_deg=8., roi_mm=None,
                   manual_angle_deg=None, max_dose_gy=40.):
    x, y = physical_grid(dose.shape, spacing)
    if roi_mm is None:
        # Stay away from scanner/film edges and their very bright artifacts.
        roi_mm = [x[0]*.75, x[-1]*.75, y[0]*.75, y[-1]*.75]
    if len(roi_mm) != 4 or not np.isfinite(roi_mm).all() or roi_mm[0] >= roi_mm[1] or roi_mm[2] >= roi_mm[3]:
        raise ValueError("Angle ROI must be increasing XMIN XMAX YMIN YMAX in mm")
    if roi_mm[0] < x[0] or roi_mm[1] > x[-1] or roi_mm[2] < y[0] or roi_mm[3] > y[-1]:
        raise ValueError("Angle ROI lies outside the film image")
    step = max(.2, min(spacing))
    gx, gy = np.meshgrid(np.arange(roi_mm[0], roi_mm[1]+step/10, step),
                         np.arange(roi_mm[2], roi_mm[3]+step/10, step))
    interior = dose[(y >= roi_mm[2]) & (y <= roi_mm[3])][:, (x >= roi_mm[0]) & (x <= roi_mm[1])]
    values = interior[np.isfinite(interior)]
    if not values.size or values.max() <= 0:
        raise ValueError("Angle ROI contains no valid positive dose")
    # Clipping is ONLY for angle estimation. Exported dose is never clipped.
    cap = min(max_dose_gy, float(np.percentile(values, 99)))
    detection = np.clip(dose, 0., cap)
    axes = ("x", "y") if lateral == "auto" else (lateral,)
    if any(axis not in ("x", "y") for axis in axes):
        raise ValueError("Profile axis must be auto, x or y")
    if not np.isfinite(limit_deg) or not 0 < limit_deg < 45:
        raise ValueError("Angle search limit must be greater than 0 and less than 45 degrees")
    if manual_angle_deg is not None and not np.isfinite(manual_angle_deg):
        raise ValueError("Manual straightening angle must be finite")
    angles = np.array([manual_angle_deg]) if manual_angle_deg is not None else np.linspace(-limit_deg, limit_deg, int(np.ceil(2*limit_deg/.1))+1)
    scores = []
    for angle in angles:
        sampled = sample_rotated(detection, spacing, angle, gx, gy)
        scores.append([projection_score(sampled, axis) for axis in axes])
    scores = np.asarray(scores)
    if not np.isfinite(scores).any():
        raise ValueError("Insufficient valid film pixels for angle estimation; change the angle ROI")
    angle_index, axis_index = np.unravel_index(np.argmax(scores), scores.shape)
    selected_axis = axes[axis_index]
    angle = float(angles[angle_index])
    if manual_angle_deg is None:
        if angle_index in (0, len(angles)-1):
            raise ValueError("Straightening angle reached the search limit; increase --angle-limit-deg or set --straighten-angle-deg")
        def loss(trial):
            return -projection_score(sample_rotated(detection, spacing, trial, gx, gy), selected_axis)
        fit = minimize_scalar(loss, bounds=(angles[angle_index-1], angles[angle_index+1]),
                              method="bounded", options={"xatol": .005})
        if fit.success and np.isfinite(fit.fun):
            angle = float(fit.x)
    report = dict(rotation_deg=angle, convention="counterclockwise in scanner x/y with origin lower",
        method="manual" if manual_angle_deg is not None else "maximum transverse projection contrast",
        lateral_axis=selected_axis, angle_roi_xy_mm=list(map(float, roi_mm)),
        angle_limit_deg=limit_deg, detection_clip_gy=cap,
        interpolation="bilinear in physical millimetres; complete finite support required")
    return angle, selected_axis, report, angles, scores, axes


def extract_straight_profile(dose, spacing, lateral, band_mm=4., band_center_mm=0.,
                             roi_mm=(-25., 25.), min_valid_fraction=.9):
    if not np.isfinite([band_mm, band_center_mm, min_valid_fraction]).all() or band_mm <= 0 or not 0 < min_valid_fraction <= 1:
        raise ValueError("Band must be positive and minimum valid fraction must be in (0, 1]")
    x, y = physical_grid(dose.shape, spacing)
    positions, across = (y, x) if lateral == "y" else (x, y)
    band_ids = np.flatnonzero(abs(across-band_center_mm) <= band_mm/2+1e-10)
    if not band_ids.size:
        raise ValueError("Averaging band contains no pixel centres")
    if band_center_mm-band_mm/2 < across[0] or band_center_mm+band_mm/2 > across[-1]:
        raise ValueError("Averaging band lies outside the straightened image")
    band = np.take(dose, band_ids, axis=1 if lateral == "y" else 0)
    reduction_axis = 1 if lateral == "y" else 0
    counts = np.isfinite(band).sum(axis=reduction_axis)
    profile = np.divide(np.nansum(band, axis=reduction_axis), counts,
        out=np.full(counts.shape, np.nan, dtype=float), where=counts > 0)
    coverage = counts/band_ids.size
    if len(roi_mm) != 2 or not np.isfinite(roi_mm).all() or roi_mm[0] >= roi_mm[1]:
        raise ValueError("Profile ROI must be increasing MIN MAX positions in mm")
    if roi_mm[0] < positions[0] or roi_mm[1] > positions[-1]:
        raise ValueError("Profile ROI extends outside the film; reduce --profile-roi-mm")
    selected = (positions >= roi_mm[0]) & (positions <= roi_mm[1])
    if selected.sum() < 3:
        raise ValueError("Profile ROI contains fewer than three samples")
    valid_profile = np.isfinite(profile[selected]) & (coverage[selected] >= min_valid_fraction)
    if not valid_profile.all():
        bad = positions[selected][~valid_profile]
        raise ValueError(f"Profile has insufficient valid dose at {bad.size} positions ({bad[0]:g} to {bad[-1]:g} mm). Review the saved dose map and choose a valid band/ROI; no invalid rows are silently removed.")
    if profile[selected].max() <= 0:
        raise ValueError("Extracted profile has no positive dose")
    return positions[selected], profile[selected], coverage[selected]


def prepare_film(before_folder, after_folder, film, calibration_path, output,
                 registration="strict", lateral="auto", band_mm=4., band_center_mm=0.,
                 profile_roi_mm=(-25., 25.), angle_limit_deg=8., angle_roi_mm=None,
                 straighten_angle_deg=None, min_valid_fraction=.9, roi_radius_mm=4.5):
    before, spacing, before_paths = average_scans(Path(before_folder), film)
    after, after_spacing, after_paths = average_scans(Path(after_folder), film)
    if not np.allclose(spacing, after_spacing):
        raise ValueError("Before/after pixel sizes differ")
    original_shapes = [list(before.shape), list(after.shape)]
    if registration not in ("strict", "center-crop", "top-left-crop"):
        raise ValueError("Unsupported registration choice")
    if registration == "strict" and before.shape != after.shape:
        raise ValueError("Before/after dimensions differ. Supply registered scans or explicitly select --registration center-crop for exploration.")
    if registration != "strict":
        shape = np.minimum(before.shape, after.shape)
        def crop(image):
            start = (np.asarray(image.shape)-shape)//2 if registration == "center-crop" else np.zeros(2, dtype=int)
            return image[start[0]:start[0]+shape[0], start[1]:start[1]+shape[1]]
        before, after = crop(before), crop(after)
    calibration_record = json.loads(Path(calibration_path).read_text())
    if calibration_record.get("schema_version") != 1 or calibration_record.get("model") != "a*netOD + b*netOD**n":
        raise ValueError("Unsupported calibration schema or model")
    calibration = Calibration(**calibration_record["coefficients"])
    dose, od = calibration.dose(before, after)
    output = prepare_output(output)
    # Preserve both calibrated data and straightened data for review.
    np.save(output / "dose_Gy.npy", dose)
    np.save(output / "netOD.npy", od)
    angle, lateral, straightening, angles, scores, axes = estimate_angle(dose, spacing,
        lateral, angle_limit_deg, angle_roi_mm, straighten_angle_deg, calibration.max_dose_gy)
    x, y = physical_grid(dose.shape, spacing)
    gx, gy = np.meshgrid(x, y)
    straight = sample_rotated(dose, spacing, angle, gx, gy)
    np.save(output / "dose_straight_Gy.npy", straight)
    np.savetxt(output / "angle_search.csv", np.column_stack([angles, scores]), delimiter=",",
        header="rotation_deg,"+",".join(f"contrast_{axis}" for axis in axes), comments="")
    roi_mask = (gx**2+gy**2) <= roi_radius_mm**2
    roi_values = dose[roi_mask & np.isfinite(dose)]
    report = dict(schema_version=1, film=film, units="Gy", pixel_spacing_xy_mm=list(spacing),
        scan_averaging=dict(method="arithmetic mean of red-channel intensities",
            applied_before="net optical density and dose calibration",
            before_count=len(before_paths), after_count=len(after_paths),
            before_scans=[str(p.resolve()) for p in before_paths],
            after_scans=[str(p.resolve()) for p in after_paths]),
        input_fingerprints=[fingerprint(p) for p in before_paths+after_paths+[Path(calibration_path)]],
        original_shapes=original_shapes, registration=registration, registration_verified=False,
        baseline_pairing_verified=False,
        straightening=straightening, lateral_axis=lateral, band_mm=band_mm,
        band_center_mm=band_center_mm, profile_roi_mm=list(profile_roi_mm),
        min_valid_fraction=min_valid_fraction, negative_od_fraction=float(np.mean(od < 0)),
        invalid_fraction=float(np.mean(~np.isfinite(dose))),
        above_calibration_range_fraction=float(np.mean(dose > calibration.max_dose_gy)),
        roi_radius_mm=roi_radius_mm, roi_mean_dose_gy=float(roi_values.mean()) if roi_values.size else None,
        calibration=calibration_record, coordinates="mm from scan centre after rigid rotation; profile axis perpendicular to beam stripes")
    (output / "film.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    # Save a map even if the requested profile region needs adjustment.
    plot_preview(dose, straight, spacing, angle, lateral, band_mm, band_center_mm,
                 profile_roi_mm, output, calibration.max_dose_gy)
    positions, profile, coverage = extract_straight_profile(straight, spacing, lateral,
        band_mm, band_center_mm, profile_roi_mm, min_valid_fraction)
    np.savetxt(output / "profile.csv", np.column_stack([positions, profile]), delimiter=",",
        header="position_mm,dose_Gy", comments="")
    np.savetxt(output / "profile_coverage.csv", np.column_stack([positions, coverage]), delimiter=",",
        header="position_mm,valid_fraction", comments="")
    report["profile_valid_fraction_min"] = float(coverage.min())
    report["profile_samples"] = int(positions.size)
    (output / "film.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    plot_profile(positions, profile, output)
    return report


def plot_preview(original, straight, spacing, angle, lateral, band_mm, band_center_mm,
                 roi_mm, output, max_dose_gy):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    height, width = original.shape
    extent = [-width*spacing[0]/2, width*spacing[0]/2, -height*spacing[1]/2, height*spacing[1]/2]
    finite = original[np.isfinite(original)]
    vmax = min(max_dose_gy, float(np.percentile(finite, 99.5)))
    fig, panels = plt.subplots(1, 2, figsize=(13, 6), layout="constrained")
    for ax, data, title in zip(panels, (original, straight),
                             ("Calibrated dose: original tilt", f"Straightened dose: rotation {angle:+.3f}°")):
        artist = ax.imshow(data, origin="lower", extent=extent, cmap="inferno", vmin=0, vmax=vmax)
        ax.set(title=title, xlabel="Film x (mm)", ylabel="Film y (mm)")
        ax.grid(alpha=.15)
    # Mark the actual averaging strip and profile limits on the corrected map.
    from matplotlib.patches import Rectangle
    bounds = (band_center_mm-band_mm/2, roi_mm[0], band_mm, roi_mm[1]-roi_mm[0]) if lateral == "y" else (roi_mm[0], band_center_mm-band_mm/2, roi_mm[1]-roi_mm[0], band_mm)
    panels[1].add_patch(Rectangle(bounds[:2], bounds[2], bounds[3], fill=False,
                                 edgecolor="cyan", linewidth=1.5, label="Profile averaging band"))
    panels[1].legend(loc="upper right")
    fig.colorbar(artist, ax=panels, label="Dose (Gy); display limited to suppress edge artifacts", shrink=.75)
    fig.savefig(output / "straightening.png", dpi=160)
    plt.close(fig)


def plot_profile(positions, profile, output):
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(11, 4), layout="constrained")
    ax.plot(positions, profile)
    ax.set(title="Film profile extracted after straightening", xlabel="Position across minibeams (mm)", ylabel="Film dose (Gy)")
    ax.grid(alpha=.2)
    fig.savefig(output / "profile.png", dpi=160)
    plt.close(fig)


def add_straightening_arguments(parser):
    parser.add_argument("--straighten-angle-deg", type=float, help="Manual applied rotation; positive is counterclockwise in the dose plot. Default: estimate automatically")
    parser.add_argument("--angle-limit-deg", type=float, default=8., help="Automatic angle search within ± this value")
    parser.add_argument("--angle-roi-mm", type=float, nargs=4, metavar=("XMIN", "XMAX", "YMIN", "YMAX"), help="Interior region used to detect beam tilt; default excludes outer 12.5%% on each side")
    parser.add_argument("--profile-roi-mm", type=float, nargs=2, default=(-25., 25.), metavar=("MIN", "MAX"), help="Export profile positions in this region after straightening")
    parser.add_argument("--band-center-mm", type=float, default=0., help="Averaging-band centre along the straightened stripe direction")
    parser.add_argument("--min-valid-fraction", type=float, default=.9, help="Required finite pixel fraction at every exported profile position")
