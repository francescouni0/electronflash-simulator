"""Summarize voxel uncertainties from the same DoseActor without assuming covariance."""
import argparse
from pathlib import Path
import json
import numpy as np
import SimpleITK as sitk


def slab_profile(dose_image, uncertainty_image, band_mm=4., depth_range_mm=None):
    """Propagate voxel errors to an x profile averaged over y and depth.

    Edep relative errors also apply to dose in homogeneous water with fixed
    voxel mass. Without covariance, return both the independent-voxel estimate
    and the upper bound sum(w*sigma), not an exact profile standard error.
    """
    from .profiles import extract

    for attribute in ("GetSize", "GetSpacing", "GetOrigin", "GetDirection"):
        if not np.allclose(getattr(dose_image, attribute)(), getattr(uncertainty_image, attribute)()):
            raise ValueError("Dose and uncertainty must share size, spacing, origin and direction")
    x, profile, info = extract(dose_image, band_mm=band_mm,
        depth_reduction="mean", depth_range_mm=depth_range_mm)
    dose = sitk.GetArrayFromImage(dose_image).astype(float)
    relative = sitk.GetArrayFromImage(uncertainty_image).astype(float)
    ny = dose.shape[1]
    y = (np.arange(ny) - (ny - 1)/2) * dose_image.GetSpacing()[1]
    selected_y = np.ones(ny, dtype=bool) if band_mm == 0 else abs(y) <= band_mm/2 + 1e-10
    depth_weights = np.asarray(info["slice_overlap_lengths_mm"]) / info["integrated_thickness_mm"]
    selected_z = depth_weights > 0
    dose = dose[selected_z][:, selected_y]
    relative = relative[selected_z][:, selected_y]
    positive = dose > 0
    if np.any(~np.isfinite(relative[positive])) or np.any(relative[positive] < 0):
        raise ValueError("Invalid uncertainty in selected positive-dose voxels")
    sigma = np.zeros_like(dose)
    sigma[positive] = dose[positive] * relative[positive]
    weights = depth_weights[selected_z, None, None] / int(selected_y.sum())
    weighted_sigma = weights * sigma
    independent = np.sqrt(np.sum(weighted_sigma**2, axis=(0, 1)))
    upper = np.sum(weighted_sigma, axis=(0, 1))
    report = dict(extraction=info,
        definition="Profile standard-error estimate and upper bound from marginal voxel standard errors",
        independent_assumption="Zero covariance between contributing voxels; not guaranteed by transport",
        upper_bound="sum(weight * voxel standard error); permits fully positively correlated voxels",
        dose_uncertainty_basis="Edep relative standard errors applied to homogeneous-water dose with fixed voxel masses",
        zero_dose_policy="Zero scored dose contributes zero estimated error; this does not establish zero true uncertainty",
        missing_covariance=True, units="Gy",
        upstream_phase_space_uncertainty_included=False)
    return x, profile, independent, upper, report


def summarize(dose_image, uncertainty_image, threshold=.01, peak_fraction=.5):
    for attribute in ("GetSize", "GetSpacing", "GetOrigin", "GetDirection"):
        if not np.allclose(getattr(dose_image, attribute)(), getattr(uncertainty_image, attribute)()):
            raise ValueError("Dose and uncertainty must share size, spacing, origin and direction")
    dose = sitk.GetArrayViewFromImage(dose_image)
    unc = sitk.GetArrayViewFromImage(uncertainty_image)
    if not np.isfinite(dose).all() or dose.max() <= 0 or np.any(dose < 0):
        raise ValueError("Dose is invalid or empty")
    if not 0 <= threshold < peak_fraction < 1:
        raise ValueError("Require 0 <= dose threshold < peak fraction < 1")
    significant = dose > threshold*dose.max()
    if not np.isfinite(unc[significant]).all() or np.any(unc[significant] < 0):
        raise ValueError("Invalid uncertainty in significant-dose voxels")
    report = {"definition": "relative standard error in individual voxels; not uncertainty of averaged profiles or PVDR"}
    for name, mask in [("high_dose", significant & (dose > peak_fraction*dose.max())),
                       ("lower_dose", significant & (dose <= peak_fraction*dose.max()))]:
        values = unc[mask]
        report[name] = dict(voxels=int(values.size), mean=float(values.mean()) if values.size else None,
                            median=float(np.median(values)) if values.size else None)
    return report


def add_arguments(parser):
    parser.add_argument("--dose", type=Path, required=True)
    parser.add_argument("--uncertainty", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)


def main(args=None):
    if args is None:
        parser = argparse.ArgumentParser(description=__doc__)
        add_arguments(parser)
        args = parser.parse_args()
    report = summarize(sitk.ReadImage(str(args.dose)), sitk.ReadImage(str(args.uncertainty)))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
