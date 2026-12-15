"""Red-channel scan averaging and EBT-XD net optical-density calibration."""
from dataclasses import dataclass
import json
import re
import numpy as np
import tifffile
from ..io.runs import fingerprint


@dataclass(frozen=True)
class Calibration:
    a: float = 29.31498361
    b: float = 110.36071005
    n: float = 3.10849762
    max_dose_gy: float = 40.

    def __post_init__(self):
        if not np.isfinite([self.a, self.b, self.n, self.max_dose_gy]).all() or min(self.a, self.b) < 0 or self.n <= 0 or self.max_dose_gy <= 0:
            raise ValueError("Invalid calibration coefficients or dose range")

    def dose(self, before, after):
        if before.shape != after.shape:
            raise ValueError("Before/after images must have identical registered shapes")
        valid = np.isfinite(before) & np.isfinite(after) & (before > 0) & (after > 0)
        od = np.full(before.shape, np.nan)
        od[valid] = np.log10(before[valid] / after[valid])
        valid &= od >= 0
        dose = np.full(before.shape, np.nan)
        dose[valid] = self.a * od[valid] + self.b * od[valid] ** self.n
        return dose, od


def read_red(path):
    with tifffile.TiffFile(path) as f:
        page = f.pages[0]
        image = page.asarray()
        unit = page.tags.get("ResolutionUnit")
        resolution = [page.tags.get(k) for k in ("XResolution", "YResolution")]
        if unit is None or int(unit.value) not in (2, 3) or any(v is None for v in resolution):
            raise ValueError(f"Missing physical scanner resolution: {path}")
        mm_per_unit = 25.4 if int(unit.value) == 2 else 10.
        spacing = tuple(mm_per_unit / (v.value[0] / v.value[1]) for v in resolution)
        if image.ndim == 3:
            if image.shape[-1] != 3 or int(page.photometric) != 2:
                raise ValueError(f"Expected RGB TIFF: {path}")
            image = image[..., 0]  # tifffile uses RGB, unlike OpenCV's BGR.
        if image.ndim != 2:
            raise ValueError(f"Expected 2D red channel: {path}")
        return image.astype(float), spacing


def average_scans(folder, film):
    """Average repeated red intensities before the nonlinear netOD/dose conversion."""
    pattern = re.compile(rf"^{re.escape(film)}_\d+\.tiff?$", re.I)
    paths = sorted(p for p in folder.iterdir() if pattern.match(p.name))
    if len(paths) < 3:
        raise ValueError(f"Need at least three repeated scans of {film}: {folder}")
    arrays = []
    reference_spacing = None
    for p in paths:
        image, spacing = read_red(p)
        if arrays and (image.shape != arrays[0].shape or not np.allclose(spacing, reference_spacing)):
            raise ValueError(f"Repeated scans have incompatible geometry: {p}")
        arrays.append(image)
        reference_spacing = spacing
    # Keep the mean in floating point; no rounding back to uint16 before log10.
    return np.mean(arrays, axis=0), reference_spacing, paths


def main(args):
    # The film command always exports a profile AFTER straightening the dose.
    from .film_preparation import prepare_film
    report = prepare_film(args.before, args.after, args.film, args.calibration, args.output,
        registration=args.registration, lateral=args.lateral, band_mm=args.band_mm,
        roi_radius_mm=args.roi_radius_mm, band_center_mm=getattr(args, "band_center_mm", 0.),
        profile_roi_mm=getattr(args, "profile_roi_mm", (-25., 25.)),
        angle_limit_deg=getattr(args, "angle_limit_deg", 8.), angle_roi_mm=getattr(args, "angle_roi_mm", None),
        straighten_angle_deg=getattr(args, "straighten_angle_deg", None),
        min_valid_fraction=getattr(args, "min_valid_fraction", .9))
    print(f"Prepared {args.film}: rotation {report['straightening']['rotation_deg']:+.3f} degrees")
    print(f"Straightened CSV profile: {args.output / 'profile.csv'}")
