"""Moving top-hat averaging and optional downsampling of a dose profile."""
import numpy as np
from scipy.signal import find_peaks
from .metrics import measure


def top_hat(x, dose, width_mm):
    """Convolve the whole profile with a centred, unit-area top hat.

    Treat each scored voxel as a constant dose over its physical width. Integrate
    fractional edge voxels so the requested filter width is not rounded to an
    odd number of samples. Return on the original grid, with NaN where the full
    filter extends beyond the exported data. Width zero returns the input.
    """
    x, dose = np.asarray(x, dtype=float), np.asarray(dose, dtype=float)
    if (x.ndim != 1 or x.size < 3 or dose.shape != x.shape
            or not np.isfinite(x).all() or not np.isfinite(dose).all()
            or np.any(dose < 0)):
        raise ValueError("Use finite position/dose arrays with nonnegative dose and at least three samples")
    dx = np.diff(x)
    if np.any(dx <= 0) or not np.allclose(dx, np.median(dx), rtol=1e-4, atol=1e-8):
        raise ValueError("Top-hat filtering requires an increasing uniform voxel grid")
    if not np.isfinite(width_mm) or width_mm < 0:
        raise ValueError("Filter total width must be finite and nonnegative")
    if width_mm == 0:
        return dose.copy()
    spacing = float(np.median(dx))
    edges = x[0] - spacing / 2 + np.arange(x.size + 1) * spacing
    cumulative = np.r_[0., np.cumsum(dose * spacing)]
    left, right = x - width_mm / 2, x + width_mm / 2
    supported = (left >= edges[0] - 1e-8) & (right <= edges[-1] + 1e-8)
    result = (np.interp(right, edges, cumulative) - np.interp(left, edges, cumulative)) / width_mm
    result = np.maximum(result, 0.)  # Roundoff at zero-dose windows.
    result[~supported] = np.nan
    return result


def sample_profile(x, profile, step_mm=None, origin_mm=0.):
    """Keep native samples or interpolate a profile onto a coarser grid.

    Grid centres are origin + n * step. Sampling adds no averaging window.
    The independent sampling study passes the original, unfiltered dose.
    """
    x, filtered = np.asarray(x, dtype=float), np.asarray(profile, dtype=float)
    if x.ndim != 1 or filtered.shape != x.shape or not np.isfinite(x).all():
        raise ValueError("Use matching 1D position and filtered-dose arrays")
    supported = np.isfinite(filtered)
    if supported.sum() < 3:
        raise ValueError("The requested filter has fewer than three supported output samples")
    x, filtered = x[supported], filtered[supported]
    if step_mm is None:
        return x, filtered
    native_spacing = float(np.median(np.diff(x)))
    if not np.isfinite([step_mm, origin_mm]).all() or step_mm < native_spacing - 1e-8:
        raise ValueError("Resampling step must be at least the original voxel spacing, with finite grid origin")
    first = int(np.ceil((x[0] - origin_mm) / step_mm - 1e-10))
    last = int(np.floor((x[-1] - origin_mm) / step_mm + 1e-10))
    centers = origin_mm + np.arange(first, last + 1) * step_mm
    return centers, np.interp(centers, x, filtered)


def pattern_metrics(x, dose, roi_mm, pitch_mm):
    """Re-detect the pattern and measure point PVDR after filtering/resampling."""
    x, dose = np.asarray(x), np.asarray(dose)
    roi = np.asarray(roi_mm, dtype=float)
    if roi.shape != (2,) or not np.isfinite(roi).all() or roi[0] >= roi[1]:
        raise ValueError("Choose a finite increasing field ROI")
    if not np.isfinite(pitch_mm) or pitch_mm <= 0:
        raise ValueError("Slit pitch must be finite and positive")
    selected = (x >= roi[0]) & (x <= roi[1])
    x, dose = x[selected], dose[selected]
    if x.size < 3 or not np.isfinite(dose).all() or np.any(dose < 0):
        raise ValueError("The measurement field needs at least three finite nonnegative samples")
    dx = np.diff(x)
    if np.any(dx <= 0) or not np.allclose(dx, np.median(dx), rtol=1e-4, atol=1e-8):
        raise ValueError("Pattern measurement requires a uniform increasing grid")
    peaks, _ = find_peaks(dose, distance=max(1, int(.7 * pitch_mm / dx[0])),
                          prominence=.15 * (dose.max() - dose.min()), height=.3 * dose.max())
    result = dict(pvdr=None, peak_count=int(peaks.size), mean_peak_dose_Gy=None,
                  mean_valley_dose_Gy=None, fwhm_mean_mm=None, pitch_mean_mm=None,
                  modulation=None, peak_positions_mm=x[peaks].tolist(),
                  valley_positions_mm=[], fwhm_per_peak_mm=[], status="fewer than two resolved peaks")
    if peaks.size < 2:
        return result
    metrics = measure(x, dose, pitch_mm, peak_window_mm=0., valley_window_mm=0.)
    peak_mean = float(np.interp(metrics["peak_positions_mm"], x, dose).mean())
    valley_mean = float(np.interp(metrics["valley_positions_mm"], x, dose).mean())
    widths = [v for v in metrics["fwhm_above_local_baseline_mm"] if v is not None]
    result.update(pvdr=metrics["pvdr_point"], mean_peak_dose_Gy=peak_mean,
                  mean_valley_dose_Gy=valley_mean, fwhm_mean_mm=float(np.mean(widths)) if widths else None,
                  pitch_mean_mm=metrics["pitch_mean_mm"],
                  modulation=(peak_mean - valley_mean) / (peak_mean + valley_mean) if peak_mean + valley_mean > 0 else None,
                  peak_positions_mm=metrics["peak_positions_mm"], valley_positions_mm=metrics["valley_positions_mm"],
                  fwhm_per_peak_mm=metrics["fwhm_above_local_baseline_mm"],
                  status="ok" if metrics["pvdr_point"] is not None else "zero mean valley dose; PVDR undefined")
    return result
