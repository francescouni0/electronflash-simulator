"""Minibeam widths, pitch and two explicit PVDR definitions."""
import json
import numpy as np
from scipy.signal import find_peaks
from .comparison import load_profile


def measure(x, y, pitch_mm, peak_window_mm=0., valley_window_mm=.2):
    dx = np.diff(x)
    if not np.allclose(dx, np.median(dx), rtol=1e-4, atol=1e-8):
        raise ValueError("Peak detection requires a uniform sample grid")
    if not np.isfinite([pitch_mm, peak_window_mm, valley_window_mm]).all() or pitch_mm <= 0 or min(peak_window_mm, valley_window_mm) < 0:
        raise ValueError("Pitch must be positive and window half-widths nonnegative")
    peaks, _ = find_peaks(y, distance=max(1, int(.7 * pitch_mm / dx[0])),
                          prominence=.15 * (y.max() - y.min()), height=.3 * y.max())
    if len(peaks) < 2:
        raise ValueError("PVDR requires at least two resolved peaks")
    valleys = np.array([a + np.argmin(y[a:b+1]) for a, b in zip(peaks[:-1], peaks[1:])])
    widths = []
    for k, p in enumerate(peaks):
        adjacent = valleys[max(0, k-1):min(len(valleys), k+1)]
        baseline = np.mean(y[adjacent])
        half = baseline + .5 * (y[p] - baseline)
        left, right = None, None
        left_bound = valleys[k-1] if k else 0
        right_bound = valleys[k] if k < len(valleys) else len(y)-1
        for i in range(p, left_bound, -1):
            if y[i-1] <= half <= y[i]:
                left = np.interp(half, [y[i-1], y[i]], [x[i-1], x[i]])
                break
        for i in range(p, right_bound):
            if y[i+1] <= half <= y[i]:
                right = np.interp(half, [y[i+1], y[i]], [x[i+1], x[i]])
                break
        widths.append(float(right-left) if left is not None and right is not None else None)
    def window(index, halfwidth, low, high):
        center = x[index]
        if center - halfwidth < low - 1e-8 or center + halfwidth > high + 1e-8:
            raise ValueError("PVDR window crosses an adjacent peak/valley or profile boundary")
        return float(y[np.abs(x-center) <= halfwidth + 1e-8].mean())
    pw = [window(p, peak_window_mm, x[valleys[k-1]] if k else x[0],
                 x[valleys[k]] if k < len(valleys) else x[-1]) for k, p in enumerate(peaks)]
    vw = [window(v, valley_window_mm, x[peaks[k]], x[peaks[k+1]]) for k, v in enumerate(valleys)]
    def ratio(a, b):
        return float(np.mean(a)/np.mean(b)) if np.mean(b) > 0 else None
    return dict(peak_positions_mm=x[peaks].tolist(), valley_positions_mm=x[valleys].tolist(),
                mean_peak_dose=float(np.mean(y[peaks])), mean_valley_dose=float(np.mean(y[valleys])),
                mean_peak_window_dose=float(np.mean(pw)), mean_valley_window_dose=float(np.mean(vw)),
                peak_count=len(peaks), pitch_mean_mm=float(np.diff(x[peaks]).mean()),
                fwhm_above_local_baseline_mm=widths, pvdr_point=ratio(y[peaks], y[valleys]),
                pvdr_window=ratio(pw, vw), peak_window_halfwidth_mm=peak_window_mm,
                valley_window_halfwidth_mm=valley_window_mm, pvdr_aggregation="mean peaks / mean valleys",
                zero_valley_policy="undefined ratios represented as null")


def main(args):
    x, y = load_profile(args.input)
    mask = (x >= args.roi[0]) & (x <= args.roi[1])
    if mask.sum() < 3:
        raise ValueError("ROI contains too few samples")
    report = measure(x[mask], y[mask], args.pitch_mm, args.peak_window_mm, args.valley_window_mm)
    print(json.dumps(report, indent=2))
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(report, indent=2) + "\n")
