"""Profile comparisons with explicit normalization, registration and common support."""
import json
import numpy as np


def load_profile(path):
    if path.suffix.lower() in (".tif", ".tiff"):
        raise ValueError("A TIFF scan is not a CSV dose profile. Process the before/after film scans "
                         "with scripts/prepare_film.py to calibrate and straighten them first, then compare the resulting profile.csv.")
    first = path.read_text().splitlines()[0].lstrip("# ")
    delimiter = ";" if first.count(";") > first.count(",") else ","
    try:
        [float(v) for v in first.split(delimiter)]
        skip = 0
    except ValueError:
        skip = 1
    a = np.loadtxt(path, delimiter=delimiter, skiprows=skip, ndmin=2)
    if a.shape[1] != 2 or a.shape[0] < 3 or not np.isfinite(a).all():
        raise ValueError(f"Profile needs at least three finite position/dose pairs: {path}")
    a = a[np.argsort(a[:, 0])]
    x, y = a.T
    if np.any(np.diff(x) <= 0) or np.any(y < 0) or y.max() <= 0:
        raise ValueError("Positions must be unique and doses nonnegative with a positive maximum")
    return x, y


def compare(reference, candidate, roi, shift_mm=0., max_shift_mm=0., normalize=True):
    rx, ry = reference
    cx, cy = candidate
    lo, hi = roi
    if not np.isfinite([lo, hi, shift_mm, max_shift_mm]).all() or lo >= hi or max_shift_mm < 0:
        raise ValueError("Invalid ROI or registration bound")
    # A fixed domain fully supported for EVERY trial shift avoids improving
    # the score merely by discarding mismatching parts of a profile.
    guard_lo = max(lo, rx[0], cx[0] + shift_mm + max_shift_mm)
    guard_hi = min(hi, rx[-1], cx[-1] + shift_mm - max_shift_mm)
    dx = max(float(np.median(np.diff(rx))), float(np.median(np.diff(cx))))
    grid = np.arange(guard_lo, guard_hi + dx * 1e-7, dx)
    if len(grid) < 3:
        raise ValueError("Profiles have insufficient common support in the requested ROI")
    r = np.interp(grid, rx, ry)
    # Normalize both maxima over the same fixed physical ROI, before alignment.
    # Retain native peak amplitudes even when the common grid misses a peak.
    rmask = (rx >= guard_lo) & (rx <= guard_hi)
    rnorm = max(r.max(), ry[rmask].max(initial=0.)) if normalize else 1.
    cmask = (cx >= guard_lo - shift_mm) & (cx <= guard_hi - shift_mm)
    if not cmask.any():
        raise ValueError("No candidate samples in ROI")
    cnorm = cy[cmask].max() if normalize else 1.
    if min(rnorm, cnorm) <= 0:
        raise ValueError("Cannot normalize a zero-dose ROI")
    r = r / rnorm
    def evaluate(shift):
        c = np.interp(grid, cx + shift, cy) / cnorm
        return float(np.mean((r - c) ** 2)), c
    initial_mse, _ = evaluate(shift_mm)
    selected = shift_mm
    if max_shift_mm:
        shifts = np.linspace(shift_mm - max_shift_mm, shift_mm + max_shift_mm,
                             max(3, int(np.ceil(2 * max_shift_mm / (dx / 10))) + 1))
        losses = np.asarray([evaluate(s)[0] for s in shifts])
        selected = float(shifts[np.argmin(losses)])
    _, c = evaluate(selected)
    residual = r - c
    scale = 100 if normalize else 1
    report = dict(roi_requested_mm=list(roi), roi_used_mm=[float(grid[0]), float(grid[-1])],
                  points=len(grid), grid_spacing_mm=dx, shift_mm=selected,
                  initial_shift_mm=shift_mm,
                  alignment_at_search_boundary=bool(max_shift_mm and np.isclose(abs(selected-shift_mm), max_shift_mm)),
                  max_shift_mm=max_shift_mm, normalize=normalize,
                  reference_normalizer=float(rnorm), candidate_normalizer=float(cnorm),
                  mae=float(abs(residual).mean()*scale), rmse=float(np.sqrt(np.mean(residual**2))*scale),
                  bias=float(residual.mean()*scale), unaligned_rmse=float(np.sqrt(initial_mse)*scale),
                  error_units="percentage points of normalized dose" if normalize else "input dose units",
                  residual_sign="reference minus candidate", extrapolation=False, smoothing=False)
    return grid, r, c, report


def main(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x, r, c, report = compare(load_profile(args.reference), load_profile(args.candidate), args.roi,
                              args.shift_mm, args.max_shift_mm, not args.absolute)
    report.update(reference=str(args.reference.resolve()), candidate=str(args.candidate.resolve()),
                  reference_label=args.reference_label, candidate_label=args.candidate_label)
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "comparison.json").write_text(json.dumps(report, indent=2) + "\n")
    np.savetxt(args.output / "profiles.csv", np.column_stack([x, r, c, r-c]), delimiter=",",
               header="position_mm,reference,candidate,residual", comments="")
    fig, axs = plt.subplots(2, 1, figsize=(10, 6), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
    axs[0].plot(x, r, label=args.reference_label)
    axs[0].plot(x, c, label=args.candidate_label)
    axs[0].set_ylabel("Dose" if args.absolute else "Normalized dose")
    axs[0].set_title(f"RMSE {report['rmse']:.2f}; shift {report['shift_mm']:.3f} mm")
    axs[0].legend()
    axs[1].plot(x, (r-c)*(1 if args.absolute else 100))
    axs[1].axhline(0, color="gray", lw=.7)
    axs[1].set(xlabel="Lateral position (mm)", ylabel="Residual" if args.absolute else "Residual (pp)")
    for ax in axs:
        ax.grid(alpha=.2)
    fig.tight_layout()
    fig.savefig(args.output / "comparison.png", dpi=160)
    plt.close(fig)
    print(json.dumps(report, indent=2))
