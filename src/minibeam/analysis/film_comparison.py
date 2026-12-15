"""Film/Monte Carlo comparisons on a shared region, retaining native dose samples."""
import numpy as np

from .comparison import compare
from .metrics import measure


def profile_mean(x, dose, roi):
    """Length-weight native sample bins, including fractional bins at ROI edges."""
    edges = np.r_[x[0]-(x[1]-x[0])/2, (x[:-1]+x[1:])/2, x[-1]+(x[-1]-x[-2])/2]
    widths = np.maximum(0., np.minimum(edges[1:], roi[1])-np.maximum(edges[:-1], roi[0]))
    return float(np.dot(dose, widths)/widths.sum())


def pvdr(x, dose, pitch_mm, peak_halfwidth_mm=0., valley_halfwidth_mm=.2):
    """Unresolved and open fields retain dose results with an explicit PVDR status."""
    if pitch_mm is None:
        return dict(status="Open field: PVDR does not apply", pvdr_point=None, pvdr_window=None)
    if len(x) < 3:
        return dict(status="Fewer than three native samples in the common region", pvdr_point=None, pvdr_window=None)
    try:
        return dict(measure(x, dose, pitch_mm, peak_halfwidth_mm, valley_halfwidth_mm), status="Resolved")
    except ValueError as error:
        return dict(status=str(error), pvdr_point=None, pvdr_window=None)


def analyze(simulation, film, roi, pitch_mm=None, shift_mm=0., max_shift_mm=0.,
            peak_halfwidth_mm=0., valley_halfwidth_mm=.2):
    """Compare normalized profile means and native-grid peak/valley ratios.

    Each profile uses the same normalizer as the shape overlay. Means use native
    sample-bin overlap lengths, retaining fine film pixels. PVDR uses the aligned
    common region on each native grid and is invariant to this normalization.
    """
    if (not np.isfinite([peak_halfwidth_mm, valley_halfwidth_mm]).all()
            or min(peak_halfwidth_mm, valley_halfwidth_mm) < 0):
        raise ValueError("PVDR half-widths must be finite and nonnegative")
    if pitch_mm is not None and (not np.isfinite(pitch_mm) or pitch_mm <= 0):
        raise ValueError("Slit pitch must be positive, or None for an open field")
    sx, sy = (np.asarray(v, dtype=float) for v in simulation)
    fx, fy = (np.asarray(v, dtype=float) for v in film)
    grid, mc_shape, film_shape, shape_report = compare((sx, sy), (fx, fy), roi, shift_mm, max_shift_mm)
    fx = fx+shape_report["shift_mm"]
    common = shape_report["roi_used_mm"]
    sy = sy/shape_report["reference_normalizer"]
    fy = fy/shape_report["candidate_normalizer"]
    mc_mean = profile_mean(sx, sy, common)
    film_mean = profile_mean(fx, fy, common)
    means = dict(simulation_mean_normalized=mc_mean, film_mean_normalized=film_mean,
                 difference_normalized=mc_mean-film_mean, difference_percentage_points=100*(mc_mean-film_mean),
                 ratio_mc_to_film=float(mc_mean/film_mean) if film_mean > 0 else None,
                 percent_difference_vs_film=float(100*(mc_mean-film_mean)/film_mean) if film_mean > 0 else None,
                 units="relative dose", roi_mm=common,
                 normalization="same per-profile maximum normalizers as the shape comparison",
                 averaging="physical overlap lengths of native sample bins; piecewise constant dose")
    native = {}
    ratios = {}
    for key, x, dose in (("simulation", sx, sy), ("film", fx, fy)):
        selected = (x >= common[0]) & (x <= common[1])
        native[key] = dict(x_mm=x[selected], dose_normalized=dose[selected])
        ratios[key] = pvdr(x[selected], dose[selected], pitch_mm, peak_halfwidth_mm, valley_halfwidth_mm)
        ratios[key]["native_spacing_mm"] = float(np.median(np.diff(x)))
        ratios[key]["dose_units"] = "relative dose"
    report = dict(comparison=shape_report, mean_dose=means, pvdr=ratios,
                  pitch_mm=pitch_mm, peak_halfwidth_mm=peak_halfwidth_mm, valley_halfwidth_mm=valley_halfwidth_mm,
                  pvdr_definition="mean detected peak doses / mean detected inter-peak valley doses",
                  pvdr_sampling="native grids within the same aligned region; no smoothing or downsampling")
    return dict(grid_mm=grid, simulation_normalized=mc_shape, film_normalized=film_shape,
                native_profiles=native, report=report)


def plot(result, title="Film and Monte Carlo"):
    from matplotlib.figure import Figure

    report = result["report"]
    means, shape = report["mean_dose"], report["comparison"]
    figure = Figure(figsize=(13, 9), layout="constrained")
    axes = figure.subplots(2, 2)
    for key, label, color in (("simulation", "Monte Carlo", "tab:blue"), ("film", "Film", "tab:orange")):
        native = result["native_profiles"][key]
        x, dose = native["x_mm"], native["dose_normalized"]
        axes[0, 0].plot(x, dose, label=label, color=color)
        axes[0, 0].axhline(means[key+"_mean_normalized"], color=color, linestyle=":", alpha=.7)
        axes[0, 1].plot(x, np.where(dose > 0, dose, np.nan), label=label, color=color)
        metrics = report["pvdr"][key]
        for positions, marker in (("peak_positions_mm", "o"), ("valley_positions_mm", "v")):
            points = metrics.get(positions, [])
            if points:
                axes[0, 1].plot(points, np.interp(points, x, dose), linestyle="none",
                                marker=marker, markersize=4, color=color)
    axes[0, 0].set(title="Normalized profiles · dotted lines are region means", ylabel="Normalized dose")
    axes[0, 1].set(title="Peaks and valleys · circles: peaks · triangles: valleys", ylabel="Normalized dose (log scale)", yscale="log")
    for ax in axes[0]:
        ax.set(xlabel="x after film shift (mm)", xlim=means["roi_mm"])
        ax.legend()
    bars = axes[1, 0].bar(["Monte Carlo", "Film"], [means["simulation_mean_normalized"], means["film_mean_normalized"]],
                          color=["tab:blue", "tab:orange"])
    axes[1, 0].bar_label(bars, labels=[f"{means[key]:.4g}" for key in ("simulation_mean_normalized", "film_mean_normalized")], padding=4)
    axes[1, 0].margins(y=.2)
    axes[1, 0].set(title="Mean normalized dose over the same aligned region", ylabel="Mean normalized dose")
    axes[1, 1].plot(result["grid_mm"], 100*(result["simulation_normalized"]-result["film_normalized"]), color="tab:purple")
    axes[1, 1].axhline(0, color="grey", linewidth=.8)
    axes[1, 1].set(title=f"Shape residual · film shift {shape['shift_mm']:+.3g} mm",
                   xlabel="x (mm)", ylabel="Monte Carlo − film (percentage points)")
    for ax in axes.flat:
        ax.grid(alpha=.2)
    figure.suptitle(title)
    return figure
