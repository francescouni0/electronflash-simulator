"""Shared dose colors, anchored to percentages of the chosen reference."""
import numpy as np


DOSE_PERCENT_MAX = 110.
DOSE_COLORS = (
    (0., '#172554'),
    (10., '#3b82f6'),
    (20., '#22d3ee'),
    (50., '#4ade80'),
    (80., '#fde047'),
    (95., '#fb923c'),
    (100., '#ef4444'),
    (110., '#e879f9'),
)


def dose_colormap():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list(
        'reference_dose', [(percent/DOSE_PERCENT_MAX, color) for percent, color in DOSE_COLORS],
        N=1024).with_extremes(bad=(0., 0., 0., 0.))


def isodose_colors(percentages):
    return dose_colormap()(np.asarray(percentages)/DOSE_PERCENT_MAX)
