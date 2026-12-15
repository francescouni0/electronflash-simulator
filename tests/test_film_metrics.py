"""Compare native-resolution PVDR and physical means of normalized profiles."""
import json
import unittest
import numpy as np

from minibeam.analysis.film_comparison import analyze, plot
from minibeam.analysis.metrics import measure


class FilmMetricTests(unittest.TestCase):
    def test_windowed_pvdr_is_ratio_of_peak_and_valley_window_means(self):
        x = np.arange(13.)
        dose = np.array([1., 2., 10., 4., 1., 3., 6., 4., 2., 5., 12., 3., 1.])
        measured = measure(x, dose, pitch_mm=4., peak_window_mm=1., valley_window_mm=1.)
        self.assertAlmostEqual(measured["mean_peak_window_dose"], 49/9)
        self.assertAlmostEqual(measured["mean_valley_window_dose"], 19/6)
        self.assertAlmostEqual(measured["pvdr_window"], 98/57)
        narrow = measure(x, dose, pitch_mm=4., peak_window_mm=0., valley_window_mm=.2)
        self.assertEqual(narrow["pvdr_window"], narrow["pvdr_point"])

    def test_means_normalize_then_weight_native_bins_on_aligned_region(self):
        mc_x = np.arange(-2., 3.)
        mc = np.array([1., 1., 5., 1., 1.])
        film_x = np.arange(-2.45, 2.5, .1)
        film = np.where(abs(film_x) < .5, 5., 1.)
        result = analyze((mc_x, mc), (film_x-.3, film), (-1.5, 1.5),
                         shift_mm=.3)
        means = result["report"]["mean_dose"]
        self.assertAlmostEqual(means["simulation_mean_normalized"], 7/15)
        self.assertAlmostEqual(means["film_mean_normalized"], 7/15)
        self.assertAlmostEqual(means["ratio_mc_to_film"], 1.)
        self.assertAlmostEqual(means["percent_difference_vs_film"], 0.)
        self.assertAlmostEqual(means["difference_percentage_points"], 0.)
        scaled = analyze((mc_x, mc*1e-8), (film_x-.3, film*1000), (-1.5, 1.5), shift_mm=.3)
        for key in ("simulation_mean_normalized", "film_mean_normalized"):
            self.assertAlmostEqual(means[key], scaled["report"]["mean_dose"][key])
        self.assertEqual(means["units"], "relative dose")
        self.assertFalse(any("Gy" in key for key in means))
        self.assertEqual(result["report"]["comparison"]["shift_mm"], .3)
        self.assertGreater(len(result["native_profiles"]["film"]["x_mm"]), len(result["grid_mm"]))
        json.dumps(result["report"], allow_nan=False)

    def test_both_pvdr_definitions_preserve_native_resolution_and_ignore_scale(self):
        def field(x):
            return .1+sum(np.exp(-(x-c)**2/(2*.12**2)) for c in (-4., -2., 0., 2., 4.))
        mc_x, film_x = np.linspace(-5, 5, 101), np.linspace(-5, 5, 501)
        result = analyze((mc_x, 7*field(mc_x)), (film_x, 3*field(film_x)), (-5., 5.), pitch_mm=2.,
                         valley_halfwidth_mm=.2)
        ratios = result["report"]["pvdr"]
        for key in ("simulation", "film"):
            self.assertAlmostEqual(ratios[key]["pvdr_point"], 11., places=5)
            self.assertEqual(ratios[key]["peak_count"], 5)
            self.assertEqual(ratios[key]["status"], "Resolved")
        self.assertAlmostEqual(ratios["simulation"]["mean_peak_dose"], 1.)
        self.assertAlmostEqual(ratios["film"]["mean_valley_dose"], 1/11)
        self.assertAlmostEqual(ratios["simulation"]["native_spacing_mm"], .1)
        self.assertAlmostEqual(ratios["film"]["native_spacing_mm"], .02)
        self.assertLess(ratios["film"]["pvdr_window"], ratios["film"]["pvdr_point"])
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        figure = plot(result)
        FigureCanvasAgg(figure).draw()
        self.assertEqual(len(figure.axes), 4)

    def test_open_unresolved_and_zero_valleys_retain_mean_dose(self):
        x = np.linspace(-5., 5., 101)
        for pitch in (None, 2.):
            result = analyze((x, np.ones_like(x)), (x, 2*np.ones_like(x)), (-4., 4.), pitch_mm=pitch)
            self.assertEqual(result["report"]["mean_dose"]["simulation_mean_normalized"], 1.)
            self.assertEqual(result["report"]["mean_dose"]["film_mean_normalized"], 1.)
            self.assertIsNone(result["report"]["pvdr"]["film"]["pvdr_point"])
        zeros = np.maximum(0., np.cos(np.pi*x))
        zeros[zeros < 1e-12] = 0.
        result = analyze((x, zeros), (x, zeros), (-4.5, 4.5), pitch_mm=2., valley_halfwidth_mm=0.)
        self.assertIsNone(result["report"]["pvdr"]["film"]["pvdr_point"])
        json.dumps(result["report"], allow_nan=False)

    def test_invalid_windows_and_pitch_are_rejected(self):
        x = np.arange(5.)
        for options in ({"pitch_mm": 0.}, {"pitch_mm": -1.},
                        {"peak_halfwidth_mm": float("nan")}, {"valley_halfwidth_mm": -.1}):
            with self.assertRaises(ValueError):
                analyze((x, x+1), (x, x+1), (0, 4), **options)


if __name__ == "__main__":
    unittest.main()
