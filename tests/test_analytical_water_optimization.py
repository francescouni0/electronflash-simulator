"""Regression checks for calibration holdouts and the minibeam plane lookup."""
import unittest

import numpy as np
from scipy.integrate import trapezoid

from minibeam.analysis.analytical_dose import (
    depth_response, fit_preset, lateral_response, minibeam_components, minibeam_profile,
)


class WaterCalibrationTests(unittest.TestCase):
    def test_fit_quality_on_saved_holdouts(self):
        _, _, open_report = fit_preset('open-app100')
        self.assertLess(open_report['profile_rmse_pp'], 1.)
        self.assertLess(open_report['opposite_half_profile_rmse_pp'], 1.2)
        _, _, mini_report = fit_preset('minibeam-11mc')
        self.assertLess(mini_report['held_out_profile_rmse_pp'], 3.)
        self.assertEqual(mini_report['nominal_pitch_mm'], 2.)
        self.assertAlmostEqual(mini_report['lateral_fit_parameters']['projected_pitch_mm'], 2.0064, places=3)
        ratio = mini_report['held_out_field_mean_to_central_roi']
        self.assertAlmostEqual(ratio['model'], ratio['reference'], delta=.025)

    def test_scalar_and_spatial_depths_use_the_same_lateral_model(self):
        parameters, _, _ = fit_preset('minibeam-11mc')
        x = np.linspace(-22.1, 22.1, 19)
        y = np.linspace(-28.5, 28.5, 13)
        lateral = lateral_response('minibeam-11mc', parameters, x, y)
        for depth, supported in ((0., 1.), (3.125, 3.125), (20., 8.)):
            centre = np.linspace(-.5, .5, 41)
            normalizer = trapezoid(minibeam_profile(centre, supported, parameters, (-.5, .5)), centre)
            u, v, halo, radius = minibeam_components(x, y, supported, parameters)
            envelope = np.exp(-.5 * (x[None, :]**2 + y[:, None]**2) / radius**2)
            expected = envelope * (v[:, None] * u[None, :] + halo) / normalizer
            np.testing.assert_allclose(lateral(depth), expected, atol=1e-12)
        levels = [0., 1.5, 4.3, 8., 15.]
        indices = (np.arange(x.size)[None, :] + np.arange(y.size)[:, None]) % len(levels)
        depths = np.take(levels, indices)
        expected = np.choose(indices, [lateral(depth) for depth in levels])
        np.testing.assert_allclose(lateral(depths), expected, atol=1e-12)

    def test_measured_entrance_sample_is_a_single_knot(self):
        response = depth_response(np.array([0., 2., 4.]), np.array([.8, 1., .3]))
        np.testing.assert_allclose(response(np.array([-.1, 0., 2., 4., 6., 8.])), [0., .8, 1., .3, 0., 0.])
