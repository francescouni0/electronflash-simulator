import unittest
from unittest.mock import patch

import numpy as np
import SimpleITK as sitk

from minibeam.analysis import analytical_dose as model
from minibeam.simulation.ct_calibration import ge_density
from minibeam.simulation.ct_geometry import get_ct_rotation


class AnalyticalCTOptimizationTests(unittest.TestCase):
    def test_integer_lookup_preserves_ge16_calibration_and_clamping(self):
        for values in (np.array([-32768, -1000, -65, 0, 47, 1345, 32767], dtype=np.int16),
                       np.array([0, 47, 1345, 65535], dtype=np.uint16),
                       np.array([-2**63, -700, 0, 2**63 - 1], dtype=np.int64)):
            expected = (ge_density(np.clip(values.astype(float), -1000, 3000)) / ge_density(0.)).astype(np.float32)
            np.testing.assert_array_equal(model.hu_density_converter(values.dtype)(values), expected)

    def test_sparse_oblique_rays_match_dense_density_resampling(self):
        rng = np.random.default_rng(11)
        hu = rng.integers(-1200, 3200, size=(51, 41, 61), dtype=np.int32)
        ct = sitk.GetImageFromArray(hu)
        spacing = np.array([.22, .30, .36])
        coarse = spacing * [10, 10, 10]
        angle = .37
        c, s = np.cos(angle), np.sin(angle)
        direction = np.array([[c, -s, 0.], [s, c, 0.], [0., 0., 1.]])
        origin = np.array([-123., 87., -37.])
        ct.SetSpacing(spacing)
        ct.SetOrigin(origin)
        ct.SetDirection(direction.ravel())
        target = ct.TransformContinuousIndexToPhysicalPoint(((np.array(ct.GetSize()) - 1) / 2).tolist())
        size, step = model.grid_size(spacing * ct.GetSize(), coarse)
        scoring = model.image_grid(size, step, origin + direction @ ((step - spacing) / 2), direction)
        basis = get_ct_rotation('+z', np.eye(3), [.35, -.7, .4])
        preset = 'open-app100'
        parameters, response, _ = model.fit_preset(preset)
        args = (scoring, target, basis, preset, parameters, response)
        reference, reference_grid = model.calculate(model.ct_density(ct), *args)
        with patch.object(model, 'ct_ray_sampler', wraps=model.ct_ray_sampler) as sampler:
            actual, actual_grid = model.calculate(ct, *args, hounsfield=True)
        sampler.assert_called_once()
        self.assertEqual(actual_grid, reference_grid)
        self.assertEqual(actual.GetOrigin(), scoring.GetOrigin())
        self.assertEqual(actual.GetDirection(), scoring.GetDirection())
        np.testing.assert_allclose(sitk.GetArrayViewFromImage(actual), sitk.GetArrayViewFromImage(reference), atol=5e-7)

    def test_uniform_water_path_matches_general_integrator_for_each_preset(self):
        scoring = model.image_grid([26, 11, 17], [.25, .45, .8], [-3.125, -2.25, .4], np.eye(3))
        target = np.array([0., 0., 5.])
        water = sitk.Cast(scoring, sitk.sitkFloat32) + 1.
        for preset in model.PRESETS:
            with self.subTest(preset=preset):
                parameters, response, _ = model.fit_preset(preset)
                args = (scoring, target, np.eye(3), preset, parameters, response)
                reference, _ = model.calculate(water, *args)
                actual, _ = model.calculate(scoring, *args, water=True)
                self.assertEqual(actual.GetOrigin(), scoring.GetOrigin())
                self.assertEqual(actual.GetSpacing(), scoring.GetSpacing())
                np.testing.assert_allclose(sitk.GetArrayViewFromImage(actual), sitk.GetArrayViewFromImage(reference), atol=2e-6)
