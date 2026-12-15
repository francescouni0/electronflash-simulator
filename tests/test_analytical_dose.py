import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import SimpleITK as sitk

from minibeam.analysis.analytical_dose import (
    REPO, add_arguments, aperture_settings, calculate, ct_density, fit_preset, image_grid, lateral_response, main,
)
from minibeam.analysis.dose_view import DoseResult
from minibeam.gui.analytical_dose import ANALYTICAL, scoring_grid, water_geometry
from minibeam.gui.commands import build_command
from minibeam.simulation.ct_calibration import ge_density
from minibeam.simulation.ct_geometry import get_ct_rotation


class AnalyticalDoseTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.open_model = fit_preset('open-app100')

    def test_lab_water_calibrations_keep_depth_origin_and_resolve_minibeams(self):
        parameters, response, report = self.open_model
        depth = np.array([4., 17., 63.])
        self.assertAlmostEqual(float(response(depth)[1]), 1.)
        self.assertAlmostEqual(report['distal_r80_mm'], 29.73, places=2)
        self.assertLess(report['profile_rmse_pp'], 5.)

        parameters, response, report = fit_preset('minibeam-11mc')
        self.assertEqual(report['held_out_profile_depth_mm'], 4)
        self.assertLess(report['held_out_profile_rmse_pp'], 6.)
        metrics = report['held_out_profile_metrics']
        self.assertAlmostEqual(metrics['reference']['pvdr'], metrics['model']['pvdr'], delta=.15)
        grid = image_grid([80, 1, 8], [.25, .25, 1.], [-9.875, 0., .5], np.eye(3))
        dose, _ = calculate(sitk.Cast(grid, sitk.sitkFloat32) + 1., grid, [0., 0., 4.], np.eye(3),
                            'minibeam-11mc', parameters, response)
        profiles = sitk.GetArrayFromImage(dose)[:, 0]
        peak, valley = 40, 44
        self.assertGreater(profiles[0, peak] / profiles[0, valley], 3.)
        self.assertLess(profiles[-1, peak] / profiles[-1, valley], 1.5)

    def test_rotated_layered_ct_integrates_density_to_native_voxel_centres(self):
        angle = .4
        c, s = np.cos(angle), np.sin(angle)
        direction = np.array([[c, -s, 0.], [s, c, 0.], [0., 0., 1.]])
        hu = np.zeros((32, 3, 3), dtype=np.int16)
        hu[:8] = 902
        image = sitk.GetImageFromArray(hu)
        image.SetSpacing([.8, 1.1, 1.5])
        image.SetOrigin([32., 14., -20.])
        image.SetDirection(direction.ravel())
        target = image.TransformContinuousIndexToPhysicalPoint([1., 1., 15.5])
        parameters, response, _ = self.open_model
        for pixels in (image, image * 0):
            dose, _ = calculate(ct_density(pixels), image, target, direction.T, 'open-app100', parameters, response)
            self.assertEqual(dose.GetDirection(), image.GetDirection())
            self.assertEqual(dose.GetOrigin(), image.GetOrigin())
            self.assertEqual(dose.GetSpacing(), image.GetSpacing())
            rho = np.repeat([ge_density(902.) / ge_density(0.) if pixels is image else 1., 1.], [8, 24])
            depth = (rho.cumsum() - rho / 2) * 1.5
            np.testing.assert_allclose(sitk.GetArrayFromImage(dose)[:, 1, 1], response(depth), atol=2e-6)

    def test_ct_ui_command_writes_a_viewable_relative_dose_run(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            ct = sitk.Image([4, 4, 20], sitk.sitkInt16)
            sitk.WriteImage(ct, str(folder / 'CT.mha'))
            body = sitk.Image([4, 4, 20], sitk.sitkUInt8) + 1
            body[0, :, :] = 0
            sitk.WriteImage(body, str(folder / 'Body.mha'))
            target = sitk.Image(ct.GetSize(), sitk.sitkUInt8)
            target[1, 1, 10] = 1
            sitk.WriteImage(target, str(folder / 'Target.mha'))
            output = folder / 'dose'
            values = {'ct': str(folder / 'CT.mha'), 'body-mask': str(folder / 'Body.mha'),
                      'target-mask': str(folder / 'Target.mha'),
                      'beam-direction': '+z', 'beam-target-mm': '1 1 10', 'output': str(output)}
            command = build_command(ANALYTICAL['ct'], values, REPO)
            parser = argparse.ArgumentParser()
            add_arguments(parser)
            main(parser.parse_args(command[4:]))
            result = DoseResult(output, REPO)
            self.assertTrue(result.units.startswith('Relative dose'))
            self.assertIsNotNone(result.body)
            self.assertIn('Target', [entry['name'] for entry in result.structures])
            self.assertTrue(np.all(result.dose[:, :, 0] == 0))
            self.assertGreater(result.maximum, 0)
            metadata = json.loads((output / 'run.json').read_text())
            self.assertEqual(metadata['beam_target_mm'], [1., 1., 10.])
            with self.assertRaises(FileExistsError):
                main(parser.parse_args(command[4:]))
            with self.assertRaisesRegex(ValueError, 'Choose a new output folder'):
                build_command(ANALYTICAL['ct'], values, REPO)

    def test_minibeam_water_form_preview_matches_command(self):
        values = {'target': 'water', 'preset': 'minibeam-11mc', 'beam-direction': '+z',
                  'beam-vector': '-1e-5 1 0', 'collimator-angle-deg': '-1e-3',
                  'water-size-mm': '32 20 16', 'spacing-mm': '.25 .5 1', 'beam-target-mm': '0 1 8'}
        command = build_command(ANALYTICAL['water-box'], values, REPO, check_paths=False)
        self.assertEqual(command[1:4], ['-m', 'minibeam', 'analytical-dose'])
        parser = argparse.ArgumentParser()
        add_arguments(parser)
        args = parser.parse_args(command[4:])
        self.assertIsNone(args.ct)
        self.assertIsNone(args.target_mask)
        self.assertEqual(args.preset, 'minibeam-11mc')
        self.assertEqual(args.collimator_angle_deg, -.001)
        self.assertEqual(args.beam_vector, [-.00001, 1., 0.])
        image, plan = water_geometry(values)
        self.assertEqual(plan['slit_pattern']['count'], 23)
        self.assertEqual(plan['collimator_angle_deg'], args.collimator_angle_deg)
        self.assertEqual(plan['beam_target_mm'], args.beam_target_mm)
        np.testing.assert_allclose(plan['beam_native_physical_direction'], args.beam_vector, atol=1e-8)
        np.testing.assert_array_equal(scoring_grid(image, values)[0], [128, 40, 16])
        with self.assertRaisesRegex(ValueError, 'either a direction vector or beam angles'):
            build_command(ANALYTICAL['water-box'], dict(values, **{'gantry-angle-deg': '90'}),
                          REPO, check_paths=False)

    def test_oblique_water_ray_has_expected_depth_at_box_centre(self):
        grid = image_grid([41, 3, 41], [.5, .5, .5], [-10., -.5, -10.], np.eye(3))
        density = sitk.Cast(grid, sitk.sitkFloat32) + 1.
        basis = get_ct_rotation('+z', np.eye(3), [1., 0., 1.])
        parameters, _, _ = self.open_model
        dose, _ = calculate(density, grid, [0., 0., 0.], basis, 'open-app100', parameters, lambda depth: depth)
        self.assertAlmostEqual(float(dose[20, 1, 20]), 10.25 * np.sqrt(2.), delta=.4)

    def test_selected_apertures_change_calculated_profiles(self):
        open_fit, _, _ = self.open_model
        x = np.array([0., 4., 15., 40.])
        shapes = [lateral_response('open-app100', open_fit, x, [0.], aperture)(3.)[0] for aperture in (
            aperture_settings('open-app100'), aperture_settings('open-app100', diameter=30),
            aperture_settings('open-app100', 'jaws', diameter=30, jaws=(2., 8., -4., 4.)),
        )]
        self.assertGreater(shapes[0][3], 4 * shapes[1][3])
        self.assertGreater(shapes[2][1], shapes[2][0])
        self.assertLess(shapes[2][2], shapes[1][2])

        minibeam_fit, _, _ = fit_preset('minibeam-11mc')
        x = np.array([0., 2., 8., 15.5])
        profiles = [lateral_response('minibeam-11mc', minibeam_fit, x, [0.], aperture)(3.)[0]
                    for aperture in (aperture_settings('minibeam-11mc'),
                                     aperture_settings('minibeam-11mc', pattern='slits5'),
                                     aperture_settings('minibeam-11mc', pattern='slits17'))]
        self.assertGreater(profiles[0][2], 4 * profiles[1][2])
        self.assertGreater(profiles[2][3], 1.5 * profiles[0][3])
        with self.assertRaisesRegex(ValueError, 'supports'):
            aperture_settings('minibeam-11mc', diameter=10, pattern='slits17')

        values = {'field-mode': 'jaws', 'applicator-mm': '30', 'jaw-positions-mm': '2 8 -4 4'}
        command = build_command(ANALYTICAL['water-box'], values, REPO, check_paths=False)
        parser = argparse.ArgumentParser()
        add_arguments(parser)
        args = parser.parse_args(command[4:])
        self.assertEqual(args.jaw_positions_mm, [2., 8., -4., 4.])
        self.assertEqual(args.applicator_mm, 30)
        self.assertEqual(args.preset, 'open-app100')
