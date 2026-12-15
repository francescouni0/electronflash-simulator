import argparse
from dataclasses import asdict, replace
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from scipy.integrate import quad
import SimpleITK as sitk

from minibeam.analysis.analytical_dose import add_arguments, aperture_settings, calculate, main
from minibeam.analysis.ef_field_fit import DEPTH_OFFSET_MM, read_campaigns
from minibeam.analysis.fermi_eyges import FermiEygesWater
from minibeam.analysis.fermi_eyges_ct import HU, MASS_SCATTERING, MASS_STOPPING, material_powers, spread_beamlets
from minibeam.analysis.dose_view import DoseResult
from minibeam.gui.analytical_dose import ANALYTICAL
from minibeam.gui.commands import build_command
from minibeam.simulation.ct_calibration import ge_density


REPO = Path(__file__).resolve().parents[1]


class FermiEygesTests(unittest.TestCase):
    def setUp(self):
        self.model = FermiEygesWater((0., 12., 30., 45.), (.9, 1., .55, .01), 32., 36.,
                                     2., .01, .04, 1., 1., .12, 12.)

    def test_variance_integrates_eyges_scattering_and_uses_a_shared_open_scale(self):
        depth = 17.
        power = lambda u: .01 + .04*(u/32.)**3
        expected = 4. + quad(lambda u: (depth-u)**2*power(u), 0., depth)[0]
        self.assertAlmostEqual(self.model.variance(depth), expected)
        depths = np.array([0., 12., 30.])
        np.testing.assert_allclose(self.model.dose(0., 0., depths), [.9, 1., .55])
        small = self.model.dose(0., 0., depths, field_mm=(10, 10))
        large = self.model.dose(0., 0., depths, field_mm=(50, 50))
        self.assertTrue(np.all(small < large))
        self.assertLess(small[2]/large[2], small[0]/large[0])

    def test_reader_uses_campaign_axis_mapping_and_rejects_duplicate_and_unstable_samples(self):
        scan_path = 'Shaper7MeV+diagonali/Shaper varie/1x5_hor_7MeV_entrance.mcc'
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / scan_path
            path.parent.mkdir(parents=True)
            rows = '\n'.join(f'{x}\t{10 - abs(x)}\t{0.005 if x == 0 else 1}' for x in range(-9, 10))
            data = ('BEGIN_SCAN 1\nENERGY=9\nSCAN_CURVETYPE=INPLANE_PROFILE\nSCAN_DEPTH=0\n'
                    'MEAS_PRESET=REFERENCE_DOSEMETER\nMEAS_MEDIUM=WATER\nBEGIN_DATA\n'+rows+'\nEND_DATA\nEND_SCAN\n')
            path.write_text(data)
            path.with_name('2x5_hor_7MeV_entrance.mcc').write_text(data)
            scans, omitted = read_campaigns(root)
            scan, = scans
            self.assertEqual((scan.campaign, scan.opening, scan.axis), ('7mev-july', (50, 10), 'x'))
            self.assertEqual(scan.depth_mm, DEPTH_OFFSET_MM)
            self.assertNotIn(0., scan.coordinate)
            self.assertTrue(any('Duplicate' in row['reason'] for row in omitted))

    def test_gui_command_writes_a_viewable_water_grid_with_the_fitted_model(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root/'fit.json'
            path.write_text(json.dumps(asdict(self.model)))
            output = root/'dose'
            arguments = {'fermi-eyges-calibration': str(path), 'output': str(output),
                         'water-size-mm': '21 21 31', 'spacing-mm': '1 1 1',
                         'field-mode': 'jaws', 'jaw-positions-mm': '-5 5 -5 5'}
            command = build_command(ANALYTICAL['water-box'], arguments, REPO)
            self.assertNotIn('--preset', command)
            parser = argparse.ArgumentParser()
            add_arguments(parser)
            args = parser.parse_args(command[4:])
            self.assertEqual(args.applicator_mm, 70)
            main(args)
            report = json.loads((output/'run.json').read_text())
            self.assertEqual(report['calibration']['preset'], 'fermi-eyges-water')
            image = sitk.ReadImage(str(output/'analytical_dose.mha'))
            actual = sitk.GetArrayFromImage(image)[:, 10, 10]
            expected = self.model.dose(0., 0., np.arange(31) + .5, field_mm=(10, 10))
            np.testing.assert_allclose(actual, expected, atol=2e-7)

    def test_ct_material_mapping_separates_range_scattering_and_dose_to_medium(self):
        density = ge_density(HU) / ge_density(0.)
        hu = np.array([-1000., -811., 0., 1343., 3000., np.nan])
        stopping, scattering, dose = material_powers(hu, density)
        np.testing.assert_allclose(dose[[0, 2, 3, 4]], MASS_STOPPING[[0, 1, 2, 2]])
        np.testing.assert_allclose(scattering[[0, 2, 3]] / density[[0, 1000, 2343]], MASS_SCATTERING)
        self.assertAlmostEqual(stopping[1], density[189], delta=.0001)
        self.assertLess(stopping[3], density[2343])
        self.assertGreater(scattering[3], density[2343])
        self.assertEqual((stopping[-1], scattering[-1], dose[-1]), (0., 0., 0.))

    def test_cropped_beamlets_preserve_kernel_at_opposite_edges(self):
        weights = np.zeros((13, 17))
        variance = np.zeros_like(weights)
        spacing = np.array([.6, 1.3, 1.])
        y, x = np.indices(weights.shape)
        expected = np.zeros_like(weights)
        for row, col, width, weight in ((1, 16, .5, .9), (12, 2, .56, .8)):
            weights[row, col], variance[row, col] = weight, width**2
            for sigma, fraction in ((width, 1-self.model.tail_weight),
                                    (np.hypot(width, self.model.tail_sigma_mm), self.model.tail_weight)):
                a = self.model.interval((x-col)*spacing[0], sigma, -spacing[0]/2, spacing[0]/2)
                b = self.model.interval((y-row)*spacing[1], sigma, -spacing[1]/2, spacing[1]/2)
                expected += weight * fraction * a * b
        actual = spread_beamlets(weights, variance, spacing, self.model)
        np.testing.assert_allclose(actual, expected, atol=5e-7)

    def dose_array(self, hu, aperture, spacing=(.5, .5, 1.), *, water=False, basis=None):
        ct = sitk.GetImageFromArray(hu)
        ct.SetSpacing(spacing)
        extent = np.asarray(hu.shape[::-1]) * spacing
        ct.SetOrigin(((np.asarray(spacing) - [extent[0], extent[1], 0.])/2).tolist())
        basis = np.eye(3) if basis is None else basis
        result, _ = calculate(ct, ct, [0., 0., extent[2]/2], basis, None, None, self.model.depth_curve(),
                              hounsfield=not water, water=water, aperture=aperture, fermi_model=self.model)
        self.assertEqual(result.GetOrigin(), ct.GetOrigin())
        self.assertEqual(result.GetDirection(), ct.GetDirection())
        return sitk.GetArrayFromImage(result)

    def test_water_equivalent_ct_matches_water_for_open_jaws_and_minibeams(self):
        hu = np.zeros((21, 159, 175), dtype=np.int16)
        for aperture in (aperture_settings('open-app100', diameter=70),
                         aperture_settings('open-app100', 'jaws', 70, jaws=(1.1, 8.7, -6.2, 6.2)),
                         aperture_settings('minibeam-11mc')):
            with self.subTest(mode=aperture['mode']):
                water = self.dose_array(hu, aperture, water=True)
                ct = self.dose_array(hu, aperture)
                np.testing.assert_allclose(ct, water, atol=.007)

    def test_air_gap_delays_range_without_resetting_angular_spread(self):
        self.model = replace(self.model, tail_weight=0.)
        hu = np.zeros((52, 59, 161), dtype=np.int16)
        aperture = aperture_settings('open-app100', 'jaws', 70, jaws=(-1, 1, -10, 10))
        solid = self.dose_array(hu, aperture)
        hu[10:24] = -1000
        gap = self.dose_array(hu, aperture)
        x = (np.arange(161) - 80)*.5
        water_variance = np.average(x**2, weights=solid[11, 29])
        # Same water depth, 14 mm farther downstream.
        gap_variance = np.average(x**2, weights=gap[25, 29])
        self.assertGreater(gap_variance, 2*water_variance)
        self.assertGreater(gap[34].sum(), 2*solid[34].sum())

    def test_bone_changes_distal_dose_in_neighboring_water_rays(self):
        hu = np.zeros((55, 83, 163), dtype=np.int16)
        aperture = aperture_settings('open-app100', diameter=70)
        water = self.dose_array(hu, aperture)
        hu[8:19, :, :81] = 1343
        mixed = self.dose_array(hu, aperture)
        np.testing.assert_allclose(mixed[:8], water[:8], atol=3e-7)
        self.assertLess(mixed[33, 41, 45], .8*water[33, 41, 45])  # Behind bone.
        self.assertLess(mixed[33, 41, 83], .9*water[33, 41, 83])  # Adjacent, water-only path.

    def test_ct_workflows_pass_fermi_calibration_and_write_oblique_dose_with_body_mask(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            hu = np.zeros((24, 29, 32), dtype=np.int16)
            hu[5:9, :, :15] = 1343
            hu[12:17, :, 15:] = -990
            ct = sitk.GetImageFromArray(hu)
            ct.SetOrigin([7., 13., -21.])
            ct.SetDirection((0., -1., 0., 1., 0., 0., 0., 0., 1.))
            body = ct > -500
            body[:, :, 0] = 0
            sitk.WriteImage(ct, str(root/'ct.mha'))
            sitk.WriteImage(body, str(root/'body.mha'))
            calibration = root/'fit.json'
            calibration.write_text(json.dumps(asdict(self.model)))
            output = root/'dose'
            arguments = {'ct': str(root/'ct.mha'), 'body-mask': str(root/'body.mha'), 'target-mask': '',
                         'fermi-eyges-calibration': str(calibration), 'output': str(output),
                         'field-mode': 'template', 'beam-vector': '0.2 -0.15 1'}
            for task in ('ct', 'mouse', 'egg'):
                command = build_command(ANALYTICAL[task], arguments, REPO, check_paths=task == 'ct')
                self.assertNotIn('--preset', command)
                self.assertIn('--fermi-eyges-calibration', command)
            parser = argparse.ArgumentParser()
            add_arguments(parser)
            main(parser.parse_args(command[4:]))
            report = json.loads((output/'run.json').read_text())
            self.assertEqual(report['transport']['method'], 'fermi-eyges-ct')
            result = DoseResult(output, REPO)
            self.assertEqual(result.image.GetDirection(), ct.GetDirection())
            self.assertTrue(np.isfinite(result.dose).all())
            self.assertTrue(np.all(result.dose[sitk.GetArrayViewFromImage(body) == 0] == 0))
            self.assertGreater(result.maximum, 0.)
