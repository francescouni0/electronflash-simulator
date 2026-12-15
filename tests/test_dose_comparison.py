import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
import SimpleITK as sitk

from minibeam.analysis.dose_comparison import DosePair
from minibeam.analysis.dose_view import DoseResult


class DoseComparisonTests(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)

    def dose(self, name, x, scale=1., units='Gy', frame=None, water=False, profile=None):
        folder = self.root / name
        folder.mkdir()
        profile = np.asarray(x) + 1. if profile is None else np.asarray(profile, dtype=float)
        values = np.broadcast_to(scale * profile, (3, 3, len(x)))
        image = sitk.GetImageFromArray(values)
        image.SetOrigin([x[0], 0., 51.5 if water else 0.])
        image.SetSpacing([x[1] - x[0], 1., 1.])
        path = folder / ('phantom_dose.mhd' if water else 'analytical_dose.mha')
        sitk.WriteImage(image, str(path))
        report = dict(status='complete', dose_units=units)
        if water:
            report.update(kind='water_box', geometry=dict(phantom_z_mm=52.5, phantom_size_mm=[4., 3., 3.]))
        if frame:
            report.update(ct=dict(frame_uid=frame))
        (folder / 'run.json').write_text(json.dumps(report))
        return DoseResult(folder, self.root)

    def test_physical_sampling_masks_nonoverlap_and_scales_both_at_one_point(self):
        reference = self.dose('reference', [0., 1., 2., 3.])
        candidate = self.dose('candidate', [1., 1.5, 2., 2.5, 3.], scale=2., units='Relative dose')
        pair = DosePair(reference, candidate)
        with self.assertRaisesRegex(ValueError, 'Saved units differ'):
            pair.scales('saved')
        scales, _ = pair.scales('relative', [1., 0., 0.])
        np.testing.assert_allclose(scales, [50., 25.])
        _, _, delta, stats = pair.plane(2, 1, scales)
        self.assertEqual(stats['common_samples'], 9)
        self.assertEqual(stats['reference_samples'], 12)
        self.assertTrue(np.isnan(delta[:, 0]).all())
        np.testing.assert_array_equal(delta[:, 1:], 0)

        mask = sitk.Image([4, 3, 3], sitk.sitkUInt8) + 1
        curves, coverage = pair.structure_dvhs(mask)
        self.assertEqual(coverage, [1., .75])
        self.assertEqual(curves, ())
        mask[0, :, :] = 0
        curves, coverage = pair.structure_dvhs(mask)
        self.assertEqual(coverage, [1., 1.])
        self.assertAlmostEqual(curves[0][1] * scales[0], curves[1][1] * scales[1])

    def test_transport_water_metadata_maps_to_native_depth(self):
        transport = self.dose('water', [0., 1., 2., 3.], water=True)
        native = self.dose('native', [0., 1., 2., 3.])
        native.image.SetOrigin([0., 0., .5])
        pair = DosePair(transport, native)
        self.assertEqual(pair.display.GetOrigin(), (0., 0., .5))
        _, _, delta, stats = pair.plane(2, 1, pair.scales('saved')[0])
        self.assertEqual(stats['common_samples'], 12)
        np.testing.assert_array_equal(delta, 0)

    def test_body_dmax_excludes_air_and_uses_only_shared_native_samples(self):
        reference = self.dose('reference', [0., 1., 2., 3.], profile=[200, 5, 10, 500])
        candidate = self.dose('candidate', [1., 2., 3., 4.], profile=[10, 20, 1000, 400], units='Relative dose')
        body = sitk.Image([5, 3, 3], sitk.sitkUInt8) + 1
        body[3, :, :] = 0
        reference.structures = [dict(name='BODY', native_mask=body)]
        pair = DosePair(reference, candidate)
        scales, units = pair.scales('body-dmax')
        self.assertEqual(units, '% of Body Dmax')
        np.testing.assert_allclose(scales, [10., 5.])
        self.assertEqual(pair.body_dmax()[1], .5)
        self.assertEqual(pair.scales('scored-dmax')[0].tolist(), [.2, .1])
        _, _, difference, stats = pair.plane(2, 1, scales, body)
        self.assertEqual(stats['rmse'], 0.)
        self.assertTrue(np.isnan(difference[:, [0, 3]]).all())

    def test_candidate_only_body_uses_its_native_water_transform(self):
        reference = self.dose('native', [0., 1., 2., 3.])
        reference.image.SetOrigin([0., 0., .5])
        candidate = self.dose('transport', [0., 1., 2., 3.], scale=2, water=True)
        body = sitk.Image([4, 3, 3], sitk.sitkUInt8) + 1
        body.CopyInformation(candidate.image)
        body[3, :, :] = 0
        candidate.structures = [dict(name='Body', native_mask=body)]
        pair = DosePair(reference, candidate)
        np.testing.assert_allclose(pair.body_dmax()[0], [3., 6.])
        self.assertEqual(pair.body_dmax()[1], 1.)
        replacement = sitk.Image(body)
        replacement.SetOrigin([100., 100., 100.])
        candidate.structures[0]['native_mask'] = replacement
        with self.assertRaisesRegex(ValueError, 'no samples scored by both'):
            pair.scales('body-dmax')

    def test_rejects_distinct_known_ct_frames(self):
        reference = self.dose('a', [0., 1.], frame='1.2.3')
        candidate = self.dose('b', [0., 1.], frame='1.2.4')
        with self.assertRaisesRegex(ValueError, 'different DICOM frames'):
            DosePair(reference, candidate)

    def test_registered_water_anatomy_and_masks_follow_the_dose_transform(self):
        transport = self.dose('water', [0., 1., 2., 3.], water=True)
        native = self.dose('native', [0., 1., 2., 3.])
        native.image.SetOrigin([0., 0., .5])
        mask = sitk.Image([4, 3, 3], sitk.sitkUInt8) + 1
        mask.CopyInformation(transport.image)
        mask[0, :, :] = 0

        pair = DosePair(transport, native)
        pair.set_display(mask)
        self.assertEqual(pair.display.GetOrigin(), (0., 0., .5))
        _, _, delta, stats = pair.plane(2, 1, pair.scales('saved')[0], mask)
        self.assertEqual(stats['common_samples'], 9)
        self.assertTrue(np.isnan(delta[:, 0]).all())
        np.testing.assert_array_equal(delta[:, 1:], 0)
        _, coverage = pair.structure_dvhs(mask)
        self.assertEqual(coverage, [1., 1.])

    def test_reuses_one_plane_and_one_anchor_during_cursor_navigation(self):
        from minibeam.analysis.dose_comparison import resample

        reference = self.dose('reference', [0., 1., 2., 3.])
        pair = DosePair(reference, reference)
        with patch('minibeam.analysis.dose_comparison.resample', wraps=resample) as measured:
            scales, _ = pair.scales('relative', [1., 0., 0.])
            pair.scales('relative', [1., 0., 0.])
            self.assertEqual(measured.call_count, 2)
            plane = pair.plane(2, 1, scales)
            self.assertIs(pair.plane(2, 1, scales), plane)
            self.assertEqual(measured.call_count, 4)
            self.assertIsNot(pair.plane(2, 2, scales), plane)
            self.assertIsNot(pair.plane(2, 1, scales), plane)
            self.assertEqual(measured.call_count, 8)
            pair.set_display(reference.image)
            pair.plane(2, 1, scales)
            self.assertEqual(measured.call_count, 10)
