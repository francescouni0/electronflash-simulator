"""Material tags and cached CT bytes must preserve geometry and source identity."""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import shutil
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
import SimpleITK as sitk

from minibeam.simulation import ct_preparation as preparation
from minibeam.simulation.ct_resources import transport_image, unmapped_voxels


class CTPreparationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.env = patch.dict('os.environ', {'EFSIM_CT_CACHE':str(self.root/'cache')})
        self.env.start()
        pixels = np.full((20, 20, 20), -925, dtype=np.int16)
        pixels[7:14, 7:14, 7:14] = 0
        pixels[2:5, 2:5, 2:5] = 200  # separate dense support
        pixels[17, 17, 17] = 100  # isolated positive CT noise
        self.image = sitk.GetImageFromArray(pixels)
        self.image.SetSpacing((.2, .2, .2)); self.image.SetOrigin((11., -2., 7.))
        self.image.SetDirection((0., -1., 0., 1., 0., 0., 0., 0., 1.))
        mask = np.zeros_like(pixels, dtype=np.uint8); mask[7:14, 7:14, 7:14] = 1
        mask[4, 8, 8] = 1  # a thin Body voxel must survive coarsening
        self.body = sitk.GetImageFromArray(mask); self.body.CopyInformation(self.image)
        self.ct_path = self.root/'input.mhd'; self.body_path = self.root/'body.mha'
        sitk.WriteImage(self.image, str(self.ct_path)); sitk.WriteImage(self.body, str(self.body_path))
        self.table = self.root/'table.txt'; self.table.write_text('material-table-version-1')
        self.args = SimpleNamespace(ct_calibration='egs-ge-provisional', density_tolerance_g_cm3=.05,
            body_mask=self.body_path, ct_region='full', ct_region_mm=None, ct_region_margin_mm=0.,
            ct_voxel_mm=[.4, .4, .4], ct_exterior_air='body', ct_air_keep_mask=None,
            ct_air_support_hu=-500., ct_air_support_min_mm3=.05)

    def tearDown(self):
        self.env.stop(); self.temp.cleanup()

    def prepare(self, key='native-key'):
        return preparation.prepare_ct(self.args, self.image, self.body, key, [self.table])

    def test_air_is_explicit_and_body_supports_keep_mask_are_conservative(self):
        keep = np.zeros((20, 20, 20), dtype=np.uint8); keep[15, 2, 15] = 1
        keep_image = sitk.GetImageFromArray(keep); keep_image.CopyInformation(self.image)
        path = self.root/'keep.mha'; sitk.WriteImage(keep_image, str(path)); self.args.ct_air_keep_mask = path
        _, _, material, report, folder, info = self.prepare()
        values = sitk.GetArrayViewFromImage(material)
        self.assertFalse(info['hit'])
        self.assertEqual(values[0, 0, 0], preparation.AIR_TAG)
        self.assertNotEqual(values[4, 4, 4], preparation.AIR_TAG)  # Body
        self.assertNotEqual(values[2, 4, 4], preparation.AIR_TAG)  # thin Body
        self.assertNotEqual(values[1, 1, 1], preparation.AIR_TAG)  # dense support
        self.assertNotEqual(values[7, 1, 7], preparation.AIR_TAG)  # explicit low-HU keep
        self.assertEqual(values[8, 8, 8], preparation.AIR_TAG)  # isolated CT noise
        self.assertEqual(report['transport']['exterior_air']['material'], 'G4_AIR')
        self.assertEqual(unmapped_voxels(material, [preparation.AIR_MATERIAL_ROW, [-1000, 3001, 'CT']]), 0)
        self.assertGreater(unmapped_voxels(material, [[-1000, 3001, 'CT']]), 0)
        self.assertTrue((folder/'exterior_air_mask.mhd').exists())
        self.assertEqual(material.GetDirection(), tuple(np.eye(3).ravel()))
        self.assertEqual(report['output_frame']['direction'], list(self.image.GetDirection()))
        np.testing.assert_array_equal(sitk.GetArrayViewFromImage(self.image), sitk.GetArrayFromImage(sitk.ReadImage(str(self.ct_path))))

    def test_native_cache_reuses_loader_and_invalidates_detached_pixels(self):
        real_loader = preparation.load_ct
        with patch.object(preparation, 'load_ct', wraps=real_loader) as loader:
            cold = preparation.load_cached_ct(self.ct_path)
            warm = preparation.load_cached_ct(self.ct_path)
            self.assertEqual(loader.call_count, 1)
            self.assertFalse(cold[3]['hit']); self.assertTrue(warm[3]['hit'])
            self.assertEqual(cold[2], warm[2])
            changed = sitk.GetArrayFromImage(self.image); changed[0, 0, 0] = -800
            header = self.ct_path.read_bytes()
            self.ct_path.with_suffix('.raw').write_bytes(changed.tobytes())
            self.assertEqual(self.ct_path.read_bytes(), header)
            new = preparation.load_cached_ct(self.ct_path)
            self.assertEqual(loader.call_count, 2)
            self.assertNotEqual(new[2], warm[2])
            self.assertNotEqual(new[3]['key'], warm[3]['key'])

    def test_transport_reuses_preparation_across_fields_but_invalidates_inputs(self):
        with patch.object(preparation, 'exterior_air', wraps=preparation.exterior_air) as classify:
            cold = self.prepare()
            self.args.beam_direction = '-y'; self.args.seed = 123; self.args.events = 999
            warm = self.prepare()
            self.assertEqual(classify.call_count, 1)
            self.assertTrue(warm[-1]['hit'])
            self.assertEqual(cold[3], warm[3])
            np.testing.assert_array_equal(sitk.GetArrayViewFromImage(cold[2]), sitk.GetArrayViewFromImage(warm[2]))
            self.args.ct_air_support_hu = -400.
            self.assertFalse(self.prepare()[-1]['hit'])
            self.table.write_text('material-table-version-2')
            self.assertFalse(self.prepare()[-1]['hit'])
            body = sitk.GetArrayFromImage(self.body); body[0, 0, 0] = 1
            changed = sitk.GetImageFromArray(body); changed.CopyInformation(self.body)
            sitk.WriteImage(changed, str(self.body_path))
            self.body = changed
            self.assertFalse(self.prepare()[-1]['hit'])

    def test_off_mode_preserves_original_resampling_and_hardlinks_survive_cache_removal(self):
        self.args.ct_exterior_air = 'off'
        result = self.prepare()
        expected, _ = transport_image(self.image, [.4]*3)
        np.testing.assert_array_equal(sitk.GetArrayViewFromImage(expected), sitk.GetArrayViewFromImage(result[2]))
        self.assertFalse(np.any(sitk.GetArrayViewFromImage(result[2]) == preparation.AIR_TAG))
        run = self.root/'run'; run.mkdir()
        preparation.install_image(result[4]/'gate.mhd', run/'calibrated_ct.mhd')
        self.assertTrue(self.prepare()[-1]['hit'])  # adding links must not invalidate
        (run/'calibrated_ct.mhd').write_text((run/'calibrated_ct.mhd').read_text()+'\n')
        self.assertTrue(self.prepare()[-1]['hit'])  # private headers are safe to edit
        shutil.rmtree(self.root/'cache')
        actual = sitk.ReadImage(str(run/'calibrated_ct.mhd'))
        np.testing.assert_array_equal(sitk.GetArrayViewFromImage(actual), sitk.GetArrayViewFromImage(expected))

    def test_corrupt_artifact_is_rebuilt_and_incomplete_build_is_not_published(self):
        cold = preparation.load_cached_ct(self.ct_path)
        raw = Path(cold[3]['path'])/'native.raw'; raw.chmod(0o644); raw.write_bytes(b'broken')
        rebuilt = preparation.load_cached_ct(self.ct_path)
        self.assertFalse(rebuilt[3]['hit'])
        self.assertEqual(rebuilt[2], cold[2])
        with patch.object(preparation, 'exterior_air', side_effect=RuntimeError('interrupted')):
            with self.assertRaisesRegex(RuntimeError, 'interrupted'): self.prepare()
        self.assertFalse(list((self.root/'cache').glob('*.building-*')))
        self.assertFalse(self.prepare()[-1]['hit'])

    def test_concurrent_builders_share_one_complete_native_entry(self):
        real_loader = preparation.load_ct
        with patch.object(preparation, 'load_ct', wraps=real_loader) as loader:
            with ThreadPoolExecutor(max_workers=2) as workers:
                results = list(workers.map(lambda _: preparation.load_cached_ct(self.ct_path), range(2)))
            self.assertEqual(loader.call_count, 1)
            self.assertEqual(sorted(r[3]['hit'] for r in results), [False, True])

    def test_noninteger_grid_overlap_preserves_partial_native_cells(self):
        mask = np.zeros((1, 1, 5), dtype=bool); mask[0, 0, 1] = True
        reduced = preparation.conservative_protection(mask, [3, 1, 1])
        np.testing.assert_array_equal(reduced, [[[True, True, False]]])

    def test_protected_float64_hu_precision_is_unchanged(self):
        values = np.full((2, 2, 2), .123456789012345, dtype=np.float64)
        image = sitk.GetImageFromArray(values)
        body = sitk.Image([2, 2, 2], sitk.sitkUInt8)+1
        tagged, _, _, _ = preparation.exterior_air(image, body, image)
        np.testing.assert_array_equal(sitk.GetArrayViewFromImage(tagged), values)

    def test_detached_slice_lists_and_dicom_directory_changes_are_tracked(self):
        for i in range(2): (self.root/f'slice{i}.raw').write_bytes(b'pixels')
        header = self.root/'slices.mhd'
        header.write_text('ObjectType = Image\nElementDataFile = LIST\nslice0.raw\nslice1.raw\n')
        self.assertEqual(len(preparation.source_files(header)), 3)
        header.write_text('ObjectType = Image\nElementDataFile = slice%d.raw 0 1 1\n')
        self.assertEqual(len(preparation.source_files(header)), 3)
        dicom = self.root/'dicom'; dicom.mkdir(); (dicom/'one.dcm').write_bytes(b'header')
        before = preparation.input_identity(dicom)
        (dicom/'two.dcm').write_bytes(b'new slice')
        self.assertNotEqual(preparation.input_identity(dicom), before)


if __name__ == '__main__': unittest.main()
