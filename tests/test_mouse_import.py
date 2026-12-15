"""Mouse imports preserve physical anatomy and the existing calculation policy."""
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock

import numpy as np
import SimpleITK as sitk

from minibeam.io.mouse import select_slices, segment_body, prepare_interval, save_mouse_bundle, planning_values
from minibeam.io.structures import structure_definitions, read_structure
from minibeam.simulation.ct_resources import calculation_zone


def mouse_image():
    pixels = np.full((48, 64, 64), -1000, dtype=np.int16)
    z, y, x = np.indices(pixels.shape)
    pixels[((x-32)/18)**2+((y-32)/16)**2+((z-24)/18)**2 < 1] = 50
    pixels[:, 5:7, :] = 200  # thin cradle, separated from the mouse
    pixels[23:26, 30:33, 30:33] = -1000  # internal air cavity
    image = sitk.GetImageFromArray(pixels)
    image.SetSpacing((.3, .4, .5)); image.SetOrigin((7., -9., 20.))
    image.SetDirection((0., 0., 1., 1., 0., 0., 0., 1., 0.))
    return image


class MouseImportTests(unittest.TestCase):
    def test_interval_is_inclusive_and_preserves_native_physical_coordinates(self):
        image = mouse_image(); original = sitk.GetArrayFromImage(image)
        cropped, report = select_slices(image, 8, 31)
        self.assertEqual(cropped.GetSize(), (64, 64, 24))
        self.assertEqual(cropped.GetDirection(), image.GetDirection())
        self.assertEqual(cropped.GetSpacing(), image.GetSpacing())
        self.assertEqual(cropped.GetOrigin(), image.TransformIndexToPhysicalPoint((0, 0, 7)))
        np.testing.assert_array_equal(sitk.GetArrayViewFromImage(cropped), original[7:31])
        np.testing.assert_array_equal(sitk.GetArrayViewFromImage(image), original)
        self.assertEqual(report['index_xyz'], [0, 0, 7])
        for first, last in ((0, 3), (3, 2), (1, 49), (1.5, 4)):
            with self.assertRaises(ValueError): select_slices(image, first, last)
        self.assertEqual(select_slices(image, 10, 10)[0].GetSize()[2], 1)

    def test_body_excludes_cradle_fills_cavity_and_stays_aligned(self):
        image = mouse_image()
        cropped, body, report = prepare_interval(image, 5, 42)
        for key in ('GetSize', 'GetSpacing', 'GetOrigin', 'GetDirection'):
            self.assertEqual(getattr(cropped, key)(), getattr(body, key)())
        pixels = sitk.GetArrayViewFromImage(body)
        self.assertFalse(pixels[:, 5:7, :].any())
        self.assertEqual(pixels[24-4, 31, 31], 1)
        self.assertGreater(report['body_properties']['volume_mm3'], 0.)
        self.assertIn('draft', report['body_segmentation']['status'])
        _, zone = calculation_zone(cropped, 'body', body=body, margin_mm=2., extract=False)
        self.assertEqual(zone['mode'], 'body')
        self.assertEqual(zone['margin_mm'], 2.)

    def test_segmentation_memory_budget_and_no_tissue_failure(self):
        image = mouse_image()
        body, report = segment_body(image, max_voxels=10_000)
        self.assertLessEqual(report['segmentation_voxels'], 10_000)
        self.assertEqual(body.GetSize(), image.GetSize())
        empty = sitk.GetImageFromArray(np.full((10, 10, 10), -1000, dtype=np.int16))
        with self.assertRaisesRegex(ValueError, 'no tissue core'): segment_body(empty)

    def test_new_bundle_roundtrips_and_planning_does_not_reuse_old_target(self):
        image, body, report = prepare_interval(mouse_image(), 5, 42)
        with tempfile.TemporaryDirectory() as folder:
            output = Path(folder)/'imported'
            save_mouse_bundle(image, body, report, dict(path='original.dcm', series_id='chosen'), output)
            saved = sitk.ReadImage(str(output/'ct.nii.gz'))
            entries = structure_definitions(output/'structures/structures.json')
            read_structure(entries[0], saved)
            self.assertEqual(entries[0]['name'], 'BODY')
            np.testing.assert_allclose(saved.GetOrigin(), image.GetOrigin(), atol=1e-5)
            np.testing.assert_array_equal(sitk.GetArrayViewFromImage(saved), sitk.GetArrayViewFromImage(image))
            provenance = json.loads((output/'mouse.json').read_text())
            self.assertEqual(provenance['source']['series_id'], 'chosen')
            self.assertEqual(provenance['slice_interval']['last_slice'], 42)
            with self.assertRaises(FileExistsError): save_mouse_bundle(image, body, report, {}, output)
            old = {'ct-region-margin-mm':'3', 'ct-voxel-mm':'.4 .4 .5', 'dose-spacing-mm':'.2 .2 .2',
                   'target-mask':'old-target.nii.gz', 'beam-target-mm':'10 20 30', 'events':'1000'}
            new = planning_values(old, output)
            self.assertEqual(new['ct-region'], 'body')
            self.assertEqual(new['ct-positioning'], 'mouse')
            self.assertEqual(new['target-mask'], '')
            self.assertEqual(new['beam-target-mm'], '')
            for key in ('ct-region-margin-mm', 'ct-voxel-mm', 'dose-spacing-mm', 'events'):
                self.assertEqual(new[key], old[key])
            self.assertEqual(old['beam-target-mm'], '10 20 30')
            from minibeam.gui.commands import workflow_for, defaults, build_command
            workflow = workflow_for('mouse', source='exit-disc')
            values = planning_values(defaults(workflow), output, report['body_properties']['centroid_mm'])
            command = build_command(workflow, values, Path(__file__).resolve().parents[1], check_paths=True)
            self.assertNotIn('--target-mask', command)
            self.assertIn('--body-mask', command)
            self.assertEqual(command[command.index('--ct-region')+1], 'body')
            from minibeam.simulation.workflow import preview
            geometry = preview(values, Path(__file__).resolve().parents[1])
            np.testing.assert_allclose(geometry['beam_placement']['beam_target_mm'],
                                       report['body_properties']['centroid_mm'], atol=1e-8)

    def test_gui_body_ready_displays_preview_and_applies_bundle(self):
        from minibeam.gui.mouse_import import MouseImport
        result = prepare_interval(mouse_image(), 5, 42)
        dialog = SimpleNamespace(draft=None, status=Mock(), draw_slice=Mock())
        MouseImport.body_ready(dialog, result)
        self.assertIs(dialog.draft, result)
        dialog.draw_slice.assert_called_once()
        dialog = SimpleNamespace(form=SimpleNamespace(key='mouse', values=lambda: {}, render=Mock()),
                                 executor=Mock(), window=Mock(), draft=result)
        MouseImport.apply(dialog, Path('/tmp/prepared-mouse'))
        values = dialog.form.render.call_args.args[0]
        self.assertEqual(values['ct-region'], 'body')
        self.assertTrue(values['body-mask'].endswith('001_BODY.nii.gz'))


if __name__ == '__main__': unittest.main()
