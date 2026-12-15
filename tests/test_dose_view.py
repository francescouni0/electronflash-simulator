"""Saved-dose viewers must respect physical coordinates, units and structure coverage."""
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
import SimpleITK as sitk
from matplotlib.backends.backend_agg import FigureCanvasAgg

from minibeam.analysis.dose_view import DoseResult, plot_slices, plot_dvhs, resample


def write_image(path, array, origin=(10., -5., 2.), direction=None):
    image = sitk.GetImageFromArray(array)
    image.SetOrigin(origin)
    if direction is not None:
        image.SetDirection(direction)
    sitk.WriteImage(image, str(path))
    return image


class DoseViewTests(unittest.TestCase):
    def test_structure_fingerprints_from_individual_and_combined_run_metadata(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            write_image(root/'ct_dose.mhd', np.ones((2, 2, 2)))
            write_image(root/'ct.mha', np.zeros((2, 2, 2)))
            write_image(root/'mask.mha', np.ones((2, 2, 2), dtype=np.uint8))
            entries = [dict(name='Target', mask={'path':str(root/'mask.mha')}, color='red')]
            metadata = dict(status='complete', kind='ct_replay', ct={'path':str(root/'ct.mha')}, structures=entries)
            (root/'run.json').write_text(json.dumps(metadata))
            result = DoseResult(root, root)
            self.assertIsNotNone(result.ct)
            self.assertEqual(result.structures[0]['name'], 'Target')
            (root/'field.json').write_text(json.dumps(metadata))
            (root/'run.json').write_text(json.dumps(dict(status='complete', kind='multi_field',
                ct=metadata['ct'], fields=[dict(run={'path':str(root/'field.json')})])))
            result = DoseResult(root, root)
            self.assertEqual(result.structures[0]['status'], 'Covered')

    def test_ct_and_masks_align_physically_and_partial_structure_has_no_complete_dvh(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            values = np.arange(1., 13.).reshape(2, 2, 3)
            write_image(root/'combined_dose.mhd', values)
            ct = np.arange(100., 120.).reshape(2, 2, 5)
            write_image(root/'ct.mha', ct, origin=(9., -5., 2.))
            covered = np.zeros(ct.shape, dtype=np.uint8)
            covered[:, :, 2] = 1
            write_image(root/'target.mha', covered, origin=(9., -5., 2.))
            write_image(root/'partial.mha', np.ones(ct.shape, dtype=np.uint8), origin=(9., -5., 2.))
            (root/'structures.json').write_text(json.dumps(dict(structures=[
                dict(name='Target', path='target.mha', color='cyan'),
                dict(name='Outside', path='partial.mha', color='green')])))
            (root/'run.json').write_text(json.dumps(dict(status='complete', kind='multi_field',
                dose_units='Gy per original source primary, weighted across fields',
                plan=dict(settings={'ct':'ct.mha', 'structures':'structures.json'}))))
            before = {p.name: p.read_bytes() for p in root.iterdir() if p.is_file()}
            with patch('minibeam.analysis.dose_view.resample', wraps=resample) as resampling:
                result = DoseResult(root, root)
                self.assertEqual(result.display_image.GetSize(), (5, 2, 2))
                self.assertFalse(any(call.kwargs.get('background') == -1000. for call in resampling.call_args_list))
                np.testing.assert_allclose(sitk.GetArrayViewFromImage(result.ct), ct[:, :, 1:4])
                self.assertIs(result.ct, result.ct)
                self.assertEqual(sum(call.kwargs.get('background') == -1000. for call in resampling.call_args_list), 1)
            self.assertIn('per original source primary', result.units)
            self.assertEqual(result.structures[0]['coverage_fraction'], 1.)
            self.assertAlmostEqual(result.structures[1]['coverage_fraction'], .6)
            records = {r['name']:r for r in result.dvhs()}
            self.assertNotIn('curve', records['Outside'])
            self.assertEqual(records['Outside']['status'], 'Structure extends outside scored dose')
            target = records['Target']
            self.assertAlmostEqual(target['volume_cc'], .004)
            self.assertAlmostEqual(target['mean'], 6.5)
            self.assertAlmostEqual(target['D95'], 2.45)
            self.assertEqual(target['maximum'], 11.)
            np.testing.assert_allclose(target['curve'][0, 1], 100.)
            self.assertEqual(target['curve'][-1, 1], 0.)
            self.assertTrue(np.all(np.diff(target['curve'][:, 1]) <= 0))
            figure = plot_slices(result, (1, 1, 0), reference=12.)
            FigureCanvasAgg(figure).draw()
            self.assertEqual(figure.axes[-1].get_ylabel(), '% of reference dose')
            no_isodoses = plot_slices(result, (1, 1, 0), levels=(), reference=12.)
            FigureCanvasAgg(no_isodoses).draw()
            self.assertEqual([len(ax.images) for ax in no_isodoses.axes[:3]], [2, 2, 2])
            contour_counts = lambda fig: sum(len(ax.collections) for ax in fig.axes[:3])
            self.assertGreater(contour_counts(no_isodoses), 0)
            self.assertLess(contour_counts(no_isodoses), contour_counts(figure))
            dvh_figure = plot_dvhs(list(records.values()), 12.)
            FigureCanvasAgg(dvh_figure).draw()
            self.assertEqual(len(dvh_figure.axes[0].lines), 2)
            for name, content in before.items():
                self.assertEqual((root/name).read_bytes(), content)
            self.assertEqual(set(before), {p.name for p in root.iterdir() if p.is_file()})

    def test_flipped_structure_and_native_units_are_not_inferred_from_array_indices(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            values = np.arange(1., 13.).reshape(2, 2, 3)
            write_image(root/'native_dose.mhd', values)
            (root/'native_dose.json').write_text(json.dumps(dict(units='Gy per original source primary')))
            mask = np.zeros_like(values, dtype=np.uint8)
            mask[:, :, 0] = 1
            write_image(root/'flipped.mha', mask, origin=(12., -5., 2.), direction=(-1.,0.,0.,0.,1.,0.,0.,0.,1.))
            result = DoseResult(root/'native_dose.mhd', root)
            result.load_structures(entries=[dict(name='Flipped', path='flipped.mha')])
            self.assertTrue(result.structures[0]['mask'][:, :, 2].all())
            self.assertFalse(result.structures[0]['mask'][:, :, :2].any())
            record = result.dvhs(['Flipped'])[0]
            self.assertEqual(record['mean'], 7.5)
            figure = plot_slices(result, (1, 1, 0), reference=12., relative=False)
            FigureCanvasAgg(figure).draw()
            self.assertEqual(figure.axes[-1].get_ylabel(), 'Gy per original source primary')
            dvh_figure = plot_dvhs([record], 12., relative=False, units=result.units)
            self.assertEqual(dvh_figure.axes[0].get_xlabel(), result.units)

    def test_zero_dose_missing_images_and_running_outputs(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            with self.assertRaises(FileNotFoundError):
                DoseResult(root, root)
            path = root/'phantom_dose.mhd'
            write_image(path, np.zeros((2, 2, 2)))
            result = DoseResult(path, root)
            self.assertEqual(result.dvhs()[0]['maximum'], 0.)
            FigureCanvasAgg(plot_slices(result, (0, 0, 0))).draw()
            FigureCanvasAgg(plot_dvhs(result.dvhs(), reference=1.)).draw()
            (root/'run.json').write_text(json.dumps(dict(status='running')))
            with self.assertRaisesRegex(ValueError, 'still marked running'):
                DoseResult(path, root)
            (root/'run.json').unlink()
            for value in (-1., float('nan')):
                write_image(path, np.full((2, 2, 2), value))
                with self.assertRaisesRegex(ValueError, 'finite and nonnegative'):
                    DoseResult(path, root)

    def test_open_dose_action_is_independent_of_simulation_runner(self):
        from minibeam.gui.app import App
        path = Path('/tmp/existing-dose.mhd')
        app = SimpleNamespace(root=object(), repo=SimpleNamespace(get=lambda: '/tmp'), selected_result=lambda: path)
        with patch('minibeam.gui.dose_viewer.DoseViewer') as viewer:
            App.open_dose_viewer(app)
        viewer.assert_called_once_with(app.root, path, '/tmp')


if __name__ == '__main__':
    unittest.main()
