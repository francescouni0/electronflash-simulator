"""Regression checks for the desktop data flow and orthogonal views."""
from pathlib import Path
import sys
import tempfile
from threading import Event, get_ident
import time
import tkinter as tk
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np
import SimpleITK as sitk

from minibeam.analysis.ct_validation import plot_geometry
from minibeam.analysis.dose_view import DoseResult, plot_slices
from minibeam.gui.app import App, default_python, report_text
from minibeam.gui.background import LatestRead
from minibeam.gui.ct_viewer import Anatomy
from minibeam.gui.results import main_result, read_preview, read_volume, result_paths
from minibeam.gui.theme import CT_VIEWPORT
from minibeam.simulation.ct_geometry import placement


class DesktopDataTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_native_interpreter_preserves_venv_symlink(self):
        candidate = self.root / '.venv/native-jobs/bin/python'
        candidate.parent.mkdir(parents=True)
        candidate.symlink_to(sys.executable)
        self.assertEqual(default_python(self.root), str(candidate))

    def test_only_top_level_results_are_automatically_selected(self):
        for name in ('phase_space.root', 'combined_dose.mhd', 'run.json', 'field-01/run.json',
                     'campaign/job0001/output/phase_space.root', 'resume-history/old/run.json',
                     '.cache/run.json', 'recovery-history/old/phase_space.root'):
            path = self.root / name
            path.parent.mkdir(exist_ok=True, parents=True)
            path.touch()
        files, truncated = result_paths(self.root)
        self.assertFalse(truncated)
        self.assertEqual(len(files), 4)
        paths = dict(enumerate(reversed(files)))
        for phase, name in ((True, 'phase_space.root'), (False, 'run.json')):
            selected = main_result(paths, self.root, phase)
            self.assertEqual(paths[selected], self.root / name)
            self.assertIsNone(main_result({1: files[-1]}, self.root, phase))
        self.assertEqual(result_paths(self.root, 2), (files[:2], True))

    def test_merged_report_opens_its_sibling_dose(self):
        report = self.root / 'run.json'
        report.write_text('{"status":"complete","run":{"events":20},"actual_events":20,'
                          '"execution":{"native_jobs":{"number_of_jobs":2,"threads_per_job":1,"workers":1}}}')
        self.assertIn('Jobs: 2', read_preview(report, report_text))
        for name in ('combined_dose.mhd', 'ct_dose.mhd'):
            (self.root / name).touch()
        app = SimpleNamespace(root=object(), selected_result=lambda: report,
                              repo=SimpleNamespace(get=lambda: str(self.root)))
        with patch('minibeam.gui.dose_viewer.DoseViewer') as viewer:
            App.open_dose_viewer(app)
        viewer.assert_called_once_with(app.root, self.root/'combined_dose.mhd', str(self.root))

    def test_preview_retains_owner_and_maps_numpy_files_read_only(self):
        raw = np.arange(60, dtype=np.int16).reshape(3, 4, 5)
        image = sitk.GetImageFromArray(raw)
        image.SetSpacing((1., 1.5, 2.))
        path = self.root / 'ct.mha'
        sitk.WriteImage(image, str(path))
        owner, array, spacing, units = read_volume(path)
        self.assertIsNotNone(owner)
        self.assertEqual((spacing, units), (image.GetSpacing(), 'mm'))
        np.testing.assert_array_equal(array, raw)
        self.assertFalse(array.flags.writeable)
        path = self.root / 'scores.npy'
        np.save(path, raw)
        _, array, _, units = read_volume(path)
        self.assertIsInstance(array, np.memmap)
        self.assertFalse(array.flags.writeable)
        self.assertEqual(units, 'pixels')
        np.save(path, np.zeros(3))
        with self.assertRaisesRegex(ValueError, '2D and 3D'):
            read_volume(path)

    def test_slow_superseded_reads_are_discarded_on_the_main_thread(self):
        owner = Mock()
        reader = LatestRead(owner)
        unblock = Event()
        obsolete = Mock()
        received = []
        main = get_ident()

        def apply(value):
            received.append((value, get_ident()))

        reader.submit(lambda: unblock.wait(3), obsolete, obsolete)
        reader.submit(obsolete, obsolete, obsolete)
        reader.submit(lambda: 'last', apply, obsolete)
        unblock.set()
        deadline = time.monotonic() + 3
        while reader.busy and time.monotonic() < deadline:
            time.sleep(.005)
            owner.after.call_args.args[1]()
        self.assertEqual(received, [('last', main)])
        obsolete.assert_not_called()
        reader.submit(lambda: 'closed', obsolete, obsolete)
        owner.bind.call_args.args[1](SimpleNamespace(widget=owner))
        owner.after_cancel.assert_called_once()
        self.assertIsNone(reader.current)

    def test_cached_anatomy_tracks_region_and_beam_edits(self):
        image = sitk.Image([20]*3, sitk.sitkInt16)
        values = {'ct': 'sample.mha', 'ct-region': 'full', 'beam-direction': '+z'}
        form = SimpleNamespace(analytical=False, key='mouse', values=lambda: values,
                               workflow=SimpleNamespace(analytical=False))
        with patch('minibeam.gui.ct_viewer.load_ct', return_value=(image, {})):
            anatomy = Anatomy(values, self.root)
        app = SimpleNamespace(root=tk.Tcl(), repo=Mock(get=lambda: str(self.root)),
                              anatomy_data=anatomy, anatomy_slice_indices=None, setup_figure=None,
                              setup_canvas_holder=Mock(winfo_width=lambda: 800), setup_canvas=Mock(),
                              draw_setup_canvas=Mock(), setup_note=Mock(), scroll_planning_slice=Mock())
        with patch('minibeam.gui.slice_scroll.bind_slice_scroll'), patch(
                'minibeam.analysis.ct_validation.plot_geometry', return_value=(None, [])):
            App.show_planning_preview(app, form)
            viewer = app.anatomy_preview
            self.assertEqual(viewer.calculation_preview()['voxels'], 8000)
            values.update({'ct-region': 'box', 'ct-region-mm': '4.5 14.5 4.5 14.5 4.5 14.5',
                           'beam-target-mm': '7 8 9'})
            App.show_planning_preview(app, form)
            self.assertIs(viewer, app.anatomy_preview)
            self.assertEqual(viewer.calculation_preview()['voxels'], 1000)
            np.testing.assert_array_equal(app.anatomy_slice_indices, [7, 8, 9])

    def test_scroll_reuses_only_unchanged_panels_and_preserves_physical_zoom(self):
        pixels = np.arange(11*12*13, dtype=np.float32).reshape(11, 12, 13)
        image = sitk.GetImageFromArray(pixels)
        image.SetSpacing((.7, .8, 1.3))
        plan = placement(image)
        figure, axes = plot_geometry(image, plan, 6., [1, 2, 3], viewport=CT_VIEWPORT)
        old = axes[1].images[0]
        axes[0].set_xlim(-1, 1)
        _, axes = plot_geometry(image, plan, 6., [1, 2, 4], figure, viewport=CT_VIEWPORT, preserve_view=True)
        self.assertIs(old, axes[1].images[0])
        self.assertEqual(axes[0].get_xlim(), (-1, 1))
        np.testing.assert_array_equal(axes[0].images[0].get_array(), pixels[4])
        _, axes = plot_geometry(image, plan, 6., [1, 2, 4], figure, viewport=CT_VIEWPORT,
                                window_hu=(-100, 250), preserve_view=True)
        self.assertIsNot(old, axes[1].images[0])
        self.assertEqual(axes[1].images[0].get_clim(), (-100, 250))

    def test_saved_dose_scroll_updates_crosshairs_and_resamples_one_plane(self):
        from minibeam.analysis import dose_view
        pixels = np.arange(8*9*10, dtype=np.float32).reshape(8, 9, 10)
        path = self.root / 'ct_dose.mhd'
        sitk.WriteImage(sitk.GetImageFromArray(pixels), str(path))
        data = DoseResult(path, self.root)
        figure = plot_slices(data, [2, 3, 4], preserve_view=True)
        figure.axes[0].set_xlim(-1, 1)
        with patch.object(dose_view, 'resample', wraps=dose_view.resample) as resample:
            plot_slices(data, [2, 3, 6], figure=figure, preserve_view=True)
            self.assertEqual(resample.call_count, 1)
        self.assertEqual(len(figure.axes), 4)
        self.assertEqual(figure.axes[0].get_xlim(), (-1, 1))
        complete = plot_slices(data, [2, 3, 6])
        for a, b in zip(figure.axes[:3], complete.axes[:3]):
            np.testing.assert_allclose(a.images[0].get_array(), b.images[0].get_array())
            for line, expected in zip(a._dose_cursor, b._dose_cursor):
                np.testing.assert_allclose(line.get_xydata(), expected.get_xydata())
        plot_slices(data, [2, 3, 6], figure=figure, preserve_view=True, relative=False)
        self.assertAlmostEqual(figure.axes[0].images[0].get_clim()[1], data.maximum * 1.1)

    def test_initial_cursor_uses_physical_peak_inside_body(self):
        from minibeam.gui.dose_viewer import peak_point
        pixels = np.zeros((5, 6, 7), dtype=np.float32)
        pixels[1, 2, 4], pixels[3, 3, 2] = 5, 20
        image = sitk.GetImageFromArray(pixels)
        image.SetSpacing((1., 1.5, 2.))
        data = SimpleNamespace(image=image, dose=pixels, body=None)
        self.assertEqual(peak_point(data), (2., 4.5, 6.))
        data.body = {'mask': pixels == 5}
        self.assertEqual(peak_point(data), (4., 3., 2.))

    def test_thin_ct_panels_do_not_require_two_rows_for_contours(self):
        image = sitk.Image([1, 32, 32], sitk.sitkInt16)
        mask = sitk.Image([1, 32, 32], sitk.sitkUInt8)
        mask[0, 15, 15] = 1
        _, axes = plot_geometry(image, placement(image), structures=[dict(name='ROI', image=mask, color='red')])
        self.assertEqual(len(axes), 3)
