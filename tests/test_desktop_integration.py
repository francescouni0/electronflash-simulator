"""Exercise real Tk widgets with synthetic data on an opt-in desktop display."""
import json
import os
from pathlib import Path
import tempfile
import time
import tkinter as tk
from threading import Event
import unittest
from unittest.mock import patch

import numpy as np
import SimpleITK as sitk

from minibeam.gui.app import App
from minibeam.gui.commands import defaults
from minibeam.gui.ct_viewer import CTViewer
from minibeam.gui.dose_viewer import DoseViewer


@unittest.skipUnless(os.environ.get('EFSIM_GUI_INTEGRATION') == '1', 'requires a desktop display')
class DesktopIntegrationTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.paths = Path(folder.name)
        self.repo = Path(__file__).resolve().parents[1]
        self.root = tk.Tk()
        self.root.geometry('1120x700')
        self.errors = []
        self.root.report_callback_exception = lambda kind, error, tb: self.errors.append(error)
        errors = patch('tkinter.messagebox.showerror', side_effect=lambda *a, **k: self.errors.append(a))
        errors.start()
        self.addCleanup(errors.stop)
        self.app = App(self.root, self.repo)
        self.addCleanup(self.app.close)
        self.addCleanup(self.root.update_idletasks)
        z, y, x = np.ogrid[-20:20, -32:32, -40:40]
        radius = (x*x + y*y + z*z)
        for name, array in [('ct', np.where(radius < 400, 20, -950).astype('int16')),
                            ('body', (radius < 400).astype('uint8')),
                            ('dose', np.exp(-radius/200.).astype('float32'))]:
            image = sitk.GetImageFromArray(array)
            image.SetSpacing((.7, .8, 1.5))
            sitk.WriteImage(image, str(self.paths / (name+'.mha')))

    def wait_for(self, condition):
        deadline = time.monotonic() + 10
        while True:
            self.root.update()
            self.assertFalse(self.errors)
            if condition():
                return
            self.assertLess(time.monotonic(), deadline, self.app.setup_note.get())
            time.sleep(.015)

    def analytical_targets(self):
        """Small, distinct CT fixtures in the same locations used by the target menu."""
        app = self.app
        self.wait_for(lambda: app.run_button.winfo_ismapped())
        app.workflows.select(app.analytical)
        self.wait_for(lambda: app.run_button.cget('text') == 'Calculate dose')
        app.repo.set(str(self.paths))
        for key, hu in (('ct', 10), ('egg', 20), ('mouse', 30)):
            if key == 'ct':
                folder = self.paths/'data/patients/P01'
                folder.mkdir(parents=True)
                files = dict(ct='ct.mha', body_mask='body.mha', target_mask='target.mha', structures='masks.json')
                (folder/'patient.json').write_text(json.dumps(files))
                paths = {name.replace('_', '-'): folder/file for name, file in files.items()}
            else:
                values = defaults(app.analytical.workflows[key])
                paths = {name: self.paths/values[name] for name in ('ct', 'body-mask', 'target-mask', 'structures')}
            for path in paths.values():
                path.parent.mkdir(parents=True, exist_ok=True)
            image = sitk.Image([11, 12, 13], sitk.sitkInt16) + hu
            sitk.WriteImage(image, str(paths['ct']))
            for role in ('body-mask', 'target-mask'):
                sitk.WriteImage(image > 0, str(paths[role]))
            paths['structures'].write_text(json.dumps({'structures': [
                dict(name='Body', path=str(paths['body-mask'])), dict(name='Target', path=str(paths['target-mask']))]}))
        return app.analytical

    def select_target(self, name):
        selector = self.app.analytical.target_selector
        selector.set(name)
        selector.event_generate('<<ComboboxSelected>>')

    def wait_for_ct(self, expected):
        app = self.app
        self.wait_for(lambda: getattr(app, 'anatomy_preview', None) is not None
                      and app.anatomy_preview.image[0, 0, 0] == expected
                      and app.preview_layout_job is None and not app.anatomy_read.busy)
        self.assertEqual(app.views.select(), str(app.setup_view))
        self.assertFalse(app.setup_message.winfo_ismapped())
        self.assertTrue(app.geometry_button.winfo_ismapped())
        self.assertEqual(len(app.setup_figure.axes), 3)
        for ax in app.setup_figure.axes:
            self.assertEqual(ax.images[0].get_array()[0, 0], expected)

    def test_analytical_dropdown_shows_ct_and_retains_replacement_when_switching(self):
        form = self.analytical_targets()
        self.app.views.select(self.app.results)
        self.select_target('Patient CT')
        self.wait_for_ct(10)
        self.assertIn('P01', self.app.setup_note.get())
        form.variables['beam-target-mm'].set('1 2 3')
        form.variables['ct'].set(str(self.paths/'ct.mha'))
        self.wait_for_ct(-950)
        for key in ('body-mask', 'target-mask', 'structures', 'beam-target-mm', 'ct-series-id'):
            self.assertEqual(form.values()[key], '')
        for name, expected in [('Mouse CT', 30), ('Egg CT', 20), ('Patient CT', -950)]:
            self.app.views.select(self.app.run_log)
            self.select_target(name)
            self.wait_for_ct(expected)

    def test_analytical_ct_retains_anatomy_during_invalid_edits(self):
        form = self.analytical_targets()
        self.select_target('Egg CT')
        self.wait_for_ct(20)
        form.variables['spacing-mm'].set('0.001 0.001 0.001')
        self.app.refresh_setup_preview()
        self.assertIn('spacing', self.app.setup_note.get())
        self.wait_for_ct(20)
        form.variables['spacing-mm'].set('')
        form.variables['beam-target-mm'].set('1 2')
        self.app.refresh_setup_preview()
        self.assertIn('isocentre', self.app.setup_note.get())
        self.wait_for_ct(20)
        for axis in self.app.setup_figure.axes:
            self.assertEqual(len(axis.images), 1)
            self.assertFalse(axis.lines)
        form.variables['beam-target-mm'].set('')
        self.app.refresh_setup_preview()
        self.assertTrue(all(len(axis.images) == 2 for axis in self.app.setup_figure.axes))
        self.assertIn('Nominal field', self.app.setup_note.get())

    def test_analytical_slow_read_cannot_replace_the_latest_target(self):
        self.analytical_targets()
        from minibeam.gui.ct_viewer import load_ct
        blocked, release = Event(), Event()
        def delayed(path, series):
            if 'mouse' in path.parts:
                blocked.set()
                release.wait(5)
            return load_ct(path, series)
        with patch('minibeam.gui.ct_viewer.load_ct', side_effect=delayed):
            try:
                self.select_target('Mouse CT')
                self.wait_for(blocked.is_set)
                self.assertTrue(self.app.setup_message.winfo_ismapped())
                self.select_target('Egg CT')
                self.wait_for(lambda: 'Loading Egg CT' in self.app.setup_note.get())
            finally:
                release.set()
            self.wait_for_ct(20)

    def test_analytical_ct_failed_read_clears_previous_image_and_recovers(self):
        form = self.analytical_targets()
        self.select_target('Mouse CT')
        self.wait_for_ct(30)
        form.variables['ct'].set(str(self.paths/'missing.mha'))
        self.wait_for(lambda: 'Cannot load CT' in self.app.setup_note.get())
        self.assertTrue(self.app.setup_message.winfo_ismapped())
        self.assertFalse(self.app.setup_figure.axes)
        self.assertIsNone(self.app.anatomy_preview)
        self.assertFalse(self.app.geometry_button.instate(['disabled']))
        form.variables['ct'].set(str(self.paths/'ct.mha'))
        self.wait_for_ct(-950)

    def test_ct_scroll_fields_and_background_dose(self):
        app = self.app
        self.wait_for(lambda: app.run_button.winfo_ismapped())
        self.assertTrue(app.cancel_button.winfo_ismapped())
        app.simulation.select_task('mouse')
        app.simulation.render({**app.simulation.values(), 'ct': str(self.paths/'ct.mha'),
                               'body-mask': str(self.paths/'body.mha'), 'structures': '', 'target-mask': '',
                               'ct-region': 'body', 'source-model': 'exit-disc', 'beam-input': 'exit-disc'})
        self.wait_for(lambda: getattr(app, 'anatomy_preview', None) is not None)
        ct = CTViewer(self.root, app.simulation, self.repo, anatomy=app.anatomy_data)
        ct.window.geometry('1120x700')
        self.wait_for(lambda: ct.toolbar.winfo_ismapped())
        self.assertIs(ct.image, app.anatomy_data.image)
        for axis in (2, 1, 0):
            ct.scroll_slice(axis, 1)
            self.root.update()
            incremental = np.asarray(ct.canvas.buffer_rgba()).copy()
            ct.canvas.draw()
            np.testing.assert_array_equal(incremental, np.asarray(ct.canvas.buffer_rgba()))
        for mode in ('box', 'full'):
            ct.region_mode.set(mode)
            ct.region_changed()
            self.root.update()
            self.assertEqual(ct.bounds_entry.instate(['disabled']), mode == 'full')
            for ax in ct.axes:
                count = sum(p.get_gid() == 'calculation-zone' for p in ax.patches)
                self.assertEqual(count, int(mode == 'box'))
        ct.window.destroy()
        app.open_fields()
        editor = app.field_editor
        self.wait_for(lambda: editor.plot_cache is not None)
        self.assertIs(editor.plot_image, app.anatomy_data.image)
        editor.duplicate()
        editor.preview_all()
        for _ in range(3):
            editor.scroll_slice(2, 1)
        for ax in editor.figure.axes:
            self.assertEqual(sum(a.get_gid() == 'field-overlay' for a in ax.lines), 4)
        editor.destroy()

        dose = DoseViewer(self.root, self.paths/'dose.mha', self.repo)
        self.wait_for(lambda: dose.ready)
        dose.read_data(self.paths/'ct.mha', 'CT')
        self.wait_for(lambda: dose.ready)
        self.assertIsNotNone(dose.data.native_ct)
        dose.notebook.select(dose.dvh_tab)
        self.wait_for(lambda: dose.records is not None)
        self.assertEqual(len(dose.stats.get_children()), 1)
        dose.window.destroy()
        self.root.update()
        self.assertFalse(self.errors)
