"""Absolute dose from the ElectronFlash output measurement, without transport."""
import json
import tempfile
import unittest
from copy import deepcopy
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import SimpleITK as sitk

from minibeam.analysis import output_calibration as oc

ROOT = Path(__file__).resolve().parents[1]
A, B, HISTORIES = 3.0, -0.05, 1000.


def beam_source(energy=9, applicator='app70', revision='full-beamline-hco-v1'):
    return dict(model=oc.FULL_MACHINE, model_revision=revision, nominal_energy_MeV=energy,
                spectrum=dict(edges_MeV=[0., 1., 2.], probabilities=[.5, .5]), source_fwhm_mm=.5,
                energy_geometry=dict(profile='estimated-energy'), material_profile='hco',
                materials_file=dict(sha256='pegs'), egs_transport=dict(photon_cut_MeV=.01), particle='e-',
                applicator=applicator, source=dict(path=f'EF_9MeV_{applicator}.egsinp'))


def water_run(energy=9, applicator_mm=70, mode='open', pattern='open', events=HISTORIES):
    return dict(kind='water_box', status='complete', target_material=dict(id='water'),
                source=beam_source(energy, f'app{applicator_mm}'),
                physics=dict(name='G4EmStandardPhysics_option4', world_cut_mm=.1, collimator_cut_mm=.01, phantom_cut_mm=.01),
                components=dict(collimator_settings=dict(mode=mode, pattern=pattern, applicator_mm=applicator_mm)),
                geometry=dict(water_entrance_mm=[0., 0., 10.]), actual_events=events, run=dict(events=events))


def replay_of(beam, kind='water_box', complete=True):
    return dict(kind=kind, status='complete', actual_events=50, run=dict(events=50),
                physics=dict(name='other', world_cut_mm=1., collimator_cut_mm=1.),
                source=dict(model=oc.REPLAY, upstream_run=beam, original_source_histories=beam['actual_events'],
                            replay_all_forward_records=complete))


def write_dose(folder, metadata):
    """Dose uniform across, linear in depth: A + B*depth (depth = z - 10 mm)."""
    folder.mkdir(parents=True, exist_ok=True)
    depth = 0.5 + np.arange(40.)
    pixels = np.broadcast_to((A + B * depth)[:, None, None], (40, 11, 11)).copy()
    for name, values in (('phantom_dose', pixels), ('phantom_edep_uncertainty', np.full_like(pixels, .02))):
        image = sitk.GetImageFromArray(values)
        image.SetOrigin((-5., -5., 10.5))
        sitk.WriteImage(image, str(folder / f'{name}.mhd'))
    (folder / 'run.json').write_text(json.dumps(metadata))
    return folder


class MeasurementTests(unittest.TestCase):
    def test_record_matches_workbook_and_its_formula(self):
        stored = oc.load_measurement()
        self.assertEqual(oc.measurement_from_workbook(), stored)
        self.assertEqual([p['working_point'] for p in stored['points']], [.2, .4, .5, .6, .8, 1., 1.2, 1.6])
        top = stored['points'][-1]
        self.assertAlmostEqual(top['gy_per_pulse_mean'], np.mean([5.493, 5.497, 5.477]) * 3.99 / 10)
        self.assertEqual(stored['conventional']['pulses_per_reading'], 25)
        self.assertEqual(stored['reference_point']['depth_mm'], 12.42)
        self.assertIsNone(stored['detector']['calibration_uncertainty'])

    def test_working_points_exact_interpolated_and_refused(self):
        m = oc.load_measurement()
        exact = oc.gy_per_pulse(m, '1.6')
        self.assertFalse(exact['interpolated'])
        self.assertIsNone(exact['warning'])
        middle = oc.gy_per_pulse(m, 1.4)
        a, b = m['points'][-2]['gy_per_pulse_mean'], m['points'][-1]['gy_per_pulse_mean']
        self.assertAlmostEqual(middle['gy_per_pulse'], (a + b) / 2)
        self.assertIn('interpolated between Wp 1.2 and 1.6', middle['warning'])
        self.assertAlmostEqual(oc.gy_per_pulse(m, 'conv')['gy_per_pulse'], m['conventional']['gy_per_pulse_mean'])
        for value in ('0.1', 2, 'nan'):
            with self.assertRaises(ValueError):
                oc.gy_per_pulse(m, value)
        self.assertEqual(oc.working_point(' CONV '), 'conv')
        self.assertEqual(oc.working_point('0.7'), .7)
        with self.assertRaises(ValueError):
            oc.working_point('high')


class BeamModelTests(unittest.TestCase):
    def test_applicator_and_target_do_not_change_the_model(self):
        reference, _ = oc.beam_model(water_run())
        other = water_run(applicator_mm=40, mode='template', pattern='slits17')
        other['physics']['phantom_cut_mm'] = 1.
        other['source']['egs_transport'] = dict(max_step_cm=5.)
        other['source']['energy_geometry'] = dict(profile='reference', provisional=False)
        self.assertTrue(oc._same(oc.beam_model(other)[0], reference))
        self.assertTrue(oc._same(oc.beam_model(replay_of(water_run(), 'ct_replay'))[0], reference))

    def test_beam_changes_and_other_sources_are_not_calibrated(self):
        reference, _ = oc.beam_model(water_run())
        for change in (lambda r: r['source'].update(nominal_energy_MeV=7),
                       lambda r: r['source']['spectrum'].update(probabilities=[.4, .6]),
                       lambda r: r['source'].update(model_revision='v2'),
                       lambda r: r['physics'].update(name='livermore'),
                       lambda r: r['source'].update(energy_geometry=dict(provisional=True, source_exit_distance_scale=1.1))):
            run = water_run()
            change(run)
            self.assertFalse(oc._same(oc.beam_model(run)[0], reference))
        disc = water_run()
        disc['source'] = dict(model='effective applicator-exit disc')
        model, reason = oc.beam_model(disc)
        self.assertIsNone(model)
        self.assertIn('not the full beamline', reason)


class CalibrationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(__import__('shutil').rmtree, self.tmp)
        self.folder = self.tmp / 'calibrations'
        patcher = patch.object(oc, 'CALIBRATIONS', self.folder)
        patcher.start()
        self.addCleanup(patcher.stop)

    def calibrate(self):
        run = write_dose(self.tmp / 'reference', water_run())
        return oc.create(run)

    def test_reference_point_gives_primaries_per_pulse(self):
        path, calibration = self.calibrate()
        self.assertEqual(path, self.folder / 'electronflash-9mev.json')
        expected = (A + B * 12.42) / HISTORIES
        self.assertAlmostEqual(calibration['reference']['gy_per_primary'], expected)
        self.assertEqual(calibration['reference']['depth_sampling'], 'linear interpolation')
        # 25 independent voxels across, two depth slices weighted 0.08 / 0.92.
        self.assertAlmostEqual(calibration['reference']['relative_uncertainty'], .02 * np.sqrt((.08**2 + .92**2) / 25), delta=2e-5)
        top = next(row for row in calibration['primaries_per_pulse'] if row['working_point'] == 1.6)
        self.assertAlmostEqual(top['primaries_per_pulse'], top['gy_per_pulse'] / expected)
        with self.assertRaises(FileExistsError):
            self.calibrate()

    def test_reference_run_must_match_the_measurement(self):
        cases = {'applicator is 100 mm': dict(applicator_mm=100), 'open applicator': dict(mode='jaws'),
                 'the beam is 7 MeV': dict(energy=7)}
        for message, change in cases.items():
            run = write_dose(self.tmp / message.replace(' ', '-'), water_run(**change))
            with self.assertRaisesRegex(ValueError, message):
                oc.create(run, output=self.tmp / 'unused.json')
        ct = write_dose(self.tmp / 'ct', dict(water_run(), kind='ct_replay'))
        with self.assertRaisesRegex(ValueError, 'water-box run'):
            oc.create(ct, output=self.tmp / 'unused.json')

    def test_runs_become_absolute_only_with_a_matching_beam(self):
        self.assertIn('no output calibration', oc.for_dose(self.tmp / 'x/phantom_dose.mhd', water_run())['reason'])
        _, calibration = self.calibrate()
        per_primary = calibration['reference']['gy_per_primary']
        shaper = water_run(applicator_mm=40, mode='jaws', events=4000)
        info = oc.for_dose(self.tmp / 'shaper/phantom_dose.mhd', shaper)
        self.assertEqual(info['status'], 'calibrated')
        self.assertEqual(info['collimation_note'], oc.COLLIMATION_NOTE)
        self.assertIsNone(oc.for_dose(self.tmp / 'open/phantom_dose.mhd', water_run())['collimation_note'])
        self.assertAlmostEqual(info['gy_per_primary_per_saved_unit'], 1 / 4000)
        scale = oc.absolute(info, '1.6', 10)
        gy_per_pulse = oc.load_measurement()['points'][-1]['gy_per_pulse_mean']
        self.assertAlmostEqual(scale['gy_per_saved_unit'], 10 * gy_per_pulse / per_primary / 4000)
        # Saved dose equal to the reference point's per-primary dose gives the measured Gy per pulse.
        self.assertAlmostEqual(per_primary * 4000 * oc.absolute(info, 1.6, 1)['gy_per_saved_unit'], gy_per_pulse)
        replay = oc.for_dose(self.tmp / 'r/ct_dose.mhd', replay_of(water_run(), 'ct_replay'))
        self.assertAlmostEqual(replay['gy_per_primary_per_saved_unit'], 1 / HISTORIES)
        partial = oc.for_dose(self.tmp / 'r/ct_dose.mhd', replay_of(water_run(), 'ct_replay', complete=False))
        self.assertIn('only part of the phase space', partial['reason'])
        seven = oc.for_dose(self.tmp / 's/phantom_dose.mhd', water_run(energy=7))
        self.assertIn('nominal_energy_MeV', seven['reason'])

    def test_calibration_from_an_older_version_asks_to_recalibrate(self):
        path, calibration = self.calibrate()
        calibration['beam_model'].pop('version')
        path.write_text(json.dumps(calibration))
        reason = oc.for_dose(self.tmp / 'o/phantom_dose.mhd', water_run())['reason']
        self.assertIn('older version', reason)

    def test_prescription_becomes_whole_pulses(self):
        self.calibrate()
        info = oc.for_dose(self.tmp / 'p/phantom_dose.mhd', water_run())
        per_pulse = oc.per_pulse(info, 1.6)['gy_per_pulse_per_saved_unit']
        result = oc.pulses_for(info, 1.6, 7.4 * per_pulse)
        self.assertEqual(result['pulses'], 7)
        self.assertAlmostEqual(result['delivered_fraction'], 7 / 7.4)
        fields = oc.pulses_for(info, 1.6, 4 * per_pulse, [('A', .5), ('B', 1.)])['fields']
        self.assertEqual([f['pulses'] for f in fields], [2, 4])
        self.assertEqual(oc.pulses_for(info, 1.6, .01 * per_pulse)['pulses'], 1)

    def test_multi_field_plan_needs_per_primary_sum_and_one_beam(self):
        self.calibrate()
        fields = []
        for name, run in (('field-01', water_run()), ('field-02', water_run(applicator_mm=40))):
            folder = self.tmp / 'plan' / name
            folder.mkdir(parents=True)
            (folder / 'run.json').write_text(json.dumps(run))
            fields.append(dict(name=name, weight=1., run=dict(path=str(folder / 'run.json'))))
        plan = dict(kind='multi_field', normalization='per-original-primary', fields=fields)
        info = oc.for_dose(self.tmp / 'plan/combined_dose.mhd', plan)
        self.assertEqual((info['status'], info['gy_per_primary_per_saved_unit'], info['per_unit_weight']), ('calibrated', 1., True))
        self.assertIn('accumulated', oc.for_dose(self.tmp / 'plan/combined_dose.mhd',
                                                 dict(plan, normalization='accumulated-dose'))['reason'])
        (self.tmp / 'plan/field-02/run.json').write_text(json.dumps(water_run(energy=7)))
        self.assertEqual(oc.for_dose(self.tmp / 'plan/combined_dose.mhd', plan)['reason'], 'the fields use different beam models')

    def test_finished_run_records_absolute_dose(self):
        from minibeam.io.runs import run_simulation
        self.calibrate()
        folder = write_dose(self.tmp / 'run', {})
        (folder / 'stats.json').write_text(json.dumps({'events': {'value': 1000}}))
        report = dict(water_run(), status='running', delivery_request=dict(working_point=1.4))
        report.pop('actual_events')
        run_simulation(SimpleNamespace(run=lambda **kwargs: None), report, folder)
        block = report['absolute_dose']
        self.assertEqual(block['status'], 'calibrated')
        self.assertTrue(block['interpolated'])
        lines = oc.summary_lines(block)
        self.assertIn('calibrated', lines[0])
        self.assertTrue(lines[-1].startswith('Warning: Wp 1.4'))
        disc = dict(report, source=dict(model='effective applicator-exit disc'), status='running')
        run_simulation(SimpleNamespace(run=lambda **kwargs: None), disc, folder)
        self.assertEqual(disc['absolute_dose']['status'], 'relative')
        self.assertIn('relative', oc.summary_lines(disc['absolute_dose'])[0])

    def test_finished_plan_records_pulses_for_target_mean_not_maximum(self):
        from minibeam.io.runs import run_simulation
        _, calibration = self.calibrate()
        folder = write_dose(self.tmp / 'target-run', {})
        image = sitk.ReadImage(str(folder / 'phantom_dose.mhd'))
        pixels = sitk.GetArrayFromImage(image)
        pixels[20, 5, 5] = 40.
        hot = sitk.GetImageFromArray(pixels)
        hot.CopyInformation(image)
        sitk.WriteImage(hot, str(folder / 'phantom_dose.mhd'))
        mask = np.zeros_like(pixels, dtype=np.uint8)
        mask[10:14, 4:7, 4:7] = 1
        target = sitk.GetImageFromArray(mask)
        target.CopyInformation(image)
        sitk.WriteImage(target, str(folder / 'target.mha'))
        (folder / 'stats.json').write_text(json.dumps({'events': {'value': 1000}}))
        report = dict(water_run(), status='running', delivery_request=dict(working_point=1.6),
                      geometry_inputs=dict(target_mask=str(folder / 'target.mha')),
                      prescription_request=dict(dose_gy=20., isodose_percent=100., reference='auto'))
        report.pop('actual_events')
        run_simulation(SimpleNamespace(run=lambda **kwargs: None), report, folder)
        rx = report['prescription']
        target_mean = float(np.mean(A + B * (0.5 + np.arange(10, 14))))
        self.assertEqual(rx['reference'], 'target-mean')
        self.assertAlmostEqual(rx['saved_reference_value'], target_mean, places=5)
        delivery = report['absolute_dose']['prescription']
        per_pulse = oc.load_measurement()['points'][-1]['gy_per_pulse_mean'] / calibration['reference']['gy_per_primary'] / 1000
        self.assertEqual(delivery['pulses'], round(20 / (target_mean * per_pulse)))
        self.assertAlmostEqual(delivery['delivered_reference_gy'], delivery['pulses'] * per_pulse * target_mean, places=4)
        self.assertAlmostEqual(delivery['maximum_gy'], delivery['pulses'] * per_pulse * 40.)
        self.assertGreater(delivery['maximum_percent_of_prescription'], 400)
        line = oc.summary_lines(report['absolute_dose'])[1]
        self.assertTrue(line.startswith(f"Delivery: {delivery['pulses']} pulses at Wp 1.6 → "))
        self.assertIn('to target mean dose (prescribed 20 Gy) · maximum', line)

    def test_command_line_status(self):
        self.calibrate()
        folder = write_dose(self.tmp / 'status', water_run(applicator_mm=40))
        from io import StringIO
        from contextlib import redirect_stdout
        out = StringIO()
        with redirect_stdout(out):
            oc.main(SimpleNamespace(action='status', run=folder, working_point='0.9'))
        self.assertIn('Calibrated with 9 MeV', out.getvalue())
        self.assertIn('Warning: Wp 0.9 was not measured', out.getvalue())


class InterfaceTests(unittest.TestCase):
    def test_ct_form_sends_working_point(self):
        from minibeam.gui.commands import workflow_for, defaults, build_command
        workflow = workflow_for('ct')
        values = dict(defaults(workflow), **{'phase-space': 'fixture.root', 'ct': 'ct.mhd', 'body-mask': 'body.mhd',
                                            'target-mask': 'target.mhd', 'working-point': '1.2'})
        command = build_command(workflow, values, ROOT, check_paths=False)
        self.assertEqual(command[command.index('--working-point') + 1], '1.2')
        with self.assertRaisesRegex(ValueError, 'outside the measured range'):
            build_command(workflow, dict(values, **{'working-point': '3'}), ROOT, check_paths=False)

    def test_viewer_shows_gy_for_pulses_and_prescription_only_sets_pulses(self):
        import os
        import tkinter as tk
        if not os.environ.get('DISPLAY') and not os.environ.get('WAYLAND_DISPLAY'):
            self.skipTest('requires a display')
        from minibeam.gui.dose_viewer import DoseViewer
        root = tk.Tk()
        root.withdraw()
        self.addCleanup(root.destroy)
        with tempfile.TemporaryDirectory() as tmp, patch.object(oc, 'CALIBRATIONS', Path(tmp) / 'cal'):
            tmp = Path(tmp)
            _, calibration = oc.create(write_dose(tmp / 'reference', water_run()))
            folder = write_dose(tmp / 'plan', water_run(events=2000))
            image = sitk.ReadImage(str(folder / 'phantom_dose.mhd'))
            pixels = sitk.GetArrayFromImage(image)
            pixels[30, 5, 5] = 50.  # a hotspot must not set the prescription
            hot = sitk.GetImageFromArray(pixels)
            hot.CopyInformation(image)
            sitk.WriteImage(hot, str(folder / 'phantom_dose.mhd'))

            def opened(path):
                viewer = DoseViewer(root, path, ROOT)
                for _ in range(400):
                    root.update()
                    if viewer.ready:
                        return viewer
                    __import__('time').sleep(.01)
                self.fail('viewer did not load')
            viewer = opened(folder / 'phantom_dose.mhd')
            self.assertEqual(viewer.scaling, 'absolute')
            scale, units = viewer.dose_scaling()
            gy = oc.load_measurement()['points'][-1]['gy_per_pulse_mean']
            per_primary = calibration['reference']['gy_per_primary']
            self.assertAlmostEqual(scale, gy / per_primary / 2000)
            self.assertEqual(units, 'Gy · 1 pulses at Wp 1.6')
            self.assertIn('Gy/pulse at the calibration point', viewer.delivery_note.get())
            self.assertIn('Beam axis at depth', viewer.rx_menu.cget('values'))
            viewer.rx_reference.set('Beam axis at depth')
            viewer.reference_kind_changed()
            viewer.rx_dose.set('20')
            viewer.compute_delivery()
            # Same saved dose from twice the histories: half the reference Gy/pulse at 12.42 mm.
            pulses = round(20 / (gy / 2))
            self.assertEqual(viewer.abs_pulses.get(), str(pulses))
            note = viewer.delivery_note.get()
            self.assertIn(f'Beam axis at 12.42 mm: {pulses * gy / 2:.3g} Gy', note)
            self.assertIn('scored maximum', note)
            self.assertEqual(viewer.reference_region.get(), viewer.PRESCRIPTION_REFERENCE)
            self.assertFalse(viewer.relative.get())
            self.assertEqual(str(viewer.wp_menu.cget('state')), 'normal')
            viewer.window.destroy()
            disc = write_dose(tmp / 'disc', dict(water_run(), source=dict(model='effective applicator-exit disc')))
            viewer = opened(disc / 'phantom_dose.mhd')
            self.assertEqual(viewer.scaling, 'saved')
            self.assertIn('Relative only', viewer.delivery_note.get())
            self.assertIn('disabled', viewer.pulses_entry.state())
            viewer.rx_reference.set('Beam axis at depth')
            viewer.rx_dose.set('2')
            viewer.compute_delivery()
            self.assertEqual(viewer.scaling, 'relative-rx')
            self.assertIn('not a delivery', viewer.dose_scaling()[1])
            viewer.window.destroy()

    def test_calibration_window_lists_measurement_and_status(self):
        import os
        import tkinter as tk
        if not os.environ.get('DISPLAY') and not os.environ.get('WAYLAND_DISPLAY'):
            self.skipTest('requires a display')
        from minibeam.gui.calibration import CalibrationWindow
        root = tk.Tk()
        root.withdraw()
        self.addCleanup(root.destroy)
        with tempfile.TemporaryDirectory() as tmp, patch.object(oc, 'CALIBRATIONS', Path(tmp)):
            window = CalibrationWindow(root)
            self.assertEqual(len(window.table.get_children()), 9)
            self.assertIn('No calibration yet', window.status.get())
            oc.create(write_dose(Path(tmp) / 'reference', water_run()))
            window.refresh()
            self.assertIn('Calibrated: 9 MeV ElectronFlash', window.status.get())
            self.assertNotEqual(window.table.item(window.table.get_children()[-2])['values'][2], '—')
            window.window.destroy()


if __name__ == '__main__':
    unittest.main()
