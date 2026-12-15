"""Prescription math, incremental logs and metadata-only replay counts; no transport."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import SimpleITK as sitk
import uproot

from minibeam.analysis.prescription import prescription
from minibeam.gui.phase_space import particle_counts, count_label
from minibeam.gui.jobs import JobRunner
from minibeam.gui.monitor import clean_output, process_memory
from minibeam.gui.commands import defaults, workflow_for, build_command
from minibeam.simulation.multifield import prepare
from minibeam.simulation.output import run_logged
from minibeam.io.runs import run_simulation

ROOT = Path(__file__).resolve().parents[1]


class PlanningControls(unittest.TestCase):
    def test_prescription_sets_target_dose_and_keeps_hotspots(self):
        from minibeam.analysis.prescription import prescription_for_image
        image = sitk.GetImageFromArray(np.array([[[100., 4., 2.]]]))
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sitk.WriteImage(sitk.GetImageFromArray(np.array([[[0, 1, 1]]], dtype=np.uint8)), str(root/'target.mha'))
            sitk.WriteImage(sitk.GetImageFromArray(np.array([[[1, 1, 1]]], dtype=np.uint8)), str(root/'body.mha'))
            metadata = dict(kind='ct_replay', geometry_inputs=dict(target_mask=str(root/'target.mha'), body_mask=str(root/'body.mha')),
                            beam_placement=dict(beam_target_mm=[1., 0., 0.]))
            auto = prescription_for_image(image, dict(dose_gy=2.), metadata, root)['prescription']
            self.assertEqual((auto['reference'], auto['saved_reference_value']), ('target-mean', 3.))
            self.assertAlmostEqual(auto['scale_gy_per_saved_unit'], 2/3)
            self.assertAlmostEqual(auto['maximum_gy'], 200/3)
            self.assertAlmostEqual(auto['maximum_percent_of_prescription'], 100*100/3)
            d95 = prescription_for_image(image, dict(dose_gy=2., reference='target-d95'), metadata, root)['prescription']
            self.assertAlmostEqual(d95['saved_reference_value'], 2.1, places=5)
            iso = prescription_for_image(image, dict(dose_gy=2., reference='isocentre'), metadata, root)['prescription']
            self.assertEqual(iso['saved_reference_value'], 4.)
            self.assertEqual(iso['point_mm'], [1., 0., 0.])
            no_target = dict(metadata, geometry_inputs={}, beam_placement={})
            self.assertIn('No target mask or isocentre', prescription_for_image(image, dict(dose_gy=2.), no_target, root)['prescription_note'])
            legacy = prescription_for_image(image, dict(dose_gy=2., reference='dmax'), no_target, root)
            self.assertIn('Body mask required', legacy['prescription_note'])

    def test_legacy_maximum_isodose_and_validation(self):
        self.assertEqual(prescription(4, 2)['scale_gy_per_saved_unit'], .5)
        result = prescription(4, 2, 'dmax', 90)
        self.assertAlmostEqual(result['prescribed_dmax_gy'], 2/0.9)
        self.assertAlmostEqual(4*.9*result['scale_gy_per_saved_unit'], 2)
        for value, dose, reference, percent in ((0, 2, 'dmax', 100), (4, 0, 'dmax', 100), (4, 2, 'dmax', 101),
                                                (4, 2, 'dmax', 0), (np.nan, 2, 'dmax', 100), (4, np.inf, 'dmax', 100),
                                                (4, 2, 'target-mean', 90), (4, 2, 'hotspot', 100)):
            with self.assertRaises(ValueError):
                prescription(value, dose, reference, percent)

    def test_clinical_and_preclinical_commands_save_prescription(self):
        for task in ('ct', 'mouse', 'egg'):
            workflow = workflow_for(task)
            values = dict(defaults(workflow), **{'phase-space':'fixture.root', 'ct':'ct.mhd',
                'body-mask':'body.mhd', 'target-mask':'target.mhd', 'prescription-gy':'2',
                'prescription-reference':'target-d95'})
            command = build_command(workflow, values, ROOT, check_paths=False)
            self.assertEqual(command[command.index('--prescription-gy')+1], '2')
            self.assertEqual(command[command.index('--prescription-reference')+1], 'target-d95')
            self.assertNotIn('--prescription-isodose-percent', command)
            with self.assertRaises(ValueError):
                build_command(workflow, dict(values, **{'prescription-reference':'dmax'}), ROOT, check_paths=False)

    def test_multifield_prescription_is_applied_only_to_sum(self):
        plan = dict(schema_version=1, normalization='accumulated-dose',
            settings={'target':'water','water-size-mm':'2 2 2','dose-spacing-mm':'1 1 1',
                      'prescription-gy':'2','prescription-reference':'isocentre'},
            fields=[dict(name='A',weight=1,settings={'source-model':'exit-disc','events':'1','threads':'1'})])
        prepared = prepare(plan, ROOT, 'unused')
        self.assertNotIn('--prescription-gy', prepared[0]['command'])
        self.assertNotIn('--prescription-reference', prepared[0]['command'])
        for change in ({'prescription-reference':'hotspot'}, {'prescription-isodose-percent':'90'}):
            with self.assertRaises(ValueError):
                prepare(dict(plan, settings={**plan['settings'], **change}), ROOT, 'unused')

    def test_completed_dose_keeps_raw_pixels_and_prescription(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            dose = sitk.GetImageFromArray(np.full((2,2,2),4.))
            sitk.WriteImage(dose, str(folder/'ct_dose.mhd'))
            sitk.WriteImage(sitk.GetImageFromArray(np.ones((2,2,2),dtype=np.uint8)), str(folder/'body.mha'))
            before = (folder/'ct_dose.raw').read_bytes()
            (folder/'stats.json').write_text(json.dumps({'events':{'value':1}}))
            class FakeSimulation:
                def run(self, **options):
                    pass
            report = dict(kind='ct_replay',run={'events':1},
                          body_scoring_crop={'mask':{'path':str(folder/'body.mha')}},
                          prescription_request={'dose_gy':2.,'isodose_percent':90.,'reference':'dmax'})
            run_simulation(FakeSimulation(), report, folder)
            saved = json.loads((folder/'run.json').read_text())
            self.assertEqual(saved['status'], 'complete')
            self.assertEqual(saved['prescription']['dose_filename'], 'ct_dose.mhd')
            self.assertAlmostEqual(saved['prescription']['prescribed_dmax_gy'], 2/.9)
            self.assertEqual((folder/'ct_dose.raw').read_bytes(), before)

    def test_prescribed_plots_scale_contours_and_dvh_to_gy(self):
        from minibeam.analysis.dose_view import DoseResult, plot_slices, plot_dvhs
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'dose.mhd'
            image = sitk.GetImageFromArray(np.arange(1,9,dtype=float).reshape(2,2,2))
            sitk.WriteImage(image, str(path))
            data = DoseResult(path, ROOT)
            figure = plot_slices(data, [1,1,1], levels=[75], relative=False,
                                 dose_scale=.5, units='Gy (prescription normalized)')
            contour_levels = [c.levels for a in figure.axes[:3] for c in a.collections if hasattr(c,'levels')]
            self.assertTrue(contour_levels)
            for levels in contour_levels:
                np.testing.assert_allclose(levels, [3.])
            self.assertEqual(figure.axes[-1].get_ylabel(), 'Gy (prescription normalized)')
            records = data.dvhs()
            chart = plot_dvhs(records, 8, relative=False, units='Gy', dose_scale=.5)
            np.testing.assert_allclose(chart.axes[0].lines[0].get_xdata(), records[0]['curve'][:,0]*.5)
            self.assertEqual(chart.axes[0].get_xlabel(), 'Gy')

    def test_root_header_count_and_explicit_forward_scan(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'beam.root'
            with uproot.recreate(path) as stream:
                tree = stream.mktree('beam', {'PreDirection_Z':'float64'})
                tree.extend({'PreDirection_Z':np.array([1.,-1.,0.,.5,1.])})
            with patch('uproot.behaviors.TBranch.HasBranches.iterate', side_effect=AssertionError('No header scan')):
                self.assertEqual(particle_counts(path), {'total':5,'forward':None})
            counts = particle_counts(path, forward=True)
            self.assertEqual(counts, {'total':5,'forward':3})
            self.assertIn('3 forward', count_label(counts))

    def test_progress_arrives_before_newline_or_process_exit(self):
        runner = JobRunner()
        code = "import sys,time;sys.stdout.write('progress 10%\\r');sys.stdout.flush();time.sleep(.4);print('complete')"
        runner.start([sys.executable,'-c',code], ROOT)
        first = runner.messages.get(timeout=5)
        self.assertEqual(first[0], 'log')
        self.assertIn('10%', first[1])
        self.assertTrue(runner.busy)
        while True:
            kind, value = runner.messages.get(timeout=5)
            if kind == 'done':
                self.assertEqual(value, (0,False))
                break
        self.assertEqual(clean_output('\x1b[32m10%\r20%\x1b[0m'), '10%\n20%')
        self.assertGreater(process_memory(__import__('os').getpid()), 0)

    def test_field_output_reaches_log_and_gui_stream(self):
        import io
        import os
        log, console = io.StringIO(), io.StringIO()
        with patch('sys.stdout', console):
            result = run_logged([sys.executable,'-c',"print('field progress 25%',flush=True)"], ROOT, dict(os.environ), log)
        self.assertEqual(result, 0)
        self.assertEqual(log.getvalue(), console.getvalue())
        self.assertIn('25%', console.getvalue())
