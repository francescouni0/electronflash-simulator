"""Field-plan validation, physical-grid safety and explicit weighted normalization."""
import json
from pathlib import Path
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np
import SimpleITK as sitk
from minibeam.simulation.multifield import prepare,combine
from minibeam.simulation import multifield

ROOT=Path(__file__).resolve().parents[1]


class MultiFieldTests(unittest.TestCase):
    def test_transport_and_summation_failures_are_recorded_as_distinct_stages(self):
        for exit_code, expected_stage in ((1, 'transport'), (0, 'summation')):
            with self.subTest(stage=expected_stage), tempfile.TemporaryDirectory() as folder:
                root=Path(folder);output=root/'result';plan_path=root/'plan.json'
                plan_path.write_text(json.dumps(self.plan()))
                prepared=[dict(name='A',weight=1.,output=str(output/'field-01'),command=['fixture'])]
                with patch.object(multifield,'prepare',return_value=prepared), \
                     patch.object(multifield,'run_logged',return_value=exit_code), \
                     patch.object(multifield,'combine',side_effect=ValueError('fixture grid mismatch')) as summation, \
                     patch('sys.argv',['multifield','--plan',str(plan_path),'--output',str(output)]):
                    with self.assertRaises((RuntimeError,ValueError)):
                        multifield.main()
                report=json.loads((output/'run.json').read_text())
                self.assertEqual(report['status'],'failed')
                self.assertEqual(report['failed_stage'],expected_stage)
                if exit_code:
                    summation.assert_not_called()
                    self.assertIn('summation was not started',report['error'])

    def plan(self):
        return dict(schema_version=1,settings={'target':'water','water-size-mm':'2 2 2','dose-spacing-mm':'1 1 1'},normalization='per-original-primary',fields=[
            dict(name='A',weight=.25,settings={'source-model':'exit-disc','events':'1','threads':'1'}),
            dict(name='B',weight=.75,settings={'source-model':'exit-disc','events':'1','threads':'1','beam-direction':'-x'})])

    def test_field_settings_cannot_change_target_or_hide_invalid_weights(self):
        for change in ('target','zero','nan','duplicate','missing-source'):
            plan=self.plan()
            if change=='target':plan['fields'][0]['settings']['water-size-mm']='4 4 4'
            elif change=='zero':plan['fields'][0]['weight']=0
            elif change=='nan':plan['fields'][0]['weight']=float('nan')
            elif change=='duplicate':plan['fields'][1]['name']='A'
            else:del plan['fields'][0]['settings']['source-model']
            with self.subTest(change=change),self.assertRaises(ValueError):prepare(plan,ROOT,'unused')

    def test_each_prepared_command_keeps_one_event_and_one_thread(self):
        prepared=prepare(self.plan(),ROOT,'unused')
        for field in prepared:
            command=field['command'];self.assertEqual(command[command.index('--events')+1],'1')
            self.assertEqual(command[command.index('--threads')+1],'1')
            self.assertIn('--water-native-placement',command)

    def write_fields(self,root,shift_second=False):
        prepared=[]
        for i,(value,events,weight) in enumerate(((4.,2,.25),(12.,3,.75))):
            folder=root/f'field-{i+1:02d}';folder.mkdir()
            run=dict(status='complete',actual_events=events,source={'model':'effective applicator-exit disc'},geometry={'phantom_z_mm':1.,'phantom_size_mm':[2,2,2]})
            (folder/'run.json').write_text(json.dumps(run))
            image=sitk.GetImageFromArray(np.full((2,2,2),value));image.SetOrigin([-.5+(.25 if shift_second and i else 0),-.5,.5])
            uncertainty=sitk.GetImageFromArray(np.full((2,2,2),.1));uncertainty.CopyInformation(image)
            sitk.WriteImage(image,str(folder/'phantom_dose.mhd'));sitk.WriteImage(uncertainty,str(folder/'phantom_edep_uncertainty.mhd'))
            prepared.append(dict(name=str(i),weight=weight,output=str(folder),command=['fixture']))
        return prepared

    def test_weights_and_original_primary_denominators_are_not_rescaled(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);prepared=self.write_fields(root);report=combine(self.plan(),prepared,root)
            actual=sitk.GetArrayFromImage(sitk.ReadImage(str(root/'combined_dose.mhd')))
            np.testing.assert_allclose(actual,.25*4/2+.75*12/3)
            individual=sitk.GetArrayFromImage(sitk.ReadImage(str(root/'field-01/native_dose.mhd')))
            np.testing.assert_allclose(individual,2.)
            self.assertFalse(report['weights_renormalized'])
            uncertainty=sitk.GetArrayFromImage(sitk.ReadImage(str(root/'combined_uncertainty_upper_bound.mhd')))
            np.testing.assert_allclose(uncertainty,.1)

    def test_accumulated_mode_remains_distinct_from_per_primary(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);prepared=self.write_fields(root);plan=self.plan();plan['normalization']='accumulated-dose';combine(plan,prepared,root)
            actual=sitk.GetArrayFromImage(sitk.ReadImage(str(root/'combined_dose.mhd')))
            np.testing.assert_allclose(actual,.25*4+.75*12)

    def test_shifted_physical_grids_are_rejected_without_resizing(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);prepared=self.write_fields(root,shift_second=True)
            with self.assertRaisesRegex(ValueError,'physical scoring grid'):combine(self.plan(),prepared,root)
