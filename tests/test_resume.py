"""Restart interrupted field plans using saved synthetic dose, never native transport."""
from copy import deepcopy
import json
import hashlib
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
import SimpleITK as sitk

from minibeam.gui.fields import FieldEditor
from minibeam.simulation import multifield
from minibeam.simulation.resume import inspect_resume,run_lock
from minibeam.io.runs import fingerprint

ROOT=Path(__file__).resolve().parents[1]


class Variable:
    def __init__(self,value):self.value=value
    def get(self):return self.value


class ResumeTests(unittest.TestCase):
    def setUp(self):
        self.temporary=tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root=Path(self.temporary.name)
        self.output=self.root/'run'
        self.output.mkdir()
        self.plan=dict(schema_version=1,task='water-box',normalization='accumulated-dose',
            settings={'target':'water','water-size-mm':'2 2 2','dose-spacing-mm':'1 1 1'},
            fields=[dict(name=name,weight=.5,settings={'source-model':'exit-disc','events':'1','threads':'1'}) for name in ('A','B')],
            output=str(self.output))
        (self.output/'plan.json').write_text(json.dumps(self.plan))
        (self.output/'requested-plan.json').write_text(json.dumps(self.plan))
        (self.output/'run.json').write_text(json.dumps(dict(status='running',kind='multi_field',plan=self.plan)))
        self.write_field(self.output/'field-01',4.)
        partial=self.output/'field-02'
        partial.mkdir()
        (partial/'run.json').write_text(json.dumps({'status':'running'}))
        (partial/'transport.log').write_text('Interrupted native initialization\n')
        self.calls=[]

    def write_field(self,folder,value,events=1):
        folder.mkdir(exist_ok=True)
        run=dict(status='complete',actual_events=events,run={'events':events},
            source={'model':'effective applicator-exit disc'},
            geometry={'phantom_z_mm':1.,'phantom_size_mm':[2,2,2]})
        (folder/'run.json').write_text(json.dumps(run))
        image=sitk.GetImageFromArray(np.full((2,2,2),value))
        image.SetOrigin([-.5,-.5,.5])
        uncertainty=sitk.GetImageFromArray(np.full((2,2,2),.1))
        uncertainty.CopyInformation(image)
        sitk.WriteImage(image,str(folder/'phantom_dose.mhd'))
        sitk.WriteImage(uncertainty,str(folder/'phantom_edep_uncertainty.mhd'))

    def launch(self,command,repo,environment,log,resource_path=None):
        folder=Path(command[command.index('--output')+1])
        self.calls.append(command)
        self.write_field(folder,12.,int(command[command.index('--events')+1]))
        return 0

    def resume(self,plan=None,dry=False):
        path=self.root/'resume.json'
        path.write_text(json.dumps(plan or self.plan))
        argv=['multifield','--resume','--plan',str(path),'--output',str(self.output),'--repo',str(ROOT)]
        if dry:argv.append('--dry-run')
        with patch('sys.argv',argv),patch.object(multifield,'run_logged',side_effect=self.launch):
            multifield.main()

    def test_resume_reuses_complete_dose_archives_failed_field_and_sums(self):
        originals={p:p.read_bytes() for p in (self.output/'field-01').iterdir()}
        old_report=(self.output/'run.json').read_bytes()
        self.resume()
        self.assertEqual(len(self.calls),1)
        self.assertEqual(Path(self.calls[0][self.calls[0].index('--output')+1]).name,'field-02')
        for path,data in originals.items():self.assertEqual(path.read_bytes(),data)
        report=json.loads((self.output/'run.json').read_text())
        self.assertEqual(report['status'],'complete')
        self.assertEqual(report['resume']['reused_fields'],['A'])
        history=self.output/report['resume']['previous_attempt']
        self.assertEqual((history/'run.json').read_bytes(),old_report)
        self.assertEqual((history/'field-02/transport.log').read_text(),'Interrupted native initialization\n')
        self.assertFalse((history/'field-01').exists())
        actual=sitk.GetArrayFromImage(sitk.ReadImage(str(self.output/'combined_dose.mhd')))
        np.testing.assert_allclose(actual,8.)

    def test_completed_plan_is_no_op_and_failed_summation_reuses_every_field(self):
        self.write_field(self.output/'field-02',12.)
        self.resume()
        self.assertEqual(self.calls,[])
        original=(self.output/'run.json').read_bytes()
        self.resume()
        self.assertEqual((self.output/'run.json').read_bytes(),original)
        self.assertEqual(self.calls,[])

    def test_settings_changes_and_missing_completed_pixels_fail_before_archiving(self):
        changed=deepcopy(self.plan)
        changed['fields'][0]['settings']['seed']='2'
        before=(self.output/'run.json').read_bytes()
        with self.assertRaisesRegex(ValueError,'different settings'):self.resume(changed)
        self.assertEqual((self.output/'run.json').read_bytes(),before)
        self.assertFalse((self.output/'resume-history').exists())
        (self.output/'field-01/phantom_dose.raw').unlink()
        with self.assertRaisesRegex(ValueError,'pixels are missing'):self.resume()
        self.assertEqual(self.calls,[])
        self.assertFalse((self.output/'resume-history').exists())

    def test_completed_auto_field_compares_against_its_recorded_job_count(self):
        self.plan['fields'][0]['settings']['events'] = '10000'
        (self.output/'plan.json').write_text(json.dumps(self.plan))
        folder = self.output/'field-01'
        self.write_field(folder, 4., events=10000)
        run = json.loads((folder/'run.json').read_text())
        run['execution'] = {'native_jobs': {'number_of_jobs': 2, 'workers': 1}}
        (folder/'run.json').write_text(json.dumps(run))
        settings = self.plan['fields'][0]['settings']
        settings['job-workers'] = '8'
        prepared = multifield.prepare(self.plan, ROOT, self.output)
        self.assertEqual(inspect_resume(self.plan, prepared, self.output, ROOT), {'A'})
        settings.update({'jobs': '1', 'job-workers': '1'})
        prepared = multifield.prepare(self.plan, ROOT, self.output)
        with self.assertRaisesRegex(ValueError, 'different settings'):
            inspect_resume(self.plan, prepared, self.output, ROOT)

    def test_unfinished_field_can_change_execution_settings(self):
        changed=deepcopy(self.plan)
        changed['fields'][1]['settings']['events']='2'
        changed['fields'][1]['settings']['threads']='2'
        self.resume(changed)
        command=self.calls[0]
        self.assertEqual(command[command.index('--events')+1],'2')
        self.assertEqual(command[command.index('--threads')+1],'2')
        self.assertEqual(json.loads((self.output/'plan.json').read_text())['fields'][1]['settings']['threads'],'2')

    def test_dry_resume_is_read_only_and_locks_reject_concurrent_execution(self):
        before={p:p.read_bytes() for p in self.output.rglob('*') if p.is_file()}
        self.resume(dry=True)
        self.assertEqual(before,{p:p.read_bytes() for p in self.output.rglob('*') if p.is_file()})
        self.assertEqual(self.calls,[])
        with run_lock(self.output):
            with self.assertRaisesRegex(RuntimeError,'already active'):
                with run_lock(self.output):pass

    def test_changed_source_spectrum_rejects_reuse(self):
        path=self.root/'spectrum.csv'
        path.write_text('old spectrum')
        run_path=self.output/'field-01/run.json'
        run=json.loads(run_path.read_text())
        run['source']['spectrum']=fingerprint(path)
        run_path.write_text(json.dumps(run))
        path.write_text('modified spectrum')
        with self.assertRaisesRegex(ValueError,'spectrum changed'):self.resume()
        self.assertEqual(self.calls,[])
        self.assertFalse((self.output/'resume-history').exists())

    def test_nonfinite_completed_dose_blocks_resume_without_new_transport(self):
        raw=self.output/'field-01/phantom_dose.raw'
        values=np.fromfile(raw,dtype=np.float64)
        values[0]=np.nan
        raw.write_bytes(values.tobytes())
        with self.assertRaisesRegex(ValueError,'invalid dose or uncertainty'):
            self.resume()
        self.assertEqual(self.calls,[])
        self.assertFalse((self.output/'resume-history').exists())

    def test_corrupted_unfinished_report_is_archived_and_restarted(self):
        damaged=b'{incomplete metadata\x00'
        (self.output/'field-02/run.json').write_bytes(damaged)
        (self.output/'run.json').write_bytes(b'{interrupted parent report')
        self.resume()
        report=json.loads((self.output/'run.json').read_text())
        self.assertEqual(report['status'],'complete')
        history=self.output/report['resume']['previous_attempt']
        self.assertEqual((history/'field-02/run.json').read_bytes(),damaged)
        self.assertEqual(len(self.calls),1)

    def test_ct_pixel_provenance_is_checked_before_reuse(self):
        ct_path=self.root/'ct.mha'
        image=sitk.GetImageFromArray(np.full((2,2,2),300,dtype=np.int16))
        sitk.WriteImage(image,str(ct_path))
        masks={}
        for name in ('body','target'):
            path=self.root/(name+'.nii.gz')
            sitk.WriteImage(sitk.GetImageFromArray(np.ones((2,2,2),dtype=np.uint8)),str(path))
            masks[name]=str(path)
        phase=self.root/'phase_space.root'
        phase.write_bytes(b'fingerprint fixture; no transport or ROOT scan')
        (self.root/'run.json').write_text(json.dumps({'status':'complete','kind':'beam_phase_space','actual_events':10}))
        plan=deepcopy(self.plan)
        plan['settings']={'target':'ct','ct':str(ct_path),'body-mask':masks['body'],
            'target-mask':masks['target'],'ct-positioning':'patient','dose-spacing-mm':'1 1 1'}
        for field in plan['fields']:
            field['settings']={'source-model':'phase-space','phase-space':str(phase),'events':'1','replay-threads':'1'}
        (self.output/'plan.json').write_text(json.dumps(plan))
        folder=self.output/'field-01'
        for original,renamed in (('phantom_dose','ct_dose'),('phantom_edep_uncertainty','ct_edep_uncertainty')):
            sitk.WriteImage(sitk.ReadImage(str(folder/(original+'.mhd'))),str(folder/(renamed+'.mhd')))
        run=json.loads((folder/'run.json').read_text())
        run.update(ct=dict(path=str(ct_path),voxel_sha256=hashlib.sha256(sitk.GetArrayViewFromImage(image)).hexdigest()),
            ct_calibration={'profile':'GE16 mass density + Schneider composition'},phase_space=fingerprint(phase),
            source={'model':'saved phase-space replay','original_source_histories':10})
        (folder/'run.json').write_text(json.dumps(run))
        prepared=multifield.prepare(plan,ROOT,self.output)
        self.assertEqual(inspect_resume(plan,prepared,self.output,ROOT),{'A'})
        image=image+4000
        sitk.WriteImage(image,str(ct_path))
        run['ct'].update(voxel_sha256_domain='original HU before material clamping',
            voxel_sha256=hashlib.sha256(sitk.GetArrayViewFromImage(image)).hexdigest())
        (folder/'run.json').write_text(json.dumps(run))
        self.assertEqual(inspect_resume(plan,prepared,self.output,ROOT),{'A'})
        sitk.WriteImage(image+1,str(ct_path))
        with self.assertRaisesRegex(ValueError,'CT pixels changed'):
            inspect_resume(plan,prepared,self.output,ROOT)

    def test_gui_resume_keeps_original_request_and_passes_resume_flag(self):
        launched=[]
        runner=SimpleNamespace(busy=False)
        app=SimpleNamespace(runner=runner,python=Variable(sys.executable),run=lambda *args:launched.append(args))
        editor=SimpleNamespace(app=app,repo=ROOT,output=Variable(str(self.output)),
            document=lambda:deepcopy(self.plan),destroy=lambda:None)
        original=(self.output/'requested-plan.json').read_bytes()
        with patch('minibeam.gui.fields.messagebox.showerror') as error:
            FieldEditor.run(editor,resume=True)
        error.assert_not_called()
        self.assertEqual(len(launched),1)
        self.assertIn('--resume',launched[0][0])
        self.assertEqual((self.output/'requested-plan.json').read_bytes(),original)
        self.assertEqual(len(list(self.output.glob('resume-request-*.json'))),1)

    def test_gui_field_buttons_build_run_and_cluster_commands(self):
        for options,flag,task in (({},None,'multi-field'),(dict(for_cluster=True),'--prepare-only','cluster')):
            launched=[]
            app=SimpleNamespace(runner=SimpleNamespace(busy=False),python=Variable(sys.executable),
                                run=lambda *args:launched.append(args))
            output=self.output.parent/f'fresh-{task}'
            editor=SimpleNamespace(app=app,repo=ROOT,output=Variable(str(output)),
                document=lambda:deepcopy(self.plan),destroy=lambda:None)
            with patch('minibeam.gui.fields.messagebox.showerror') as error:
                FieldEditor.run(editor,**options)
            error.assert_not_called()
            self.assertEqual(launched[0][2],task)
            if flag:self.assertIn(flag,launched[0][0])
            else:self.assertNotIn('--prepare-only',launched[0][0])
