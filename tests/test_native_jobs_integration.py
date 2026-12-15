"""Opt-in, tiny native transport tests in the isolated candidate environment.

EFSIM_NATIVE_INTEGRATION=1 .venv/native-jobs/bin/python -m unittest discover \
    -s tests -p test_native_jobs_integration.py -v
"""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import SimpleITK as sitk
import uproot


@unittest.skipUnless(os.environ.get('EFSIM_NATIVE_INTEGRATION') == '1', 'opt-in native transport')
class NativeIntegrationTests(unittest.TestCase):
    def test_auto_water_dose_is_unchanged_by_worker_limit(self):
        with tempfile.TemporaryDirectory() as tmp:
            doses = []
            for limit in (1, 2):
                root = Path(tmp)/str(limit)
                self.command('simulations/electronflash.py', '--source-model', 'exit-disc',
                             '--target', 'water', '--events', '300', '--threads', '1',
                             '--jobs', 'auto', '--job-workers', str(limit), '--applicator-mm', '10',
                             '--water-size-mm', '20', '20', '20', '--dose-spacing-mm', '2', '2', '2',
                             '--seed', '20261102', '--output', root)
                settings = json.loads((root/'settings.json').read_text())
                report = json.loads((root/'run.json').read_text())
                self.assertEqual((settings['jobs'], settings['job_workers']), (1, 1))
                self.assertEqual((report['actual_events'], report['run']['seed']), (300, 20261102))
                doses.append(sitk.GetArrayFromImage(sitk.ReadImage(str(root/'phantom_dose.mhd'))))
            self.assertGreater(doses[0].max(), 0)
            np.testing.assert_array_equal(*doses)

    def test_explicit_multijob_merges_mixed_axis_planes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)/'beam'
            self.command('simulations/electronflash.py', '--target', 'beam', '--events', '10000', '--jobs', '2',
                         '--phase-space-z-planes-mm', '10', '--phase-space-x-planes-mm', '-15',
                         '--phase-space-y-planes-mm', '15', '--output', root)
            report = json.loads((root/'run.json').read_text())
            self.assertEqual(report['actual_events'], 10_000)
            self.assertEqual(report['execution']['native_jobs']['number_of_jobs'], 2)
            planes = report['geometry']['phase_space_planes']
            self.assertEqual(len(planes), 4)
            for plane in planes:
                children = sorted((root/'campaign').glob('job*/output/'+plane['filename']))
                self.assertEqual(len(children), 2)
                entries = 0
                for child in children:
                    with child.open('rb') as stream, uproot.open(stream) as f:
                        entries += f[plane['actor']].num_entries
                with (root/plane['filename']).open('rb') as stream, uproot.open(stream) as f:
                    axis = plane.get('axis', 'z').upper()
                    positions = f[plane['actor']]['PrePosition_'+axis].array(library='np')
                self.assertEqual(len(positions), entries)
                self.assertGreater(entries, 0)
                np.testing.assert_allclose(positions, plane.get('position_mm', plane.get('z_mm')),
                                           atol=plane['thickness_mm']/2+1e-8, rtol=0)

    def command(self, *args):
        result = subprocess.run([sys.executable, *map(str, args)], capture_output=True, text=True, timeout=300)
        self.assertEqual(result.returncode, 0, result.stdout[-3000:]+result.stderr[-3000:])

    def test_reference_10mm_generation_retry_and_streamed_root_merge(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)/'beam'
            self.command('simulations/electronflash.py', '--source-model','full-machine','--target','beam',
                         '--applicator-mm','10','--geometry-profile','reference','--events','1200',
                         '--threads','2','--jobs','3','--job-workers','2','--output',root)
            report = json.loads((root/'run.json').read_text())
            self.assertEqual(report['actual_events'],1200)
            children = sorted((root/'campaign').glob('job*/output/phase_space.root'))
            self.assertEqual(len(children),3)
            entries = 0
            for child in children:
                with uproot.open(child) as f: entries += f['PhaseSpace'].num_entries
            with uproot.open(root/'phase_space.root') as f:
                self.assertEqual(f['PhaseSpace'].num_entries,entries)
                self.assertGreater(entries,0)
            # Simulate one failed child and an interrupted parent, keeping the
            # other successful child outputs. This touches only this fixture.
            status_path = children[-1].parent.parent/'job_execution_status.json'
            status = json.loads(status_path.read_text());status['status']='failed'
            status_path.write_text(json.dumps(status))
            report['status']='failed';report['error']='synthetic retry validation'
            (root/'run.json').write_text(json.dumps(report))
            mtimes = [child.stat().st_mtime_ns for child in children]
            self.command('-m','minibeam.simulation.native_jobs','resume','--output',root,'--job-workers','8')
            resumed = json.loads((root/'run.json').read_text())
            self.assertEqual(resumed['execution']['native_jobs']['workers'], 3)
            after = [child.stat().st_mtime_ns for child in children]
            self.assertEqual(after[:2],mtimes[:2])
            self.assertNotEqual(after[2],mtimes[2])
            self.assertEqual(json.loads((root/'run.json').read_text())['actual_events'],1200)

    def test_dose_and_uncertainty_use_native_merged_moments(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)/'water'
            self.command('simulations/electronflash.py','--source-model','exit-disc','--target','water',
                         '--applicator-mm','10','--events','300','--jobs','3','--threads','1',
                         '--water-size-mm','20','20','20','--dose-spacing-mm','2','2','2','--output',root)
            def array(path): return sitk.GetArrayFromImage(sitk.ReadImage(str(path))).astype(float)
            children = sorted((root/'campaign').glob('job*/output'))
            dose = array(root/'phantom_dose.mhd')
            expected = sum(array(child/'phantom_dose.mhd') for child in children)
            np.testing.assert_allclose(dose,expected,rtol=1e-5,atol=1e-20)
            first = sum(array(child/'phantom_edep.mhd') for child in children)
            second = sum(array(child/'phantom_edep_squared.mhd') for child in children)
            mask = first>0
            relative = np.sqrt(np.maximum((300*second-first**2)/299,0))[mask]/first[mask]
            np.testing.assert_allclose(array(root/'phantom_edep_uncertainty.mhd')[mask],relative,rtol=1e-4,atol=1e-6)

    def test_exact_native_replay_keeps_every_record_and_weight(self):
        # Vacuum photons preserve their known X coordinates and weights. This
        # measures actual scored crossings, not only serialized range settings.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            script = root/'replay.py'
            script.write_text('''
import json,sys
from pathlib import Path
import numpy as np,uproot,opengate as gate
from minibeam.simulation.phase_space_source import add_particle_source
from minibeam.simulation.native_jobs import execute
from minibeam.io.runs import run_simulation
if __name__ == '__main__':
    root=Path(sys.argv[1]);source_file=root/'incident.root'
    columns={'KineticEnergy':np.ones(14), 'Weight':np.arange(1,15,dtype=float),
        'PrePosition_X':np.arange(14,dtype=float)-7,'PrePosition_Y':np.zeros(14),'PrePosition_Z':np.zeros(14),
        'PreDirection_X':np.zeros(14),'PreDirection_Y':np.zeros(14),'PreDirection_Z':np.ones(14),
        'PDGCode':np.full(14,22,dtype=np.int32)}
    with uproot.recreate(source_file) as f:
        tree=f.mktree('particles',{k:v.dtype for k,v in columns.items()});tree.extend(columns)
    s=gate.Simulation();s.output_dir=root;s.number_of_threads=2;s.random_seed=12345
    s.world.size=[50,50,50];s.world.material='G4_Galactic'
    s.physics_manager.physics_list_name='G4EmStandardPhysics_option4'
    add_particle_source(s,source_file,14,2)
    plane=s.add_volume('Box','plane');plane.size=[40,40,.01];plane.translation=[0,0,1];plane.material='G4_Galactic'
    actor=s.add_actor('PhaseSpaceActor','crossings');actor.attached_to='plane';actor.output_filename='crossings.root'
    actor.attributes=['PrePosition','Weight','EventID'];actor.steps_to_store='entering'
    stats=s.add_actor('SimulationStatisticsActor','stats');stats.output_filename='stats.json'
    report={'run':{'events':14,'threads':2,'event_units':'replayed particle records'}}
    run_simulation(s,report,root,transport=lambda:execute(s,report,root,3,1))
''')
            self.command(script,root)
            with (root/'crossings.root').open('rb') as stream, uproot.open(stream) as f:
                data=f['crossings'].arrays(library='np')
            self.assertEqual(len(data['Weight']),14)
            np.testing.assert_array_equal(np.sort(data['PrePosition_X']),np.arange(14)-7)
            np.testing.assert_array_equal(np.sort(data['Weight']),np.arange(1,15))

    def test_synthetic_ct_fields_resume_unfinished_native_jobs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'phase_space.root'
            columns={'KineticEnergy':np.full(32,9.),'Weight':np.ones(32),
                'PrePosition_X':np.linspace(-1,1,32),'PrePosition_Y':np.zeros(32),'PrePosition_Z':np.full(32,.002),
                'PreDirection_X':np.zeros(32),'PreDirection_Y':np.zeros(32),'PreDirection_Z':np.ones(32),
                'PDGCode':np.full(32,11,dtype=np.int32)}
            with uproot.recreate(source) as f:
                tree=f.mktree('particles',{k:v.dtype for k,v in columns.items()});tree.extend(columns)
            upstream=dict(status='complete',kind='beam_phase_space',actual_events=32,
                run=dict(events=32,event_units='source particle histories'),
                physics=dict(name='G4EmStandardPhysics_option4',world_cut_mm=.1,collimator_cut_mm=.01,phantom_cut_mm=.01),
                geometry=dict(target_present=False,phase_plane_z_mm=.002,final_collimator_exit_mm=[0,0,0]),
                source=dict(air_material='G4_AIR'),components=dict(applicator='disc10',pattern='open',collimator_present=False))
            (root/'run.json').write_text(json.dumps(upstream))
            image=sitk.GetImageFromArray(np.zeros((9,9,9),dtype=np.int16));image.SetOrigin([-4,-4,-4])
            body=sitk.GetImageFromArray(np.ones((9,9,9),dtype=np.uint8));body.CopyInformation(image)
            sitk.WriteImage(image,str(root/'ct.mha'));sitk.WriteImage(body,str(root/'body.mha'))
            fields=[dict(name=name,weight=weight,settings={'source-model':'phase-space','phase-space':str(source),
                'events':'32','replay-threads':'2','jobs':'3','job-workers':'1','beam-direction':direction})
                for name,weight,direction in [('A',1.,'+y'),('B',.5,'-y')]]
            plan=dict(schema_version=1,normalization='accumulated-dose',settings={'target':'ct',
                'ct':str(root/'ct.mha'),'body-mask':str(root/'body.mha'),'ct-voxel-mm':'2 2 2',
                'dose-spacing-mm':'2 2 2','ct-positioning':'mouse','ct-region':'full'},fields=fields)
            plan_path=root/'plan.json';plan_path.write_text(json.dumps(plan));output=root/'result'
            command=['simulations/multifield.py','--plan',plan_path,'--output',output]
            self.command(*command)
            self.assertEqual(json.loads((output/'run.json').read_text())['status'],'complete')

            first=output/'field-01/ct_dose.mhd';second=output/'field-02'
            child=second/'campaign/job0001/output/ct_dose.mhd'
            original_mtimes=(first.stat().st_mtime_ns,child.stat().st_mtime_ns)
            for path in [output/'run.json',second/'run.json']:
                report=json.loads(path.read_text());report['status']='failed';path.write_text(json.dumps(report))
            status_path=second/'campaign/job0003/job_execution_status.json'
            status=json.loads(status_path.read_text());status['status']='failed';status_path.write_text(json.dumps(status))
            for field in fields:
                field['settings']['job-workers'] = '2'
            plan_path.write_text(json.dumps(plan))
            self.command(*command,'--resume')
            self.assertEqual((first.stat().st_mtime_ns,child.stat().st_mtime_ns),original_mtimes)
            self.assertEqual(json.loads((output/'run.json').read_text())['status'],'complete')

    def test_direct_disc_ct_fields_use_source_histories_without_root(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            image=sitk.GetImageFromArray(np.zeros((9,9,9),dtype=np.int16));image.SetOrigin([-4,-4,-4])
            body=sitk.GetImageFromArray(np.ones((9,9,9),dtype=np.uint8));body.CopyInformation(image)
            sitk.WriteImage(image,str(root/'ct.mha'));sitk.WriteImage(body,str(root/'body.mha'))
            plan=dict(schema_version=1,normalization='per-original-primary',settings={'target':'ct',
                'ct':str(root/'ct.mha'),'body-mask':str(root/'body.mha'),'ct-voxel-mm':'2 2 2',
                'dose-spacing-mm':'2 2 2','ct-positioning':'mouse','ct-region':'full'},
                fields=[dict(name=f'Disc {i}',weight=weight,settings={'source-model':'exit-disc',
                    'applicator-mm':'10','events':'60','threads':'2','jobs':'2','beam-direction':direction,
                    'field-mode':mode,'pattern':'slits5' if mode=='template' else 'open',
                    'jaw-positions-mm':'-3 3 -2 2','collimator-gap-mm':'2','collimator-angle-deg':'15'})
                    for i,weight,direction,mode in [(1,1.,'+y','open'),(2,.5,'-y','jaws'),(3,.25,'+x','template')]])
            path=root/'plan.json';path.write_text(json.dumps(plan));output=root/'result'
            self.command('simulations/multifield.py','--plan',path,'--output',output)
            doses=[]
            for index in (1,2,3):
                folder=output/f'field-{index:02}'
                report=json.loads((folder/'run.json').read_text())
                self.assertEqual(report['kind'],'ct_direct')
                self.assertEqual(report['actual_events'],60)
                self.assertEqual(report['source']['radius_mm'],5.)
                self.assertEqual(report['run']['event_units'],'source particle histories')
                self.assertNotIn('phase_space',report)
                self.assertFalse(list(folder.rglob('*.root')))
                if index>1:
                    self.assertTrue(report['components']['collimator_present'])
                    self.assertGreater(report['beam_placement']['phase_z_mm'],0.)
                field_dose=sitk.GetArrayFromImage(sitk.ReadImage(str(folder/'ct_dose.mhd')))
                self.assertGreater(float(field_dose.max()),0.)
                doses.append(field_dose)
            combined=sitk.GetArrayFromImage(sitk.ReadImage(str(output/'combined_dose.mhd')))
            self.assertGreater(float(combined.max()),0.)
            np.testing.assert_allclose(combined,(doses[0]+.5*doses[1]+.25*doses[2])/60,rtol=1e-5,atol=1e-20)



if __name__ == '__main__': unittest.main()
