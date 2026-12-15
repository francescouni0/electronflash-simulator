"""Opt-in edge cases for the isolated native-job environment."""
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time
import unittest

import numpy as np
import SimpleITK as sitk
import uproot

REPO=Path(__file__).resolve().parents[1]


@unittest.skipUnless(os.environ.get('EFSIM_NATIVE_INTEGRATION')=='1','opt-in native transport')
class NativeMatrixTests(unittest.TestCase):
    def command(self,*args):
        result=subprocess.run([sys.executable,*map(str,args)],cwd=REPO,capture_output=True,text=True,timeout=180)
        details=result.stdout[-3500:]+result.stderr[-3500:]
        if result.returncode and '--output' in args:
            output=Path(args[args.index('--output')+1])
            details+='\n'.join(p.read_text()[-3500:] for p in output.glob('campaign/job*/job.log'))
        self.assertEqual(result.returncode,0,details)
        return result

    def test_patient_oblique_anisotropic_direct_disc_crop_and_spectrum(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            image=sitk.GetImageFromArray(np.zeros((13,11,9),dtype=np.int16))
            image.SetSpacing([.7,.9,1.1]);image.SetOrigin([-3.,2.,5.])
            angle=np.radians(30);rotation=[np.cos(angle),-np.sin(angle),0.,np.sin(angle),np.cos(angle),0.,0.,0.,1.]
            image.SetDirection(rotation)
            pixels=np.zeros((13,11,9),dtype=np.uint8);pixels[3:10,2:9,1:8]=1
            body=sitk.GetImageFromArray(pixels);body.CopyInformation(image)
            pixels=np.zeros_like(pixels);pixels[5:8,4:7,3:6]=1
            target=sitk.GetImageFromArray(pixels);target.CopyInformation(image)
            for name,volume in [('ct',image),('body',body),('target',target)]:sitk.WriteImage(volume,str(root/f'{name}.mha'))
            (root/'spectrum.csv').write_text('energy_MeV,weight\n8,1\n9,1\n')
            output=root/'result'
            self.command('simulations/electronflash.py','--source-model','exit-disc','--target','ct',
                '--ct',root/'ct.mha','--body-mask',root/'body.mha','--target-mask',root/'target.mha',
                '--ct-positioning','patient','--ct-region','body','--ct-region-margin-mm','0',
                '--ct-voxel-mm','1.4','1.8','2.2','--dose-spacing-mm','1','1','1',
                '--applicator-mm','10','--source-radius-mm','3','--spectrum',root/'spectrum.csv',
                '--beam-vector','1','-2','.5','--events','120','--threads','2','--jobs','3',
                '--prescription-gy','2','--prescription-isodose-percent','90','--output',output)
            report=json.loads((output/'run.json').read_text())
            self.assertEqual(report['actual_events'],120)
            self.assertTrue(report['ct_calculation_zone']['cropped'])
            self.assertEqual(report['source']['radius_mm'],3.)
            dose=sitk.ReadImage(str(output/'ct_dose.mhd'))
            np.testing.assert_allclose(dose.GetDirection(),image.GetDirection(),atol=1e-8)
            point=report['beam_placement']['beam_target_mm']
            index=np.asarray(dose.TransformPhysicalPointToContinuousIndex(point))
            self.assertTrue(np.all(index>=-.5) and np.all(index<=np.asarray(dose.GetSize())-.5))
            self.assertGreater(float(sitk.GetArrayViewFromImage(dose).max()),0.)
            self.assertEqual(report['prescription']['dose_filename'],'ct_dose.mhd')
            np.testing.assert_allclose(report['beam_native_physical_direction'],np.array([1,-2,.5])/np.linalg.norm([1,-2,.5]))

    def test_replay_all_prime_record_count(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'phase_space.root'
            columns={'KineticEnergy':np.full(37,9.),'Weight':np.ones(37),'PDGCode':np.full(37,11,dtype=np.int32)}
            for prefix in ('PrePosition','PreDirection'):
                for axis in 'XYZ':columns[f'{prefix}_{axis}']=np.full(37,1. if prefix=='PreDirection' and axis=='Z' else .002 if prefix=='PrePosition' and axis=='Z' else 0.)
            with uproot.recreate(source) as f:
                tree=f.mktree('particles',{k:v.dtype for k,v in columns.items()});tree.extend(columns)
            upstream=dict(kind='beam_phase_space',status='complete',actual_events=37,
                run=dict(events=37,event_units='source particle histories'),
                geometry=dict(target_present=False,phase_plane_z_mm=.002,final_collimator_exit_mm=[0,0,0]),
                source=dict(air_material='G4_AIR'),components=dict(applicator='disc10',pattern='open',collimator_present=False),
                physics=dict(name='G4EmStandardPhysics_option4',world_cut_mm=.1,collimator_cut_mm=.01,phantom_cut_mm=.01))
            (root/'run.json').write_text(json.dumps(upstream));output=root/'result'
            self.command('simulations/electronflash.py','--source-model','phase-space','--phase-space',source,
                '--target','water','--water-size-mm','10','10','10','--dose-spacing-mm','2','2','2',
                '--replay-threads','4','--jobs','3','--job-workers','2','--output',output)
            report=json.loads((output/'run.json').read_text())
            self.assertEqual(report['actual_events'],37)
            self.assertEqual(report['run']['threads'],1)
            ranges=report['execution']['native_jobs']['replay_ranges']
            self.assertEqual([i for item in ranges for i in range(item['start'],item['start']+item['records'])],list(range(37)))
            auto = root/'auto'
            self.command('simulations/electronflash.py', '--source-model', 'phase-space', '--phase-space', source,
                '--target', 'water', '--water-size-mm', '10', '10', '10', '--dose-spacing-mm', '2', '2', '2',
                '--replay-threads', '4', '--jobs', 'auto', '--job-workers', '8', '--output', auto)
            report = json.loads((auto/'run.json').read_text())
            self.assertEqual(report['actual_events'], 37)
            self.assertTrue(report['execution']['transport_in_workflow_process'])
            settings = json.loads((auto/'settings.json').read_text())
            self.assertEqual((settings['jobs'], settings['job_workers']), (1, 1))

    def test_gui_stop_with_queued_jobs_can_resume(self):
        from minibeam.gui.jobs import JobRunner
        with tempfile.TemporaryDirectory() as tmp:
            output=Path(tmp)/'result'
            command=[sys.executable,str(REPO/'simulations/electronflash.py'),'--source-model','full-machine',
                '--target','beam','--applicator-mm','10','--events','200000','--threads','1',
                '--jobs','4','--job-workers','1','--output',str(output)]
            runner=JobRunner();runner.start(command,REPO)
            completed=None
            try:
                deadline=time.monotonic()+90
                while time.monotonic()<deadline and runner.busy:
                    for path in sorted((output/'campaign').glob('job*/job_execution_status.json')):
                        try:state=json.loads(path.read_text())
                        except (OSError,ValueError):continue
                        if state.get('status')=='completed':completed=path.parent/'output/phase_space.root';break
                    if completed is not None:break
                    time.sleep(.1)
                self.assertIsNotNone(completed,'No job completed before cancellation deadline')
                before=completed.stat().st_mtime_ns
                runner.cancel();runner._thread.join(timeout=15)
                self.assertFalse(runner.busy,'Owned native launcher failed to stop')
                states=[json.loads(p.read_text())['status'] for p in (output/'campaign').glob('job*/job_execution_status.json')]
                self.assertNotIn('submitted',states)
                self.assertNotIn('running',states)
                self.command('-m','minibeam.simulation.native_jobs','resume','--output',output)
                self.assertEqual(completed.stat().st_mtime_ns,before)
                self.assertEqual(json.loads((output/'run.json').read_text())['actual_events'],200000)
                # A missing merged output is repaired from the completed jobs.
                (output/'phase_space.root').unlink()
                self.command('-m','minibeam.simulation.native_jobs','resume','--output',output)
                self.assertEqual(completed.stat().st_mtime_ns,before)
                with uproot.open(output/'phase_space.root') as f:self.assertGreater(f['PhaseSpace'].num_entries,0)
            finally:
                if runner.busy:
                    runner.cancel();runner._thread.join(timeout=15)

    def test_more_jobs_than_pool_batch_threshold_use_fresh_processes(self):
        # Pool.map's default batching must not reuse a Geant4 process across
        # jobs: 9 jobs exceeds 4*workers and exposed the upstream batching bug.
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);output=root/'result';seen={}
            command=[sys.executable,str(REPO/'simulations/electronflash.py'),'--source-model','exit-disc',
                '--target','beam','--applicator-mm','10','--events','180','--threads','1',
                '--jobs','9','--job-workers','1','--output',str(output)]
            with (root/'workflow.log').open('w') as log:
                process=subprocess.Popen(command,cwd=REPO,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
                try:
                    deadline=time.monotonic()+90
                    while process.poll() is None and time.monotonic()<deadline:
                        for path in (output/'campaign').glob('job*/job_execution_status.json'):
                            try:state=json.loads(path.read_text())
                            except (OSError,ValueError):continue
                            if state.get('status')=='running' and state.get('pid'):seen[path.parent.name]=state['pid']
                        time.sleep(.02)
                    self.assertEqual(process.wait(timeout=5),0,(root/'workflow.log').read_text()[-4000:])
                finally:
                    if process.poll() is None:
                        os.killpg(process.pid,signal.SIGTERM);process.wait(timeout=10)
            self.assertEqual(len(seen),9,'Did not observe each running child')
            self.assertEqual(len(set(seen.values())),9,'A native worker was reused for multiple Gate jobs')
            self.assertEqual(json.loads((output/'run.json').read_text())['actual_events'],180)

    @unittest.skipUnless(sys.platform.startswith('linux'), 'uses the Linux native worker watchdog')
    def test_two_worker_exits_recover_and_merge_in_the_same_launch(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            output = root / 'result'
            campaign = output / 'campaign'
            cmd = [sys.executable, str(REPO/'simulations/electronflash.py'),
                   '--source-model', 'full-machine', '--target', 'water',
                   '--applicator-mm', '70', '--events', '12000', '--threads', '1',
                   '--jobs', '2', '--job-workers', '1', '--output', str(output)]
            workflow_log = root / 'workflow.log'
            first_stats = campaign / 'job0001/output/stats.json'
            victim = campaign / 'job0002/job_execution_status.json'
            with workflow_log.open('w') as log:
                process = subprocess.Popen(cmd, cwd=REPO, stdout=log, stderr=subprocess.STDOUT,
                                           start_new_session=True)
                try:
                    deadline = time.monotonic() + 60
                    killed_pids = set()
                    first_mtime = None
                    while len(killed_pids) < 2 and process.poll() is None and time.monotonic() < deadline:
                        if victim.is_file():
                            state = json.loads(victim.read_text())
                            if state['status'] == 'running' and state['pid'] not in killed_pids:
                                pid = state['pid']
                                self.assertNotEqual(pid, process.pid)
                                self.assertEqual(os.getpgid(pid), process.pid)
                                if first_mtime is None:
                                    first_mtime = first_stats.stat().st_mtime_ns
                                os.kill(pid, signal.SIGKILL)
                                killed_pids.add(pid)
                        time.sleep(.02)
                    self.assertEqual(len(killed_pids), 2, workflow_log.read_text())
                    self.assertEqual(process.wait(timeout=60), 0, workflow_log.read_text())
                finally:
                    if process.poll() is None:
                        os.killpg(process.pid, signal.SIGTERM)
                        process.wait(timeout=10)

            self.assertEqual(first_stats.stat().st_mtime_ns, first_mtime)
            self.assertEqual(json.loads(victim.read_text())['status'], 'completed')
            self.assertEqual(len(list(campaign.glob('recovery-history/*/job0002/job.log'))), 2)
            report = json.loads((output/'run.json').read_text())
            self.assertEqual((report['status'], report['actual_events']), ('complete', 12000))


if __name__=='__main__':unittest.main()
