"""Native cancellation and merged-output repair without Geant4 transport."""
import json
import ast
import os
from pathlib import Path
import signal
import socket
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np
import SimpleITK as sitk
import uproot

from minibeam.platforms import linux
from minibeam.simulation import native_jobs


# These tests build a fake /proc, so they exercise the Linux module on every system.
@patch.object(native_jobs, 'platforms', linux)
class NativeRecoveryTests(unittest.TestCase):
    def campaign(self, root, status='submitted', pid=None):
        campaign=root/'campaign';job=campaign/'job0001';job.mkdir(parents=True)
        (campaign/'jobs_manifest.json').write_text(json.dumps({'jobs':[{'folder_name':'job0001','job_index':1}]}))
        data={'status':status,'hostname':socket.gethostname()}
        if pid is not None:data['pid']=pid
        (job/'job_execution_status.json').write_text(json.dumps(data))
        return campaign,job

    def dose(self, folder, count=10):
        folder.mkdir(parents=True,exist_ok=True)
        (folder/'stats.json').write_text(json.dumps({'events':{'value':count}}))
        for name in ('ct_dose','ct_edep_uncertainty'):
            sitk.WriteImage(sitk.GetImageFromArray(np.ones((2,2,2))),str(folder/f'{name}.mhd'))

    def process(self, proc, pid, ticks=100, state='S', log=None):
        folder=proc/str(pid);(folder/'fd').mkdir(parents=True,exist_ok=True)
        fields=[state]+['0']*18+[str(ticks)]
        (folder/'stat').write_text(f'{pid} (native worker) '+ ' '.join(fields))
        if log is not None:(folder/'fd/1').symlink_to(log)

    def test_stale_submitted_status_is_recoverable_with_native_cancel(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);campaign,job=self.campaign(root)
            proc=root/'proc';proc.mkdir()
            jobs=SimpleNamespace(jobs_cancel=Mock(return_value={'cancelled_jobs':['job0001']}))
            native_jobs.cancel_campaign(campaign,jobs,require_inactive=True,proc=proc)
            jobs.jobs_cancel.assert_called_once_with(campaign.resolve())

    def test_reused_pid_is_not_passed_to_native_cancel_and_original_status_is_preserved(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);campaign,job=self.campaign(root,'running',999)
            proc=root/'proc';fd=proc/'999/fd';fd.mkdir(parents=True)
            unrelated=root/'unrelated.log';unrelated.write_text('unrelated')
            (fd/'1').symlink_to(unrelated)
            jobs=SimpleNamespace(jobs_cancel=Mock())
            native_jobs.cancel_campaign(campaign,jobs,require_inactive=True,proc=proc)
            self.assertNotIn('pid',json.loads((job/'job_execution_status.json').read_text()))
            archive=list((campaign/'recovery-history').glob('*/job0001/job_execution_status.json'))
            self.assertEqual(len(archive),1)
            self.assertEqual(json.loads(archive[0].read_text())['pid'],999)
            jobs.jobs_cancel.assert_called_once()
            self.assertEqual(unrelated.read_text(),'unrelated')

    def test_recovery_refuses_live_campaign_worker(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);campaign,job=self.campaign(root,'running',999)
            proc=root/'proc';fd=proc/'999/fd';fd.mkdir(parents=True)
            (job/'job.log').write_text('native worker')
            (fd/'1').symlink_to(job/'job.log')
            jobs=SimpleNamespace(jobs_cancel=Mock())
            with self.assertRaisesRegex(RuntimeError,'active workers'):
                native_jobs.cancel_campaign(campaign,jobs,require_inactive=True,proc=proc)
            jobs.jobs_cancel.assert_not_called()
            self.assertEqual(json.loads((job/'job_execution_status.json').read_text())['pid'],999)

    def test_unknown_process_identity_never_cancels(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);campaign,_=self.campaign(root,'running',999)
            proc=root/'proc';proc.mkdir()
            jobs=SimpleNamespace(jobs_cancel=Mock())
            with patch.object(native_jobs,'_process_uses_campaign',return_value=None):
                with self.assertRaisesRegex(RuntimeError,'Cannot verify'):
                    native_jobs.cancel_campaign(campaign,jobs,require_inactive=True,proc=proc)
            jobs.jobs_cancel.assert_not_called()

    def test_sigterm_uses_native_cancellation_and_restores_handler(self):
        before=signal.getsignal(signal.SIGTERM)
        jobs=SimpleNamespace(jobs_cancel=Mock())
        with patch.object(native_jobs,'cancel_campaign') as cancel:
            with self.assertRaisesRegex(RuntimeError,'completed jobs were preserved'):
                with native_jobs.interruptible_campaign(Path('/tmp/campaign'),jobs):
                    signal.getsignal(signal.SIGTERM)(signal.SIGTERM,None)
        cancel.assert_called_once_with(Path('/tmp/campaign'),jobs)
        self.assertIs(signal.getsignal(signal.SIGTERM),before)

    def test_hard_dead_worker_is_detected_but_normal_completion_race_is_ignored(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);campaign,job=self.campaign(root,'running',999)
            proc=root/'proc';proc.mkdir()
            self.assertEqual(native_jobs.dead_worker(campaign,proc=proc),'job0001')
            def completed(*args):
                (job/'job_execution_status.json').write_text(json.dumps({'status':'completed','pid':999}))
                return {'dead':True}
            with patch.object(native_jobs,'_process_info',side_effect=completed):
                self.assertIsNone(native_jobs.dead_worker(campaign,proc=proc))

    def test_zombie_worker_is_dead_without_waiting_for_a_progress_timeout(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);campaign,_=self.campaign(root,'running',999)
            proc=root/'proc';self.process(proc,999,state='Z')
            self.assertEqual(native_jobs.dead_worker(campaign,proc=proc),'job0001')

    def test_slow_live_worker_and_stopped_worker_are_not_declared_dead(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);campaign,job=self.campaign(root,'running',999)
            proc=root/'proc';log=job/'job.log';log.write_text('live')
            self.process(proc,999,log=log)
            path=job/'job_execution_status.json';data=json.loads(path.read_text())
            data.update(started_at='2000-01-01T00:00:00',updated_at='2000-01-01T00:00:00')
            path.write_text(json.dumps(data));known={}
            self.assertIsNone(native_jobs.dead_worker(campaign,known,proc))
            self.process(proc,999,state='T')
            self.assertIsNone(native_jobs.dead_worker(campaign,known,proc))

    def test_observed_process_birth_identity_detects_pid_reuse(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);campaign,job=self.campaign(root,'running',999)
            proc=root/'proc';log=job/'job.log';log.write_text('live')
            self.process(proc,999,log=log)
            known={};self.assertIsNone(native_jobs.dead_worker(campaign,known,proc))
            (proc/'999/fd/1').unlink();self.process(proc,999,ticks=200)
            self.assertEqual(native_jobs.dead_worker(campaign,known,proc),'job0001')

    def test_deleted_worker_log_still_identifies_an_active_campaign(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);campaign,job=self.campaign(root,'running',999)
            proc=root/'proc';self.process(proc,999,log=str(job/'job.log')+' (deleted)')
            self.assertTrue(native_jobs._process_uses_campaign(999,campaign,proc))
            self.assertIsNone(native_jobs.dead_worker(campaign,proc=proc))

    def test_hard_death_callback_signals_only_its_own_attached_launcher_once(self):
        with patch('os.kill') as kill, patch.object(native_jobs,'cancel_campaign'):
            with native_jobs.interruptible_campaign(Path('/tmp/campaign'),SimpleNamespace()) as on_dead:
                on_dead('job0001');on_dead('job0001')
            kill.assert_called_once_with(os.getpid(),signal.SIGUSR1)

    def test_watchdog_retries_two_worker_exits_and_stops_after_the_third(self):
        for exits in (2, 3):
            with self.subTest(exits=exits), tempfile.TemporaryDirectory() as tmp:
                campaign, job = self.campaign(Path(tmp))
                jobs = SimpleNamespace()
                merge = Mock()
                attempts = []

                def run(_campaign, workers, _jobs, metadata, on_dead):
                    attempts.append(workers)
                    output = job/'output'
                    self.assertFalse(output.exists())
                    (job/'job.log').write_text(f'attempt {len(attempts)}')
                    if len(attempts) <= exits:
                        output.mkdir()
                        (output/'partial').write_text(str(len(attempts)))
                        on_dead(job.name)

                previous = signal.getsignal(signal.SIGUSR1)
                with patch.object(native_jobs, 'run_campaign', side_effect=run), \
                     patch.object(native_jobs, 'cancel_campaign') as cancel:
                    if exits == 3:
                        with self.assertRaisesRegex(RuntimeError, 'after 2 automatic retries'):
                            native_jobs.run_recoverable_campaign(campaign, 2, jobs, {}, merge)
                        merge.assert_not_called()
                    else:
                        native_jobs.run_recoverable_campaign(campaign, 2, jobs, {}, merge)
                        merge.assert_called_once_with()
                    cancel.assert_called_with(campaign, jobs, require_inactive=True)

                self.assertEqual(attempts, [2, 2, 2])
                self.assertIs(signal.getsignal(signal.SIGUSR1), previous)
                logs = sorted(campaign.glob('recovery-history/*/job0001/job.log'))
                self.assertEqual([p.read_text() for p in logs],
                                 [f'attempt {i}' for i in range(1, exits+1)])
                self.assertEqual([(p.parent/'output/partial').read_text() for p in logs],
                                 [str(i) for i in range(1, exits+1)])

    def test_user_stop_does_not_retry_even_if_watchdog_signal_is_pending(self):
        jobs = SimpleNamespace()
        merge = Mock()

        def stop(_campaign, _workers, _jobs, _metadata, on_dead):
            on_dead('job0001')
            signal.getsignal(signal.SIGTERM)(signal.SIGTERM, None)

        with patch('os.kill'), patch.object(native_jobs, 'cancel_campaign') as cancel, \
             patch.object(native_jobs, 'run_campaign', side_effect=stop) as run:
            campaign = Path('/tmp/campaign')
            with self.assertRaisesRegex(RuntimeError, 'Native campaign stopped'):
                native_jobs.run_recoverable_campaign(campaign, 1, jobs, {}, merge)
            cancel.assert_called_once_with(campaign, jobs)
        run.assert_called_once()
        merge.assert_not_called()

    def test_complete_root_missing_dose_is_remerged_without_changing_children(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);campaign,job=self.campaign(root,'completed')
            self.dose(job/'output')
            snapshots={p.name:p.read_bytes() for p in (job/'output').iterdir()}
            environment={'opengate':'test','core':'test','jobs_sha256':'abc'}
            metadata={'kind':'ct_direct','status':'complete','actual_events':10,'run':{'events':10},
                'execution':{'native_jobs':{'configuration_sha256':{'x':'a'},'input_identities':{},
                    'environment':environment,'number_of_jobs':1,'workers':1,'campaign':'campaign'}}}
            (root/'run.json').write_text(json.dumps(metadata))
            jobs=SimpleNamespace(jobs_run=Mock(),jobs_status=Mock(return_value={
                'number_of_jobs':1,'execution_counts':{'completed':1}}),
                jobs_merge=Mock(side_effect=lambda *a,**kw:self.dose(root)))
            with patch.object(native_jobs,'api',return_value=(jobs,None,None,None)), \
                 patch.object(native_jobs,'environment',return_value={**environment,'implementation_sha256':{}}), \
                 patch.object(native_jobs,'campaign_files',return_value={'x':'a'}), \
                 patch.object(native_jobs,'campaign_inputs',return_value={}):
                native_jobs.resume(root)
            jobs.jobs_merge.assert_called_once()
            self.assertEqual(json.loads((root/'run.json').read_text())['status'],'complete')
            self.assertEqual(snapshots,{p.name:p.read_bytes() for p in (job/'output').iterdir()})

    def test_damaged_completed_child_is_rejected_without_deleting_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);campaign,job=self.campaign(root,'completed')
            self.dose(job/'output')
            raw=job/'output/ct_dose.raw';raw.write_bytes(b'truncated')
            with self.assertRaisesRegex(RuntimeError,'job0001.*damaged outputs'):
                native_jobs.check_completed_jobs(campaign,{'kind':'ct_direct'})
            self.assertEqual(raw.read_bytes(),b'truncated')

    def test_root_header_validation_accepts_empty_tree_and_rejects_missing_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);(root/'stats.json').write_text(json.dumps({'events':{'value':1}}))
            with uproot.recreate(root/'phase_space.root') as f:f.mktree('PhaseSpace',{'Weight':'float64'})
            self.assertEqual(native_jobs.check_outputs(root,{'kind':'beam_phase_space'}),1)
            (root/'phase_space.root').unlink()
            with self.assertRaises(OSError):native_jobs.check_outputs(root,{'kind':'beam_phase_space'})

    def test_explicit_native_empty_phase_output_needs_no_root_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);(root/'stats.json').write_text(json.dumps({'events':{'value':1}}))
            sidecar=root/'phase_space-PhaseSpace-metadata.json'
            empty=dict(metadata_version=1,actor_name='PhaseSpace',actor_type='PhaseSpaceActor',
                actor_output_name='root_output',expected_on_disk=True,root_file_written=False,
                number_of_entries=0,trees=[],merge_sources=[],root_output_path=str(root/'phase_space.root'))
            sidecar.write_text(json.dumps(empty))
            self.assertEqual(native_jobs.check_outputs(root,{'kind':'beam_phase_space'}),1)
            for key,value in [('root_file_written',True),('number_of_entries',1),
                              ('trees',[{'tree_name':'PhaseSpace'}]),('actor_name','Other'),
                              ('root_output_path',str(root/'other.root'))]:
                with self.subTest(key=key):
                    sidecar.write_text(json.dumps({**empty,key:value}))
                    with self.assertRaises(OSError):native_jobs.check_outputs(root,{'kind':'beam_phase_space'})

    def test_all_empty_native_campaign_is_valid_but_missing_nonempty_contribution_is_not(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);campaign,job=self.campaign(root,'completed')
            output=job/'output';output.mkdir()
            for folder in (root,output):
                (folder/'stats.json').write_text(json.dumps({'events':{'value':1}}))
            empty=dict(metadata_version=1,actor_name='PhaseSpace',actor_type='PhaseSpaceActor',actor_output_name='root_output',
                expected_on_disk=True,root_file_written=False,number_of_entries=0,trees=[],merge_sources=[],
                root_output_path=str(output/'phase_space.root'))
            sidecar=output/'phase_space-PhaseSpace-metadata.json';sidecar.write_text(json.dumps(empty))
            self.assertEqual(native_jobs.check_outputs(root,{'kind':'beam_phase_space'}),1)
            with uproot.recreate(root/'phase_space.root'):pass
            self.assertEqual(native_jobs.check_outputs(root,{'kind':'beam_phase_space'}),1)
            empty['root_file_written']=True;sidecar.write_text(json.dumps(empty))
            with self.assertRaisesRegex(ValueError,'no scored particle tree'):
                native_jobs.check_outputs(root,{'kind':'beam_phase_space'})

    def test_legacy_environment_contract_still_matches_but_new_implementation_hashes_are_enforced(self):
        legacy={'opengate':'test','core':'test','jobs_sha256':'x'}
        current={**legacy,'implementation_sha256':{'sources/base.py':'new'}}
        self.assertTrue(native_jobs.same_environment(current,legacy))
        self.assertFalse(native_jobs.same_environment(current,{**legacy,'implementation_sha256':{'sources/base.py':'old'}}))

    def test_verified_native_pool_keeps_gate_workers_but_sets_one_job_per_map_batch(self):
        # Compile only the upstream function with fake process primitives. No
        # Gate import or worker/native transport is needed to check the patch.
        paths=list((Path(__file__).parents[1]/'.venv/native-jobs/lib').glob('python*/site-packages/opengate/jobs.py'))
        if not paths:self.skipTest('Pinned native candidate source is not installed')
        path=paths[0];module=ast.parse(path.read_text())
        node=next(n for n in module.body if isinstance(n,ast.FunctionDef) and n.name=='_run_job_folders_in_local_pool')
        pool=SimpleNamespace(map=Mock(return_value=['native result']),close=Mock(),join=Mock(),terminate=Mock())
        context=SimpleNamespace(Pool=Mock(return_value=pool))
        get_context=Mock(return_value=context)
        namespace={'multiprocessing':SimpleNamespace(get_context=get_context),
            'GateJobsBackendError':RuntimeError,'_run_job_folder_local_pool':lambda job:job,
            '_ignore_sigint_in_pool_worker':lambda:None,'__name__':'native_pool_fixture'}
        exec(compile(ast.Module(body=[node],type_ignores=[]),str(path),'exec'),namespace)
        original=namespace[node.name]
        jobs=SimpleNamespace(__file__=str(path),_run_job_folders_in_local_pool=original)
        with native_jobs.native_pool_batches(jobs):
            self.assertEqual(jobs._run_job_folders_in_local_pool([f'job{i}' for i in range(9)],1),['native result'])
            self.assertIsNot(jobs._run_job_folders_in_local_pool,original)
        self.assertIs(jobs._run_job_folders_in_local_pool,original)
        self.assertEqual(pool.map.call_args.kwargs,{'chunksize':1})
        self.assertEqual(context.Pool.call_args.kwargs['maxtasksperchild'],1)
        get_context.assert_called_once_with('spawn')
        pool.close.assert_called_once();pool.join.assert_called_once()


if __name__=='__main__':unittest.main()
