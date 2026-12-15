"""Native orchestration contracts, without running Geant4 in the unit suite."""
import argparse
from contextlib import nullcontext
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

from minibeam.gui.commands import SIMULATIONS, build_command, defaults
from minibeam.io.runs import run_simulation
from minibeam.simulation import native_jobs
from minibeam.simulation.source_counts import set_source_counts
from minibeam.simulation.workflow import arguments, normalize, validate


class NativeJobsTests(unittest.TestCase):
    def test_auto_defaults_and_manual_overrides(self):
        parser = argparse.ArgumentParser()
        arguments(parser)
        for task, workflow in SIMULATIONS.items():
            self.assertEqual(defaults(workflow)['jobs'], 'auto', task)
        for target, events, jobs in [('beam', 10_000, 1), ('beam', 1_000_000_000, 100),
                                     ('water', 3_000_000, 3), ('ct', 1_000_000, 4),
                                     ('ct', 50, 1), ('ct', 1_000_000_000, 128)]:
            args = normalize(parser.parse_args(['--target', target, '--output', 'unused',
                                                '--events', str(events)]))
            self.assertEqual((args.jobs, args.events, args.job_workers), (jobs, events, 1))
        self.assertEqual(native_jobs.automatic_jobs('water', None, 4, 1), 'auto')
        for choice in ('1', '9', 'auto'):
            form = SIMULATIONS['beam']
            cmd = build_command(form, dict(defaults(form), jobs=choice), Path.cwd(), check_paths=False)
            self.assertEqual(normalize(parser.parse_args(cmd[2:])).jobs, 1 if choice == 'auto' else int(choice))

    def test_auto_splits_only_above_each_target_size(self):
        for target, size in [('beam', 10_000_000), ('water', 1_000_000), ('ct', 250_000)]:
            for events, count in [(10_000, 1), (size, 1), (size + 1, 2), (2 * size, 2), (2 * size + 1, 3)]:
                with self.subTest(target=target, events=events):
                    self.assertEqual(native_jobs.automatic_jobs(target, events, 2, 1), count)

    def test_auto_worker_limit_never_changes_the_partition(self):
        parser = argparse.ArgumentParser()
        arguments(parser)
        for target, events, jobs in [('water', 12, 1), ('water', 50_000, 1), ('water', 1_000_002, 2),
                                     ('ct', 1_000_000, 4), ('beam', 1_000_000_000, 100)]:
            for workers in (1, 2, 4, 8):
                with self.subTest(target=target, events=events, workers=workers):
                    self.assertEqual(native_jobs.automatic_jobs(target, events, 2, workers), jobs)
                    args = normalize(parser.parse_args(['--target', target, '--output', 'unused',
                        '--events', str(events), '--job-workers', str(workers)]))
                    self.assertEqual((args.jobs, args.job_workers), (jobs, min(workers, jobs)))
                    native_jobs.validate_options(args)
        with self.assertRaisesRegex(ValueError, 'positive'):
            normalize(parser.parse_args(['--output', 'unused', '--job-workers', '0']))

    def test_direct_reader_is_scoped_to_native_merge(self):
        import uproot
        previous = uproot.open.defaults['handler']
        with self.assertRaises(KeyboardInterrupt):
            with native_jobs.local_root_merge():
                self.assertIs(uproot.open.defaults['handler'], uproot.source.file.MultithreadedFileSource)
                raise KeyboardInterrupt
        self.assertIs(uproot.open.defaults['handler'], previous)

    def test_native_merge_rejects_mismatched_event_totals(self):
        jobs = SimpleNamespace(jobs_run=Mock(), jobs_status=Mock(return_value={
            'number_of_jobs': 2, 'execution_counts': {'completed': 2}}))
        metadata = {'run': {'events': 15}, 'execution': {'native_jobs': {'number_of_jobs': 2}}}
        with patch.object(native_jobs, 'progress', return_value=nullcontext()), \
                patch.object(native_jobs, 'check_completed_jobs', return_value=(2, 14)):
            with self.assertRaisesRegex(RuntimeError, '14/15'):
                native_jobs.run_campaign(Path('/tmp/campaign'), 1, jobs, metadata)

    def test_capacity_includes_retained_child_outputs(self):
        from minibeam.io.resources import check_capacity
        record = {'run': {'threads': 1}, 'dose_size_xyz': [100, 100, 100]}
        with patch('shutil.disk_usage', return_value=SimpleNamespace(free=12_000_000)):
            check_capacity(Path.cwd(), record, 1)
            with self.assertRaisesRegex(OSError, 'Insufficient output space'):
                check_capacity(Path.cwd(), record, 2)

    def test_old_and_new_source_counts_preserve_total(self):
        old = SimpleNamespace(user_info={'n': 0})
        new = SimpleNamespace(user_info={'number_of_primaries': 0})
        set_source_counts(old, 125, 8)
        set_source_counts(new, 125, 8)
        self.assertEqual(old.n, 125)
        self.assertEqual(new.number_of_primaries, 1000)
        self.assertFalse(hasattr(new, 'n'))

    def test_gui_and_validation_keep_events_as_total(self):
        workflow = SIMULATIONS['beam']
        values = {**defaults(workflow), 'events': '1000000000', 'jobs': '100',
                  'job-workers': '1', 'threads': '2'}
        command = build_command(workflow, values, Path.cwd(), python='/usr/bin/python3', check_paths=False)
        parser = argparse.ArgumentParser(); arguments(parser)
        args = normalize(parser.parse_args(command[2:]))
        self.assertEqual(args.events, 1_000_000_000)
        self.assertEqual((args.jobs, args.job_workers), (100, 1))
        for jobs, workers in ((0, 1), (2, 3), (2, 0), (1_000_000_001, 1)):
            args.jobs, args.job_workers = jobs, workers
            with self.assertRaises(ValueError): validate(args)

    def test_replay_uses_native_counts_with_no_padding_overlap_or_recycling(self):
        for threads in (1, 2, 3):
            with self.subTest(threads=threads), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                counts = [10, 9, 10]
                manifest = {'jobs': [{'job_index': i+1, 'folder_name': f'job{i+1:04}'} for i in range(3)]}
                (root/'jobs_manifest.json').write_text(json.dumps(manifest))
                children = {}
                for item, count in zip(manifest['jobs'], counts):
                    folder = root/item['folder_name']; folder.mkdir()
                    source = SimpleNamespace(number_of_primaries=[count], entry_start=0)
                    child = SimpleNamespace(number_of_threads=threads, multithreaded=threads>1,
                        source_manager=SimpleNamespace(sources={'beam': source}))
                    child.to_dictionary = lambda s=source: {'entry_start': s.entry_start}
                    children[folder.name] = child
                create = lambda path: children[path.parent.name]
                ranges = native_jobs.configure_replay(root, 29, (None, create, json.dump, json.load))
                covered = []
                for item, count in zip(ranges, counts):
                    quotient, remainder = divmod(count, threads)
                    for index, start in enumerate(item['thread_starts']):
                        covered.extend(range(start, start+quotient+(index<remainder)))
                self.assertEqual(covered, list(range(29)))

    def test_native_run_skips_completed_keeps_attached_and_never_merges_partial(self):
        jobs = SimpleNamespace(jobs_run=Mock(), jobs_status=Mock(return_value={
            'number_of_jobs': 3, 'execution_counts': {'completed': 2, 'failed': 1}}))
        with patch.object(native_jobs, 'progress', return_value=nullcontext()):
            with self.assertRaisesRegex(RuntimeError, 'incomplete'):
                native_jobs.run_campaign(Path('/tmp/campaign'), 1, jobs)
        jobs.jobs_run.assert_called_once_with(Path('/tmp/campaign'), backend='local_pool',
            number_of_workers=1, detach=False, force_rerun_completed=False)

    def test_native_merge_history_is_mutable_but_job_configuration_is_protected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);path=root/'jobs_manifest.json'
            manifest={'number_of_jobs':2,'jobs':[{'job_index':1},{'job_index':2}]}
            path.write_text(json.dumps(manifest));original=native_jobs.campaign_files(root)
            manifest['merges']=[{'output_dir':'result','generated_events':100}]
            path.write_text(json.dumps(manifest))
            self.assertEqual(native_jobs.campaign_files(root),original)
            manifest['jobs'][0]['job_index']=9;path.write_text(json.dumps(manifest))
            self.assertNotEqual(native_jobs.campaign_files(root),original)

    def test_transport_hook_validates_actual_merged_events(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            metadata = {'run': {'events': 100}}
            def transport(): (root/'stats.json').write_text(json.dumps({'events': {'value': 99}}))
            with self.assertRaisesRegex(RuntimeError, 'Expected 100 events, received 99'):
                run_simulation(None, metadata, root, transport=transport)
            self.assertEqual(json.loads((root/'run.json').read_text())['status'], 'failed')

    def test_field_retry_keeps_only_unchanged_native_campaigns(self):
        from minibeam.simulation.resume import normalized_command, archive_attempts
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); folder = root/'field-01'; folder.mkdir()
            field = dict(name='A',output=str(folder),command=['python','simulations/electronflash.py',
                '--output',str(folder),'--target','water','--events','100','--jobs','5','--threads','1'])
            settings = normalized_command(field)
            (folder/'settings.json').write_text(json.dumps(settings, default=str))
            (folder/'run.json').write_text(json.dumps({'execution': {'native_jobs': {'configuration_sha256': {'x':'abc'}}}}))
            (root/'run.json').write_text('{}'); (root/'plan.json').write_text('{}')
            keep = native_jobs.resumable_fields([field], set())
            self.assertEqual(keep, {'A'})
            archive_attempts(root,[field],set(),preserve=keep)
            self.assertTrue((folder/'run.json').is_file())
            field['command'] += ['--seed', '999']
            self.assertEqual(native_jobs.resumable_fields([field], set()), set())

    def test_auto_resume_keeps_existing_split_across_worker_and_sizing_changes(self):
        from minibeam.simulation.resume import normalized_command
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            field = dict(name='A', output=tmp, command=['python', 'simulations/electronflash.py',
                '--output', tmp, '--target', 'water', '--events', '10000', '--job-workers', '8'])
            settings = normalized_command(field)
            self.assertEqual(settings['jobs'], 1)
            settings.update(jobs=2, job_workers=1)
            (folder/'settings.json').write_text(json.dumps(settings, default=str))
            native = dict(number_of_jobs=2, configuration_sha256={'x':'abc'})
            (folder/'run.json').write_text(json.dumps({'execution': {'native_jobs': native}}))
            self.assertEqual(native_jobs.resumable_fields([field], set()), {'A'})
            field['command'] += ['--jobs', '4', '--job-workers', '1']
            self.assertEqual(native_jobs.resumable_fields([field], set()), set())


if __name__ == '__main__': unittest.main()
