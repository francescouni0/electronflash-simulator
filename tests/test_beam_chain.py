"""Runs that generate their beam and replay it, here or through a fake Slurm."""
import io
import json
import os
import re
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from unittest.mock import patch

from minibeam import cluster
from minibeam.simulation import beam_chain

ROOT = Path(__file__).resolve().parents[1]
NATIVE = os.environ.get('EFSIM_NATIVE_INTEGRATION') == '1'


def fake_beam(folder, content=b'particles', status='complete'):
    folder = Path(folder)
    folder.mkdir(parents=True)
    (folder/'phase_space.root').write_bytes(content)
    (folder/'stats.json').write_text('{}')
    (folder/'run.json').write_text(json.dumps(dict(
        status=status, actual_events=10,
        geometry=dict(phase_space_planes=[dict(filename='phase_space.root', stage='post-collimator')]))))
    return folder


class SplitTests(unittest.TestCase):
    VALUES = {'target': 'ct', 'beam-input': 'new-beam', 'beam-events': '5000', 'beam-jobs': '3',
              'replay-jobs': '4', 'energy-mev': '9', 'applicator-mm': '40', 'field-mode': 'template',
              'pattern': 'x', 'threads': '2', 'replay-threads': '1', 'seed': '7', 'job-workers': '2',
              'events': '', 'ct': '/data/ct', 'body-mask': '/data/body.mha', 'beam-direction': '+y'}

    def test_beam_and_replay_settings(self):
        beam, replay = beam_chain.split(self.VALUES)
        self.assertEqual(beam, {'energy-mev': '9', 'applicator-mm': '40', 'field-mode': 'template', 'pattern': 'x',
                                'threads': '2', 'seed': '7', 'target': 'beam', 'source-model': 'full-machine',
                                'events': '5000', 'jobs': '3'})
        self.assertEqual(replay['source-model'], 'phase-space')
        self.assertEqual(replay['phase-space-stage'], 'post-collimator')
        self.assertEqual((replay['applicator-mm'], replay['seed'], replay['ct']), ('40', '7', '/data/ct'))
        for key in ('field-mode', 'pattern', 'energy-mev', 'beam-events', 'replay-jobs', 'job-workers', 'events'):
            self.assertNotIn(key, replay)

    def test_beam_histories_are_required(self):
        with self.assertRaisesRegex(ValueError, 'beam histories'):
            beam_chain.split(dict(self.VALUES, **{'beam-events': ''}))

    def test_predicted_replay_jobs(self):
        single = dict(replay=dict(type='single'), fields=[dict(jobs=2)])
        self.assertEqual(beam_chain.predicted_jobs(single), ['campaign/job0001', 'campaign/job0002'])
        plan = dict(replay=dict(type='plan'), fields=[dict(jobs=1), dict(jobs=2)])
        self.assertEqual(beam_chain.predicted_jobs(plan), ['field-01/campaign/job0001', 'field-02/campaign/job0001',
                                                           'field-02/campaign/job0002'])

    def test_beam_key_ignores_job_ids_but_not_definitions(self):
        with tempfile.TemporaryDirectory() as tmp:
            def key(simulation, metadata):
                folder = Path(tmp)/simulation/metadata
                folder.mkdir(parents=True, exist_ok=True)
                native = dict(environment=dict(opengate='10.1.2'), portable_configuration={
                    'simulation.json': simulation, 'job0001/simulation.json': simulation,
                    'job0001/job_metadata.json': metadata, 'jobs_manifest.json': metadata})
                (folder/'run.json').write_text(json.dumps(dict(execution=dict(native_jobs=native))))
                return beam_chain.beam_key(folder)
            self.assertEqual(key('a', 'id1'), key('a', 'id2'))
            self.assertNotEqual(key('a', 'id1'), key('b', 'id1'))


def fake_campaign_beam(folder, seed=1, histories=100, jobs=2, threads=1, energy=9.0, opengate='10.1.2'):
    """A prepared beam: job definitions as Gate writes them, split over jobs."""
    folder = Path(folder)
    for index in range(1, jobs + 1):
        job = folder/'campaign'/f'job{index:04d}'
        job.mkdir(parents=True)
        definition = dict(
            user_info=dict(random_seed=seed + index - 1, number_of_threads=threads,
                           run_timing_intervals=[[index - 1, index]],
                           simulation_dir={'__pathlib_path__': [str(folder), f'job{index:04d}']},
                           output_dir={'__pathlib_path__': [str(folder), f'job{index:04d}', 'output']}),
            volume_manager=dict(applicator=dict(radius_mm=35)),
            source_manager=dict(sources=dict(electronflash_source=dict(user_info=dict(
                energy_MeV=energy, n=0, number_of_primaries=[histories // jobs])))))
        (job/'simulation.json').write_text(json.dumps(definition))
    native = dict(campaign='campaign', number_of_jobs=jobs, environment=dict(opengate=opengate),
                  portable_configuration={f'job{index:04d}/simulation.json': f'{seed}-{index}'
                                          for index in range(1, jobs + 1)})
    (folder/'run.json').write_text(json.dumps(dict(run=dict(events=histories), execution=dict(native_jobs=native))))
    return folder


class IdentityTests(unittest.TestCase):
    def identity(self, **options):
        with tempfile.TemporaryDirectory() as tmp:
            return beam_chain.beam_identity(fake_campaign_beam(Path(tmp)/'beam', **options))

    def test_identity_ignores_sampling_and_folder_but_not_physics_or_opengate(self):
        same = self.identity()
        self.assertEqual(self.identity(seed=99, histories=5000, jobs=5, threads=4), same)
        self.assertNotEqual(self.identity(energy=7.0), same)
        self.assertNotEqual(self.identity(opengate='10.1.3'), same)

    def test_find_prefers_the_identical_beam_then_the_smallest_with_enough_histories(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp, library = Path(tmp), Path(tmp)/'library'
            def add(key, histories, energy=9.0, seed=1):
                folder = fake_campaign_beam(tmp/key, seed=seed, histories=histories, energy=energy)
                report = json.loads((folder/'run.json').read_text())
                report.update(status='complete', actual_events=histories, geometry=dict(phase_space_planes=[
                    dict(filename='phase_space.root', stage='post-collimator')]))
                (folder/'run.json').write_text(json.dumps(report))
                (folder/'phase_space.root').write_bytes(key.encode())
                return beam_chain.register(folder, key, {'energy-mev': str(energy), 'seed': str(seed)}, library)
            small, large, huge = add('small', 1000), add('large', 5000, seed=7), add('huge', 50000, seed=3)
            add('other-energy', 100000, energy=7.0)
            request = dict(key='new', identity=beam_chain.beam_identity(tmp/'small'), histories=2000)
            self.assertEqual(beam_chain.find_beam(request, library), large)  # Not small: too few histories.
            self.assertEqual(beam_chain.find_beam(dict(request, histories=1000), library), small)
            self.assertEqual(beam_chain.find_beam(dict(request, histories=10 ** 6), library), None)
            self.assertEqual(beam_chain.find_beam(dict(request, key='huge', histories=10 ** 6), library), huge)
            # A request planned before identities existed reuses only the identical beam.
            self.assertIsNone(beam_chain.find_beam(dict(key='new'), library))
            shown = io.StringIO()
            with redirect_stdout(shown):
                cluster.library(library)
            text = shown.getvalue()
            self.assertEqual(len(re.findall(r'^Beam \d', text, re.M)), 2)  # 9 MeV (three samples) and 7 MeV.
            self.assertIn('5,000 histories  seed 7', text)


class LibraryTests(unittest.TestCase):
    def test_register_reuse_and_damage(self):
        with tempfile.TemporaryDirectory() as tmp:
            library = Path(tmp)/'library'
            beam = fake_beam(Path(tmp)/'run/beams/beam-01')
            self.assertIsNone(beam_chain.library_entry('k1', library))
            entry = beam_chain.register(beam, 'k1', {'events': '10'}, library)
            self.assertEqual(beam_chain.library_entry('k1', library), entry)
            index = beam_chain.check_entry(entry)
            self.assertEqual((index['phase_space'], index['settings']), ('phase_space.root', {'events': '10'}))
            self.assertEqual((entry/'phase_space.root').read_bytes(), b'particles')
            # A second run with the same beam keeps the first entry.
            other = fake_beam(Path(tmp)/'other/beams/beam-01', b'different')
            self.assertEqual(beam_chain.register(other, 'k1', {}, library), entry)
            self.assertEqual((entry/'phase_space.root').read_bytes(), b'particles')
            self.assertEqual([path.name for path in library.iterdir()], ['k1'])
            (entry/'phase_space.root').unlink()
            (entry/'phase_space.root').write_bytes(b'particlez')
            with self.assertRaisesRegex(RuntimeError, 'damaged'):
                beam_chain.check_entry(entry)

    def test_unfinished_beams_are_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            beam = fake_beam(Path(tmp)/'beam', status='prepared')
            with self.assertRaisesRegex(ValueError, 'not complete'):
                beam_chain.register(beam, 'k', {}, Path(tmp)/'library')


class StagingTests(unittest.TestCase):
    def test_ct_masks_and_structures_are_copied_without_dicom_headers(self):
        import numpy as np
        import SimpleITK as sitk
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            sources = tmp/'patient'
            (sources/'masks').mkdir(parents=True)
            image = sitk.GetImageFromArray(np.arange(27, dtype=np.int16).reshape(3, 3, 3))
            image.SetOrigin([1.5, -2, 3])
            sitk.WriteImage(image, str(sources/'ct.mha'))
            (sources/'patient.json').write_text(json.dumps(dict(ct='ct.mha', frame_of_reference_uid='1.2.3')))
            mask = sitk.GetImageFromArray(np.ones((3, 3, 3), dtype=np.uint8))
            mask.CopyInformation(image)
            sitk.WriteImage(mask, str(sources/'body.mhd'))
            sitk.WriteImage(mask, str(sources/'masks/Target.nii.gz'))
            run = tmp/'run'
            with patch.dict(os.environ, EFSIM_CT_CACHE=str(tmp/'cache')):
                staged = beam_chain.stage_inputs({'ct': str(sources/'ct.mha'), 'body-mask': str(sources/'body.mhd'),
                                                  'structures': str(sources/'masks'), 'seed': '3'}, run)
            self.assertEqual(staged['ct'], 'inputs/replay/ct/native.mhd')
            self.assertEqual(staged['body-mask'], 'inputs/replay/body-mask/body.mhd')
            self.assertEqual(staged['structures'], 'inputs/replay/structures/structures.json')
            self.assertEqual(staged['seed'], '3')
            shutil.rmtree(sources)  # The run must not depend on the originals.
            copied = sitk.ReadImage(str(run/staged['ct']))
            self.assertTrue(np.array_equal(sitk.GetArrayFromImage(copied), np.arange(27).reshape(3, 3, 3)))
            self.assertEqual(copied.GetOrigin(), (1.5, -2.0, 3.0))
            self.assertFalse([key for key in copied.GetMetaDataKeys() if key.startswith('00')])
            self.assertEqual(json.loads((run/'inputs/replay/ct/patient.json').read_text())['frame_of_reference_uid'],
                             '1.2.3')
            self.assertTrue((run/'inputs/replay/body-mask/body.raw').is_file())
            from minibeam.io.structures import structure_definitions
            self.assertEqual([item['name'] for item in structure_definitions(run/staged['structures'])], ['Target'])


class TransferTests(unittest.TestCase):
    def test_fetch_leaves_particle_files_and_inputs_behind(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)/'run'
            for name in ('run.json', 'ct_dose.mhd', 'ct_dose.raw', 'incident.root', 'beams/beam-01/run.json',
                         'inputs/replay/ct/native.raw', 'campaign/job0001/output/dose.mhd', 'cluster/logs/a.out'):
                (run/name).parent.mkdir(parents=True, exist_ok=True)
                (run/name).write_text('x')
            with patch('builtins.print'):
                cluster.fetch(run, Path(tmp)/'home/runs/back')  # Neither runs/ nor back/ exists yet.
            back = Path(tmp)/'home/runs/back'
            copied = sorted(str(path.relative_to(back)) for path in back.rglob('*')
                            if path.is_file())
            self.assertEqual(copied, ['cluster/logs/a.out', 'ct_dose.mhd', 'ct_dose.raw', 'run.json'])

    def test_send_submits_through_a_login_shell_on_the_host(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp).resolve()/'run'  # Resolved: on macOS /var links to /private/var.
            run.mkdir()
            (run/'run.json').write_text('{}')
            calls = []
            with patch.object(cluster, '_rsync', lambda *a: calls.append(('rsync',) + a)), \
                    patch.object(cluster.subprocess, 'run',
                                 lambda command: calls.append(tuple(command)) or subprocess.CompletedProcess(command, 0)):
                cluster.send(run, 'me@hpc:runs/my plan', ['--partition', 'short'])
            self.assertEqual(calls[0], ('rsync', run, 'me@hpc:runs/my plan'))
            self.assertEqual(calls[1], ('ssh', 'me@hpc',
                                        "bash -lc 'efsim-run submit '\"'\"'runs/my plan'\"'\"' --partition short'"))

    def test_a_library_folder_is_sent_once_and_each_run_submitted(self):
        with tempfile.TemporaryDirectory() as tmp:
            library = Path(tmp).resolve()/'library'
            for name in ('9mev-app70-open', '7mev-app10-open'):
                (library/name).mkdir(parents=True)
                (library/name/'chain.json').write_text('{}')
            (library/'notes').mkdir()  # Not a run: neither sent as one nor submitted.
            calls = []
            with patch.object(cluster, '_rsync', lambda *a: calls.append(('rsync',) + a)), \
                    patch.object(cluster.subprocess, 'run',
                                 lambda command: calls.append(tuple(command)) or subprocess.CompletedProcess(command, 0)), \
                    patch('builtins.print'):
                cluster.send(library, 'me@hpc:/scratch/me/library/', ['--mem', '8G'])
            self.assertEqual(calls[0], ('rsync', library, 'me@hpc:/scratch/me/library/'))
            self.assertEqual(calls[1][:2], ('ssh', 'me@hpc'))
            self.assertIn('set -e; efsim-run submit /scratch/me/library/7mev-app10-open --mem 8G; '
                          'efsim-run submit /scratch/me/library/9mev-app70-open --mem 8G', calls[1][2])
            with self.assertRaisesRegex(FileNotFoundError, 'neither a prepared run'):
                cluster.send(library/'notes', 'me@hpc:x')

    def test_fetching_a_library_folder_leaves_each_runs_particles_and_jobs(self):
        with tempfile.TemporaryDirectory() as tmp:
            library = Path(tmp)/'library'
            for name in ('a/run.json', 'a/phantom_dose.mhd', 'a/beams/beam-01/run.json', 'a/inputs/replay/x.mha',
                         'a/campaign/job0001/output/dose.mhd', 'a/cluster/cache/ct/x', 'a/cluster/logs/l.out',
                         'b/phantom_dose.mhd', 'b/campaign/job0002/simulation.json'):
                (library/name).parent.mkdir(parents=True, exist_ok=True)
                (library/name).write_text('x')
            with patch('builtins.print'):
                cluster.fetch(library, Path(tmp)/'back')
            back = Path(tmp)/'back'
            self.assertEqual(sorted(str(path.relative_to(back)) for path in back.rglob('*') if path.is_file()),
                             ['a/cluster/logs/l.out', 'a/phantom_dose.mhd', 'a/run.json', 'b/phantom_dose.mhd'])

    def test_remote_locations(self):
        self.assertEqual(cluster._remote('me@hpc:runs/a'), ('me@hpc', 'runs/a'))
        self.assertEqual(cluster._remote('/data/runs/a'), (None, '/data/runs/a'))


class DesktopTests(unittest.TestCase):
    def test_new_beam_is_offered_with_beam_and_replay_job_counts(self):
        from minibeam.gui.commands import workflow_for
        for task in ('water-box', 'ct', 'mouse', 'egg'):
            fields = {field.key: field for field in workflow_for(task, beam_input='new-beam').fields}
            self.assertIn('new-beam', fields['beam-input'].choices, task)
            for key in ('beam-events', 'beam-jobs', 'replay-jobs', 'energy-mev', 'field-mode', 'replay-threads'):
                self.assertIn(key, fields, (task, key))
            self.assertNotIn('jobs', fields)
            self.assertNotIn('phase-space', fields)

    def test_form_becomes_one_chain_command(self):
        from minibeam.gui.commands import build_command, defaults, workflow_for
        workflow = workflow_for('water-box', beam_input='new-beam')
        values = dict(defaults(workflow), **{'beam-input': 'new-beam', 'output': '/runs/new', 'beam-events': '5000',
                                             'job-workers': '2'})
        command = build_command(workflow, values, ROOT, sys.executable, check_paths=False)
        self.assertEqual(command[1], str(ROOT/'simulations/beam_chain.py'))
        self.assertEqual(command[-6:], ['--repo', str(ROOT), '--output', '/runs/new', '--job-workers', '2'])
        settings = json.loads(command[command.index('--settings-json') + 1])
        self.assertEqual((settings['beam-input'], settings['beam-events'], settings['target']), ('new-beam', '5000', 'water'))
        with self.assertRaises(ValueError):
            build_command(workflow, dict(values, **{'beam-events': ''}), ROOT, sys.executable, check_paths=False)

    def test_ct_preview_uses_the_planned_beam(self):
        from minibeam.gui.ct_viewer import preview_beam
        diameter, plane, known = preview_beam({'target': 'ct', 'beam-input': 'new-beam', 'source-model': 'full-machine',
                                               'applicator-mm': '40'}, ROOT)
        self.assertEqual((diameter, known), (40.0, True))

    def test_fields_editor_runs_a_plan_with_new_beams_through_the_chain(self):
        from types import SimpleNamespace
        from minibeam.gui.fields import FieldEditor
        from tkinter import Variable
        # A headless macOS runner aborts the whole process in Tk() (an uncatchable
        # NSException), so require a display as the other Tk tests do.
        if not os.environ.get('DISPLAY') and not os.environ.get('WAYLAND_DISPLAY'):
            self.skipTest('requires a display')
        try:
            import tkinter as tk
            root = tk.Tk()
            root.withdraw()
        except tk.TclError:
            self.skipTest('no display')
        self.addCleanup(root.destroy)
        plan = dict(schema_version=1, normalization='accumulated-dose', settings={'target': 'water'}, fields=[
            dict(name='A', weight=1, settings={'beam-input': 'new-beam', 'beam-events': '1000', 'applicator-mm': '40',
                                               'replay-jobs': '2'})])
        with tempfile.TemporaryDirectory() as tmp:
            for options, flag, task in (({}, None, 'multi-field'), (dict(for_cluster=True), '--prepare-only', 'cluster')):
                launched = []
                app = SimpleNamespace(runner=SimpleNamespace(busy=False), python=Variable(value=sys.executable),
                                      run=lambda *args: launched.append(args))
                output = Path(tmp)/task
                editor = SimpleNamespace(app=app, repo=ROOT, output=Variable(value=str(output)),
                                         document=lambda: json.loads(json.dumps(plan)), destroy=lambda: None)
                editor.run_new_beam = lambda *args: FieldEditor.run_new_beam(editor, *args)
                with patch('minibeam.gui.fields.messagebox.showerror') as error:
                    FieldEditor.run(editor, **options)
                error.assert_not_called()
                command = launched[0][0]
                self.assertEqual((command[1], launched[0][2]), (str(ROOT/'simulations/beam_chain.py'), task))
                self.assertEqual(json.loads(Path(command[command.index('--plan') + 1]).read_text())['fields'],
                                 plan['fields'])
                self.assertEqual('--prepare-only' in command, bool(flag))
            with patch('minibeam.gui.fields.messagebox.showerror') as error:
                FieldEditor.run(editor, resume=True)
            self.assertIn('efsim-run run', error.call_args[0][1])


def write_fake_sbatch(folder):
    from test_cluster_bundle import write_fake_sbatch as write
    return write(folder)


@unittest.skipUnless(NATIVE, 'set EFSIM_NATIVE_INTEGRATION=1 with the OpenGATE native-jobs environment')
class ChainIntegrationTests(unittest.TestCase):
    """The chain, moved and finished through a fake Slurm, equals the two steps run locally."""

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp)
        self.env = dict(EFSIM_BEAM_LIBRARY=str(self.tmp/'library'), EFSIM_PHASE_SPACE_CACHE=str(self.tmp/'cache'),
                        EFSIM_CT_CACHE=str(self.tmp/'ct-cache'))
        self.fake = write_fake_sbatch(self.tmp)

    def tool(self, *arguments, env=None, check=True):
        environment = dict(os.environ, PYTHONPATH=str(ROOT/'src'), MPLBACKEND='Agg',
                           PATH=f'{self.fake.parent}{os.pathsep}{os.environ["PATH"]}', **self.env, **(env or {}))
        result = subprocess.run([sys.executable, *map(str, arguments)], cwd=ROOT, capture_output=True, text=True,
                                env=environment, timeout=900)
        if check and result.returncode:
            self.fail(f'{arguments[:2]} failed:\n{result.stdout[-4000:]}\n{result.stderr[-3000:]}')
        return result

    def reference_beam(self, seed=4242):
        folder = self.tmp/'reference-beam'
        if not folder.exists():
            self.tool('simulations/electronflash.py', '--target', 'beam', '--source-model', 'full-machine',
                      '--applicator-mm', '40', '--events', '2000', '--threads', '1', '--jobs', '2',
                      '--seed', seed, '--output', folder)
        return folder/'phase_space.root'

    def move(self, planned, name):
        moved = self.tmp/'cluster'/name
        shutil.copytree(planned, moved, symlinks=True)
        shutil.rmtree(planned)
        return moved

    def assert_same(self, first, second, names):
        import numpy as np
        import SimpleITK as sitk
        for name in names:
            values = [sitk.GetArrayFromImage(sitk.ReadImage(str(Path(folder)/name))) for folder in (first, second)]
            self.assertTrue(np.array_equal(*values), name)

    BEAM = {'beam-input': 'new-beam', 'beam-events': '2000', 'beam-jobs': '2', 'applicator-mm': '40',
            'threads': '1', 'replay-threads': '1', 'seed': '4242'}

    def test_water_chain_with_a_lost_beam_task_then_a_library_hit(self):
        self.tool('simulations/electronflash.py', '--target', 'water', '--source-model', 'phase-space',
                  '--phase-space', self.reference_beam(), '--applicator-mm', '40', '--threads', '1',
                  '--replay-threads', '1', '--jobs', '2', '--seed', '4242', '--output', self.tmp/'reference')
        settings = self.tmp/'settings.json'
        settings.write_text(json.dumps(dict(self.BEAM, target='water', **{'replay-jobs': '2'})))
        self.tool('-m', 'minibeam.simulation.beam_chain', '--settings', settings, '--output', self.tmp/'planned',
                  '--prepare-only')
        run = self.move(self.tmp/'planned', 'water')
        # Beam task 2 is lost, so nothing after it runs; submitting again resends only that task.
        lost = self.tool('-m', 'minibeam.cluster', 'submit', run, env=dict(FAKE_LOSE_TASK='2'), check=False)
        self.assertNotEqual(lost.returncode, 0)
        self.assertIn('1 of 2 beam jobs complete', self.tool('-m', 'minibeam.cluster', 'status', run).stdout)
        self.tool('-m', 'minibeam.cluster', 'submit', run)
        self.assertEqual((run/'cluster/beam-jobs.txt').read_text().split(), ['beams/beam-01/campaign/job0002'])
        self.assertEqual((run/'cluster/submitted-jobs.txt').read_text().split(),
                         ['campaign/job0001', 'campaign/job0002'])
        self.assert_same(self.tmp/'reference', run, ('phantom_dose.mhd', 'phantom_edep.mhd',
                                                      'phantom_edep_uncertainty.mhd'))
        chain = json.loads((run/'chain.json').read_text())
        self.assertEqual(chain['status'], 'complete')
        self.assertFalse(list((run/'beams').rglob('*.root')))  # The library keeps the particles.
        # The same beam again: no beam jobs, only the replay.
        self.tool('-m', 'minibeam.simulation.beam_chain', '--settings', settings, '--output', self.tmp/'again',
                  '--prepare-only')
        again = self.move(self.tmp/'again', 'again')
        self.tool('-m', 'minibeam.cluster', 'submit', again)
        bundle = json.loads((again/'cluster/bundle.json').read_text())
        self.assertNotIn('beams', bundle['submissions'][-1]['stages'])
        shown = self.tool('-m', 'minibeam.cluster', 'status', again).stdout
        self.assertIn('in the beam library', shown)
        self.assertIn('Last Slurm submission: prepare replay', shown)
        self.assert_same(self.tmp/'reference', again, ('phantom_dose.mhd',))
        # The same physical beam with another seed, fewer histories and another split reuses it too,
        # and the replay is normalized by the histories of the beam it used.
        other = self.tmp/'other.json'
        other.write_text(json.dumps(dict(self.BEAM, target='water', seed='77', **{
            'beam-events': '1000', 'beam-jobs': '1', 'replay-jobs': '2'})))
        self.tool('-m', 'minibeam.simulation.beam_chain', '--settings', other, '--output', self.tmp/'other',
                  '--prepare-only')
        reused = self.move(self.tmp/'other', 'other')
        self.tool('-m', 'minibeam.cluster', 'submit', reused)
        self.assertNotIn('beams', json.loads((reused/'cluster/bundle.json').read_text())['submissions'][-1]['stages'])
        report = json.loads((reused/'run.json').read_text())
        self.assertEqual(report['status'], 'complete')
        self.assertEqual(report['source']['original_source_histories'], 2000)
        self.assertIn('2,000 histories', self.tool('-m', 'minibeam.cluster', 'library').stdout)

    def test_apptainer_helper_queues_the_whole_chain(self):
        import stat
        from test_cluster_bundle import FAKE_APPTAINER
        self.tool('simulations/electronflash.py', '--target', 'water', '--source-model', 'phase-space',
                  '--phase-space', self.reference_beam(), '--applicator-mm', '40', '--threads', '1',
                  '--replay-threads', '1', '--jobs', '2', '--seed', '4242', '--output', self.tmp/'reference')
        settings = self.tmp/'settings.json'
        settings.write_text(json.dumps(dict(self.BEAM, target='water', **{'replay-jobs': '2'})))
        self.tool('-m', 'minibeam.simulation.beam_chain', '--settings', settings, '--output', self.tmp/'planned',
                  '--prepare-only')
        run = self.move(self.tmp/'planned', 'image')
        for name, text in (('apptainer', FAKE_APPTAINER), ('python3', f'#!/bin/sh\nexec "{sys.executable}" "$@"\n')):
            (self.tmp/name).write_text(text)
            (self.tmp/name).chmod((self.tmp/name).stat().st_mode | stat.S_IEXEC)
        (self.tmp/'electronflash.sif').touch()
        environment = dict(os.environ, PYTHONPATH=str(ROOT/'src'), PATH=f'{self.tmp}{os.pathsep}{os.environ["PATH"]}',
                           EFSIM_BEAM_LIBRARY=self.env['EFSIM_BEAM_LIBRARY'])
        environment.pop('EFSIM_PHASE_SPACE_CACHE', None)  # The image is read-only: caches go in the run.
        result = subprocess.run(['bash', str(ROOT/'containers/efsim-run-apptainer.sh'), str(self.tmp/'electronflash.sif'),
                                 str(run), '--partition=short'], capture_output=True, text=True, env=environment,
                                timeout=900)
        self.assertEqual(result.returncode, 0, result.stdout[-3000:] + result.stderr[-3000:])
        self.assertEqual((run/'cluster/submit-order.txt').read_text().split(),
                         ['beams.slurm', 'prepare-replay.slurm', 'array.slurm', 'finalize.slurm'])
        self.assertIn(f"--bind {self.env['EFSIM_BEAM_LIBRARY']}", (run/'cluster/prepare-replay.slurm').read_text())
        self.assertTrue(list((run/'cluster/cache/phase-space').iterdir()))
        self.assert_same(self.tmp/'reference', run, ('phantom_dose.mhd',))

    def test_two_field_ct_plan_sharing_one_new_beam(self):
        import numpy as np
        import SimpleITK as sitk
        sources = self.tmp/'planning-inputs'
        sources.mkdir()
        image = sitk.GetImageFromArray(np.zeros((9, 9, 9), dtype=np.int16))
        image.SetOrigin([-4, -4, -4])
        body = sitk.GetImageFromArray(np.ones((9, 9, 9), dtype=np.uint8))
        body.CopyInformation(image)
        sitk.WriteImage(image, str(sources/'ct.mha'))
        sitk.WriteImage(body, str(sources/'body.mha'))
        shared = {'target': 'ct', 'ct': str(sources/'ct.mha'), 'body-mask': str(sources/'body.mha'),
                  'ct-voxel-mm': '2 2 2', 'dose-spacing-mm': '2 2 2', 'ct-positioning': 'mouse',
                  'ct-region': 'full', 'prescription-gy': '2',
                  'prescription-reference': 'dmax'}  # Body maximum: checks the staged Body mask.
        directions = [('Field 1', 1., '+y'), ('Field 2', .5, '-y')]
        reference = dict(schema_version=1, normalization='accumulated-dose', settings=shared, fields=[
            dict(name=name, weight=weight, settings={
                'source-model': 'phase-space', 'phase-space': str(self.reference_beam()), 'applicator-mm': '40',
                'threads': '1', 'replay-threads': '1', 'jobs': '2', 'seed': '4242', 'beam-direction': direction})
            for name, weight, direction in directions])
        chained = dict(reference, fields=[
            dict(name=name, weight=weight, settings=dict(self.BEAM, **{'replay-jobs': '2', 'beam-direction': direction}))
            for name, weight, direction in directions])
        for name, plan in (('reference.json', reference), ('chained.json', chained)):
            (self.tmp/name).write_text(json.dumps(plan))
        self.tool('simulations/multifield.py', '--plan', self.tmp/'reference.json', '--output', self.tmp/'reference')
        self.tool('-m', 'minibeam.simulation.beam_chain', '--plan', self.tmp/'chained.json',
                  '--output', self.tmp/'planned', '--prepare-only')
        chain = json.loads((self.tmp/'planned/chain.json').read_text())
        self.assertEqual(len(chain['beams']), 1)  # Both fields share the beam.
        self.assertTrue((self.tmp/'planned/inputs/replay/ct/native.mhd').is_file())  # Not the original file.
        run = self.move(self.tmp/'planned', 'ct')
        shutil.rmtree(sources)
        self.tool('-m', 'minibeam.cluster', 'submit', run)
        self.assertEqual(len((run/'cluster/submitted-jobs.txt').read_text().split()), 4)
        self.assert_same(self.tmp/'reference', run, ('combined_dose.mhd',))
        first, second = (json.loads((folder/'run.json').read_text()) for folder in (self.tmp/'reference', run))
        self.assertEqual(second['status'], 'complete')
        self.assertEqual(first['prescription']['dose_gy'], second['prescription']['dose_gy'])
        self.assertEqual(second['prescription']['normalization_region'], 'Body')


@unittest.skipUnless(NATIVE and os.environ.get('EFSIM_GUI_INTEGRATION') == '1',
                     'requires the native-jobs environment and a desktop display')
class NewBeamButtonTests(unittest.TestCase):
    def test_prepare_for_cluster_with_a_new_beam(self):
        import time
        import tkinter as tk
        from minibeam.gui.app import App
        root = tk.Tk()
        errors = []
        root.report_callback_exception = lambda kind, error, tb: errors.append(error)
        with tempfile.TemporaryDirectory() as tmp, \
                patch.dict(os.environ, EFSIM_BEAM_LIBRARY=str(Path(tmp)/'library')), \
                patch('tkinter.messagebox.showerror', side_effect=lambda *a, **k: errors.append(a)):
            app = App(root, ROOT, Path(sys.executable))
            try:
                app.simulation.select_task('water-box')
                form = app.current_form()
                form.select_choice('beam-input', 'new-beam')
                form = app.current_form()
                for key, value in (('beam-events', '2000'), ('threads', '1'), ('beam-jobs', '2'), ('replay-jobs', '2'),
                                   ('output', str(Path(tmp)/'planned'))):
                    form.variables[key].set(value)
                app.cluster_button.invoke()
                deadline = time.monotonic() + 300
                while app.runner.busy or app.status.get().startswith('Running'):
                    root.update()
                    self.assertLess(time.monotonic(), deadline)
                    time.sleep(.05)
                for _ in range(20):
                    root.update()
                self.assertFalse(errors)
                self.assertEqual(app.status.get(), 'Completed')
                chain = json.loads((Path(tmp)/'planned/chain.json').read_text())
                self.assertEqual((chain['status'], len(chain['beams'])), ('prepared', 1))
                windows = [w for w in root.winfo_children() if isinstance(w, tk.Toplevel)]
                self.assertIn('Run prepared for a cluster', [w.title() for w in windows])
            finally:
                app.close()


if __name__ == '__main__':
    unittest.main()
