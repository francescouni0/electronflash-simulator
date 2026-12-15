"""Prepared runs that are copied to a cluster or shared machine and finished there."""
import importlib.util
import json
import os
from pathlib import Path
import shutil
import stat
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from minibeam import cluster
from minibeam.simulation import native_jobs

ROOT = Path(__file__).resolve().parents[1]
NATIVE = os.environ.get('EFSIM_NATIVE_INTEGRATION') == '1'

FAKE_SBATCH = r'''#!/bin/bash
# Run an array script task by task, or a plain script once, synchronously, like Slurm would.
script="${@: -1}"; id=$(( 1000 + RANDOM % 9000 ))
echo "sbatch $*" >> "$(dirname "$script")/fake-sbatch.log"
array=$(sed -n 's/^#SBATCH --array=1-\([0-9]*\)$/\1/p' "$script")
if [ -n "$array" ]; then
  for i in $(seq 1 "$array"); do
    [ "$i" = "${FAKE_LOSE_TASK:-}" ] && { echo "task $i lost" >&2; exit 1; }
    log="$(dirname "$script")/logs/task-$id-$i.out"
    SLURM_ARRAY_TASK_ID=$i bash "$script" > "$log" 2>&1 || { tail -n 25 "$log" >&2; echo "task $i failed" >&2; exit 1; }
  done
else
  log="$(dirname "$script")/logs/finalize-$id.out"
  bash "$script" > "$log" 2>&1 || { tail -n 25 "$log" >&2; echo "finalize failed" >&2; exit 1; }
fi
echo "$id"
'''

FAKE_APPTAINER = r'''#!/bin/bash
# "exec --bind PATH IMAGE command..." runs the command directly, as the image would.
[ "$1" = exec ] || exit 2
shift; while [ "$1" = --bind ]; do shift 2; done
shift; exec "$@"
'''


def fake_campaign(root, jobs=2, input_files=()):
    """A minimal prepared campaign with jobs that link the given input files."""
    campaign = Path(root)/'campaign'
    names = [f'job{index:04d}' for index in range(1, jobs + 1)]
    for name in names:
        job = campaign/name
        job.mkdir(parents=True)
        (job/'job_metadata.json').write_text(json.dumps(dict(input_files=[Path(f).name for f in input_files])))
        (job/'simulation.json').write_text(json.dumps(dict(
            user_info=dict(output_dir={'__pathlib_path__': list((job/'output').parts)}),
            source=dict(phsp_file=str(job/'incident.root')))))
        for source in input_files:
            (job/Path(source).name).symlink_to(source)
    (campaign/'jobs_manifest.json').write_text(json.dumps(dict(jobs=[dict(folder_name=n) for n in names])))
    return campaign, names


class RelocationTests(unittest.TestCase):
    def test_paths_inside_the_run_move_and_others_stay(self):
        old, new = Path('/plan/runs/a'), Path('/cluster/runs/a')
        data = dict(path={'__pathlib_path__': ['/', 'plan', 'runs', 'a', 'campaign', 'x.root']},
                    text='/plan/runs/a/inputs/ct.mha', other='/opt/gate/materials.db', command='/vis/open',
                    items=['/plan/runs/a', 'relative.txt'])
        moved = native_jobs._relocated(data, old, new)
        self.assertEqual(moved['path'], {'__pathlib_path__': ['/', 'cluster', 'runs', 'a', 'campaign', 'x.root']})
        self.assertEqual(moved['text'], '/cluster/runs/a/inputs/ct.mha')
        self.assertEqual((moved['other'], moved['command']), ('/opt/gate/materials.db', '/vis/open'))
        self.assertEqual(moved['items'], ['/cluster/runs/a', 'relative.txt'])
        self.assertEqual(native_jobs._relocated(data, Path('/plan/runs/ab'), new)['text'], data['text'])

    def test_configuration_hash_ignores_location_but_not_content(self):
        with tempfile.TemporaryDirectory() as tmp:
            first, second = Path(tmp)/'a', Path(tmp)/'b'
            fake_campaign(first)
            fake_campaign(second)
            self.assertEqual(native_jobs.portable_configuration(first/'campaign', first),
                             native_jobs.portable_configuration(second/'campaign', second))
            job = second/'campaign/job0002/simulation.json'
            job.write_text(job.read_text().replace('incident', 'other'))
            self.assertNotEqual(native_jobs.portable_configuration(first/'campaign', first),
                                native_jobs.portable_configuration(second/'campaign', second))

    def test_relocate_rewrites_a_moved_run_and_refuses_an_edited_one(self):
        with tempfile.TemporaryDirectory() as tmp:
            planned = Path(tmp).resolve()/'planned'  # Resolved: on macOS /var links to /private/var.
            campaign, _ = fake_campaign(planned)
            native = dict(campaign='campaign', prepared_root=str(planned),
                          portable_configuration=native_jobs.portable_configuration(campaign, planned))
            (planned/'run.json').write_text(json.dumps(dict(execution=dict(native_jobs=native))))
            moved = Path(tmp).resolve()/'elsewhere/run'
            shutil.copytree(planned, moved, symlinks=True)
            self.assertTrue(native_jobs.relocate(moved))
            job = json.loads((moved/'campaign/job0001/simulation.json').read_text())
            self.assertEqual(job['source']['phsp_file'], str(moved/'campaign/job0001/incident.root'))
            self.assertFalse(native_jobs.relocate(moved))  # Already at home.
            edited = Path(tmp)/'edited'
            shutil.copytree(planned, edited, symlinks=True)
            path = edited/'campaign/job0001/simulation.json'
            path.write_text(path.read_text().replace('incident', 'tampered'))
            with self.assertRaisesRegex(ValueError, 'changed after preparation'):
                native_jobs.relocate(edited)


class StagingTests(unittest.TestCase):
    def test_outside_inputs_are_copied_once_and_linked_relatively(self):
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp)/'cache'
            source.mkdir()
            for name in ('ct.mhd', 'ct.raw'):
                (source/name).write_bytes(name.encode() * 100)
            run = Path(tmp)/'run'
            campaign, names = fake_campaign(run, input_files=[source/'ct.mhd', source/'ct.raw'])
            staged = native_jobs.stage_external_inputs(run, campaign)
            self.assertEqual(sorted(staged.values()), ['inputs/1/ct.mhd', 'inputs/1/ct.raw'])
            for name in names:
                link = campaign/name/'ct.mhd'
                self.assertFalse(Path(os.readlink(link)).is_absolute())
                self.assertEqual(link.resolve(), (run/'inputs/1/ct.mhd').resolve())
            identities = native_jobs.portable_inputs(run, campaign)
            self.assertEqual(sorted(identities), ['inputs/1/ct.mhd', 'inputs/1/ct.raw'])
            self.assertFalse(identities['inputs/1/ct.raw']['sampled'])
            shutil.rmtree(source)  # The copy must not depend on the original.
            moved = Path(tmp)/'moved'
            shutil.copytree(run, moved, symlinks=True)
            self.assertEqual(native_jobs.portable_inputs(moved, moved/'campaign'), identities)

    def test_large_inputs_use_a_sampled_hash(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'big.root'
            with path.open('wb') as stream:
                stream.truncate(17 * native_jobs.SAMPLED_BYTES)
            identity = native_jobs._content_identity(path)
            self.assertTrue(identity['sampled'])
            with path.open('r+b') as stream:
                stream.seek(path.stat().st_size - 1)
                stream.write(b'x')
            self.assertNotEqual(native_jobs._content_identity(path)['sha256'], identity['sha256'])


@unittest.skipUnless(importlib.util.find_spec('opengate'), 'needs an OpenGATE installation')
class LoginNodeTests(unittest.TestCase):
    def test_installation_check_does_not_import_opengate(self):
        # Login nodes may lack the processor features Geant4 and Qt need; submit checks there.
        # Each check runs from a script file: on macOS, importing OpenGATE restarts the process.
        def run(code):
            with tempfile.TemporaryDirectory() as tmp:
                script = Path(tmp)/'check.py'
                script.write_text('import json, sys\nfrom minibeam.simulation import native_jobs as n\n' + code)
                result = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, check=True,
                                        env=dict(os.environ, PYTHONPATH=str(Path(__file__).resolve().parents[1]/'src')))
            return json.loads(result.stdout.strip().splitlines()[-1])
        found, imported = run('print(json.dumps([n.installed_environment(), "opengate" in sys.modules]))')
        self.assertFalse(imported)
        self.assertEqual(found, run('print(json.dumps(n.environment(n.api()[0])))'))


class MissingRunTests(unittest.TestCase):
    def test_a_run_not_copied_here_is_named_as_missing(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaisesRegex(FileNotFoundError, 'does not exist on this machine'):
                cluster.submit(Path(tmp)/'never-sent')
            (Path(tmp)/'empty').mkdir()
            with self.assertRaisesRegex(FileNotFoundError, 'has no run.json'):
                cluster.submit(Path(tmp)/'empty')


class ScriptTests(unittest.TestCase):
    def test_array_and_finalize_scripts(self):
        run = Path('/cluster/runs/water test')
        array, finalize = cluster.render_scripts(run, ['field-01/campaign/job0001', 'field-02/campaign/job0001'], 4,
                                                 python='/env/bin/python', sbatch_lines=['--qos=short'])
        self.assertIn('#SBATCH --array=1-2\n', array)
        self.assertIn('#SBATCH --cpus-per-task=4\n', array)
        self.assertIn('#SBATCH --qos=short\n', array)
        self.assertIn("/env/bin/python -m opengate.bin.opengate_job_runner '/cluster/runs/water test'/\"$job\"",
                      array)
        self.assertIn('glibc.rtld.optional_static_tls=2000000', array)
        self.assertIn("/env/bin/python -m minibeam.cluster finalize '/cluster/runs/water test'", finalize)
        array, finalize = cluster.render_scripts(run, ['campaign/job0001'], 2, container='/images/efsim.sif')
        self.assertIn("apptainer exec --bind '/cluster/runs/water test' /images/efsim.sif python3 -m opengate", array)
        self.assertIn("EFSIM_CT_CACHE=\"${EFSIM_CT_CACHE:-'/cluster/runs/water test/cluster/cache'/ct}\"", array)

    def test_incomplete_jobs_and_merge_only_refusal(self):
        with tempfile.TemporaryDirectory() as tmp:
            campaign, names = fake_campaign(Path(tmp))
            (campaign/names[0]/'job_execution_status.json').write_text(json.dumps(dict(status='completed')))
            (campaign/names[1]/'job_execution_status.json').write_text(json.dumps(dict(status='failed')))
            self.assertEqual(native_jobs.incomplete_jobs(campaign), ['job0002'])


def write_fake_sbatch(folder):
    path = Path(folder)/'sbatch'
    path.write_text(FAKE_SBATCH)
    path.chmod(path.stat().st_mode | stat.S_IEXEC)
    return path


@unittest.skipUnless(NATIVE, 'set EFSIM_NATIVE_INTEGRATION=1 with the OpenGATE native-jobs environment')
class MovedRunIntegrationTests(unittest.TestCase):
    """Prepare here, copy elsewhere, finish through a fake Slurm: identical to a local run."""

    def run_tool(self, *arguments, env=None, check=True):
        environment = dict(os.environ, PYTHONPATH=str(ROOT/'src'), MPLBACKEND='Agg', **(env or {}))
        result = subprocess.run([sys.executable, *arguments], cwd=ROOT, capture_output=True, text=True,
                                env=environment, timeout=600)
        if check and result.returncode:
            self.fail(f'{arguments[0]} failed:\n{result.stdout[-3000:]}\n{result.stderr[-3000:]}')
        return result

    def simulate(self, output, *extra):
        return self.run_tool('simulations/electronflash.py', '--target', 'water', '--events', '3000',
                             '--threads', '1', '--jobs', '2', '--seed', '4242', '--output', str(output), *extra)

    def dose(self, folder):
        import SimpleITK as sitk
        return {name: sitk.GetArrayFromImage(sitk.ReadImage(str(Path(folder)/name)))
                for name in ('phantom_dose.mhd', 'phantom_edep.mhd', 'phantom_edep_uncertainty.mhd')}

    def assert_identical(self, first, second):
        import numpy as np
        for name, values in self.dose(first).items():
            self.assertTrue(np.array_equal(values, self.dose(second)[name]), name)
        self.assertEqual(json.loads((Path(second)/'run.json').read_text())['actual_events'], 3000)

    def test_slurm_path_with_a_lost_task_and_the_no_slurm_path(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            self.simulate(tmp/'reference')
            self.simulate(tmp/'planned', '--prepare-only')
            self.assertEqual(json.loads((tmp/'planned/run.json').read_text())['status'], 'prepared')
            for name in ('slurm', 'here'):
                shutil.copytree(tmp/'planned', tmp/'cluster'/name, symlinks=True)
            shutil.rmtree(tmp/'planned')
            fake = write_fake_sbatch(tmp)
            path = dict(PATH=f'{fake.parent}{os.pathsep}{os.environ["PATH"]}')
            lost = self.run_tool('-m', 'minibeam.cluster', 'submit', str(tmp/'cluster/slurm'),
                                 env=dict(path, FAKE_LOSE_TASK='2'), check=False)
            self.assertNotEqual(lost.returncode, 0)
            refused = self.run_tool('-m', 'minibeam.cluster', 'finalize', str(tmp/'cluster/slurm'), check=False)
            self.assertIn('job0002', refused.stderr)
            self.run_tool('-m', 'minibeam.cluster', 'submit', str(tmp/'cluster/slurm'), env=path)
            self.assertEqual((tmp/'cluster/slurm/cluster/submitted-jobs.txt').read_text().split(), ['campaign/job0002'])
            self.assert_identical(tmp/'reference', tmp/'cluster/slurm')
            self.run_tool('-m', 'minibeam.cluster', 'run', str(tmp/'cluster/here'))
            self.assert_identical(tmp/'reference', tmp/'cluster/here')

    def test_apptainer_helper_submits_with_host_sbatch(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            self.simulate(tmp/'reference')
            self.simulate(tmp/'planned', '--prepare-only')
            shutil.copytree(tmp/'planned', tmp/'cluster/run', symlinks=True)
            shutil.rmtree(tmp/'planned')
            write_fake_sbatch(tmp)
            apptainer = tmp/'apptainer'
            apptainer.write_text(FAKE_APPTAINER)
            apptainer.chmod(apptainer.stat().st_mode | stat.S_IEXEC)
            (tmp/'electronflash.sif').touch()
            # Inside the "image", python3 must be this environment's Python. A wrapper, not a
            # symlink: a symlinked venv interpreter elsewhere would not find its pyvenv.cfg.
            python3 = tmp/'python3'
            python3.write_text(f'#!/bin/sh\nexec "{sys.executable}" "$@"\n')
            python3.chmod(python3.stat().st_mode | stat.S_IEXEC)
            environment = dict(os.environ, PYTHONPATH=str(ROOT/'src'),
                               PATH=f'{tmp}{os.pathsep}{os.environ["PATH"]}')
            helper = ROOT/'containers/efsim-run-apptainer.sh'
            result = subprocess.run(['bash', str(helper), str(tmp/'electronflash.sif'), str(tmp/'cluster/run'),
                                     '--partition=short'], capture_output=True, text=True, env=environment, timeout=600)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertIn('nothing was submitted', result.stdout)
            self.assertIn('apptainer exec', (tmp/'cluster/run/cluster/array.slurm').read_text())
            self.assert_identical(tmp/'reference', tmp/'cluster/run')
            again = subprocess.run(['bash', str(helper), str(tmp/'electronflash.sif'), str(tmp/'cluster/run')],
                                   capture_output=True, text=True, env=environment, timeout=600)
            self.assertEqual(again.returncode, 0, again.stderr)
            self.assertIn('already complete', again.stdout)
            self.assertFalse((tmp/'cluster/run/cluster/array.slurm').exists())

    def test_multiple_field_ct_plan_with_prescription(self):
        import numpy as np
        import SimpleITK as sitk
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            sources = tmp/'planning-inputs'
            sources.mkdir()
            image = sitk.GetImageFromArray(np.zeros((9, 9, 9), dtype=np.int16))
            image.SetOrigin([-4, -4, -4])
            body = sitk.GetImageFromArray(np.ones((9, 9, 9), dtype=np.uint8))
            body.CopyInformation(image)
            sitk.WriteImage(image, str(sources/'ct.mha'))
            sitk.WriteImage(body, str(sources/'body.mha'))
            plan = dict(schema_version=1, normalization='accumulated-dose', settings={
                'target': 'ct', 'ct': str(sources/'ct.mha'), 'body-mask': str(sources/'body.mha'),
                'ct-voxel-mm': '2 2 2', 'dose-spacing-mm': '2 2 2', 'ct-positioning': 'mouse',
                'ct-region': 'full', 'prescription-gy': '2', 'prescription-reference': 'dmax'},
                fields=[dict(name=f'Field {i}', weight=weight, settings={
                    'source-model': 'exit-disc', 'applicator-mm': '10', 'events': '400', 'threads': '1',
                    'jobs': '2', 'seed': str(100 + i), 'beam-direction': direction, 'field-mode': 'open'})
                    for i, weight, direction in [(1, 1., '+y'), (2, .5, '-y')]])
            plan_path = tmp/'plan.json'
            plan_path.write_text(json.dumps(plan))
            cache = dict(EFSIM_CT_CACHE=str(tmp/'ct-cache'))
            self.run_tool('simulations/multifield.py', '--plan', str(plan_path), '--output', str(tmp/'reference'),
                          env=cache)
            self.run_tool('simulations/multifield.py', '--plan', str(plan_path), '--output', str(tmp/'planned'),
                          '--prepare-only', env=cache)
            self.assertEqual(json.loads((tmp/'planned/run.json').read_text())['status'], 'prepared')
            shutil.copytree(tmp/'planned', tmp/'cluster/plan', symlinks=True)
            for gone in ('planned', 'planning-inputs', 'ct-cache'):
                shutil.rmtree(tmp/gone)
            fake = write_fake_sbatch(tmp)
            self.run_tool('-m', 'minibeam.cluster', 'submit', str(tmp/'cluster/plan'),
                          env=dict(PATH=f'{fake.parent}{os.pathsep}{os.environ["PATH"]}'))
            self.assertEqual(len((tmp/'cluster/plan/cluster/submitted-jobs.txt').read_text().split()), 4)
            reference, moved = (json.loads((folder/'run.json').read_text())
                                for folder in (tmp/'reference', tmp/'cluster/plan'))
            self.assertEqual(moved['status'], 'complete')
            for name in ('combined_dose.mhd',):
                first, second = (sitk.GetArrayFromImage(sitk.ReadImage(str(folder/name)))
                                 for folder in (tmp/'reference', tmp/'cluster/plan'))
                self.assertTrue(np.array_equal(first, second), name)
            self.assertEqual(reference['prescription']['dose_gy'], moved['prescription']['dose_gy'])
            self.assertEqual(reference['prescription']['normalization_region'], 'Body')
            self.assertEqual(moved['prescription']['normalization_region'], 'Body')
            numbers = [{key: value for key, value in run['prescription'].items()
                        if isinstance(value, (int, float)) and not isinstance(value, bool)}
                       for run in (reference, moved)]
            self.assertTrue(numbers[0])
            self.assertEqual(numbers[0], numbers[1])


@unittest.skipUnless(NATIVE and os.environ.get('EFSIM_GUI_INTEGRATION') == '1',
                     'requires the native-jobs environment and a desktop display')
class PrepareButtonTests(unittest.TestCase):
    def test_button_prepares_a_bundle_and_shows_the_next_steps(self):
        import time
        import tkinter as tk
        from minibeam.gui.app import App
        root = tk.Tk()
        errors = []
        root.report_callback_exception = lambda kind, error, tb: errors.append(error)
        with tempfile.TemporaryDirectory() as tmp, \
                patch('tkinter.messagebox.showerror', side_effect=lambda *a, **k: errors.append(a)):
            app = App(root, ROOT, Path(sys.executable))
            try:
                app.simulation.select_task('water-box')
                form = app.current_form()
                for key, value in (('events', '2000'), ('threads', '1'), ('jobs', '2'),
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
                run = json.loads((Path(tmp)/'planned/run.json').read_text())
                self.assertEqual(run['status'], 'prepared')
                windows = [w for w in root.winfo_children() if isinstance(w, tk.Toplevel)]
                self.assertIn('Run prepared for a cluster', [w.title() for w in windows])
            finally:
                app.close()


if __name__ == '__main__':
    unittest.main()
