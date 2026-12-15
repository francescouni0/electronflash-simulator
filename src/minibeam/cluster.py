"""Finish prepared electronFLASH runs from a terminal: Slurm cluster or shared machine.

Plan in the GUI (Prepare for cluster…) or with --prepare-only, copy the run
folder to the other machine, then:

  efsim-run submit RUN [--partition P --time T ...]   Slurm: one array task per job, then finalize
  efsim-run status RUN                                  progress of each job
  efsim-run finalize RUN                                merge and validate once every job is complete
  efsim-run run RUN [--job-workers N]                   no Slurm: run the jobs here, then merge

From the planning computer, with your own ssh setup:

  efsim-run send RUN user@cluster:runs/NAME [--submit -- --partition P ...]
  efsim-run fetch user@cluster:runs/NAME RUN            dose and reports only, no particle files

RUN is a single simulation, a multiple-field plan, or a run that generates its
beam first (New beam): then submit queues the beam jobs, a step that adds the
beam to the library and prepares the replay, the replay jobs and the final
merge, each starting when the previous one succeeds. Copy the finished folder
back and open it in the GUI Results panel.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform
import shlex
import shutil
import subprocess
import sys

README = """electronFLASH run prepared for a cluster or shared machine
==========================================================

{description}
{jobs} native jobs, {threads} thread(s) per job. Prepared on {system}, {created}.

1. Copy this whole folder to the other machine, for example:
     rsync -a "{run}/" user@cluster:runs/{name}/

2. Install electronFLASH there with the same pinned versions:
     bash scripts/install.sh --headless
   (On Linux older than glibc 2.34, use the Apptainer image; see docs/cluster.md.)

3a. Slurm cluster:
     efsim-run submit runs/{name} --partition <name> --time 02:00:00
   Each job becomes one array task with --cpus-per-task={threads}. A dependent
   finalize task merges the jobs{summation} when all of them succeed.
     efsim-run status runs/{name}
   If tasks fail, run `efsim-run submit runs/{name}` again: it submits only the
   unfinished jobs.

3b. Shared machine without Slurm:
     efsim-run run runs/{name} --job-workers 1

4. Copy the folder back and open it in the GUI Results panel:
     rsync -a user@cluster:runs/{name}/ "{run}/"
"""


CHAIN_README = """electronFLASH run that generates its beam, prepared for a cluster or shared machine
==================================================================================

{description}
Beam: {beams} ({beam_jobs} native jobs). Replay: {replay_jobs} native jobs.
Prepared on {system}, {created}.

1. Copy this whole folder to the other machine, for example:
     efsim-run send "{run}" user@cluster:runs/{name}
   (or rsync -a "{run}/" user@cluster:runs/{name}/)

2. Install electronFLASH there with the same pinned versions:
     bash scripts/install.sh --headless
   Set "beam_library" in ~/.config/efsim/config.json to a group folder, for
   example /project/<group>/efsim-beams, so generated beams are shared.

3a. Slurm cluster:
     efsim-run submit runs/{name} --partition <name> --time 02:00:00
   This queues, each step starting when the previous one succeeds: the beam
   jobs (skipped when the beam library already has this beam), one step that
   adds the beam to the library and prepares the replay, the replay jobs, and
   the final merge{summation}.
     efsim-run status runs/{name}
   If tasks fail, run `efsim-run submit runs/{name}` again: it resubmits only
   what is unfinished.

3b. Shared machine without Slurm:
     efsim-run run runs/{name} --job-workers 1

4. Bring back the dose and reports (not the particle files) and open the
   folder in the GUI Results panel:
     efsim-run fetch user@cluster:runs/{name} "{run}"
"""


def _write_json(path, data):
    from minibeam.io.phase_space_cache import write_json
    write_json(path, data)


def lock_sha256():
    """Hash of the pinned environment this checkout installs (None outside a checkout)."""
    lock = Path(__file__).resolve().parents[2]/'requirements'/'lock-py312.txt'
    return hashlib.sha256(lock.read_bytes()).hexdigest() if lock.is_file() else None


def _read(path):
    return json.loads(Path(path).read_text())


def _load(run):
    """The run folder, its report, and its native-jobs units: one folder, or one per field."""
    run = Path(run).expanduser().resolve()
    if not run.is_dir():
        raise FileNotFoundError(f'{run} does not exist on this machine. Copy the prepared run here first '
                                '(efsim-run send from the computer that prepared it).')
    path = run/'run.json'
    if not path.is_file():
        if (run/'chain.json').is_file():
            raise RuntimeError(f'{run.name}: the replay is prepared once its beam exists. '
                               f'Use efsim-run submit or efsim-run run on this folder.')
        raise FileNotFoundError(f'{run} has no run.json. Choose a folder made with Prepare for cluster.')
    report = _read(path)
    if report.get('kind') == 'multi_field':
        if not report.get('prepared_fields'):
            raise ValueError(f'{run} is a multiple-field plan that was not prepared for a cluster.')
        units = [run/field['folder'] for field in report['prepared_fields']]
    else:
        units = [run]
    for unit in units:
        native = _read(unit/'run.json').get('execution', {}).get('native_jobs')
        if not native or not native.get('configuration_sha256'):
            raise ValueError(f'{unit} is not a prepared native-jobs run.')
    return run, report, units


def _native(unit):
    return _read(Path(unit)/'run.json')['execution']['native_jobs']


def _jobs(run, units):
    """Every job folder, relative to the run folder."""
    result = []
    for unit in units:
        native = _native(unit)
        manifest = _read(unit/native['campaign']/'jobs_manifest.json')
        prefix = Path(unit).relative_to(run)/native['campaign']
        result.extend((prefix/item['folder_name']).as_posix() for item in manifest['jobs'])
    return result


def write_bundle(run):
    """Write cluster/bundle.json, cluster/jobs.txt and cluster/README.txt."""
    if (Path(run)/'chain.json').is_file():
        return write_chain_bundle(run)
    run, report, units = _load(run)
    folder = run/'cluster'
    (folder/'logs').mkdir(parents=True, exist_ok=True)
    jobs = _jobs(run, units)
    (folder/'jobs.txt').write_text('\n'.join(jobs) + '\n')
    natives = [_native(unit) for unit in units]
    threads = max(native['threads_per_job'] for native in natives)
    multiple = report.get('kind') == 'multi_field'
    if multiple:
        description = f'Multiple-field plan with {len(units)} fields.'
    else:
        units_label = report['run'].get('event_units', 'events')
        description = f'{report["run"]["events"]:,} {units_label}.'
    bundle = dict(format=1, kind='multi_field' if multiple else 'single', fields=len(units), jobs=len(jobs),
                  threads_per_job=threads, environment=natives[0]['environment'],
                  requirements_sha256=lock_sha256(), prepared_on=platform.system(),
                  prepared_at=datetime.now(timezone.utc).isoformat(), submissions=[])
    _write_json(folder/'bundle.json', bundle)
    readme = folder/'README.txt'
    readme.write_text(README.format(description=description, jobs=len(jobs), threads=threads,
                                    system=bundle['prepared_on'],
                                    created=bundle['prepared_at'][:16].replace('T', ' ') + ' UTC',
                                    run=run, name=run.name,
                                    summation=', then sums the weighted fields' if multiple else ''))
    return dict(bundle, readme=str(readme))


def is_chain(run):
    return (Path(run)/'chain.json').is_file()


def _beam_units(run, chain, pending_only=False):
    from minibeam.simulation import beam_chain
    return [run/beam['folder'] for beam in chain['beams']
            if not pending_only or beam_chain.find_beam(beam) is None]


def write_chain_bundle(run):
    """The bundle of a run that generates its beam; written once, kept by the replay step."""
    from minibeam.simulation import beam_chain
    run = Path(run).expanduser().resolve()
    folder = run/'cluster'
    readme = folder/'README.txt'
    path = folder/'bundle.json'
    if path.is_file():
        return dict(_read(path), readme=str(readme))
    chain = beam_chain.read(run)
    (folder/'logs').mkdir(parents=True, exist_ok=True)
    beams = _beam_units(run, chain)
    beam_jobs = _jobs(run, beams)
    replay_jobs = beam_chain.predicted_jobs(chain)
    natives = [_native(unit) for unit in beams]
    multiple = chain['replay']['type'] == 'plan'
    target = (chain['replay']['plan']['settings'] if multiple else chain['replay']['settings']).get('target')
    fields = f' for {len(chain["fields"])} fields' if multiple else ''
    description = f'New beam replayed into {"CT" if target == "ct" else "water"}{fields}.'
    bundle = dict(format=1, kind='beam_then_replay', beams=len(beams), beam_jobs=len(beam_jobs),
                  replay_jobs=len(replay_jobs), jobs=len(replay_jobs), fields=len(chain['fields']),
                  threads_per_job=max(native['threads_per_job'] for native in natives),
                  environment=natives[0]['environment'], requirements_sha256=lock_sha256(),
                  prepared_on=platform.system(), prepared_at=datetime.now(timezone.utc).isoformat(),
                  submissions=[])
    _write_json(path, bundle)
    readme.write_text(CHAIN_README.format(
        description=description, beams=', '.join(beam['name'] for beam in chain['beams']),
        beam_jobs=len(beam_jobs), replay_jobs=len(replay_jobs), system=bundle['prepared_on'],
        created=bundle['prepared_at'][:16].replace('T', ' ') + ' UTC', run=run, name=run.name,
        summation=', which sums the weighted fields' if multiple else ''))
    return dict(bundle, readme=str(readme))


def _relocate_plan(run, report):
    """A copied multiple-field plan: point its report at the new folder."""
    from minibeam.simulation.native_jobs import _relocated
    old = Path(report.get('prepared_root') or run)
    if old == run:
        return report
    report = _relocated(report, old, run)
    report['prepared_root'] = str(run)
    _write_json(run/'run.json', report)
    return report


def verify(run):
    """Fail before queueing hours of work if this machine cannot finish the run."""
    from minibeam.simulation import native_jobs
    run, report, units = _load(run)
    bundle_path = run/'cluster'/'bundle.json'
    bundle = _read(bundle_path) if bundle_path.is_file() else {}
    if report.get('kind') == 'multi_field':
        _relocate_plan(run, report)
    _verify_units(units, bundle)
    return run, report, units, bundle


def _verify_units(units, bundle):
    from minibeam.simulation import native_jobs
    current = native_jobs.installed_environment()  # Without importing OpenGATE: login nodes may not run it.
    for unit in units:
        native = _native(unit)
        if not native_jobs.same_environment(current, native['environment']):
            expected = bundle.get('requirements_sha256')
            hint = (f' This machine installs lock {lock_sha256()}, the run needs {expected}.'
                    if expected and expected != lock_sha256() else '')
            raise RuntimeError('This OpenGATE installation differs from the one that prepared the run. '
                               'Install the same electronFLASH version with scripts/install.sh.' + hint)
        if native_jobs.relocate(unit):
            print(f'Run folder moved since preparation; paths now point to {unit}.', flush=True)
            native = _native(unit)
        campaign = unit/native['campaign']
        if native_jobs.campaign_files(campaign) != native['configuration_sha256']:
            raise RuntimeError(f'The job configurations in {unit.name} changed after preparation; prepare again.')
        if native_jobs.campaign_inputs(campaign) != native['input_identities']:
            portable = native.get('portable_inputs')
            if not portable or native_jobs.portable_inputs(unit, campaign) != portable:
                raise RuntimeError('Input files are missing or differ from the prepared ones. '
                                   'Copy the complete run folder again (rsync -a).')


def verify_beams(run):
    """Check the beams still to be generated, and record where the run folder is now."""
    from minibeam.simulation import beam_chain
    run = Path(run).expanduser().resolve()
    chain = beam_chain.read(run)
    bundle_path = run/'cluster'/'bundle.json'
    bundle = _read(bundle_path) if bundle_path.is_file() else {}
    pending = _beam_units(run, chain, pending_only=True)
    _verify_units(pending, bundle)
    if chain.get('prepared_root') != str(run):
        chain['prepared_root'] = str(run)
        _write_json(run/'chain.json', chain)
    return run, chain, pending, bundle


def _states(run, units):
    result = {}
    for job in _jobs(run, units):
        try:
            result[job] = _read(run/job/'job_execution_status.json').get('status', 'unknown')
        except (OSError, ValueError):
            result[job] = 'not started'
    return result


def incomplete(run, units):
    return [job for job, state in _states(run, units).items() if state != 'completed']


def status(run):
    if is_chain(run) and not (Path(run).expanduser()/'run.json').is_file():
        return chain_status(run)
    if is_chain(run):
        chain_status(run, replay=False)
    run, report, units = _load(run)
    states = _states(run, units)
    counts = {}
    for state in states.values():
        counts[state] = counts.get(state, 0) + 1
    print(f'{run.name}: {report.get("status")} · ' +
          ', '.join(f'{count} {state}' for state, count in sorted(counts.items())))
    unfinished = [job for job, state in states.items() if state != 'completed']
    if unfinished and len(unfinished) < len(states):
        print('Unfinished: ' + ', '.join(unfinished[:20]) + (' …' if len(unfinished) > 20 else ''))
    bundle_path = run/'cluster'/'bundle.json'
    if bundle_path.is_file():
        submissions = _read(bundle_path).get('submissions', [])
        if submissions:
            last = submissions[-1]
            if 'stages' in last:  # A run that generates its beam: one Slurm job per step.
                steps = ', '.join(f'{stage.replace("_", " ")} {job}' for stage, job in last['stages'].items())
                print(f'Last Slurm submission: {steps} ({last["submitted_at"][:16]})')
            else:
                print(f'Last Slurm submission: array {last["array_job"]}, finalize {last["finalize_job"]} '
                      f'({last["jobs"]} jobs, {last["submitted_at"][:16]})')
    return states


def _python(run, python=None, container=None):
    quote = shlex.quote
    if container:
        binds = [run]
        if is_chain(run):
            from minibeam import config
            binds.append(config.beam_library())  # Beams are read from, and added to, the library.
        return (f'apptainer exec {" ".join(f"--bind {quote(str(path))}" for path in binds)} '
                f'{quote(str(Path(container).resolve()))} python3')
    return quote(str(python or sys.executable))


def _container_caches(run, container):
    """The image is read-only: keep the CT and phase-space caches inside the run."""
    if not container:
        return ''
    cache = shlex.quote(str(Path(run)/'cluster'/'cache'))
    return (f'export EFSIM_PHASE_SPACE_CACHE="${{EFSIM_PHASE_SPACE_CACHE:-{cache}/phase-space}}" '
            f'EFSIM_CT_CACHE="${{EFSIM_CT_CACHE:-{cache}/ct}}"\n')


# Slurm clusters run Linux: set Geant4's glibc loader option for each task.
COMMON = ('set -euo pipefail\n'
          'export GLIBC_TUNABLES="${GLIBC_TUNABLES:+$GLIBC_TUNABLES:}glibc.rtld.optional_static_tls=2000000"\n'
          'export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1\n')


def render_array(run, jobs, threads, *, python=None, container=None, sbatch_lines=(),
                 jobs_file='submitted-jobs.txt', name=None):
    """One Slurm array task per job folder listed in cluster/<jobs_file>."""
    quote = shlex.quote
    job_runner = f'{_python(run, python, container)} -m opengate.bin.opengate_job_runner'
    extra = ''.join(f'#SBATCH {line}\n' for line in sbatch_lines)
    return (f'#!/bin/bash\n#SBATCH --job-name={name or f"efsim-{run.name}"}\n#SBATCH --array=1-{len(jobs)}\n'
            f'#SBATCH --cpus-per-task={threads}\n#SBATCH --output={run}/cluster/logs/%x-%A_%a.out\n{extra}'
            f'{COMMON}{_container_caches(run, container)}'
            f'job="$(sed -n "${{SLURM_ARRAY_TASK_ID}}p" {quote(str(run/"cluster"/jobs_file))})"\n'
            f'exec {job_runner} {quote(str(run))}/"$job" --backend slurm\n')


def render_step(run, action, name, *, python=None, container=None, sbatch_lines=()):
    """One single-CPU step that runs an efsim-run action on this run."""
    extra = ''.join(f'#SBATCH {line}\n' for line in sbatch_lines)
    return (f'#!/bin/bash\n#SBATCH --job-name={name}\n#SBATCH --cpus-per-task=1\n'
            f'#SBATCH --output={run}/cluster/logs/%x-%j.out\n{extra}{COMMON}{_container_caches(run, container)}'
            f'exec {_python(run, python, container)} -m minibeam.cluster {action} {shlex.quote(str(run))}\n')


def render_scripts(run, jobs, threads, *, python=None, container=None, sbatch_lines=()):
    """The array and finalize batch scripts, as text.

    Both call the environment's Python with -m, so they work without the
    console-script shims and inside the Apptainer image alike. Each line of
    cluster/submitted-jobs.txt is a job folder relative to the run folder.
    """
    array = render_array(run, jobs, threads, python=python, container=container, sbatch_lines=sbatch_lines)
    finalize = render_step(run, 'finalize', f'efsim-{run.name}-finalize', python=python, container=container,
                           sbatch_lines=sbatch_lines)
    return array, finalize


def chain_status(run, replay=True):
    from minibeam.simulation import beam_chain
    run = Path(run).expanduser().resolve()
    chain = beam_chain.read(run)
    for beam in chain['beams']:
        entry = beam_chain.find_beam(beam)
        if entry:
            print(f'{beam["name"]}: in the beam library ({entry})')
        else:
            states = _states(run, [run/beam['folder']])
            done = sum(state == 'completed' for state in states.values())
            print(f'{beam["name"]}: {done} of {len(states)} beam jobs complete')
    if replay:
        print(f'Replay: waiting for the beam ({len(beam_chain.predicted_jobs(chain))} jobs planned)')
    return chain


def library(location=None):
    """Print the beam library, one line per beam, grouped by physical beam."""
    from minibeam.simulation import beam_chain
    root = beam_chain.library_root(location)
    entries = beam_chain.library_index(location)
    if not entries:
        print(f'The beam library {root} is empty.')
        return []
    print(f'Beam library: {root}')
    groups = {}
    for entry, index in entries:
        groups.setdefault(index.get('identity') or f'exact:{index.get("key")}', []).append((entry, index))
    for number, (identity, members) in enumerate(groups.items(), 1):
        settings = members[0][1].get('settings') or {}
        energy = settings.get('energy-mev') or 'default energy'
        beam = ', '.join(part for part in (
            f'{energy} MeV' if settings.get('energy-mev') else energy,
            f"applicator {settings.get('applicator-mm') or settings.get('applicator') or 'default'} mm",
            settings.get('field-mode') and f"{settings['field-mode']}"
            + (f" {settings['pattern']}" if settings.get('pattern') else '')) if part)
        reuse = '' if not identity.startswith('exact:') else ' (registered before reuse by identity: exact match only)'
        print(f'Beam {number}: {beam}{reuse}')
        for entry, index in sorted(members, key=lambda item: item[1].get('histories') or 0):
            histories = index.get('histories') or index.get('events') or 0
            seed = (index.get('settings') or {}).get('seed', '-')
            print(f"  {histories:>14,} histories  seed {seed:<8} {index.get('created_at', '')[:10]}  {entry.name}")
    return entries


def _sbatch(arguments, script, dry_run):
    command = ['sbatch', '--parsable', *arguments, str(script)]
    if dry_run:
        print('Would run: ' + ' '.join(shlex.quote(part) for part in command), flush=True)
        return '$ARRAY_JOB'
    if shutil.which('sbatch') is None:
        raise RuntimeError('sbatch was not found. On a machine without Slurm use: efsim-run run RUN')
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError(f'sbatch failed: {result.stderr.strip() or result.stdout.strip()}')
    return result.stdout.strip().split(';')[0]


def submit(run, *, partition=None, time=None, account=None, memory=None, sbatch_args=(),
           container=None, dry_run=False):
    if is_chain(run):
        return submit_chain(run, partition=partition, time=time, account=account, memory=memory,
                            sbatch_args=sbatch_args, container=container, dry_run=dry_run)
    run, report, units, bundle = verify(run)
    jobs = incomplete(run, units)
    folder = run/'cluster'
    if not jobs:
        # Remove scripts from an earlier submission so nothing can resubmit them.
        for name in ('array.slurm', 'finalize.slurm', 'submitted-jobs.txt', 'submit-order.txt'):
            (folder/name).unlink(missing_ok=True)
        print('Every job is already complete. Merge them with: efsim-run finalize ' + shlex.quote(str(run)))
        return None
    options = [f'--{name}={value}' for name, value in
               (('partition', partition), ('time', time), ('account', account), ('mem', memory)) if value]
    options.extend(sbatch_args)
    (folder/'logs').mkdir(parents=True, exist_ok=True)
    (folder/'submitted-jobs.txt').write_text('\n'.join(jobs) + '\n')
    threads = max(_native(unit)['threads_per_job'] for unit in units)
    array_text, finalize_text = render_scripts(run, jobs, threads, container=container)
    (folder/'array.slurm').write_text(array_text)
    (folder/'finalize.slurm').write_text(finalize_text)
    (folder/'submit-order.txt').write_text('array.slurm\nfinalize.slurm\n')
    array_job = _sbatch(options, folder/'array.slurm', dry_run)
    finalize_job = _sbatch([*options, f'--dependency=afterok:{array_job}'], folder/'finalize.slurm', dry_run)
    record = dict(array_job=array_job, finalize_job=finalize_job, jobs=len(jobs),
                  options=options, container=str(container) if container else None,
                  submitted_at=datetime.now(timezone.utc).isoformat())
    label = 'job' if len(jobs) == 1 else 'jobs'
    if dry_run:
        print(f'Wrote {folder/"array.slurm"} and {folder/"finalize.slurm"} for {len(jobs)} {label}; '
              'nothing was submitted.')
        return record
    bundle.setdefault('submissions', []).append(record)
    _write_json(folder/'bundle.json', bundle)
    print(f'Submitted {len(jobs)} {label} as Slurm array {array_job}; finalize {finalize_job} runs when all succeed.')
    print(f'Progress: efsim-run status {shlex.quote(str(run))}')
    return record


def submit_chain(run, *, partition=None, time=None, account=None, memory=None, sbatch_args=(),
                 container=None, dry_run=False):
    """Queue beam jobs, the beam-to-replay step, replay jobs and the final merge, in order."""
    from minibeam.simulation import beam_chain
    run, chain, pending, bundle = verify_beams(run)
    folder = run/'cluster'
    (folder/'logs').mkdir(parents=True, exist_ok=True)
    options = [f'--{name}={value}' for name, value in
               (('partition', partition), ('time', time), ('account', account), ('mem', memory)) if value]
    options.extend(sbatch_args)
    prepared = (run/'run.json').is_file()
    if prepared:
        _, _, units, _ = verify(run)
        replay_jobs = incomplete(run, units)
        replay_threads = max(_native(unit)['threads_per_job'] for unit in units)
        if not replay_jobs:
            for name in ('beams.slurm', 'prepare-replay.slurm', 'array.slurm', 'finalize.slurm', 'submit-order.txt'):
                (folder/name).unlink(missing_ok=True)
            print('Every job is already complete. Merge them with: efsim-run finalize ' + shlex.quote(str(run)))
            return None
    else:
        replay_jobs = beam_chain.predicted_jobs(chain)
        replay_threads = max(field.get('threads', 1) for field in chain['fields'])
    beam_jobs = incomplete(run, pending) if pending else []
    record = dict(stages={}, options=options, container=str(container) if container else None,
                  submitted_at=datetime.now(timezone.utc).isoformat())
    dependency = []
    if container:
        from minibeam import config
        config.beam_library().mkdir(parents=True, exist_ok=True)  # Apptainer binds only existing folders.
    order = folder/'submit-order.txt'
    order.write_text('')
    def queue(stage, script_name, text):
        (folder/script_name).write_text(text)
        with order.open('a') as stream:
            stream.write(script_name + '\n')
        job = _sbatch([*options, *dependency], folder/script_name, dry_run)
        record['stages'][stage] = job
        dependency[:] = [f'--dependency=afterok:{job}']
    if beam_jobs:
        (folder/'beam-jobs.txt').write_text('\n'.join(beam_jobs) + '\n')
        threads = max(_native(unit)['threads_per_job'] for unit in pending)
        queue('beams', 'beams.slurm', render_array(run, beam_jobs, threads, container=container,
                                                   jobs_file='beam-jobs.txt', name=f'efsim-{run.name}-beam'))
    if pending or not prepared:
        queue('prepare_replay', 'prepare-replay.slurm',
              render_step(run, 'prepare-replay', f'efsim-{run.name}-prepare-replay', container=container))
    (folder/'submitted-jobs.txt').write_text('\n'.join(replay_jobs) + '\n')
    queue('replay', 'array.slurm', render_array(run, replay_jobs, replay_threads, container=container))
    queue('finalize', 'finalize.slurm', render_step(run, 'finalize', f'efsim-{run.name}-finalize',
                                                    container=container))
    record.update(beam_jobs=len(beam_jobs), replay_jobs=len(replay_jobs))
    if dry_run:
        print(f'Wrote the Slurm scripts in {folder} for {len(beam_jobs)} beam and {len(replay_jobs)} replay jobs; '
              'nothing was submitted.')
        return record
    bundle.setdefault('submissions', []).append(record)
    _write_json(folder/'bundle.json', bundle)
    beams = f'{len(beam_jobs)} beam jobs, then ' if beam_jobs else ''
    print(f'Submitted {beams}{len(replay_jobs)} replay jobs and the final merge, each step after the previous '
          f'one succeeds (Slurm jobs {", ".join(record["stages"].values())}).')
    print(f'Progress: efsim-run status {shlex.quote(str(run))}')
    return record


def _finish(run, report, units, workers=None):
    """Run (workers given) or only merge (workers None) each unit, then sum a plan's fields."""
    from minibeam.simulation.native_jobs import resume
    for unit in units:
        if _read(unit/'run.json').get('status') == 'complete':
            continue
        if workers is None:
            resume(unit, workers=1, merge_only=True)
        else:
            resume(unit, workers=workers)
    if report.get('kind') == 'multi_field':
        from minibeam.simulation.multifield import finalize_prepared
        finalize_prepared(run)


def _chain_complete(run):
    if is_chain(run):
        from minibeam.simulation import beam_chain
        chain = beam_chain.read(run)
        if _read(Path(run)/'run.json').get('status') == 'complete' and chain.get('status') != 'complete':
            chain['status'] = 'complete'
            _write_json(Path(run)/'chain.json', chain)


def finalize(run):
    if is_chain(run) and not (Path(run).expanduser()/'run.json').is_file():
        raise RuntimeError('The replay has not been prepared yet: its beam is still being generated. '
                           'Run efsim-run submit RUN on Slurm, or efsim-run run RUN.')
    run, report, units, _ = verify(run)
    missing = incomplete(run, units)
    if missing:
        raise RuntimeError(f'{len(missing)} jobs are not complete: {", ".join(missing[:10])}'
                           f'{" …" if len(missing) > 10 else ""}. '
                           'Run them first: efsim-run submit RUN on Slurm, or efsim-run run RUN.')
    _finish(run, _read(run/'run.json'), units)
    _chain_complete(run)


def run_here(run, workers=1):
    if is_chain(run) and not (Path(run).expanduser()/'run.json').is_file():
        from minibeam.simulation import beam_chain
        return beam_chain.run_here(run, workers)
    run, report, units, _ = verify(run)
    _finish(run, _read(run/'run.json'), units, workers)
    _chain_complete(run)


def prepare_replay(run):
    from minibeam.simulation import beam_chain
    run, _, _, _ = verify_beams(run)
    beam_chain.prepare_replay(run)


# Not anchored, so they also apply inside each run of a fetched library folder.
FETCH_EXCLUDES = ('*.root', 'beams/', 'inputs/', 'campaign/job*/', 'cluster/cache/')


def _rsync(source, destination, excludes=()):
    if shutil.which('rsync') is None:
        raise RuntimeError('rsync was not found. Install it, or copy the folder another way.')
    command = ['rsync', '-a', '--partial', *(f'--exclude={pattern}' for pattern in excludes),
               str(source).rstrip('/') + '/', str(destination).rstrip('/') + '/']
    print('$ ' + shlex.join(command), flush=True)
    result = subprocess.run(command)
    if result.returncode:
        raise RuntimeError(f'rsync failed with exit code {result.returncode}')


def _remote(location):
    """user@host:path -> (user@host, path); a local path -> (None, path)."""
    text = str(location)
    head, separator, tail = text.partition(':')
    if separator and '/' not in head and not Path(text).exists():
        return head, tail
    return None, text


def _prepared(folder):
    return (folder/'run.json').is_file() or is_chain(folder)


def send(run, destination, submit_args=None):
    """Copy a prepared run, or a folder of prepared runs (a library), to another machine
    with your ssh setup; optionally submit each run there."""
    run = Path(run).expanduser().resolve()
    if _prepared(run):
        names = [None]
    else:
        names = sorted(path.name for path in run.iterdir() if path.is_dir() and _prepared(path)) \
            if run.is_dir() else []
        if not names:
            raise FileNotFoundError(f'{run} is neither a prepared run nor a folder of prepared runs')
        print(f'Sending {len(names)} prepared runs: {", ".join(names)}', flush=True)
    _rsync(run, destination)
    if submit_args is None:
        return
    host, path = _remote(destination)
    command = '; '.join(shlex.join(['efsim-run', 'submit', path if name is None else f'{path.rstrip("/")}/{name}',
                                    *submit_args]) for name in names)
    if len(names) > 1:
        command = 'set -e; ' + command
    if host is None:
        result = subprocess.run(['bash', '-lc', command])
    else:
        # A login shell, so the PATH set by the installer (~/.local/bin) applies.
        result = subprocess.run(['ssh', host, 'bash -lc ' + shlex.quote(command)])
    if result.returncode:
        raise RuntimeError(f'efsim-run submit failed on {host or "this machine"} (exit code {result.returncode})')


def fetch(source, destination):
    """Bring back the dose, reports and logs of a run; particle files stay where they are."""
    destination = Path(destination).expanduser()
    destination.parent.mkdir(parents=True, exist_ok=True)  # rsync creates only the last folder.
    print(f'Copying into {destination.resolve()}', flush=True)
    _rsync(source, destination, FETCH_EXCLUDES)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    from minibeam import platforms
    # OpenGATE's Geant4 libraries need a loader setting read only at process start.
    platforms.restart_with_runtime_environment(['-m', 'minibeam.cluster', *argv])
    parser = argparse.ArgumentParser(prog='efsim-run', description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest='command', required=True)
    submit_parser = commands.add_parser('submit', help='submit unfinished jobs to Slurm, then finalize')
    submit_parser.add_argument('run', type=Path)
    submit_parser.add_argument('--partition')
    submit_parser.add_argument('--time', help='per array task, e.g. 02:00:00')
    submit_parser.add_argument('--account')
    submit_parser.add_argument('--mem', help='per array task, e.g. 8G')
    submit_parser.add_argument('--sbatch-arg', action='append', default=[], metavar='ARG',
                               help='any other sbatch option, e.g. --sbatch-arg=--qos=short (repeatable)')
    submit_parser.add_argument('--container', type=Path, help='run inside this Apptainer image (.sif)')
    submit_parser.add_argument('--dry-run', action='store_true', help='write the scripts, do not submit')
    for name, text in (('status', 'show the state of every job'),
                       ('finalize', 'merge and validate once every job is complete')):
        commands.add_parser(name, help=text).add_argument('run', type=Path)
    here = commands.add_parser('run', help='no Slurm: run unfinished jobs here, then merge')
    here.add_argument('run', type=Path)
    here.add_argument('--job-workers', type=int, default=1)
    commands.add_parser('prepare-replay', help='add finished beams to the library and prepare the replay '
                        '(a step submit queues)').add_argument('run', type=Path)
    sender = commands.add_parser('send', help='copy a prepared run to user@host:path with rsync')
    sender.add_argument('run', type=Path)
    sender.add_argument('destination')
    sender.add_argument('--submit', nargs=argparse.REMAINDER, metavar='SUBMIT OPTIONS',
                        help='then run efsim-run submit there; options after it go to submit')
    commands.add_parser('library', help='list the beams in the beam library')
    fetcher = commands.add_parser('fetch', help='copy back dose and reports, without particle files')
    fetcher.add_argument('source')
    fetcher.add_argument('destination', type=Path)
    args = parser.parse_args(argv)
    try:
        if args.command == 'submit':
            submit(args.run, partition=args.partition, time=args.time, account=args.account,
                   memory=args.mem, sbatch_args=args.sbatch_arg, container=args.container, dry_run=args.dry_run)
        elif args.command == 'status':
            status(args.run)
        elif args.command == 'finalize':
            finalize(args.run)
        elif args.command == 'prepare-replay':
            prepare_replay(args.run)
        elif args.command == 'send':
            send(args.run, args.destination, args.submit)
        elif args.command == 'fetch':
            fetch(args.source, args.destination)
        elif args.command == 'library':
            library()
        else:
            run_here(args.run, args.job_workers)
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(1, f'efsim-run: {error}\n')


if __name__ == '__main__':
    main()
