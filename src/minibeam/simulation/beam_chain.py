"""Generate a beam and replay it in one run, here or on a cluster.

A request is an ordinary single-run settings dictionary, or a multiple-field
plan, in which "beam-input" is "new-beam". The beam settings (energy,
applicator, field shaping, beam-events) describe a target-free phase space to
generate; the rest describes the water or CT replay of every forward record.

  python -m minibeam.simulation.beam_chain --settings S.json --output RUN [--prepare-only]
  python -m minibeam.simulation.beam_chain --plan P.json --output RUN [--prepare-only]

Prepared run folder:

  chain.json         the beams to generate and the replay to run with them
  beams/beam-NN/     each beam, prepared as native jobs (as --prepare-only does)
  inputs/replay/     the CT as a de-identified HU volume, masks and structures
  cluster/           scripts and README for efsim-run

Generated beams are kept in the beam library (config beam_library). A later
run reuses a library beam with the same physics (beam_identity: machine,
field shaping, physics, OpenGATE build; not the seed or job split) and at least
the requested histories, and skips generation. The replay is prepared next to
chain.json once its beams exist, so the finished folder opens in Results like
any run.
"""
import argparse
from copy import deepcopy
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import uuid

REPO = Path(__file__).resolve().parents[3]
NEW_BEAM = 'new-beam'
PLACEHOLDER = '@beam:'
CHAIN_KEYS = {'beam-events', 'beam-jobs', 'beam-model', 'replay-jobs'}
# Settings that shape the generated beam. A replay inherits all of them from the file.
BEAM_ONLY = {'energy-mev', 'geometry-profile', 'applicator-length-mm', 'applicator-bore-mm', 'applicator-material',
             'jaw-thickness-mm', 'field-mode', 'pattern', 'jaw-positions-mm', 'collimator-gap-mm',
             'collimator-angle-deg', 'spectrum', 'source-radius-mm', 'particle'}
# Settings both steps use; the applicator must match for the replay to accept the beam.
BEAM_SHARED = {'applicator-mm', 'applicator', 'case', 'physics', 'world-cut-mm', 'collimator-cut-mm',
               'threads', 'seed', 'batch-size'}
# Chosen when the jobs run (efsim-run --job-workers), not when they are planned.
EXECUTION_ONLY = {'job-workers'}
IMAGE_KEYS = ('body-mask', 'target-mask', 'ct-air-keep-mask')


def _blank(value):
    return value is None or value == ''


def is_chain(values):
    return isinstance(values, dict) and values.get('beam-input') == NEW_BEAM


def split(values):
    """Beam-generation settings and replay settings for one request."""
    if _blank(values.get('beam-events')):
        raise ValueError('Enter the number of beam histories to generate')
    beam = {key: deepcopy(value) for key, value in values.items()
            if key in BEAM_ONLY | BEAM_SHARED and not _blank(value)}
    beam.update({'target': 'beam', 'source-model': values.get('beam-model') or 'full-machine',
                 'events': values['beam-events'], 'jobs': values.get('beam-jobs') or 'auto'})
    replay = {key: deepcopy(value) for key, value in values.items()
              if key not in BEAM_ONLY | CHAIN_KEYS | EXECUTION_ONLY | {'beam-input', 'events', 'jobs'}}
    replay.update({'beam-input': 'phase-space', 'source-model': 'phase-space',
                   'phase-space-stage': 'post-collimator'})
    return beam, replay


def beam_command(beam, repo, output):
    from .workflow import configuration_tokens
    return [sys.executable, str(Path(repo)/'simulations/electronflash.py'),
            *configuration_tokens(beam, repo, output)]


def _environment(repo):
    environment = dict(os.environ, PYTHONPATH=os.pathsep.join(filter(None, [str(Path(repo)/'src'),
                                                                           os.environ.get('PYTHONPATH')])))
    environment.setdefault('GLIBC_TUNABLES', 'glibc.rtld.optional_static_tls=2000000')
    return environment


def _run(command, repo):
    print('$ ' + ' '.join(str(part) for part in command[1:]), flush=True)
    result = subprocess.run(command, cwd=repo, env=_environment(repo))
    if result.returncode:
        raise RuntimeError(f'{Path(command[1]).name} failed with exit code {result.returncode}')


def beam_key(folder):
    """Fingerprint of a prepared beam: what Gate will simulate, and with which software.

    Only the simulation definitions count: OpenGATE also writes random job IDs
    and timestamps, which differ between two preparations of the same beam.
    This exact key names the library folder; reuse goes by beam_identity.
    """
    native = json.loads((Path(folder)/'run.json').read_text())['execution']['native_jobs']
    definitions = {name: digest for name, digest in native['portable_configuration'].items()
                   if Path(name).name.startswith('simulation')}
    from minibeam.cluster import lock_sha256
    text = json.dumps(dict(definitions=definitions, environment=native['environment'], lock=lock_sha256()),
                      sort_keys=True, default=str)
    return hashlib.sha256(text.encode()).hexdigest()[:32]


# Parts of a Gate simulation definition that follow the random seed, the number
# of histories, the job split, the threads or the folder, never the beam itself.
VOLATILE_SIMULATION = ('random_seed', 'current_random_seed', 'run_timing_intervals', 'number_of_threads',
                       'force_multithread_mode', 'simulation_dir', 'output_dir', 'json_archive_filename')
VOLATILE_SOURCE = ('n', 'number_of_primaries')


def _beam_definition(path):
    data = json.loads(Path(path).read_text())
    info = data.get('user_info', {})
    for key in VOLATILE_SIMULATION:
        info.pop(key, None)
    for source in data.get('source_manager', {}).get('sources', {}).values():
        for key in VOLATILE_SOURCE:
            source.get('user_info', {}).pop(key, None)
    return data


def beam_identity(folder):
    """Fingerprint of the beam itself, for reuse from the library.

    Machine, energy, applicator, field shaping, materials, physics and the
    OpenGATE build count; the seed, the number of histories, the job split,
    the threads and where the run sits do not. Two beams with one identity are
    the same physical beam, sampled with different random numbers.
    """
    folder = Path(folder)
    native = json.loads((folder/'run.json').read_text())['execution']['native_jobs']
    jobs = sorted((folder/native['campaign']).glob('job*/simulation.json'))
    if not jobs:
        raise ValueError(f'{folder.name} has no prepared jobs')
    definitions = sorted({hashlib.sha256(json.dumps(_beam_definition(path), sort_keys=True, default=str)
                                         .encode()).hexdigest() for path in jobs})
    text = json.dumps(dict(definitions=definitions, environment=native['environment']), sort_keys=True, default=str)
    return hashlib.sha256(text.encode()).hexdigest()[:32]


def beam_histories(folder):
    return int(json.loads((Path(folder)/'run.json').read_text())['run']['events'])


# Beam library -------------------------------------------------------------

def library_root(location=None):
    from minibeam import config
    return Path(location) if location else config.beam_library()


def library_entry(key, library=None):
    entry = library_root(library)/key
    return entry if (entry/'index.json').is_file() else None


def library_index(library=None):
    """Every registered beam: (entry folder, index), oldest first."""
    root = library_root(library)
    found = []
    for path in sorted(root.glob('*/index.json')) if root.is_dir() else ():
        if path.parent.name.startswith('.'):
            continue  # A beam being registered.
        try:
            found.append((path.parent, json.loads(path.read_text())))
        except (OSError, ValueError):
            continue
    return sorted(found, key=lambda item: item[1].get('created_at', ''))


def find_beam(beam, library=None):
    """The library beam a request can use, or None to generate it.

    The identical beam first; otherwise the same physical beam (same identity)
    with at least the requested histories, the smallest such so the replay is
    no longer than needed. Its seed may differ: that is a different sample of
    the same beam, and the replay normalizes by its own source histories.
    """
    exact = library_entry(beam['key'], library)
    if exact:
        return exact
    identity, wanted = beam.get('identity'), beam.get('histories')
    if not identity or not wanted:
        return None
    matches = [(index.get('histories') or 0, index.get('created_at', ''), entry)
               for entry, index in library_index(library)
               if index.get('identity') == identity and (index.get('histories') or 0) >= wanted]
    return min(matches)[2] if matches else None


def final_plane(folder):
    """The ROOT file recorded after the final collimator."""
    report = json.loads((Path(folder)/'run.json').read_text())
    planes = report.get('geometry', {}).get('phase_space_planes', [])
    names = [plane['filename'] for plane in planes if plane.get('stage') == 'post-collimator']
    if not names:
        raise ValueError(f'{folder} has no phase space recorded after the final collimator')
    return names[0]


def register(folder, key, settings, library=None, identity=None):
    """Keep a finished beam in the library: its top-level files, not the job folders."""
    folder = Path(folder)
    report = json.loads((folder/'run.json').read_text())
    if report.get('status') != 'complete':
        raise ValueError(f'{folder.name} is not complete; it cannot join the beam library')
    if identity is None:
        try:
            identity = beam_identity(folder)
        except (OSError, ValueError, KeyError):
            identity = None  # Reusable only as the identical beam.
    entry = library_entry(key, library)
    if entry:
        return entry
    root = library_root(library)
    root.mkdir(parents=True, exist_ok=True)
    temporary = root/f'.{key}.{uuid.uuid4().hex}'
    temporary.mkdir()
    try:
        files = {}
        for path in sorted(folder.iterdir()):
            if path.is_file() and not path.name.startswith('.'):
                try:
                    os.link(path, temporary/path.name)
                except OSError:
                    shutil.copy2(path, temporary/path.name)
                if path.suffix == '.root':
                    from .native_jobs import _content_identity
                    files[path.name] = _content_identity(path)
        index = dict(key=key, identity=identity, histories=report.get('actual_events'), settings=settings,
                     created_at=datetime.now(timezone.utc).isoformat(), events=report.get('actual_events'),
                     phase_space=final_plane(folder), files=files)
        (temporary/'index.json').write_text(json.dumps(index, indent=2) + '\n')
        try:
            temporary.rename(root/key)
        except OSError:
            if not library_entry(key, library):  # Another run registered the same beam first.
                raise
    finally:
        if temporary.exists():
            shutil.rmtree(temporary)
    return root/key


def check_entry(entry):
    """A library beam must still hold the files it was registered with."""
    from .native_jobs import _content_identity
    index = json.loads((Path(entry)/'index.json').read_text())
    for name, identity in index['files'].items():
        path = Path(entry)/name
        if not path.is_file() or _content_identity(path) != identity:
            raise RuntimeError(f'Beam library entry {Path(entry).name} is damaged ({name}). '
                               'Delete that folder; the next run generates the beam again.')
    return index


# Replay inputs --------------------------------------------------------------

def _copy_image(path, folder):
    """Copy an image file, with the pixel file a MetaImage header points to."""
    path = Path(path).expanduser().resolve()
    folder.mkdir(parents=True, exist_ok=True)
    shutil.copy2(path, folder/path.name)
    if path.suffix.lower() == '.mhd':
        for line in path.read_text(errors='replace').splitlines():
            name, _, value = line.partition('=')
            if name.strip() == 'ElementDataFile' and value.strip() != 'LOCAL':
                shutil.copy2(path.parent/value.strip(), folder/value.strip())
    return folder/path.name


def stage_inputs(values, output):
    """Copy what the replay reads into the run: the CT as a de-identified HU volume.

    A DICOM series is never copied. Its HU voxels and geometry go in as the
    MetaImage the CT cache writes without any DICOM header; only the Frame of
    Reference UID is kept, to align structures. Paths become relative to the run.
    """
    output = Path(output).resolve()
    folder = output/'inputs'/'replay'
    staged = dict(values)
    image = None
    if not _blank(values.get('ct')):
        from .ct_preparation import load_cached_ct
        image, ct_input, _, info = load_cached_ct(Path(values['ct']), values.get('ct-series-id') or None)
        target = folder/'ct'
        target.mkdir(parents=True, exist_ok=True)
        for path in Path(info['path']).glob('native.*'):
            shutil.copy2(path, target/path.name)
        if ct_input.get('frame_uid'):
            (target/'patient.json').write_text(json.dumps(dict(
                ct='native.mhd', frame_of_reference_uid=ct_input['frame_uid'])) + '\n')
        staged['ct'] = (target/'native.mhd').relative_to(output).as_posix()
        staged.pop('ct-series-id', None)
    for key in IMAGE_KEYS:
        if not _blank(values.get(key)):
            staged[key] = _copy_image(values[key], folder/key).relative_to(output).as_posix()
    if not _blank(values.get('structures')):
        source = Path(values['structures']).expanduser().resolve()
        target = folder/'structures'
        if source.is_file() and source.suffix.lower() == '.dcm':
            if image is None:
                raise ValueError('An RTSTRUCT needs its CT')
            from minibeam.io.structures import convert_rtstruct
            convert_rtstruct(source, image, target)
        else:
            from minibeam.io.structures import structure_definitions
            entries = []
            for item in structure_definitions(source):
                copy = _copy_image(item['path'], target)
                entries.append(dict(name=item['name'], color=item['color'], path=copy.name))
            (target/'structures.json').write_text(json.dumps(dict(structures=entries), indent=2) + '\n')
        staged['structures'] = (target/'structures.json').relative_to(output).as_posix()
    return staged


# Planning -------------------------------------------------------------------

def _validate_replay(values, repo, name='Replay'):
    """Check the replay settings now, with a stand-in for the beam not yet generated."""
    import argparse as _argparse
    from .workflow import arguments, configuration_tokens, normalize, validate
    probe = dict(values, **{'phase-space': '/beam-not-yet-generated/phase_space.root', 'jobs': '1'})
    parser = _argparse.ArgumentParser()
    arguments(parser)
    try:
        args = normalize(parser.parse_args(configuration_tokens(probe, repo)))
    except SystemExit:
        raise ValueError(f'{name}: invalid simulation settings') from None
    validate(args)
    if args.target not in ('water', 'ct'):
        raise ValueError(f'{name}: a new beam is replayed into water or CT dose')


def _validate_beam(settings, repo, name='Beam'):
    import argparse as _argparse
    from .workflow import arguments, configuration_tokens, normalize, validate
    parser = _argparse.ArgumentParser()
    arguments(parser)
    try:
        validate(normalize(parser.parse_args(configuration_tokens(settings, repo))))
    except SystemExit:
        raise ValueError(f'{name}: invalid beam settings') from None


def check(values, repo, name='Replay'):
    """Validate one new-beam request without preparing anything (for the desktop form)."""
    from .multifield import resolve_settings
    values = resolve_settings(values, repo)
    beam, replay = split(values)
    _validate_beam(beam, repo, name)
    _validate_replay(replay, repo, name)
    if not _blank(values.get('replay-jobs')):
        _replay_jobs(values, 1, name)
    return beam, replay


def _replay_jobs(values, beam_jobs, name):
    jobs = values.get('replay-jobs')
    jobs = beam_jobs if _blank(jobs) else jobs
    try:
        jobs = int(jobs)
    except (TypeError, ValueError):
        raise ValueError(f'{name}: replay jobs must be a positive whole number') from None
    if jobs < 1:
        raise ValueError(f'{name}: replay jobs must be a positive whole number')
    return jobs


def _beam_jobs(folder):
    return json.loads((Path(folder)/'run.json').read_text())['execution']['native_jobs']['number_of_jobs']


def prepare(request, repo, output):
    """Prepare every beam as native jobs and write chain.json; nothing is transported."""
    repo, output = Path(repo).resolve(), Path(output).expanduser().resolve()
    if (output/'chain.json').exists() or (output/'run.json').exists():
        raise FileExistsError(f'{output} already contains a run. Choose a new output folder.')
    output.mkdir(parents=True, exist_ok=True)
    beams, chain_fields = [], []
    def add_beam(settings):
        for beam in beams:
            if beam['settings'] == settings:
                return beam
        name = f'beam-{len(beams) + 1:02d}'
        folder = output/'beams'/name
        _run([*beam_command(settings, repo, folder), '--prepare-only'], repo)
        shutil.rmtree(folder/'cluster', ignore_errors=True)  # The run's own bundle covers this beam.
        beam = dict(name=name, folder=f'beams/{name}', settings=settings, key=beam_key(folder),
                    identity=beam_identity(folder), histories=beam_histories(folder), jobs=_beam_jobs(folder))
        beams.append(beam)
        return beam
    if 'plan' in request:
        from .multifield import FIELD_KEYS, resolve_settings
        plan = deepcopy(request['plan'])
        common = resolve_settings(plan.get('settings', {}), repo)
        if common.get('target') not in ('water', 'ct'):
            raise ValueError('Multiple fields require water or CT dose')
        # Check every field before preparing any beam.
        chained = 0
        for index, field in enumerate(plan.get('fields') or [], 1):
            values = resolve_settings({**common, **field.get('settings', {})}, repo)
            if is_chain(values):
                check(values, repo, field.get('name') or f'Field {index}')
                chained += 1
        if not chained:
            raise ValueError('No field generates a new beam; run this plan with simulations/multifield.py')
        for index, field in enumerate(plan.get('fields') or [], 1):
            name = field.get('name') or f'Field {index}'
            overrides = field.get('settings', {})
            values = resolve_settings({**common, **overrides}, repo)
            if is_chain(values):
                beam_settings, replay = split(values)
                _validate_replay(replay, repo, name)
                beam = add_beam(beam_settings)
                jobs = _replay_jobs(values, beam['jobs'], name)
                field['settings'] = {key: value for key, value in replay.items() if key in FIELD_KEYS}
                field['settings'].update({'phase-space': PLACEHOLDER + beam['name'], 'jobs': str(jobs),
                                          'events': ''})
            else:
                if values.get('source-model') == 'phase-space':
                    raise ValueError(f'{name}: in a run that generates its beam, every field uses a new beam '
                                     'or a direct source; saved phase-space files stay on this computer')
                jobs, threads = _fixed_jobs(values, repo, name)
                chain_fields.append(dict(name=name, jobs=jobs, threads=threads))
                continue
            chain_fields.append(dict(name=name, jobs=jobs, threads=_threads(values)))
        plan['settings'] = stage_inputs(common, output)
        replay = dict(type='plan', plan=plan)
    else:
        from .multifield import resolve_settings
        values = resolve_settings(request['settings'], repo)
        if not is_chain(values):
            raise ValueError('Select New beam as the beam input')
        beam_settings, settings = check(values, repo)
        beam = add_beam(beam_settings)
        jobs = _replay_jobs(values, beam['jobs'], 'Replay')
        settings.update({'phase-space': PLACEHOLDER + beam['name'], 'jobs': str(jobs), 'events': ''})
        settings.pop('output', None)
        replay = dict(type='single', settings=stage_inputs(settings, output))
        chain_fields.append(dict(name='Replay', jobs=jobs, threads=_threads(values)))
    from minibeam.cluster import lock_sha256
    chain = dict(schema_version=1, kind='beam_then_replay', status='prepared', prepared_root=str(output),
                 created_at=datetime.now(timezone.utc).isoformat(), beams=beams, replay=replay,
                 fields=chain_fields, requirements_sha256=lock_sha256())
    _write(output/'chain.json', chain)
    from minibeam.cluster import write_bundle
    return write_bundle(output)


def _fixed_jobs(values, repo, name):
    """A direct-source field in a chained plan needs a job count known before transport."""
    import argparse as _argparse
    from .workflow import arguments, configuration_tokens, normalize, validate
    parser = _argparse.ArgumentParser()
    arguments(parser)
    try:
        args = normalize(parser.parse_args(configuration_tokens(values, repo)))
    except SystemExit:
        raise ValueError(f'{name}: invalid simulation settings') from None
    validate(args)
    if args.jobs == 'auto':
        raise ValueError(f'{name}: set an explicit number of jobs')
    return int(args.jobs), int(args.threads)


def _threads(values):
    return int(values.get('replay-threads') or 1)


def _write(path, data):
    from minibeam.io.phase_space_cache import write_json
    write_json(path, data)


def read(run):
    return json.loads((Path(run)/'chain.json').read_text())


def predicted_jobs(chain):
    """The replay job folders, relative to the run, known before the beams exist."""
    if chain['replay']['type'] == 'single':
        return [f'campaign/job{index:04d}' for index in range(1, chain['fields'][0]['jobs'] + 1)]
    return [f'field-{number:02d}/campaign/job{index:04d}'
            for number, field in enumerate(chain['fields'], 1) for index in range(1, field['jobs'] + 1)]


def resolved_replay(run, chain):
    """The replay request with each beam and staged input replaced by its path here."""
    run = Path(run).resolve()
    paths = {}
    for beam in chain['beams']:
        entry = beam.get('library') and Path(beam['library'])
        if not entry or not (entry/'index.json').is_file():
            raise RuntimeError(f'{beam["name"]} has not been generated yet')
        paths[PLACEHOLDER + beam['name']] = str(entry/check_entry(entry)['phase_space'])
    def resolve(values):
        result = dict(values)
        for key, value in values.items():
            if isinstance(value, str) and value in paths:
                result[key] = paths[value]
            elif isinstance(value, str) and value.startswith('inputs/'):
                result[key] = str(run/value)
        return result
    replay = deepcopy(chain['replay'])
    if replay['type'] == 'single':
        replay['settings'] = resolve(replay['settings'])
    else:
        replay['plan']['settings'] = resolve(replay['plan']['settings'])
        for field in replay['plan']['fields']:
            field['settings'] = resolve(field.get('settings', {}))
    return replay


# Cluster stages -------------------------------------------------------------

def finish_beams(run, library=None, workers=None):
    """Merge (or, with workers, run) each beam not yet in the library, then register it."""
    from minibeam.cluster import _finish, _read
    run = Path(run).resolve()
    chain = read(run)
    for beam in chain['beams']:
        entry = find_beam(beam, library)
        if entry is None:
            folder = run/beam['folder']
            _finish(folder, _read(folder/'run.json'), [folder], workers)
            entry = register(folder, beam['key'], beam['settings'], library, beam.get('identity'))
            # The library now holds the merged beam: drop the run's copies of the particles.
            for path in [*folder.glob('*.root'), *folder.glob('campaign/job*/output/*.root')]:
                path.unlink()
            print(f'{beam["name"]}: added to the beam library as {entry}', flush=True)
        else:
            index = check_entry(entry)
            found = index.get('histories') or index.get('events')
            more = (f' ({found:,} histories; {beam["histories"]:,} requested)'
                    if found and beam.get('histories') and found != beam['histories'] else '')
            print(f'{beam["name"]}: reusing {entry} from the beam library{more}', flush=True)
        beam['library'] = str(entry)
    _write(run/'chain.json', chain)
    return chain


def prepare_replay(run, repo=REPO, library=None, chain=None):
    """Bridge step: once the beams exist, prepare the replay jobs next to chain.json."""
    run = Path(run).resolve()
    chain = chain or finish_beams(run, library)
    if (run/'run.json').is_file():
        print('The replay is already prepared.', flush=True)
        return chain
    replay = resolved_replay(run, chain)
    if replay['type'] == 'single':
        from .workflow import configuration_tokens
        command = [sys.executable, str(Path(repo)/'simulations/electronflash.py'),
                   *configuration_tokens(replay['settings'], repo, run), '--prepare-only']
    else:
        plan_path = run/'replay-plan.json'
        _write(plan_path, replay['plan'])
        command = [sys.executable, str(Path(repo)/'simulations/multifield.py'), '--plan', str(plan_path),
                   '--output', str(run), '--prepare-only']
    _run(command, repo)
    from minibeam.cluster import _jobs, _load
    _, _, units = _load(run)
    if _jobs(run, units) != predicted_jobs(chain):
        raise RuntimeError('The replay was split differently from the plan; it was not started. '
                           'Prepare the run again.')
    chain['status'] = 'replay prepared'
    _write(run/'chain.json', chain)
    return chain


def run_here(run, workers=1, repo=REPO, library=None):
    """No Slurm: generate (or reuse) the beams, then run the replay, in this terminal."""
    from minibeam import cluster
    run = Path(run).resolve()
    cluster.verify_beams(run)
    prepare_replay(run, repo, library, finish_beams(run, library, workers))
    cluster.run_here(run, workers)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--settings', type=Path, help='single-run settings with beam-input new-beam')
    source.add_argument('--settings-json', help='the same settings as a JSON text (used by the desktop app)')
    source.add_argument('--plan', type=Path, help='multiple-field plan; fields may use beam-input new-beam')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--repo', type=Path, default=REPO)
    parser.add_argument('--prepare-only', action='store_true',
                        help='prepare for a cluster or shared machine; finish with efsim-run')
    parser.add_argument('--job-workers', type=int, default=1)
    args = parser.parse_args(argv)
    if args.plan:
        request = dict(plan=json.loads(args.plan.read_text()))
    elif args.settings_json:
        request = dict(settings=json.loads(args.settings_json))
    else:
        request = dict(settings=json.loads(args.settings.read_text()))
    bundle = prepare(request, args.repo, args.output)
    if args.prepare_only:
        print(f'Prepared {len(read(args.output)["beams"])} beam(s) and the replay: {args.output.resolve()}',
              flush=True)
        print(f'Next steps: {bundle["readme"]}', flush=True)
        return
    run_here(args.output, args.job_workers, args.repo)


if __name__ == '__main__':
    main()
