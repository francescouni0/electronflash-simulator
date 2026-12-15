"""OpenGATE-owned split, run, retry and merge, with simulator provenance.

No transport scheduler or dose/ROOT merger is implemented here. The only
post-split source adaptation assigns exact, contiguous replay ranges to the
counts already allocated by Gate, avoiding its padded automatic lane offsets.
"""
import argparse
import ast
from collections import Counter
from contextlib import contextmanager
from datetime import datetime
import hashlib
import importlib.metadata
import inspect
import json
import math
import os
from pathlib import Path
import shutil
import signal
import socket
import threading
import time

from minibeam import platforms
from minibeam.io.runs import fingerprint

MAX_WORKER_RETRIES = 2

def api():
    try:
        from opengate import jobs
        from opengate.managers import create_sim_from_json
        from opengate.serialization import dump_json, load_json
    except ImportError as error:
        raise RuntimeError('This interpreter has no native OpenGATE jobs API. '
                           'Select .venv/native-jobs/bin/python or explicitly set Jobs to 1.') from error
    return jobs, create_sim_from_json, dump_json, load_json


def environment(jobs):
    return _environment(Path(jobs.__file__).parent, jobs.__file__)


def installed_environment():
    """environment() of the installed OpenGATE, read from its files without importing it.

    Importing OpenGATE loads Geant4 and Qt, which need a recent processor;
    cluster login nodes are often virtual machines that cannot run them, yet
    efsim-run submit checks the installation there.
    """
    import importlib.util
    spec = importlib.util.find_spec('opengate')
    if spec is None or not spec.submodule_search_locations:
        raise RuntimeError('OpenGATE is not installed in this environment. Install electronFLASH with '
                           'scripts/install.sh.')
    package = Path(next(iter(spec.submodule_search_locations)))
    return _environment(package, package/'jobs.py')


def _environment(package, jobs_file):
    files = ('sources/base.py', 'sources/phspsources.py', 'actors/actoroutput.py',
             'actors/dataitems.py', 'coordinators.py', 'rootio.py')
    return dict(opengate=importlib.metadata.version('opengate'),
                core=importlib.metadata.version('opengate-core'),
                jobs_sha256=fingerprint(jobs_file)['sha256'],
                implementation_sha256={name:fingerprint(package/name)['sha256']
                                       for name in files if (package/name).is_file()})


def same_environment(current, saved):
    # Existing campaigns did not record implementation_sha256. Preserve their
    # original version/jobs.py contract; new campaigns check the extra files.
    return all(current.get(key) == value for key, value in saved.items())


@contextmanager
def native_pool_batches(jobs):
    """Fix one verified upstream batching call, leaving Gate's scheduler intact.

    Python Pool.map batches jobs by default. maxtasksperchild=1 then counts a
    batch, not a simulation, and Gate can initialize repeatedly in one process.
    The pinned native function needs only map(..., chunksize=1). Rebind that
    exact function for this call rather than changing the installed environment
    or patching generic multiprocessing behavior.
    """
    if not hasattr(jobs, '__file__'):
        # Lightweight jobs API fixtures used by non-transport tests.
        yield
        return
    original = jobs._run_job_folders_in_local_pool
    tree = ast.parse(inspect.getsource(original))
    digest = hashlib.sha256(ast.dump(tree.body[0],include_attributes=False).encode()).hexdigest()
    if digest == '608a56de4d933459db4e4a2984eb4602130fec0106cd6f8913366b9f40c49d07':
        yield
        return
    if digest != '60ef7584d72c5e3e4c1283b0abe0939537e86ee13c8d548554b319cf96517c9a':
        raise RuntimeError('Unverified native OpenGATE pool implementation; use the pinned native-jobs environment')
    call = next(node for node in ast.walk(tree)
                if isinstance(node,ast.Call) and isinstance(node.func,ast.Attribute) and node.func.attr=='map')
    call.keywords.append(ast.keyword(arg='chunksize',value=ast.Constant(value=1)))
    ast.fix_missing_locations(tree)
    ast.increment_lineno(tree,original.__code__.co_firstlineno-1)
    namespace = dict(original.__globals__)
    exec(compile(tree,original.__code__.co_filename,'exec'),namespace)
    jobs._run_job_folders_in_local_pool = namespace[original.__name__]
    try:
        yield
    finally:
        jobs._run_job_folders_in_local_pool = original


def job_count(value):
    if value == 'auto':
        return value
    try:
        return int(value)
    except ValueError:
        raise argparse.ArgumentTypeError('Jobs must be auto or a positive integer') from None


def automatic_jobs(target, events, threads, workers=1):
    """Keep the partition and child seeds independent of the worker limit."""
    if workers < 1:
        raise ValueError('Simultaneous jobs must be positive')
    if events is None:
        return 'auto'  # Replay-all needs the validated forward count.
    chunk = {'beam': 10_000_000, 'water': 1_000_000, 'ct': 250_000}[target]
    jobs = (events + chunk - 1) // chunk
    return max(1, min(events // max(threads, 1), 128, jobs))


def resolve_automatic_jobs(args, events, threads):
    """Resolve auto once the event count is known, including replay-all."""
    args.jobs = automatic_jobs(args.target, events, threads, args.job_workers)
    if args.jobs != 'auto':
        args.job_workers = min(args.job_workers, args.jobs)


def validate_options(args):
    if args.jobs == 'auto':
        if args.job_workers < 1:
            raise ValueError('Simultaneous jobs must be positive')
        return
    if args.jobs < 1 or args.job_workers < 1 or args.job_workers > args.jobs:
        raise ValueError('Native jobs must be positive; simultaneous jobs must be between 1 and jobs')
    if args.events is not None and args.jobs > args.events:
        raise ValueError('Each native job needs at least one event')
    if args.jobs>1 and args.source_model=='phase-space' and args.events is not None and args.events<args.jobs*args.replay_threads:
        raise ValueError('Each replay job needs at least one record per thread; reduce jobs or replay threads')


def configure_replay(campaign, expected, jobs_api):
    """Use Gate-assigned counts; change only entry_start in each child source.

    Each child uses the explicit starts corresponding to Gate's quotient and
    remainder distribution over worker threads. No records are skipped,
    repeated or selected randomly, including when a count is not divisible.
    """
    _, create_sim, dump_json, load_json = jobs_api
    campaign = Path(campaign)
    with (campaign/'jobs_manifest.json').open() as stream:
        manifest = load_json(stream)
    offset = 0
    ranges = []
    for job in sorted(manifest['jobs'], key=lambda item: item['job_index']):
        folder = campaign/job['folder_name']
        child = create_sim(folder/'simulation.json')
        sources = list(child.source_manager.sources.values())
        if len(sources) != 1:
            raise ValueError('Exact replay allocation requires one phase-space source')
        source = sources[0]
        counts = source.number_of_primaries
        count = int(sum(counts)) if hasattr(counts, '__iter__') else int(counts)
        threads = child.number_of_threads
        quotient, remainder = divmod(count, threads)
        if count < threads:
            raise ValueError('Replay jobs need at least one record per thread; reduce jobs or replay threads')
        starts = [offset + index*quotient + min(index, remainder) for index in range(threads)]
        source.entry_start = starts if child.multithreaded else starts[0]
        # Loading resolves the input paths. Gate's writer retains these paths
        # and the child simulation directory; no source ROOT data is copied.
        with (folder/'simulation.json').open('w') as stream:
            dump_json(child.to_dictionary(), stream)
        ranges.append(dict(job=job['folder_name'], start=offset, records=count, thread_starts=starts))
        offset += count
    if offset != expected:
        raise ValueError(f'Native replay split allocated {offset} records; expected {expected}')
    return ranges


def campaign_files(campaign):
    """Protect the small serialized configurations used by retries."""
    paths = [*Path(campaign).glob('simulation*.json'),
             *Path(campaign).glob('job*/simulation.json'), *Path(campaign).glob('job*/job_metadata.json')]
    result = {str(path.relative_to(campaign)): fingerprint(path)['sha256'] for path in sorted(paths)}
    manifest = json.loads((Path(campaign)/'jobs_manifest.json').read_text())
    manifest.pop('merges', None)  # Gate appends merge history to this manifest.
    result['jobs_manifest.json'] = hashlib.sha256(json.dumps(manifest, sort_keys=True).encode()).hexdigest()
    return result


def campaign_inputs(campaign):
    """Check linked inputs without scanning multi-gigabyte ROOT payloads."""
    result = {}
    for path in Path(campaign).glob('job*/job_metadata.json'):
        for name in json.loads(path.read_text()).get('input_files', []):
            target = (path.parent/name).resolve(strict=True)
            stat = target.stat()
            result[str(target)] = dict(bytes=stat.st_size, mtime_ns=stat.st_mtime_ns,
                                       device=stat.st_dev, inode=stat.st_ino)
    return result


SAMPLED_BYTES = 16 * 1024**2


def _content_identity(path):
    """Size and SHA-256. Above 256 MiB, hash the first and last 16 MiB with the size."""
    size = path.stat().st_size
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        if size <= 16 * SAMPLED_BYTES:
            for block in iter(lambda: stream.read(1024**2), b''):
                digest.update(block)
            return dict(bytes=size, sha256=digest.hexdigest(), sampled=False)
        digest.update(stream.read(SAMPLED_BYTES))
        stream.seek(size - SAMPLED_BYTES)
        digest.update(stream.read(SAMPLED_BYTES))
        digest.update(str(size).encode())
    return dict(bytes=size, sha256=digest.hexdigest(), sampled=True)


def portable_inputs(output, campaign):
    """Input identities that survive copying the run folder to another machine."""
    output = Path(output).resolve()
    result = {}
    for path in sorted(Path(campaign).glob('job*/job_metadata.json')):
        for name in json.loads(path.read_text()).get('input_files', []):
            target = (path.parent/name).resolve(strict=True)
            if not target.is_relative_to(output):
                raise ValueError(f'Input {name} of {path.parent.name} lies outside the run folder')
            key = target.relative_to(output).as_posix()
            if key not in result:
                result[key] = _content_identity(target)
    return result


def stage_external_inputs(output, campaign):
    """Make a campaign self-contained: inputs outside the run folder are copied
    once into <run>/inputs, and every job links to them by a relative path."""
    output = Path(output).resolve()
    folders, staged = {}, {}
    for link in sorted(Path(campaign).glob('job*/*')):
        if not link.is_symlink():
            continue
        target = link.resolve(strict=True)
        if not target.is_relative_to(output):
            if target not in staged:
                # One subfolder per source folder keeps .mhd/.raw pairs together.
                folder = folders.setdefault(target.parent, output/'inputs'/str(len(folders) + 1))
                folder.mkdir(parents=True, exist_ok=True)
                destination = folder/target.name
                if not destination.exists():
                    try:
                        os.link(target, destination)
                    except OSError:
                        shutil.copy2(target, destination)
                staged[target] = destination
            target = staged[target]
        relative = os.path.relpath(target, link.parent.resolve())
        if os.readlink(link) != relative:
            link.unlink()
            link.symlink_to(relative)
    return {str(source): str(copy.relative_to(output)) for source, copy in staged.items()}


def _configuration_paths(campaign):
    """The serialized configurations that campaign_files protects."""
    campaign = Path(campaign)
    return sorted([*campaign.glob('simulation*.json'), *campaign.glob('job*/simulation.json'),
                   *campaign.glob('job*/job_metadata.json'), campaign/'jobs_manifest.json'])


def _relocated(value, old, new):
    """Move absolute paths inside the run folder old to the same place under new."""
    old, new = Path(old), Path(new)
    if isinstance(value, dict):
        if set(value) == {'__pathlib_path__'}:
            parts = value['__pathlib_path__']
            path = Path(*parts) if parts else None
            if path is not None and path.is_absolute() and path.is_relative_to(old):
                return {'__pathlib_path__': list((new/path.relative_to(old)).parts)}
            return value
        return {key: _relocated(item, old, new) for key, item in value.items()}
    if isinstance(value, list):
        return [_relocated(item, old, new) for item in value]
    if isinstance(value, str) and value.startswith('/') and Path(value).is_relative_to(old):
        return str(new/Path(value).relative_to(old))
    return value


PLACEHOLDER_ROOT = Path('/__electronflash_run__')


def portable_configuration(campaign, root):
    """Configuration hashes that ignore where the run folder is."""
    result = {}
    for path in _configuration_paths(campaign):
        data = json.loads(path.read_text())
        if path.name == 'jobs_manifest.json':
            data.pop('merges', None)
        data = _relocated(data, root, PLACEHOLDER_ROOT)
        result[path.relative_to(campaign).as_posix()] = hashlib.sha256(
            json.dumps(data, sort_keys=True).encode()).hexdigest()
    return result


def relocate(output):
    """Point a prepared campaign that was copied to a new folder at its new location.

    OpenGATE stores some input paths (such as a replayed phase space) as absolute
    paths. A prepared run records where it was made; after a copy, those paths
    are rewritten to the new folder once the configurations are proven unchanged.
    Returns True when the run was moved.
    """
    from minibeam.io.phase_space_cache import write_json
    output = Path(output).resolve()
    metadata = json.loads((output/'run.json').read_text())
    native = metadata['execution']['native_jobs']
    old = Path(native.get('prepared_root') or output)
    if old == output:
        return False
    campaign = output/native['campaign']
    if portable_configuration(campaign, old) != native.get('portable_configuration'):
        raise ValueError('The job configurations changed after preparation; prepare the run again')
    for path in _configuration_paths(campaign):
        data = _relocated(json.loads(path.read_text()), old, output)
        path.write_text(json.dumps(data, indent=4) + '\n')
    # Recorded inputs inside the run (such as the staged Body mask) move with it.
    metadata = _relocated(metadata, old, output)
    native = metadata['execution']['native_jobs']
    native['configuration_sha256'] = campaign_files(campaign)
    native['input_identities'] = campaign_inputs(campaign)
    native.setdefault('relocations', []).append(dict(source=str(old), destination=str(output)))
    native['prepared_root'] = str(output)
    write_json(output/'run.json', metadata)
    return True


def stage_body_mask(metadata, output):
    """Copy the Body mask into the run so prescription works after the run is moved.

    The recorded path stays absolute; relocate() rewrites it with the folder.
    """
    crop = metadata.get('body_scoring_crop') or {}
    mask = crop.get('mask')
    path = mask.get('path') if isinstance(mask, dict) else mask
    if not path or not Path(path).is_absolute() or not Path(path).is_file():
        return None
    destination = Path(output)/'inputs'/'body'/Path(path).name
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(path, destination)
    if isinstance(mask, dict):
        mask['path'] = str(destination)
    else:
        crop['mask'] = str(destination)
    return destination.relative_to(output).as_posix()


def _campaign_statuses(campaign):
    manifest = json.loads((Path(campaign)/'jobs_manifest.json').read_text())
    result = []
    for item in manifest['jobs']:
        path = Path(campaign)/item['folder_name']/'job_execution_status.json'
        if path.is_file():
            result.append((path, json.loads(path.read_text())))
    return result


def _process_uses_campaign(pid, campaign, proc=platforms.PROC):
    """True/False whether a worker writes this campaign's job.log; None if unknown."""
    return platforms.process_uses_campaign(pid, campaign, proc)


def cancel_campaign(campaign, jobs, require_inactive=False, proc=platforms.PROC):
    """Use native cancellation after checking local process identities.

    Stale submitted jobs have no worker to stop. Old recorded PIDs can belong
    to unrelated processes, so remove those stale references (preserving the
    original status files) before handing the campaign to native jobs_cancel.
    """
    from minibeam.io.phase_space_cache import write_json
    campaign = Path(campaign).resolve()
    entries = [(path, data) for path, data in _campaign_statuses(campaign)
               if data.get('status') in ('running', 'submitted')]
    if not entries:
        return None
    active = [pid for pid in platforms.list_pids(proc) if _process_uses_campaign(pid, campaign, proc) is True]
    if require_inactive and active:
        raise RuntimeError(f'Native campaign still has active workers: {active}; stop it before resuming')
    edits = []
    for path, data in entries:
        if data.get('hostname') not in (None, socket.gethostname()):
            raise RuntimeError('Cannot recover a native job recorded on another host automatically')
        pid = data.get('pid')
        if pid is not None:
            belongs = _process_uses_campaign(pid, campaign, proc)
            if belongs is None:
                raise RuntimeError(f'Cannot verify native worker PID {pid}; cancellation was not attempted')
            if not belongs:
                edits.append((path, data, 'pid'))
    backend_path = campaign/'jobs_backend_status.json'
    if backend_path.is_file():
        backend = json.loads(backend_path.read_text())
        pid = backend.get('campaign_process_pid')
        if pid is not None:
            # This app uses attached orchestration (PID is None). A live
            # external scheduler is outside this local recovery contract.
            if platforms.pid_exists(pid, proc):
                raise RuntimeError('An external native campaign controller may still be active; use its cancellation tool')
            edits.append((backend_path, backend, 'campaign_process_pid'))
    if edits:
        history = campaign/'recovery-history'/str(time.time_ns())
        for path, data, key in edits:
            archive = history/path.relative_to(campaign)
            archive.parent.mkdir(parents=True, exist_ok=True)
            write_json(archive, data)
            updated = dict(data)
            updated.pop(key, None)
            write_json(path, updated)
    return jobs.jobs_cancel(campaign)


def _process_info(pid, proc=platforms.PROC):
    """Process birth identity; a zombie has already stopped transport."""
    return platforms.process_info(pid, proc)


def dead_worker(campaign, known=None, proc=platforms.PROC):
    """Confirm worker death without treating a slow/native-GIL call as failure.

    Pool.map may otherwise wait forever after a native worker segfault. Read
    the running status again after checking its PID to exclude the normal
    completion race. Saved process birth identities also catch PID reuse.
    """
    if known is None:
        known = {}
    for path, data in _campaign_statuses(campaign):
        if data.get('status') != 'running' or data.get('hostname') not in (None,socket.gethostname()):
            continue
        pid = data.get('pid')
        if type(pid) is not int or pid <= 0:
            continue
        info = _process_info(pid,proc)
        belongs = _process_uses_campaign(pid,campaign,proc)
        key = (str(path),pid)
        if info is not None and not info['dead'] and belongs is True:
            known[key] = info['start_ticks']
            continue
        confirmed = info is not None and info['dead']
        if info is not None and not info['dead'] and belongs is False:
            confirmed = key in known and known[key] != info['start_ticks']
            if not confirmed and data.get('started_at'):
                try:
                    birth = platforms.birth_time(info, proc)
                    # /proc btime is rounded to seconds. Only use this fallback
                    # for a clearly newer, unrelated process, never a live job.
                    confirmed = birth > datetime.fromisoformat(data['started_at']).timestamp()+2
                except (OSError, ValueError, StopIteration):
                    pass
        if confirmed:
            current = json.loads(path.read_text())
            if current.get('status') == 'running' and current.get('pid') == pid:
                return path.parent.name
    return None


class _WorkerInterrupt(KeyboardInterrupt):
    """Unwind OpenGATE's pool after a confirmed worker exit."""


class _WorkerExited(RuntimeError):
    def __init__(self, job):
        super().__init__(f'Native worker {job} exited before completion')
        self.job = job


@contextmanager
def interruptible_campaign(campaign, jobs):
    """Let native pool cleanup handle GUI SIGTERM like terminal Control-C."""
    handlers = {}
    reason = []
    armed = threading.Event()
    worker_signal = getattr(signal, 'SIGUSR1', None)

    def interrupted(signum, frame):
        if signum == worker_signal and reason:
            raise _WorkerInterrupt()
        raise KeyboardInterrupt('Native campaign stopped')

    if threading.current_thread() is threading.main_thread():
        handlers[signal.SIGTERM] = signal.signal(signal.SIGTERM, interrupted)
        if worker_signal is not None:
            handlers[worker_signal] = signal.signal(worker_signal, interrupted)
        armed.set()

    def interrupt_dead_worker(name):
        if armed.is_set() and not reason:
            reason.append(name)
            print(f'Native worker {name} exited before completion; closing the pool.', flush=True)
            # Wake Pool.map without treating a user Stop as a retry request.
            os.kill(os.getpid(), worker_signal)

    try:
        yield interrupt_dead_worker if worker_signal in handlers else None
    except _WorkerInterrupt as error:
        # OpenGATE has already terminated and joined its old pool.
        cancel_campaign(campaign, jobs, require_inactive=True)
        raise _WorkerExited(reason[0]) from error
    except KeyboardInterrupt as error:
        cancel_campaign(campaign, jobs)
        raise RuntimeError('Native campaign stopped; completed jobs were preserved and unfinished jobs can be resumed') from error
    finally:
        armed.clear()
        for signum, previous in handlers.items():
            signal.signal(signum, previous)


def _explicit_empty_phase_output(folder, filename='phase_space.root', actor='PhaseSpace'):
    path = Path(folder)/filename
    sidecar = path.with_name(f'{path.stem}-{actor}-metadata.json')
    empty = json.loads(sidecar.read_text()) if sidecar.is_file() else {}
    return (empty.get('metadata_version') == 1
            and empty.get('actor_name') == actor
            and empty.get('actor_type') == 'PhaseSpaceActor'
            and empty.get('actor_output_name') == 'root_output'
            and empty.get('expected_on_disk') is True
            and empty.get('root_file_written') is False
            and type(empty.get('number_of_entries')) is int
            and empty['number_of_entries'] == 0
            and empty.get('trees') == []
            and empty.get('merge_sources') == []
            and Path(empty.get('root_output_path','')).resolve() == path.resolve())


def _empty_phase_campaign(folder, expected_events, filename='phase_space.root', actor='PhaseSpace'):
    """Native merging of entirely empty ROOT contributions has no tree."""
    campaign = Path(folder)/'campaign'
    if not (campaign/'jobs_manifest.json').is_file():
        return False
    manifest = json.loads((campaign/'jobs_manifest.json').read_text())
    entries = _campaign_statuses(campaign)
    if not entries or len(entries) != len(manifest['jobs']):
        return False
    total = 0
    for path, data in entries:
        output = path.parent/'output'
        if data.get('status') != 'completed' or not _explicit_empty_phase_output(output, filename, actor):
            return False
        stats = json.loads((output/'stats.json').read_text())
        count = stats['events']['value']
        if type(count) not in (int,float) or not math.isfinite(count) or count < 0:
            return False
        total += count
    return total == expected_events


def check_outputs(folder, metadata):
    """Read bounded output headers; never scan a large ROOT particle payload."""
    folder = Path(folder)
    stats = json.loads((folder/'stats.json').read_text())
    events = stats['events']['value']
    if type(events) not in (int, float) or not math.isfinite(events) or events < 0 or int(events) != events:
        raise ValueError('Invalid saved event count')
    if metadata.get('kind') == 'beam_phase_space':
        import uproot
        planes = metadata.get('geometry', {}).get('phase_space_planes') or [
            dict(filename='phase_space.root', actor='PhaseSpace')]
        for plane in planes:
            filename, actor = plane['filename'], plane['actor']
            path = folder/filename
            if not path.exists() and (_explicit_empty_phase_output(folder, filename, actor)
                                      or _empty_phase_campaign(folder, events, filename, actor)):
                continue
            with path.open('rb') as stream, uproot.open(stream) as root:
                if root.file.fEND > path.stat().st_size:
                    raise ValueError(f'{filename} is truncated')
                if (not any(hasattr(value, 'num_entries') for value in root.values())
                        and not _empty_phase_campaign(folder, events, filename, actor)):
                    raise ValueError(f'{filename} has no scored particle tree')
    elif metadata.get('kind') in ('ct_replay','ct_direct','water_box','slab'):
        from .resume import check_outputs as check_dose
        check_dose(folder, 'ct' if metadata.get('kind') in ('ct_replay','ct_direct') else 'water')
    return events


def check_completed_jobs(campaign, metadata):
    total = 0
    completed = 0
    for path, data in _campaign_statuses(campaign):
        if data.get('status') != 'completed':
            continue
        try:
            total += check_outputs(path.parent/'output', metadata)
            completed += 1
        except (OSError, ValueError, KeyError, RuntimeError) as error:
            raise RuntimeError(f'Completed native job {path.parent.name} has missing or damaged outputs; '
                               'its files were preserved. Repair that job with OpenGATE before merging.') from error
    return completed, total


@contextmanager
def local_root_merge():
    """Use Uproot's direct local reader only during Gate's synchronous merge.

    The default fsspec queue can stall on multi-basket Geant4 trees. Restore
    file-like reader support before validation, including on cancellation.
    """
    import uproot
    defaults = uproot.open.defaults
    previous = defaults['handler']
    try:
        defaults['handler'] = uproot.source.file.MultithreadedFileSource
        yield
    finally:
        defaults['handler'] = previous


@contextmanager
def progress(jobs, campaign, on_dead=None):
    """Report native campaign progress to the GUI's existing stdout monitor."""
    stop = threading.Event()
    known = {}

    def report():
        while not stop.is_set():
            try:
                status = jobs.jobs_status(campaign, check_inputs=False)
                counts = status.get('execution_counts', {})
                fraction = status.get('progress', {}).get('fraction')
                percent = '' if fraction is None else f' · {fraction:.1%}'
                print(f"Native jobs: {counts.get('completed', 0)}/{status['number_of_jobs']} complete"
                      f" · {counts.get('running', 0)} running · {counts.get('failed', 0)} failed{percent}", flush=True)
                if on_dead is not None:
                    failed = dead_worker(campaign,known)
                    if failed:
                        on_dead(failed)
                        return
            except (OSError, ValueError, KeyError):
                # Native status files may be replaced while a worker updates.
                pass
            stop.wait(5)

    worker = threading.Thread(target=report, daemon=True)
    worker.start()
    try:
        yield
    finally:
        stop.set()
        worker.join(timeout=2)


def run_campaign(campaign, workers, jobs, metadata=None, on_dead=None):
    print(f'Native campaign: {campaign}\nPer-job transport logs: {campaign}/job*/job.log', flush=True)
    if metadata is not None:
        check_completed_jobs(campaign, metadata)
    with progress(jobs, campaign, on_dead):
        # Keep the native orchestration attached to the launcher so GUI Stop
        # reaches its process group. Native retry skips completed child jobs.
        with native_pool_batches(jobs):
            jobs.jobs_run(campaign, backend='local_pool', number_of_workers=workers,
                          detach=False, force_rerun_completed=False)
    status = jobs.jobs_status(campaign, check_inputs=False)
    if status.get('execution_counts', {}).get('completed', 0) != status['number_of_jobs']:
        raise RuntimeError(f'Native jobs are incomplete. Saved jobs are preserved in {campaign}; '
                           'use Resume native jobs to retry and merge. Inspect job*/job.log.')
    if metadata is not None:
        completed, total = check_completed_jobs(campaign, metadata)
        expected = metadata['run']['events']
        count = metadata['execution']['native_jobs']['number_of_jobs']
        if total != expected or completed != count:
            raise RuntimeError(f'Refusing to merge {completed}/{count} jobs with {total}/{expected} events')


def run_recoverable_campaign(campaign, workers, jobs, metadata, merge):
    """Retry confirmed worker exits with a per-job limit and the saved configuration."""
    retries = Counter()
    while True:
        try:
            with interruptible_campaign(campaign, jobs) as on_dead:
                run_campaign(campaign, workers, jobs, metadata, on_dead)
                print('All jobs complete. Merging outputs…', flush=True)
                with local_root_merge():
                    merge()
                if metadata.get('kind'):
                    check_outputs(campaign.parent, metadata)
            return
        except _WorkerExited as error:
            job = campaign / error.job
            archive = campaign / 'recovery-history' / str(time.time_ns()) / error.job
            archive.mkdir(parents=True)
            for name in ('job.log', 'job_progress.json', 'job_execution_status.json'):
                path = job / name
                if path.is_file():
                    shutil.copy2(path, archive / name)
            for path, state in _campaign_statuses(campaign):
                partial = path.parent / 'output'
                if state.get('status') != 'completed' and partial.exists():
                    saved_output = archive.parent / path.parent.name / 'output'
                    saved_output.parent.mkdir(exist_ok=True)
                    partial.rename(saved_output)
            if retries[error.job] >= MAX_WORKER_RETRIES:
                raise RuntimeError(f'Native worker {error.job} still exited after {retries[error.job]} automatic retries. '
                                   f'Completed jobs were preserved. Inspect {archive}.') from error
            retries[error.job] += 1
            print(f'Retrying unfinished native jobs after {error.job} exited '
                  f'(retry {retries[error.job]}/{MAX_WORKER_RETRIES}). '
                  f'Crash files saved in {archive}.', flush=True)


def _split(simulation, metadata, output, count, workers):
    """Write the native campaign and its identities; no transport runs here."""
    jobs_api = api()
    jobs = jobs_api[0]
    output = Path(output).resolve()
    campaign = output/'campaign'
    if metadata['run']['events'] < count:
        raise ValueError('Each native job needs at least one event')
    if metadata['run'].get('event_units')=='replayed particle records' and metadata['run']['events']<count*simulation.number_of_threads:
        raise ValueError('Each replay job needs at least one record per thread; reduce jobs or replay threads')
    execution = metadata.setdefault('execution', {})
    execution.update(native_jobs=dict(number_of_jobs=count, workers=workers,
                     threads_per_job=simulation.number_of_threads, campaign='campaign',
                     environment=environment(jobs),pool_map_chunksize=1))
    controller = jobs.SplitRunMergeController(simulation, campaign_dir=campaign,
                                              backend='local_pool', cleanup=False)
    controller.split(number_of_jobs=count, link_files=True)
    if metadata.get('run', {}).get('event_units') == 'replayed particle records':
        execution['native_jobs']['replay_ranges'] = configure_replay(campaign, metadata['run']['events'], jobs_api)
    execution['native_jobs']['configuration_sha256'] = campaign_files(campaign)
    execution['native_jobs']['input_identities'] = campaign_inputs(campaign)
    return jobs, campaign, controller


def execute(simulation, metadata, output, count, workers):
    jobs, campaign, controller = _split(simulation, metadata, output, count, workers)
    from minibeam.io.phase_space_cache import write_json
    write_json(Path(output).resolve()/'run.json', metadata)
    # Keep child outputs so a merge error can be retried without transport.
    run_recoverable_campaign(campaign, workers, jobs, metadata, controller.merge)


def prepare(simulation, metadata, output, count, workers):
    """Split into native jobs without running them, as a folder that can be
    copied to a cluster or shared machine and finished with efsim-run."""
    output = Path(output).resolve()
    _, campaign, _ = _split(simulation, metadata, output, count, workers)
    native = metadata['execution']['native_jobs']
    native['staged_inputs'] = stage_external_inputs(output, campaign)
    native['input_identities'] = campaign_inputs(campaign)
    native['portable_inputs'] = portable_inputs(output, campaign)
    native['prepared_root'] = str(output)
    native['portable_configuration'] = portable_configuration(campaign, output)
    # A multiple-field plan applies its prescription after summation, so always keep the mask.
    native['staged_body_mask'] = stage_body_mask(metadata, output)
    metadata['status'] = 'prepared'
    from minibeam.io.phase_space_cache import write_json
    write_json(output/'run.json', metadata)
    from minibeam.cluster import write_bundle
    return write_bundle(output)


def incomplete_jobs(campaign):
    statuses = dict((path.parent.name, data.get('status')) for path, data in _campaign_statuses(campaign))
    manifest = json.loads((Path(campaign)/'jobs_manifest.json').read_text())
    return [item['folder_name'] for item in manifest['jobs']
            if statuses.get(item['folder_name']) != 'completed']


def resume(output, workers=1, merge_only=False):
    from minibeam.io.resources import ResourceRecorder
    from minibeam.io.runs import run_simulation
    from .resume import run_lock
    output = Path(output).expanduser().resolve()
    with run_lock(output):
        path = output/'run.json'
        metadata = json.loads(path.read_text())
        settings = metadata.get('execution', {}).get('native_jobs')
        if not settings or not settings.get('configuration_sha256'):
            raise ValueError('Select a run with a fully prepared native campaign')
        if metadata.get('status') == 'complete':
            try:
                actual = check_outputs(output, metadata)
                if actual != metadata['run']['events']:
                    raise ValueError('Merged event count differs from the requested count')
            except (OSError, ValueError, KeyError, RuntimeError):
                print('Merged output is missing or damaged; rebuilding it from preserved native jobs.',flush=True)
            else:
                print('This native campaign is already complete.'); return
        if workers < 1:
            raise ValueError('Simultaneous jobs must be positive')
        if workers > settings['number_of_jobs']:
            workers = settings['number_of_jobs']
            print(f'Limiting simultaneous jobs to the saved campaign size of {workers}.', flush=True)
        jobs = api()[0]
        if not same_environment(environment(jobs), settings['environment']):
            raise ValueError('Resume with the same OpenGATE/core/jobs implementation that prepared this campaign')
        campaign = output/settings['campaign']
        if campaign_files(campaign) != settings['configuration_sha256']:
            raise ValueError('Native campaign configurations changed; resume refused')
        if campaign_inputs(campaign) != settings['input_identities']:
            # A prepared bundle copied to another machine has new paths and inodes;
            # accept it when the relative paths and contents still match.
            portable = settings.get('portable_inputs')
            if not portable or portable_inputs(output, campaign) != portable:
                raise ValueError('Native campaign input files changed; resume refused')
        if merge_only:
            missing = incomplete_jobs(campaign)
            if missing:
                raise RuntimeError(f'{len(missing)} of {settings["number_of_jobs"]} jobs are not complete: '
                                   f'{", ".join(missing[:10])}{" …" if len(missing) > 10 else ""}. '
                                   'Run them first: efsim-run submit RUN on Slurm, or efsim-run run RUN.')
        metadata.pop('error', None)
        metadata.pop('process_returncode', None)
        settings['workers'] = workers
        settings['pool_map_chunksize'] = 1
        with ResourceRecorder(output/'resources.jsonl'):
            def transport():
                # GUI Stop and host interruption can leave unstarted jobs
                # submitted. Recover those only after proving workers absent.
                cancel_campaign(campaign, jobs, require_inactive=True)
                run_recoverable_campaign(campaign, workers, jobs, metadata,
                                         lambda: jobs.jobs_merge(campaign, to_path=output, execute=True))
            run_simulation(None, metadata, output, transport=transport)
        print('Completed:', output)


def resumable_fields(prepared, reused):
    """Keep interrupted native campaigns when the field configuration matches."""
    from .resume import normalized_command, read_report
    result = set()
    for field in prepared:
        if field['name'] in reused:
            continue
        folder = Path(field['output'])
        run = read_report(folder/'run.json', tolerate_damage=True) or {}
        native = run.get('execution', {}).get('native_jobs', {})
        if not native.get('configuration_sha256') or not (folder/'settings.json').is_file():
            continue
        saved = json.loads((folder/'settings.json').read_text())
        count = native.get('number_of_jobs')
        if count is not None and saved.get('jobs') == 'auto':
            # Replay-all was sized only after reading the forward records.
            saved['jobs'] = count
        current = normalized_command(field, saved_jobs=count)
        saved.setdefault('ct_egg_enclosure', 'off')
        saved.setdefault('phase_space_x_planes_mm', None)
        saved.setdefault('phase_space_y_planes_mm', None)
        for key in ('output', 'job_workers'):
            saved.pop(key, None)
        if json.dumps(saved, sort_keys=True, default=str) == json.dumps(current, sort_keys=True, default=str):
            result.add(field['name'])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('resume', 'status'))
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--job-workers', type=int, default=1)
    args = parser.parse_args()
    if args.action == 'resume':
        resume(args.output, args.job_workers)
    else:
        print(json.dumps(api()[0].jobs_status(args.output/'campaign', check_inputs=False), indent=2, default=str))


if __name__ == '__main__':
    main()
