#!/usr/bin/env python3
"""Compare bounded native-job profiles on synthetic inputs, never production data.

Profiles run sequentially with identical event totals and seed. Per-job transport
durations help distinguish transport from CT/material/startup and merge overhead.
Short samples may be startup-limited; these measurements do not establish an
optimal configuration or long-run workstation stability.
"""
import argparse
import csv
from datetime import datetime, timezone
import importlib.metadata
import json
import math
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'src'))

from minibeam.io.phase_space_cache import write_json
from minibeam.io.resources import ResourceRecorder

PROFILE_TIMEOUT_SECONDS = 180
SEED = 20261102
CSV_COLUMNS = (
    'profile', 'workers', 'threads', 'total_transport_threads', 'events',
    'actual_events', 'status', 'returncode', 'timed_out', 'wall_seconds',
    'completed_child_events', 'transport_seconds_sum', 'transport_seconds_max',
    'peak_tree_rss_bytes', 'minimum_mem_available_bytes', 'short_transport_sample',
)


def profiles(tokens):
    result = []
    for token in tokens:
        for value in token.split(','):
            parts = value.lower().split('x')
            if len(parts) != 2 or not all(part.isdigit() and int(part)>0 for part in parts):
                raise ValueError('Profiles use positive workers x threads, for example 2x4')
            workers, threads = map(int, parts)
            name = f'{workers}x{threads}'
            if any(item['profile']==name for item in result):
                raise ValueError(f'Duplicate profile: {name}')
            result.append(dict(profile=name, workers=workers, threads=threads,
                               total_transport_threads=workers*threads))
    return result


def synthetic_ct(folder):
    import numpy as np
    import SimpleITK as sitk
    folder.mkdir()
    image = sitk.GetImageFromArray(np.zeros((64,64,64), dtype=np.int16))
    image.SetSpacing([.5,.5,.5])
    image.SetOrigin([-15.75,-15.75,-15.75])
    body = sitk.GetImageFromArray(np.ones((64,64,64), dtype=np.uint8))
    body.CopyInformation(image)
    ct_path, body_path = folder/'ct.mha', folder/'body.mha'
    sitk.WriteImage(image, str(ct_path))
    sitk.WriteImage(body, str(body_path))
    return ct_path, body_path


def command_for(args, profile, output, fixture):
    command = [sys.executable, str(ROOT/'simulations/electronflash.py'),
               '--source-model', 'full-machine' if args.workload=='beam' else 'exit-disc',
               '--target', 'beam' if args.workload=='beam' else 'ct',
               '--applicator-mm', '10', '--field-mode', 'open',
               '--events', str(args.events), '--seed', str(SEED),
               '--jobs', str(args.jobs), '--job-workers', str(profile['workers']),
               '--threads', str(profile['threads']), '--output', str(output)]
    if args.workload=='beam':
        command += ['--energy-mev', '9', '--geometry-profile', 'reference']
    else:
        ct, body = fixture
        command += ['--ct', str(ct), '--body-mask', str(body),
                    '--ct-voxel-mm', '.5', '.5', '.5', '--dose-spacing-mm', '1', '1', '1',
                    '--ct-region', 'full', '--ct-positioning', 'mouse', '--beam-direction=+y']
    return command


def stop_owned_group(process):
    """Only terminate the new session created for this benchmark subprocess."""
    try:
        os.killpg(process.pid, signal.SIGTERM)
    except ProcessLookupError:
        return
    try:
        process.wait(timeout=5)
    except subprocess.TimeoutExpired:
        pass
    # The parent can exit before a stubborn child; signal its original group.
    try:
        os.killpg(process.pid, signal.SIGKILL)
    except ProcessLookupError:
        pass
    process.wait()


def read_json(path):
    try:
        return json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return {}


def duration_seconds(stats):
    """Convert wall-clock actor duration with explicit units; never infer them."""
    duration = stats.get('duration', {})
    scales = {'s':1., 'ms':1e-3, 'us':1e-6, 'µs':1e-6, 'ns':1e-9, 'ps':1e-12}
    if duration.get('unit') not in scales:
        return None
    value = duration.get('value')
    if isinstance(value, bool) or not isinstance(value, (int,float)) or not math.isfinite(value) or value<0:
        return None
    return value*scales[duration['unit']]


def observations(path):
    rows = []
    try:
        for line in Path(path).read_text().splitlines():
            try:
                rows.append(json.loads(line))
            except ValueError:
                continue
    except OSError:
        pass
    rss = [row['rss_bytes_sum'] for row in rows if 'rss_bytes_sum' in row]
    available = [row['system_memory_bytes']['MemAvailable'] for row in rows
                 if 'MemAvailable' in row.get('system_memory_bytes', {})]
    return dict(peak_tree_rss_bytes=max(rss) if rss else None,
                minimum_mem_available_bytes=min(available) if available else None)


def run_profile(args, profile, root, fixture):
    folder = root/profile['profile']
    folder.mkdir()
    output = folder/'run'
    command = command_for(args, profile, output, fixture)
    write_json(folder/'command.json', command)
    environment = dict(os.environ, PYTHONUNBUFFERED='1', PYTHONFAULTHANDLER='1', MPLBACKEND='Agg')
    environment['PYTHONPATH'] = os.pathsep.join(filter(None, [str(ROOT/'src'), environment.get('PYTHONPATH')]))
    environment.setdefault('GLIBC_TUNABLES', 'glibc.rtld.optional_static_tls=2000000')
    environment.setdefault('MPLCONFIGDIR', str(root/'matplotlib-cache'))
    started = time.monotonic()
    timed_out = False
    interrupted = False
    print(f"Benchmark {profile['profile']}: {args.events:,} events, {args.jobs} jobs", flush=True)
    with (folder/'workflow.log').open('w') as log:
        process = subprocess.Popen(command, cwd=ROOT, env=environment, stdout=log,
                                   stderr=subprocess.STDOUT, start_new_session=True)
        with ResourceRecorder(folder/'benchmark-resources.jsonl', interval=.5, pid=process.pid) as recorder:
            try:
                returncode = process.wait(timeout=PROFILE_TIMEOUT_SECONDS)
            except subprocess.TimeoutExpired:
                timed_out = True
                stop_owned_group(process)
                returncode = process.returncode
            except KeyboardInterrupt:
                interrupted = True
                stop_owned_group(process)
                returncode = process.returncode
    wall = time.monotonic()-started
    run = read_json(output/'run.json')
    children = []
    for path in sorted(output.glob('campaign/job*/output/stats.json')):
        stats = read_json(path)
        state = read_json(path.parent.parent/'job_execution_status.json').get('status')
        children.append(dict(job=path.parent.parent.name,
                             status=state,
                             events=stats.get('events', {}).get('value'),
                             transport_seconds=duration_seconds(stats)))
    durations = [child['transport_seconds'] for child in children
                 if child['status']=='completed' and child['transport_seconds'] is not None]
    child_events = [child['events'] for child in children
                    if child['status']=='completed' and isinstance(child['events'], (int,float))]
    complete = returncode==0 and run.get('status')=='complete' and run.get('actual_events')==args.events
    status = 'interrupted' if interrupted else 'timeout' if timed_out else 'complete' if complete else 'failed'
    result = dict(profile, events=args.events, actual_events=run.get('actual_events'),
                  status=status, returncode=returncode, timed_out=timed_out,
                  wall_seconds=wall, command=command, run_folder=str(output),
                  completed_child_events=sum(child_events), children=children,
                  transport_seconds_sum=sum(durations) if durations else None,
                  transport_seconds_max=max(durations) if durations else None,
                  short_transport_sample=not durations or max(durations)<20,
                  **observations(recorder.path))
    if not complete:
        result['error'] = run.get('error') or f'Inspect {folder/"workflow.log"}'
    write_json(folder/'result.json', result)
    print(f"{profile['profile']}: {status}, {wall:.2f} s wall time", flush=True)
    return result


def save_results(output, report):
    write_json(output/'results.json', report)
    temporary = output/'results.csv.tmp'
    with temporary.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=CSV_COLUMNS, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(report['profiles'])
    temporary.replace(output/'results.csv')


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workload', choices=('beam','ct'), default='beam')
    parser.add_argument('--events', type=int, default=400000)
    parser.add_argument('--jobs', type=int, default=4)
    parser.add_argument('--profiles', nargs='+', default=['1x4','2x2','2x4'], metavar='WORKERSxTHREADS')
    parser.add_argument('--output', type=Path, required=True, help='A new, nonexistent benchmark directory')
    args = parser.parse_args(argv)
    try:
        selected = profiles(args.profiles)
        if args.events<1 or args.jobs<1 or args.jobs>args.events:
            raise ValueError('Events and jobs must be positive; jobs cannot exceed events')
        if any(item['workers']>args.jobs or args.events%item['threads'] for item in selected):
            raise ValueError('Workers cannot exceed jobs; events must be divisible by each thread count')
        if os.name!='posix':
            raise ValueError('This benchmark requires POSIX process groups (Linux/WSL)')
        output = args.output.expanduser().resolve()
        output.mkdir(parents=True, exist_ok=False)
    except (ValueError, FileExistsError) as error:
        parser.error(str(error))
    versions = {}
    for name in ('opengate','opengate-core'):
        try:
            versions[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            versions[name] = None
    report = dict(created_utc=datetime.now(timezone.utc).isoformat(), workload=args.workload,
                  events=args.events, jobs=args.jobs, seed=SEED, python=sys.executable,
                  versions=versions, timeout_seconds=PROFILE_TIMEOUT_SECONDS,
                  interpretation='Bounded samples include preparation, startup and merge. Short transport may be startup-limited; no optimality or long-run stability claim.',
                  rss_note='Observed process-tree RSS sums may double-count shared pages and miss peaks between 0.5-second samples.',
                  profiles=[])
    save_results(output, report)
    fixture = synthetic_ct(output/'fixtures') if args.workload=='ct' else None
    for profile in selected:
        result = run_profile(args, profile, output, fixture)
        report['profiles'].append(result)
        save_results(output, report)
        if result['status']=='interrupted':
            return 130
    print('Saved:', output/'results.json', 'and', output/'results.csv')
    return 0 if all(row['status']=='complete' for row in report['profiles']) else 1


if __name__=='__main__':
    raise SystemExit(main())
