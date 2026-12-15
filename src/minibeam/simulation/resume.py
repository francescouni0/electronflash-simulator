"""Reuse completed field transport and preserve interrupted attempts on restart."""
import argparse
from contextlib import contextmanager
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import time

import numpy as np

from minibeam.io.runs import fingerprint
from minibeam.io.phase_space_cache import cached_fingerprint
from .workflow import arguments, normalize
from .phase_space_source import original_histories, input_metadata


def read_report(path, tolerate_damage=False):
    path = Path(path)
    if not path.is_file():return None
    try:return json.loads(path.read_text())
    except (ValueError,UnicodeError):
        if tolerate_damage:return None
        raise


def normalized_command(field, *, saved_jobs=None):
    parser = argparse.ArgumentParser()
    arguments(parser)
    requested = parser.parse_args(field['command'][2:])
    args = normalize(requested)
    if requested.jobs == 'auto' and saved_jobs is not None:
        # A resumed field keeps its original partition even if sizing defaults changed.
        args.jobs = saved_jobs
    result = vars(args).copy()
    # Neither the folder nor the concurrency limit changes a child simulation.
    result.pop('output', None)
    result.pop('job_workers', None)
    return result


def check_outputs(folder, target, read_pixels=False):
    """Inspect headers and raw lengths without allocating full dose arrays."""
    import SimpleITK as sitk
    name = 'ct' if target == 'ct' else 'phantom'
    grids, pixels = [], []
    for suffix in ('dose','edep_uncertainty'):
        path = folder/f'{name}_{suffix}.mhd'
        if not path.is_file():
            raise ValueError(f'Completed field is missing {path.name}: {folder}')
        reader = sitk.ImageFileReader()
        reader.SetFileName(str(path))
        reader.ReadImageInformation()
        if reader.GetDimension()!=3 or reader.GetNumberOfComponents()!=1 or min(reader.GetSize())<1:
            raise ValueError(f'Completed field has an invalid 3D dose image: {path}')
        header = dict(line.split('=',1) for line in path.read_text().splitlines() if '=' in line)
        header = {key.strip():value.strip() for key,value in header.items()}
        raw = path.parent/header['ElementDataFile']
        if not raw.is_file():
            raise ValueError(f'Completed field pixels are missing: {raw}')
        if header.get('CompressedData','False').lower() != 'true':
            sample = sitk.Image([1,1,1],reader.GetPixelID())
            dtype = sitk.GetArrayViewFromImage(sample).dtype
            bytes_per_voxel = dtype.itemsize
            if raw.stat().st_size != int(np.prod(reader.GetSize()))*bytes_per_voxel:
                raise ValueError(f'Completed field pixels are truncated or invalid: {raw}')
            dtype = dtype.newbyteorder('>' if header.get('BinaryDataByteOrderMSB','False').lower()=='true' else '<')
            pixels.append((raw,dtype))
        grids.append((reader.GetSize(),reader.GetSpacing(),reader.GetOrigin(),reader.GetDirection()))
    if grids[0] != grids[1]:
        raise ValueError(f'Completed dose and uncertainty use different physical grids: {folder}')
    if read_pixels and len(pixels)==2:
        dose, uncertainty = [np.memmap(path,dtype=dtype,mode='r') for path,dtype in pixels]
        for start in range(0,dose.size,1_000_000):
            values,errors = dose[start:start+1_000_000],uncertainty[start:start+1_000_000]
            positive = values>0
            if (not np.isfinite(values).all() or np.any(values<0)
                    or not np.isfinite(errors[positive]).all() or np.any(errors[positive]<0)):
                raise ValueError(f'Completed field contains invalid dose or uncertainty values: {folder}')


def check_inputs(run, settings, cache):
    """Match scientific inputs to the completed run, not just their filenames."""
    for value in (run.get('phase_space'),run.get('source',{}).get('phase_space')):
        if isinstance(value,dict) and value.get('sha256'):
            key = value['path']
            if key not in cache:
                cache[key] = cached_fingerprint(key)['sha256']
            if cache[key] != value['sha256']:
                raise ValueError(f'Phase space changed since this field completed: {key}')
    masks = [run.get('body_scoring_crop',{}),run.get('beam_placement',{})]
    for item in masks:
        if not isinstance(item,dict):continue
        for key in ('mask','body_mask','target_mask'):
            value = item.get(key)
            if isinstance(value,dict) and value.get('sha256'):
                path = value['path']
                if path not in cache:cache[path] = fingerprint(path)['sha256']
                if cache[path] != value['sha256']:
                    raise ValueError(f'Structure mask changed since this field completed: {path}')
                # Older MHD mask fingerprints only cover the header. Reject a
                # companion pixel file changed after the completed run.
                if Path(path).suffix.lower()=='.mhd':
                    header = dict(line.split('=',1) for line in Path(path).read_text().splitlines() if '=' in line)
                    raw = Path(path).parent/{k.strip():v.strip() for k,v in header.items()}['ElementDataFile']
                    if raw.stat().st_mtime_ns > settings['completed_mtime_ns']:
                        raise ValueError(f'Structure mask pixels changed since this field completed: {raw}')
    source = run.get('source',{})
    spectrum = source.get('spectrum')
    if isinstance(spectrum,dict) and spectrum.get('sha256'):
        if fingerprint(spectrum['path'])['sha256'] != spectrum['sha256']:
            raise ValueError('Source spectrum changed since this field completed')
    ct = run.get('ct',{})
    provenance = [ct,*ct.get('files',[]),*run.get('ct_calibration',{}).values()]
    enclosure = run.get('egg_enclosure', {})
    provenance.extend(enclosure.get(key) for key in ('cad', 'air_cell'))
    for value in provenance:
        if isinstance(value,dict) and value.get('path') and value.get('sha256'):
            path = value['path']
            if path not in cache:cache[path] = fingerprint(path)['sha256']
            if cache[path] != value['sha256']:
                raise ValueError(f'CT input or material calibration changed since this field completed: {path}')
    if ct.get('voxel_sha256'):
        from minibeam.io.ct import read_ct
        import SimpleITK as sitk
        raw = ct.get('voxel_sha256_domain')=='original HU before material clamping'
        key = ('ct',ct['path'],ct.get('series_id'),raw,run.get('ct_calibration',{}).get('profile'))
        if key not in cache:
            image = read_ct(ct['path'],ct.get('series_id'))
            if not raw and ('provisional' in str(key[-1]).lower() or 'GE16' in str(key[-1])):
                image = sitk.Clamp(image,lowerBound=-1000,upperBound=3000)
            cache[key] = hashlib.sha256(sitk.GetArrayViewFromImage(image)).hexdigest()
        if cache[key] != ct['voxel_sha256']:
            raise ValueError('CT pixels changed since this field completed')
    from minibeam.io.source import PHYSICS
    physics = run.get('physics',{})
    if physics:
        if physics.get('name') != PHYSICS.get(settings['physics'],settings['physics']):
            raise ValueError('Inherited physics changed since this field completed')
        for key in ('world_cut_mm','phantom_cut_mm'):
            if key in physics and physics[key] != settings[key]:
                raise ValueError('Inherited production cuts changed since this field completed')
    if source.get('model') == 'saved phase-space replay':
        upstream,_ = input_metadata(settings['phase_space'])
        if original_histories(upstream) != source.get('original_source_histories'):
            raise ValueError('Original source history normalization changed since this field completed')


def inspect_resume(plan, prepared, output, repo, verify_inputs=True):
    """Return fields to reuse; do not write or move any file during inspection."""
    from .multifield import prepare
    output = Path(output)
    saved = read_report(output/'plan.json')
    if saved is None:
        raise ValueError('Choose an existing field-plan run containing plan.json')
    old = prepare(saved,repo,output)
    if len(old)!=len(prepared) or saved['normalization']!=plan['normalization']:
        raise ValueError('Resume requires the same fields and dose normalization')
    cache, reused = {}, set()
    for before,after in zip(old,prepared):
        if (before['name'],before['weight']) != (after['name'],after['weight']):
            raise ValueError('Resume keeps field order, names and weights unchanged')
        folder = Path(after['output'])
        run = read_report(folder/'run.json',tolerate_damage=True)
        if not run or run.get('status')!='complete':continue
        saved_jobs = run.get('execution', {}).get('native_jobs', {}).get('number_of_jobs', 1)
        expected = normalized_command(before, saved_jobs=saved_jobs)
        current = normalized_command(after, saved_jobs=saved_jobs)
        if expected != current:
            raise ValueError(f'{after["name"]} already completed with different settings; keep its settings or use a new run')
        actual = run.get('actual_events')
        if (not isinstance(actual,int) or actual<=0 or actual != run.get('run',{}).get('events')
                or current['events'] is not None and actual != current['events']):
            raise ValueError(f'{after["name"]} has inconsistent completed event counts')
        if current['source_model']=='phase-space' and current['events'] is None and not run.get('source',{}).get('replay_all_forward_records'):
            raise ValueError(f'{after["name"]} did not complete the requested full phase-space replay')
        check_outputs(folder,plan['settings']['target'],read_pixels=verify_inputs)
        if verify_inputs:
            print(f'Checking completed field: {after["name"]}',flush=True)
            current['completed_mtime_ns'] = (folder/'run.json').stat().st_mtime_ns
            check_inputs(run,current,cache)
        reused.add(after['name'])
    return reused


def active_processes(output):
    """Also detect older launchers that did not take the new run lock."""
    from minibeam import platforms
    output = Path(output).resolve()
    active = []
    for pid in platforms.list_pids():
        try:
            args, cwd = platforms.process_command(pid)
            # A timeout wrapper repeats its child's entire command line.
            if not args or Path(args[0]).name == 'timeout':
                continue
            if not any(arg.endswith(('simulations/multifield.py','simulations/electronflash.py','simulations/ct.py')) for arg in args):continue
            for index,arg in enumerate(args):
                value = args[index+1] if arg=='--output' and index+1<len(args) else arg.removeprefix('--output=') if arg.startswith('--output=') else None
                if value:
                    path = Path(value)
                    if not path.is_absolute():path = cwd()/path
                    path = path.resolve()
                    if path==output or path.is_relative_to(output):active.append(pid);break
        except OSError:continue
    return active


@contextmanager
def run_lock(output):
    output = Path(output)
    if active_processes(output):
        raise RuntimeError('This run folder still has an active simulation process')
    output.mkdir(parents=True,exist_ok=True)
    with (output/'.run.lock').open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:raise RuntimeError('This run folder is already active') from None
        yield


def archive_attempts(output, prepared, reused, preserve=()):
    """Keep previous reports and incomplete field directories, without copying ROOT data."""
    output = Path(output)
    history = output/'resume-history'/str(time.time_ns())
    history.mkdir(parents=True)
    for name in ('plan.json','run.json'):
        if (output/name).is_file():shutil.copy2(output/name,history/name)
    for field in prepared:
        folder = Path(field['output'])
        if field['name'] not in reused and field['name'] not in preserve and folder.exists():
            folder.rename(history/folder.name)
    return str(history.relative_to(output))
