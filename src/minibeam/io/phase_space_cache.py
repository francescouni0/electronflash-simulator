"""Persistent local phase-space work, invalidated by file identity and implementation."""
from contextlib import contextmanager
import errno
import fcntl
import hashlib
import json
import os
from pathlib import Path
import time
import uuid

DEFAULT_CACHE = Path(__file__).resolve().parents[3]/'data/local/phase-space-cache'


def identity(path, include_ctime=True):
    path = Path(path).resolve()
    stat = path.stat()
    result = dict(path=str(path), device=stat.st_dev, inode=stat.st_ino,
                  bytes=stat.st_size, mtime_ns=stat.st_mtime_ns)
    if include_ctime:
        result['ctime_ns'] = stat.st_ctime_ns
    return result


def implementation(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def location(path, operation):
    source = identity(path)
    key = hashlib.sha256(json.dumps([source, operation],sort_keys=True).encode()).hexdigest()
    root = Path(os.environ.get('EFSIM_PHASE_SPACE_CACHE', DEFAULT_CACHE)).expanduser().resolve()
    return root/key, source


@contextmanager
def entry(path, operation):
    """Serialize builders across field processes; incomplete work is never reusable."""
    folder, source = location(path, operation)
    folder.mkdir(parents=True,exist_ok=True)
    with (folder/'lock').open('a') as lock:
        try:
            fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            print(f"Waiting for shared phase-space preparation: {Path(path).name}",flush=True)
            fcntl.flock(lock,fcntl.LOCK_EX)
        if identity(path) != source:
            raise RuntimeError('Phase-space input changed while waiting for preparation')
        yield folder, source
        if identity(path) != source:
            raise RuntimeError('Phase-space input changed during preparation')


def peek_json(path, operation):
    """Read a completed cache entry without creating directories or scanning ROOT."""
    folder, source = location(path,operation)
    result = read_json(folder/'result.json')
    return result if isinstance(result,dict) and identity(path) == source else None


def read_json(path):
    try:
        return json.loads(Path(path).read_text())
    except (FileNotFoundError, ValueError):
        return None


def write_json(path, value):
    path = Path(path)
    temporary = path.with_name(path.name+'.'+uuid.uuid4().hex+'.tmp')
    try:
        temporary.write_text(json.dumps(value,indent=2)+'\n')
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def cached_json(path, operation, build):
    with entry(path,operation) as (folder,source):
        saved = read_json(folder/'result.json')
        if isinstance(saved,dict):
            print(f'Phase-space cache: reuse {operation.split(":")[0]} for {Path(path).name}',flush=True)
            return saved
        start = time.monotonic()
        print(f'Phase-space preparation: {operation.split(":")[0]} for {Path(path).name}',flush=True)
        result = build()
        if identity(path) != source:
            raise RuntimeError('Phase-space input changed during preparation; result was not cached')
        write_json(folder/'result.json',result)
        print(f'Phase-space {operation.split(":")[0]} finished in {time.monotonic()-start:.1f} s',flush=True)
        return result


def cached_fingerprint(path):
    from .runs import fingerprint
    return cached_json(path,'SHA256:v1',lambda: fingerprint(path,progress=True))


def prepare_forward(input_path, output_path, max_records=None, overwrite=False):
    """Share one normalized ROOT per source/record limit; link it into each new run."""
    from minibeam.analysis import phase_space
    export_forward = phase_space.export_forward
    input_path, output_path = Path(input_path).resolve(), Path(output_path).absolute()
    if input_path == output_path.resolve():
        raise ValueError('Forward export input and output must be different files')
    if max_records is not None and (not isinstance(max_records,int) or max_records <= 0):
        raise ValueError('Forward record limit must be a positive integer')
    if output_path.exists() and not overwrite:
        raise FileExistsError(output_path)
    operation = f'forward:{implementation(__file__)}:{implementation(phase_space.__file__)}:{max_records}'
    with entry(input_path,operation) as (folder,source):
        prepared = folder/'forward.root'
        manifest = read_json(folder/'prepared.json')
        reusable = (prepared.is_file() and isinstance(manifest,dict)
                    and isinstance(manifest.get('provenance'),dict)
                    and manifest.get('artifact') == identity(prepared,include_ctime=False))
        if not reusable:
            print(f'Preparing shared forward ROOT: {"all" if max_records is None else f"{max_records:,}"} records',flush=True)
            temporary = folder/(uuid.uuid4().hex+'.root')
            try:
                export_forward(input_path,temporary,max_records=max_records)
                if identity(input_path) != source:
                    raise RuntimeError('Phase-space input changed during forward export')
                temporary.replace(prepared)
                # Gate only reads this artifact. All run links share these bytes.
                prepared.chmod(0o444)
                manifest = dict(artifact=identity(prepared,include_ctime=False),
                                provenance=read_json(temporary.with_suffix('.json')))
                write_json(folder/'prepared.json',manifest)
            finally:
                temporary.unlink(missing_ok=True)
                temporary.with_suffix('.json').unlink(missing_ok=True)
        else:
            print(f'Phase-space cache: reuse prepared forward ROOT ({max_records or "all"} records)',flush=True)
        output_path.parent.mkdir(parents=True,exist_ok=True)
        if output_path.exists() or output_path.is_symlink():
            output_path.unlink()
        try:
            os.link(prepared,output_path)
        except OSError as error:
            if error.errno != errno.EXDEV:
                raise
            output_path.symlink_to(prepared)
        # Keep metadata current even when particle bytes were prepared earlier.
        from minibeam.simulation.phase_space_source import input_metadata, phase_plane_metadata
        upstream,stage = input_metadata(input_path)
        provenance = dict(manifest['provenance'],upstream_run=upstream,phase_space_stage=stage,
                          phase_plane=phase_plane_metadata(input_path, upstream),
                          shared_prepared_root=str(prepared),cache_source_identity=source,cache_operation=operation)
        write_json(output_path.with_suffix('.json'),provenance)
    return output_path
