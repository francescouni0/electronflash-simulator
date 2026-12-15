"""Per-user settings: where runs are saved and the transport defaults tuned at install.

Precedence: built-in defaults < ~/.config/efsim/config.json < environment
(EFSIM_RUNS_DIR, EFSIM_THREADS, EFSIM_JOB_WORKERS, EFSIM_BEAM_LIBRARY). The
installer records the detected machine and tuned defaults; it never overwrites
values you edit. beam_library is where generated beams are kept for reuse; on a
cluster, point it at a group folder so everyone shares them.
"""
import argparse
import json
import os
from pathlib import Path

DEFAULTS = dict(runs_dir=None, threads=2, job_workers=1, beam_library=None)
ENVIRONMENT = dict(runs_dir='EFSIM_RUNS_DIR', threads='EFSIM_THREADS', job_workers='EFSIM_JOB_WORKERS',
                   beam_library='EFSIM_BEAM_LIBRARY')


def path():
    base = os.environ.get('XDG_CONFIG_HOME') or Path.home()/'.config'
    return Path(base)/'efsim'/'config.json'


def _read(location):
    try:
        data = json.loads(Path(location).read_text())
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def _positive(value, name):
    try:
        number = int(value)
    except (TypeError, ValueError):
        number = 0
    if number < 1:
        raise ValueError(f'{name} must be a positive integer, not {value!r}')
    return number


def load(location=None):
    settings = dict(DEFAULTS)
    settings.update({key: value for key, value in _read(location or path()).items() if key in DEFAULTS})
    for key, variable in ENVIRONMENT.items():
        if os.environ.get(variable):
            settings[key] = os.environ[variable]
    for key in ('threads', 'job_workers'):
        settings[key] = _positive(settings[key], key)
    return settings


def _writable(folder):
    folder = Path(folder)
    while not folder.exists():
        folder = folder.parent
    return os.access(folder, os.W_OK | os.X_OK)


def runs_dir(repo, location=None):
    """The configured folder, else <repo>/runs when writable, else ~/efsim-runs."""
    configured = load(location)['runs_dir']
    if configured:
        return Path(configured).expanduser()
    default = Path(repo)/'runs'
    return default if _writable(default) else Path.home()/'efsim-runs'


def beam_library(location=None):
    """The configured beam library, else ~/efsim-beams."""
    configured = load(location)['beam_library']
    return Path(configured).expanduser() if configured else Path.home()/'efsim-beams'


def tuned(machine):
    """Conservative defaults validated on the workstation benchmarks.

    Threads: half the usable cores, at most 4, and about 2 GiB of RAM each.
    Simultaneous jobs stay at 1: two workers finished sooner but used more
    memory, and an earlier workstation crashed with 2 workers x 4 threads.
    """
    cores = max(1, int(machine.get('cores') or 1))
    memory_gib = (machine.get('memory_bytes') or 0) / 1024**3
    by_memory = int(memory_gib // 2) if memory_gib else 4
    return dict(threads=max(1, min(4, cores // 2, by_memory)), job_workers=1)


def write_machine_defaults(location=None, machine=None):
    """Record the machine; fill tuned values only where the user has set nothing."""
    from minibeam import platforms
    location = Path(location or path())
    machine = machine or platforms.machine()
    data = _read(location)
    data['machine'] = dict(machine, memory_gib=round((machine.get('memory_bytes') or 0) / 1024**3, 1))
    for key, value in tuned(machine).items():
        data.setdefault(key, value)
    data.setdefault('runs_dir', None)
    data.setdefault('beam_library', None)
    location.parent.mkdir(parents=True, exist_ok=True)
    temporary = location.with_suffix('.tmp')
    temporary.write_text(json.dumps(data, indent=2) + '\n')
    temporary.replace(location)
    return data


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write-machine-defaults', action='store_true')
    parser.add_argument('--config', type=Path)
    args = parser.parse_args(argv)
    if args.write_machine_defaults:
        data = write_machine_defaults(args.config)
        print(f"Machine: {data['machine']['system']}, {data['machine']['cores']} cores, "
              f"{data['machine']['memory_gib']} GiB")
        print(f"Defaults: {data['threads']} threads per job, {data['job_workers']} simultaneous job")
        print(f'Settings: {args.config or path()}')
    else:
        print(json.dumps(load(args.config), indent=2))


if __name__ == '__main__':
    main()
