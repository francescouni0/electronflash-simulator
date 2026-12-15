"""macOS process inspection through psutil (macOS has no /proc).

Same interface as platforms.linux. Every check returns None when the
operating system refuses to report an identity, so recovery stays
conservative instead of assuming a worker is dead. The proc argument
exists only to match the Linux signatures and is ignored.
"""
import os
from pathlib import Path

import psutil

PROC = None


def list_pids(proc=PROC):
    """Visible process IDs except this one."""
    return [pid for pid in psutil.pids() if pid != os.getpid()]


def pid_exists(pid, proc=PROC):
    return psutil.pid_exists(pid)


def process_uses_campaign(pid, campaign, proc=PROC):
    """True if the process has a job.log inside this campaign open as stdout/stderr."""
    try:
        files = psutil.Process(pid).open_files()
    except psutil.NoSuchProcess:
        return False
    except (psutil.AccessDenied, OSError):
        return None
    campaign = Path(campaign).resolve()
    for item in files:
        if getattr(item, 'fd', -1) not in (1, 2):
            continue
        target = Path(item.path)
        if not target.is_absolute():
            continue
        target = target.resolve()
        if target.name == 'job.log' and target.is_relative_to(campaign):
            return True
    return False


def process_info(pid, proc=PROC):
    """Liveness and birth identity; create_time is already absolute."""
    try:
        process = psutil.Process(pid)
        birth = process.create_time()
        return dict(dead=process.status() == psutil.STATUS_ZOMBIE, start_ticks=birth, birth=birth)
    except psutil.NoSuchProcess:
        return {'dead': True}
    except (psutil.AccessDenied, OSError):
        return None


def birth_time(info, proc=PROC):
    return info['birth']


def process_command(pid, proc=PROC):
    """argv, and a callable that resolves the working directory only when needed."""
    try:
        process = psutil.Process(pid)
        args = process.cmdline()
    except (psutil.NoSuchProcess, psutil.AccessDenied) as error:
        raise OSError(str(error)) from error

    def cwd():
        try:
            return Path(process.cwd()).resolve()
        except (psutil.NoSuchProcess, psutil.AccessDenied) as error:
            raise OSError(str(error)) from error
    return args, cwd


def memory_snapshot(pid, proc=PROC):
    """Process-tree RSS. macOS has no anonymous-RSS or peak-RSS counter: those are None."""
    rss = processes = 0
    try:
        root = psutil.Process(pid)
        tree = [root, *root.children(recursive=True)]
    except (psutil.NoSuchProcess, psutil.AccessDenied):
        tree = []
    for process in tree:
        try:
            rss += process.memory_info().rss
            processes += 1
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            continue
    virtual, swap = psutil.virtual_memory(), psutil.swap_memory()
    memory = dict(MemTotal=virtual.total, MemAvailable=virtual.available,
                  SwapTotal=swap.total, SwapFree=swap.free)
    return dict(processes=processes, rss_bytes_sum=rss, anonymous_rss_bytes_sum=None,
                largest_process_peak_rss_bytes=None, system_memory_bytes=memory)


def _sysctl(name):
    import subprocess
    try:
        return int(subprocess.run(['sysctl', '-n', name], capture_output=True, text=True,
                                  check=True).stdout.strip())
    except (OSError, ValueError, subprocess.CalledProcessError):
        return None


def machine(proc=PROC):
    """Performance cores on Apple Silicon (efficiency cores slow Geant4 threads), and memory."""
    cores = _sysctl('hw.perflevel0.physicalcpu') or _sysctl('hw.physicalcpu') or os.cpu_count() or 1
    return dict(system='macOS', cores=cores, memory_bytes=_sysctl('hw.memsize'))


def runtime_environment(environment=None):
    """macOS needs no loader setting for Geant4."""
    return dict(os.environ if environment is None else environment)


def restart_with_runtime_environment(argv):
    return None
