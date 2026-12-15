"""Linux process inspection through /proc.

These are the original implementations from native_jobs, resume and
resources, moved here unchanged so that macOS support cannot alter them.
"""
import os
from pathlib import Path

PROC = Path('/proc')


def list_pids(proc=PROC):
    """Visible process IDs except this one."""
    if not proc.is_dir():
        raise RuntimeError('Cannot verify native worker identities on this platform; use OpenGATE cancellation tools')
    return [int(folder.name) for folder in proc.iterdir()
            if folder.name.isdigit() and int(folder.name) != os.getpid()]


def pid_exists(pid, proc=PROC):
    return (proc/str(pid)).exists()


def process_uses_campaign(pid, campaign, proc=PROC):
    """Native local workers redirect stdout/stderr to their job's job.log.

    A PID alone is unsafe after a reboot or PID reuse. The open log descriptors
    identify the actual campaign; None means that process identity is unknown.
    """
    folder = proc/str(pid)
    if not folder.exists():
        return False
    try:
        descriptors = list((folder/'fd').iterdir())
        for descriptor in descriptors:
            if descriptor.name not in ('1', '2'):
                continue
            try:
                link = os.readlink(descriptor).removesuffix(' (deleted)')
                if not Path(link).is_absolute():
                    continue
                target = Path(link).resolve()
            except FileNotFoundError:
                continue
            if target.name == 'job.log' and target.is_relative_to(Path(campaign).resolve()):
                return True
        return False
    except (PermissionError, OSError):
        return None


def process_info(pid, proc=PROC):
    """Linux process birth identity; a zombie has already stopped transport."""
    folder = proc/str(pid)
    if not folder.exists():
        return {'dead':True}
    try:
        fields = (folder/'stat').read_text().rsplit(')',1)[1].split()
        return dict(dead=fields[0]=='Z',start_ticks=int(fields[19]))
    except (OSError, ValueError, IndexError):
        return None


def birth_time(info, proc=PROC):
    """Absolute start time in epoch seconds. /proc btime is rounded to seconds."""
    boot = next(line for line in (proc/'stat').read_text().splitlines() if line.startswith('btime '))
    return float(boot.split()[1])+info['start_ticks']/os.sysconf('SC_CLK_TCK')


def process_command(pid, proc=PROC):
    """argv, and a callable that resolves the working directory only when needed."""
    item = proc/str(pid)
    args = (item/'cmdline').read_bytes().decode(errors='replace').split('\0')
    return args, lambda: (item/'cwd').resolve()


def memory_snapshot(pid, proc=PROC):
    """Sum process-tree RSS once per process; shared pages can be counted twice."""
    rss = anonymous = high_water = processes = 0
    pending, seen = [pid], set()
    while pending:
        current = pending.pop()
        if current in seen:
            continue
        seen.add(current)
        root = proc/str(current)
        try:
            status = {}
            for line in (root/'status').read_text().splitlines():
                key, _, value = line.partition(':')
                if key in ('VmRSS','RssAnon','VmHWM'):
                    status[key] = int(value.split()[0])*1024
            processes += 1
            rss += status.get('VmRSS',0)
            anonymous += status.get('RssAnon',0)
            high_water = max(high_water,status.get('VmHWM',0))
            for task in (root/'task').iterdir():
                pending.extend(int(child) for child in (task/'children').read_text().split())
        except (OSError, ValueError):
            continue
    memory = {}
    try:
        for line in (proc/'meminfo').read_text().splitlines():
            key, _, value = line.partition(':')
            if key in ('MemTotal','MemAvailable','SwapTotal','SwapFree'):
                memory[key] = int(value.split()[0])*1024
    except OSError:
        pass
    return dict(processes=processes,rss_bytes_sum=rss,anonymous_rss_bytes_sum=anonymous,
                largest_process_peak_rss_bytes=high_water,system_memory_bytes=memory)


def machine(proc=PROC):
    """CPU cores usable by this process and total memory, for install-time tuning."""
    try:
        cores = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        cores = os.cpu_count() or 1
    memory = None
    try:
        for line in (proc/'meminfo').read_text().splitlines():
            if line.startswith('MemTotal:'):
                memory = int(line.split()[1])*1024
                break
    except (OSError, ValueError, IndexError):
        pass
    return dict(system='Linux', cores=cores, memory_bytes=memory)


STATIC_TLS = 'glibc.rtld.optional_static_tls=2000000'


def runtime_environment(environment=None):
    """Geant4's thread-local storage exceeds glibc's default static TLS reserve."""
    environment = dict(os.environ if environment is None else environment)
    if STATIC_TLS not in environment.get('GLIBC_TUNABLES', ''):
        current = environment.get('GLIBC_TUNABLES')
        environment['GLIBC_TUNABLES'] = f'{current}:{STATIC_TLS}' if current else STATIC_TLS
    return environment


def restart_with_runtime_environment(argv):
    """glibc reads GLIBC_TUNABLES only at process start: re-exec once if it is missing."""
    import sys
    if STATIC_TLS not in os.environ.get('GLIBC_TUNABLES', ''):
        os.execve(sys.executable, [sys.executable, *argv], runtime_environment())
