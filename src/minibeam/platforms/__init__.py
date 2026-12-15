"""Operating-system specific process inspection.

Linux and macOS each have their own module with the same functions.
Exactly one is imported: Linux never loads the macOS code or psutil.
Shared recovery logic (native_jobs, resume, resources) calls only these names.
"""
import sys

if sys.platform == 'darwin':
    from .macos import (PROC, birth_time, list_pids, machine, memory_snapshot, pid_exists,
                        process_command, process_info, process_uses_campaign,
                        restart_with_runtime_environment, runtime_environment)
else:
    from .linux import (PROC, birth_time, list_pids, machine, memory_snapshot, pid_exists,
                        process_command, process_info, process_uses_campaign,
                        restart_with_runtime_environment, runtime_environment)

__all__ = ['PROC', 'birth_time', 'list_pids', 'machine', 'memory_snapshot', 'pid_exists',
           'process_command', 'process_info', 'process_uses_campaign',
           'restart_with_runtime_environment', 'runtime_environment']
