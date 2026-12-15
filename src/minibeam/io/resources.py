"""Persist lightweight Linux memory observations without changing execution limits."""
from datetime import datetime, timezone
import json
import math
import os
import shutil
import sys
from pathlib import Path
import threading
import time


def check_capacity(folder, record=None, jobs=1, workers=1):
    """Reject clearly insufficient local storage and flag memory pressure.

    The storage floor accounts for just the dose and uncertainty arrays.
    ROOT multiplicity, CT caches, compression and allocator overhead vary.
    """
    record = record or {}
    grid = record.get('dose_size_xyz') or record.get('geometry', {}).get('dose_grid_size')
    voxels = math.prod(map(int, grid)) if grid and record.get('kind') != 'beam_phase_space' else 0
    copies = jobs + 1 if jobs > 1 else 1
    minimum = max(1024**2, 8 * voxels * copies)
    free = shutil.disk_usage(folder).free
    if free < minimum:
        raise OSError(f'Insufficient output space in {folder}: {free:,} bytes free, '
                      f'at least {minimum:,} needed. Choose a larger disk or fewer jobs.')
    if not record:
        return
    available = memory_snapshot(os.getpid())['system_memory_bytes'].get('MemAvailable')
    ct = record.get('ct_transport', {}).get('voxels', 0)
    estimate = workers * (ct * 2 + voxels * 16 * record['run']['threads'])
    if available and estimate > available * .7:
        print('Memory warning: CT and scoring arrays may exhaust available RAM. '
              'Reduce simultaneous jobs or threads per job.', flush=True)
    if record.get('kind') == 'beam_phase_space':
        planes = len(record['geometry']['phase_space_planes'])
        if record['run']['events'] * 80 * planes * (2 if jobs > 1 else 1) > free:
            print('Disk warning: retained and merged phase spaces may exceed available space. '
                  'Actual size depends on crossings and compression.', flush=True)


def memory_snapshot(pid, proc=None):
    """Process-tree memory from the operating-system module (Linux /proc or macOS)."""
    from minibeam import platforms
    return platforms.memory_snapshot(pid, platforms.PROC if proc is None else proc)


class ResourceRecorder:
    """Record preparation and transport; fsync samples to help after an abrupt reboot."""
    def __init__(self, path, interval=5., pid=None):
        self.path, self.interval = Path(path), interval
        if self.path.exists():
            self.path = self.path.with_name(f'{self.path.stem}-{time.time_ns()}{self.path.suffix}')
        self.stopped = threading.Event()
        self.started = time.monotonic()
        self.pid = os.getpid() if pid is None else pid
        self.stream = None
        self.thread = None

    def sample(self):
        record = dict(time_utc=datetime.now(timezone.utc).isoformat(),
                      elapsed_s=round(time.monotonic()-self.started,3),pid=self.pid,
                      **memory_snapshot(self.pid))
        self.stream.write(json.dumps(record)+'\n')
        self.stream.flush()
        os.fsync(self.stream.fileno())

    def record(self):
        while not self.stopped.wait(self.interval):
            try:
                self.sample()
            except OSError:
                # Diagnostics must not abort dose transport if the log disk fails.
                return

    def __enter__(self):
        # A fresh workflow output is required by the caller; never truncate old telemetry.
        try:
            self.stream = self.path.open('x')
            self.sample()
        except OSError as error:
            if self.stream is not None:
                self.stream.close()
            print(f'Cannot save resource diagnostics: {error}',file=sys.stderr,flush=True)
            return self
        self.thread = threading.Thread(target=self.record,daemon=True)
        self.thread.start()
        return self

    def __exit__(self, *error):
        if self.thread is None:
            return
        self.stopped.set()
        self.thread.join()
        try:
            self.sample()
        except OSError:
            pass
        finally:
            self.stream.close()
