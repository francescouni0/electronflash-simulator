"""The per-OS process modules. Linux is checked against the real /proc; the
macOS module runs here through psutil, which reports the same facts on Linux."""
import importlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time
import unittest
from unittest.mock import patch

import minibeam.platforms as platforms
from minibeam.platforms import linux

try:
    import psutil  # noqa: F401  (macOS dependency; optional on Linux)
    from minibeam.platforms import macos
except ImportError:
    macos = None

needs_psutil = unittest.skipIf(macos is None, 'psutil is only installed on macOS')


def campaign_with_worker(root, *, status='running'):
    """A minimal native campaign whose job0001 is run by a real child process."""
    campaign = Path(root) / 'campaign'
    job = campaign / 'job0001'
    job.mkdir(parents=True)
    (campaign / 'jobs_manifest.json').write_text(json.dumps({'jobs': [{'folder_name': 'job0001'}]}))
    log = (job / 'job.log').open('w')
    worker = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(60)'], stdout=log, stderr=log)
    log.close()
    (job / 'job_execution_status.json').write_text(json.dumps(
        dict(status=status, pid=worker.pid, started_at='2026-01-01T00:00:00+00:00')))
    return campaign, worker


def stop(worker):
    worker.kill()
    worker.wait()


class SelectionTests(unittest.TestCase):
    def test_linux_uses_proc_and_never_imports_psutil(self):
        if sys.platform != 'linux':
            self.skipTest('Linux only')
        self.assertIs(platforms.list_pids, linux.list_pids)
        code = 'import sys, minibeam.platforms; print("psutil" in sys.modules)'
        result = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True, check=True,
                                env=dict(os.environ, PYTHONPATH=str(Path(__file__).parents[1] / 'src')))
        self.assertEqual(result.stdout.strip(), 'False')

    @needs_psutil
    def test_darwin_selects_the_macos_module(self):
        try:
            with patch.object(sys, 'platform', 'darwin'):
                selected = importlib.reload(platforms)
                self.assertIs(selected.process_info, macos.process_info)
                self.assertIsNone(selected.PROC)
        finally:
            importlib.reload(platforms)  # Restore this machine's module for later tests.


@needs_psutil
class MacOSModuleTests(unittest.TestCase):
    def test_worker_identity_follows_its_job_log(self):
        with tempfile.TemporaryDirectory() as tmp:
            campaign, worker = campaign_with_worker(tmp)
            other = Path(tmp) / 'other'
            other.mkdir()
            try:
                self.assertTrue(macos.process_uses_campaign(worker.pid, campaign))
                self.assertFalse(macos.process_uses_campaign(worker.pid, other))
                self.assertFalse(macos.process_uses_campaign(os.getpid(), campaign))
                self.assertIn(worker.pid, macos.list_pids())
                self.assertNotIn(os.getpid(), macos.list_pids())
                self.assertTrue(macos.pid_exists(worker.pid))
            finally:
                stop(worker)
            self.assertFalse(macos.process_uses_campaign(worker.pid, campaign))
            self.assertEqual(macos.process_info(worker.pid), {'dead': True})

    def test_birth_identity_and_zombie(self):
        worker = subprocess.Popen([sys.executable, '-c', 'pass'])
        deadline = time.monotonic() + 10
        info = macos.process_info(worker.pid)
        while not info.get('dead') and time.monotonic() < deadline:
            time.sleep(.05)
            info = macos.process_info(worker.pid)
        self.assertTrue(info['dead'])  # Exited but not yet reaped: a zombie.
        self.assertAlmostEqual(macos.birth_time(info), time.time(), delta=30)
        worker.wait()

    def test_command_and_working_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            worker = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(60)', '--output', 'run'], cwd=tmp)
            try:
                deadline = time.monotonic() + 10
                args, cwd = macos.process_command(worker.pid)
                while args[-2:] != ['--output', 'run'] and time.monotonic() < deadline:
                    time.sleep(.05)  # The child may not have exec'd Python yet.
                    args, cwd = macos.process_command(worker.pid)
                self.assertEqual(args[-2:], ['--output', 'run'])
                self.assertEqual(cwd(), Path(tmp).resolve())
            finally:
                stop(worker)
            with self.assertRaises(OSError):
                macos.process_command(worker.pid)

    def test_memory_snapshot_reports_what_macos_can_measure(self):
        snapshot = macos.memory_snapshot(os.getpid())
        self.assertGreaterEqual(snapshot['processes'], 1)
        self.assertGreater(snapshot['rss_bytes_sum'], 0)
        self.assertIsNone(snapshot['anonymous_rss_bytes_sum'])
        self.assertIsNone(snapshot['largest_process_peak_rss_bytes'])
        self.assertGreater(snapshot['system_memory_bytes']['MemAvailable'], 0)


@needs_psutil
class SharedRecoveryWithMacOSModule(unittest.TestCase):
    """The shared native-jobs logic, driven by the macOS module as on a Mac."""

    def setUp(self):
        from minibeam.simulation import native_jobs
        self.native_jobs = native_jobs
        self.patch = patch.object(native_jobs, 'platforms', macos)
        self.patch.start()

    def tearDown(self):
        self.patch.stop()

    def test_live_worker_is_not_reported_dead(self):
        with tempfile.TemporaryDirectory() as tmp:
            campaign, worker = campaign_with_worker(tmp)
            try:
                self.assertIsNone(self.native_jobs.dead_worker(campaign, proc=None))
            finally:
                stop(worker)

    def test_exited_worker_is_reported_dead(self):
        with tempfile.TemporaryDirectory() as tmp:
            campaign, worker = campaign_with_worker(tmp)
            stop(worker)
            self.assertEqual(self.native_jobs.dead_worker(campaign, proc=None), 'job0001')

    def test_resume_refuses_while_a_worker_is_alive(self):
        with tempfile.TemporaryDirectory() as tmp:
            campaign, worker = campaign_with_worker(tmp)
            try:
                with self.assertRaisesRegex(RuntimeError, 'still has active workers'):
                    self.native_jobs.cancel_campaign(campaign, jobs=None, require_inactive=True, proc=None)
            finally:
                stop(worker)


if __name__ == '__main__':
    unittest.main()
