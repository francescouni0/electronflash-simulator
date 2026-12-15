"""Run one workflow off the UI thread and cancel its subprocess tree."""
from pathlib import Path
import os
import queue
import signal
import sys
import subprocess
import threading
import time

from minibeam.simulation.output import output_chunks


class JobRunner:
    def __init__(self):
        self.messages = queue.Queue(maxsize=2000)
        self.started = None
        self._lock = threading.Lock()
        self._thread = None
        self._process = self._stopping = None
        self._cancelled = threading.Event()

    @property
    def busy(self):
        return self._thread is not None and self._thread.is_alive()

    def start(self, command, repo):
        if self.busy:
            raise RuntimeError("A workflow is already running")
        self._cancelled.clear()
        self.started = time.monotonic()
        self._thread = threading.Thread(target=self._run, args=(list(command), Path(repo)), daemon=True)
        self._thread.start()

    def _run(self, command, repo):
        environment = dict(os.environ)
        environment["PYTHONUNBUFFERED"] = "1"
        environment["PYTHONFAULTHANDLER"] = "1"
        environment["MPLBACKEND"] = "Agg"
        environment["EFSIM_PROGRESS"] = "1"
        if sys.platform.startswith("linux"):
            environment.setdefault("GLIBC_TUNABLES", "glibc.rtld.optional_static_tls=2000000")
        environment["PYTHONPATH"] = os.pathsep.join(filter(None, [str(repo / "src"), environment.get("PYTHONPATH")]))
        code = None
        try:
            kwargs = {"start_new_session": True} if os.name != "nt" else {
                "creationflags": subprocess.CREATE_NEW_PROCESS_GROUP}
            with self._lock:
                self._process = subprocess.Popen(command, cwd=repo, env=environment,
                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, **kwargs)
            if self._cancelled.is_set():
                self._stop()
            for chunk in output_chunks(self._process.stdout):
                self.messages.put(("log", chunk))
            code = self._process.wait()
        except Exception as error:
            self.messages.put(("log", f"{type(error).__name__}: {error}\n"))
        finally:
            # A runner may exit while a worker still holds stdout; cancellation
            # uses the original process group ID to reach all Gate children.
            with self._lock:
                if self._process is not None and self._process.stdout is not None:
                    self._process.stdout.close()
                self._process = self._stopping = None
            self.messages.put(("done", (code, self._cancelled.is_set())))

    def cancel(self):
        if self.busy and not self._cancelled.is_set():
            self._cancelled.set()
            self._stop()

    def _stop(self):
        with self._lock:
            process = self._process
            if process is None or self._stopping is process:
                return
            self._stopping = process
            pid = process.pid
            try:
                if os.name == "nt":
                    subprocess.run(["taskkill", "/PID", str(pid), "/T", "/F"], capture_output=True)
                else:
                    os.killpg(pid, signal.SIGTERM)
                    # Kill stubborn workers even if their parent has already exited.
                    threading.Thread(target=self._kill_later, args=(process,), daemon=True).start()
            except ProcessLookupError:
                pass

    def _kill_later(self, process):
        threading.Event().wait(3)
        try:
            with self._lock:
                if self._process is process:
                    os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
