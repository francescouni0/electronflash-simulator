"""One running read and at most one pending request per desktop view."""
from queue import Empty, SimpleQueue
from threading import Thread


class LatestRead:
    """Run I/O off Tk. Only the newest request may update a live widget."""

    def __init__(self, owner):
        self.owner = owner
        self.results = SimpleQueue()
        self.pending = self.current = None
        self.busy = False
        self.timer = None
        owner.bind('<Destroy>', self._close, add='+')

    def _close(self, event):
        if event.widget is self.owner:
            self.cancel()
            if self.timer is not None:
                self.owner.after_cancel(self.timer)
            self.owner = None

    def cancel(self):
        self.pending = self.current = None

    def submit(self, read, receive, failed):
        self.pending = (read, receive, failed)
        self.current = None
        if not self.busy:
            self._start()

    def _start(self):
        read, receive, failed = self.pending
        self.pending = None
        self.current = (receive, failed)
        self.busy = True
        results = self.results

        def worker():
            try:
                results.put((True, read()))
            except Exception as error:
                results.put((False, str(error)))

        Thread(target=worker, daemon=True).start()
        self.timer = self.owner.after(25, self._poll)

    def _poll(self):
        self.timer = None
        try:
            ok, result = self.results.get_nowait()
        except Empty:
            self.timer = self.owner.after(25, self._poll)
            return
        callbacks = self.current
        self.current = None
        self.busy = False
        if self.pending is not None:
            self._start()
        elif callbacks:
            callbacks[0 if ok else 1](result)
