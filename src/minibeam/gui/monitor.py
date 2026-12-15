"""Compact run status, with no CT arrays or Matplotlib canvases."""
import re
import time
import tkinter as tk
from tkinter import ttk
from tkinter.scrolledtext import ScrolledText
from .theme import MONO_FONT, TITLE_BG, TITLE_TEXT

ANSI = re.compile(r'\x1b\[[0-?]*[ -/]*[@-~]')


def clean_output(value):
    return ANSI.sub('', value).replace('\r', '\n')


def process_memory(pid):
    from minibeam.io.resources import memory_snapshot
    return memory_snapshot(pid)['rss_bytes_sum']


class RunMonitor:
    def __init__(self, app):
        self.app = app
        self.window = tk.Toplevel(app.root)
        self.window.title('electronFLASH · run monitor')
        self.window.geometry('850x430')
        self.status = tk.StringVar(value='Starting…')
        self.activity = tk.StringVar(value='Waiting for run output')
        self.window.protocol('WM_DELETE_WINDOW', self.restore)
        ttk.Label(self.window, textvariable=app.status, padding=10).pack(fill='x')
        ttk.Label(self.window, textvariable=self.status, padding=(10, 0)).pack(fill='x')
        ttk.Label(self.window, textvariable=self.activity, padding=10, wraplength=810).pack(fill='x')
        self.log = ScrolledText(self.window, height=12, state='disabled', wrap='word',
                                background=TITLE_BG, foreground=TITLE_TEXT,
                                font=MONO_FONT, relief='sunken', borderwidth=2)
        self.log.pack(fill='both', expand=True, padx=10)
        controls = ttk.Frame(self.window, padding=10)
        controls.pack(side='bottom', before=self.log.frame, fill='x')
        ttk.Button(controls, text='Restore planning GUI', command=self.restore).pack(side='left')
        self.stop = ttk.Button(controls, text='Stop run', command=app.cancel)
        self.stop.pack(side='right')
        app.root.withdraw()
        self.last_output = time.monotonic()
        self.tick()

    def append(self, value):
        value = clean_output(value)
        self.last_output = time.monotonic()
        self.log.configure(state='normal')
        self.log.insert('end', value)
        if int(self.log.index('end-1c').split('.')[0]) > 600:
            self.log.delete('1.0', '301.0')
        self.log.see('end')
        self.log.configure(state='disabled')
        lines = [line.strip() for line in value.splitlines() if line.strip()]
        if lines:
            self.activity.set(lines[-1][-180:])

    def tick(self):
        if not self.window.winfo_exists():
            return
        elapsed = int(time.monotonic()-self.app.runner.started)
        process = self.app.runner._process
        memory = process_memory(process.pid) if process else 0
        self.status.set(f'Elapsed {elapsed//3600:02}:{elapsed//60%60:02}:{elapsed%60:02} · '
                        f'Worker RSS (sum) {memory/1024**3:.2f} GiB · '
                        f'Last output {int(time.monotonic()-self.last_output)} s ago')
        self.timer = self.window.after(2000, self.tick)

    def completed(self):
        self.window.after_cancel(self.timer)
        self.timer = None
        elapsed = int(time.monotonic() - self.app.runner.started)
        self.status.set(f'Elapsed {elapsed//3600:02}:{elapsed//60%60:02}:{elapsed%60:02}')
        self.stop.configure(state='disabled')

    def restore(self, refresh_preview=True):
        if self.timer is not None:
            self.window.after_cancel(self.timer)
        self.window.destroy()
        self.app.monitor = None
        self.app.root.deiconify()
        if refresh_preview and not self.app.runner.busy:
            self.app.after_idle(self.app.refresh_setup_preview)
