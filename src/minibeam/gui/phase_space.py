"""Cheap ROOT entry counts, with an explicit bounded-memory forward count."""
from pathlib import Path

import numpy as np
import uproot


def particle_counts(path, forward=False, cancelled=None):
    """Header reads never scan particles; the optional scan reads only direction Z."""
    path = Path(path).expanduser()
    from minibeam.analysis.phase_space import cached_geometry
    summary = cached_geometry(path)
    if summary is not None:
        return dict(total=summary["entries"],forward=summary["forward_entries"])
    with path.open("rb") as stream, uproot.open(stream) as source:
        trees = [item for item in source.values() if hasattr(item, 'num_entries')]
        if len(trees) != 1:
            raise ValueError('Choose a phase space containing one particle tree')
        tree = trees[0]
        total = int(tree.num_entries)
        count = None
        if forward:
            count = 0
            for batch in tree.iterate(['PreDirection_Z'], step_size='16 MB', library='np'):
                if cancelled is not None and cancelled.is_set():
                    raise InterruptedError('Count cancelled')
                count += int(np.count_nonzero(batch['PreDirection_Z'] > 0))
    return dict(total=total, forward=count)


def count_label(counts):
    if counts['forward'] is None:
        return f"{counts['total']:,} stored particle records (upper limit). Check forward count for exact replay limit."
    return f"{counts['forward']:,} forward replay records available / {counts['total']:,} stored. Blank events uses all."


def add_count_controls(parent, path, set_events=None, get_threads=lambda: 1):
    """Keep a long optional count off Tk's event thread; never write run files."""
    import queue
    import threading
    import tkinter as tk
    from tkinter import ttk

    label = tk.StringVar()
    messages = queue.Queue()
    frame = ttk.Frame(parent)
    frame.pack(fill='x')
    cancelled = threading.Event()
    poll_id = None

    def dispose(event):
        if event.widget is frame:
            cancelled.set()
            if poll_id is not None:
                frame.after_cancel(poll_id)
    frame.bind('<Destroy>', dispose)
    ttk.Label(frame, textvariable=label, wraplength=390).pack(fill='x')
    try:
        counts = particle_counts(path)
        label.set(count_label(counts))
    except (OSError, ValueError, KeyError) as error:
        label.set(f'Particle count unavailable: {error}')
        return

    def scan():
        nonlocal poll_id
        button.configure(state='disabled')
        label.set('Counting forward records, reading direction Z only…')
        def worker():
            try:
                messages.put(particle_counts(path, forward=True, cancelled=cancelled))
            except Exception as error:
                messages.put(f'Cannot count forward records: {error}')
        threading.Thread(target=worker, daemon=True).start()
        poll_id = frame.after(200, poll)

    def poll():
        nonlocal poll_id
        try:
            result = messages.get_nowait()
            if isinstance(result, dict):
                counts.update(result)
                label.set(count_label(counts))
                for choice in choices:
                    choice.configure(state='normal')
            else:
                label.set(result)
            button.configure(state='normal')
        except queue.Empty:
            poll_id = frame.after(200, poll)

    button = ttk.Button(frame, text='Check exact forward count', command=scan)
    button.pack(anchor='w', pady=3)

    choices = []
    if set_events is not None:
        quick = ttk.Frame(frame)
        quick.pack(fill='x')
        def choose(fraction):
            if fraction is None:
                set_events('')
                return
            try:
                threads = max(1, int(get_threads()))
                available = counts['forward']
                number = int(available*fraction)//threads*threads
                if number < threads:
                    label.set('Too few records for this fraction and thread count; reduce replay threads.')
                    return
                set_events(str(number))
            except ValueError:
                label.set('Enter a valid replay thread count first.')
        for text, fraction in (('Use 1%', .01), ('Use 10%', .1), ('Use all', None)):
            choice = ttk.Button(quick, text=text, state='normal' if counts['forward'] is not None else 'disabled', command=lambda f=fraction: choose(f))
            choice.pack(side='left', padx=(0, 4))
            choices.append(choice)
