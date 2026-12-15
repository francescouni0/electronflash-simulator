"""Select a mouse CT interval and inspect an automatic Body draft."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from uuid import uuid4
import tkinter as tk
from tkinter import ttk, filedialog, messagebox

import numpy as np
import SimpleITK as sitk
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

from minibeam.io.ct import load_ct
from minibeam.io.mouse import prepare_interval, save_mouse_bundle, planning_values
from .ct_import import select_series
from .slice_scroll import bind_slice_scroll, next_slice


class MouseImport:
    def __init__(self, parent, form, repo):
        self.form, self.repo = form, Path(repo)
        self.image = self.source = self.draft = None
        self.future = None
        self.executor = ThreadPoolExecutor(max_workers=1)
        self.window = tk.Toplevel(parent)
        self.window.title('Import mouse CT · slice interval & Body')
        self.window.geometry('1050x850')
        self.window.protocol('WM_DELETE_WINDOW', self.close)
        self.status = tk.StringVar(value='Choose a CT volume or a DICOM CT folder.')
        source_bar = ttk.Frame(self.window, padding=12); source_bar.pack(fill='x')
        self.source_buttons = []
        for title, folder in (('Choose CT volume…', False), ('Choose DICOM folder…', True)):
            button = ttk.Button(source_bar, text=title, command=lambda f=folder: self.choose_source(f))
            button.pack(side='left', padx=4); self.source_buttons.append(button)
        ttk.Label(self.window, textvariable=self.status, padding=(16, 0), wraplength=1000).pack(fill='x')
        controls = ttk.Frame(self.window, padding=12); controls.pack(fill='x')
        self.first, self.last = tk.StringVar(value='1'), tk.StringVar(value='1')
        self.threshold, self.opening = tk.StringVar(value='-350'), tk.StringVar(value='1')
        self.inputs = []
        for title, variable in (('First slice', self.first), ('Last slice (included)', self.last),
                                ('Body threshold (HU)', self.threshold), ('Cradle separation (mm)', self.opening)):
            cell = ttk.Frame(controls); cell.pack(side='left', padx=6)
            ttk.Label(cell, text=title).pack(anchor='w')
            entry = ttk.Spinbox(cell, textvariable=variable, width=16, from_=1, to=1) if variable in (self.first, self.last) else ttk.Entry(cell, textvariable=variable, width=16)
            entry.pack(fill='x'); self.inputs.append(entry)
            variable.trace_add('write', self.settings_changed)
        ttk.Label(self.window, text='Slices are numbered 1…N along native image Z, in loaded physical order. '
                  'They are not DICOM InstanceNumbers. The interval is saved as a new CT; original files stay intact.',
                  padding=(16, 4), wraplength=1000).pack(fill='x')
        self.figure = Figure(figsize=(8, 5), layout='constrained')
        self.canvas = FigureCanvasTkAgg(self.figure, master=self.window)
        self.canvas.get_tk_widget().pack(fill='both', expand=True)
        NavigationToolbar2Tk(self.canvas, self.window).update()
        bind_slice_scroll(self.canvas, self.scroll_slice, single_axis=lambda: 2)
        self.slider = ttk.Scale(self.window, from_=1, to=1, command=self.draw_slice)
        self.slider.pack(fill='x', padx=18, pady=6)
        footer = ttk.Frame(self.window, padding=12); footer.pack(fill='x')
        self.preview_button = ttk.Button(footer, text='Preview automatic Body', command=self.preview_body)
        self.preview_button.pack(side='left')
        self.use_button = ttk.Button(footer, text='Use CT & Body', command=self.use)
        self.use_button.pack(side='right')
        ttk.Label(self.window, text='Automatic draft: check the contour, especially cradle contacts and small anatomy. '
                  'Body calculation stays as before: bounding box + your current margin. Scroll over the image to browse slices.',
                  padding=(16, 8), wraplength=1000).pack(fill='x')
        self.update_controls()

    def update_controls(self):
        busy = self.future is not None
        for widget in self.source_buttons:
            widget.configure(state='disabled' if busy else 'normal')
        for widget in self.inputs:
            widget.configure(state='disabled' if busy or self.image is None else 'normal')
        self.preview_button.configure(state='normal' if not busy and self.image is not None else 'disabled')
        self.use_button.configure(state='normal' if not busy and self.draft is not None else 'disabled')

    def start(self, operation, finished, text):
        self.status.set(text)
        self.future = self.executor.submit(operation)
        self.update_controls()
        self.window.after(100, lambda: self.poll(finished))

    def poll(self, finished):
        if not self.future.done():
            self.window.after(100, lambda: self.poll(finished)); return
        future, self.future = self.future, None
        try:
            finished(future.result())
        except (ValueError, OSError, RuntimeError) as error:
            self.status.set(str(error))
            messagebox.showerror('Mouse CT import', str(error), parent=self.window)
        if self.window.winfo_exists():
            self.update_controls()

    def choose_source(self, folder):
        path = (filedialog.askdirectory(parent=self.window) if folder else
                filedialog.askopenfilename(parent=self.window, filetypes=(
                    ('CT volumes', '*.nii *.nii.gz *.mhd *.mha *.nrrd *.nhdr'), ('All files', '*'))))
        if not path:
            return
        try:
            series = select_series(self.window, path) if folder else None
            if folder and series is None:
                return
            self.start(lambda: load_ct(path, series), self.source_loaded, 'Loading CT and recording source provenance…')
        except (ValueError, OSError, RuntimeError) as error:
            messagebox.showerror('Cannot load mouse CT', str(error), parent=self.window)

    def source_loaded(self, result):
        self.image, self.source = result
        self.draft = None
        count = self.image.GetSize()[2]
        for widget in self.inputs[:2]:
            widget.configure(to=count)
        self.first.set('1'); self.last.set(str(count))
        self.slider.set((count+1)//2)
        self.status.set(f"{self.source['path']} · {self.image.GetSize()} voxels · {self.image.GetSpacing()} mm")
        self.draw_slice()

    def settings(self):
        first, last = int(self.first.get()), int(self.last.get())
        if self.image is None or not 1 <= first <= last <= self.image.GetSize()[2]:
            raise ValueError('Choose an ordered slice interval within the loaded CT')
        threshold, opening = float(self.threshold.get()), float(self.opening.get())
        if not np.isfinite([threshold, opening]).all() or opening < 0:
            raise ValueError('Body settings must be finite; cradle separation must be nonnegative')
        return first, last, threshold, opening

    def settings_changed(self, *args):
        self.draft = None
        if not hasattr(self, 'use_button'):
            return
        self.update_controls()
        try:
            first, last, _, _ = self.settings()
            self.slider.configure(from_=first, to=last)
            self.slider.set(np.clip(self.slider.get(), first, last))
            self.draw_slice()
        except ValueError:
            pass  # Spinbox edits may temporarily be empty or an unfinished interval.

    def preview_body(self):
        try:
            settings = self.settings()
            self.start(lambda: prepare_interval(self.image, *settings), self.body_ready,
                       'Building Body draft on a bounded grid; CT and dose grid settings are preserved…')
        except ValueError as error:
            messagebox.showerror('Check mouse CT settings', str(error), parent=self.window)

    def body_ready(self, result):
        self.draft = result
        properties = result[2]['body_properties']
        self.status.set(f"Body draft ready · {properties['volume_mm3']:.3g} mm³. Inspect slices, then use CT & Body.")
        self.draw_slice()

    def draw_slice(self, value=None):
        if self.image is None:
            return
        index = int(np.clip(round(self.slider.get())-1, 0, self.image.GetSize()[2]-1))
        plane = sitk.GetArrayViewFromImage(self.image)[index]
        spacing = self.image.GetSpacing(); size = self.image.GetSize()
        extent = [0, size[0]*spacing[0], 0, size[1]*spacing[1]]
        self.figure.clear(); axis = self.figure.subplots()
        axis.imshow(plane, origin='lower', extent=extent, cmap='gray', vmin=-1000, vmax=1500)
        if self.draft is not None:
            image, mask, report = self.draft
            local_index = index-report['slice_interval']['first_slice']+1
            if 0 <= local_index < image.GetSize()[2]:
                body = sitk.GetArrayViewFromImage(mask)[local_index]
                if body.any() and not body.all():
                    axis.contour(body, levels=[.5], origin='lower', extent=extent, colors=['#4ade80'], linewidths=1.2)
        point = self.image.TransformIndexToPhysicalPoint([0, 0, index])
        axis.set(title=f'Native image Z · slice {index+1} / {size[2]} · slice origin {tuple(round(v, 2) for v in point)} mm',
                 xlabel='Image X (mm)', ylabel='Image Y (mm)')
        self.canvas.draw_idle()

    def scroll_slice(self, axis, step):
        if self.image is not None:
            first, last = int(float(self.slider.cget('from'))), int(float(self.slider.cget('to')))
            index = next_slice(self.slider.get()-first, step, last-first+1)+first
            self.slider.set(index)
            self.draw_slice()

    def use(self):
        image, body, preparation = self.draft
        output = self.repo/'data/local/mouse-imports'/uuid4().hex[:12]
        self.start(lambda: save_mouse_bundle(image, body, preparation, self.source, output), self.apply,
                   'Saving the selected CT interval and its aligned Body mask…')

    def apply(self, output):
        if self.form.key != 'mouse':
            raise ValueError('Return to Preclinical → Mouse before applying this import')
        centroid = self.draft[2]['body_properties']['centroid_mm']
        self.form.render(planning_values(self.form.values(), output, centroid))
        self.executor.shutdown(wait=False)
        self.window.destroy()

    def close(self):
        if self.future is not None:
            self.status.set('Preparation is still running; close after it finishes.')
            return
        self.executor.shutdown(wait=False)
        self.window.destroy()
