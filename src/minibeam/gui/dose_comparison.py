"""Linked dose comparison slices inside Open dose."""
import tkinter as tk
from tkinter import filedialog, ttk

import numpy as np
import SimpleITK as sitk
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure

from minibeam.analysis.ct_validation import VIEWS
from minibeam.analysis.dose_colors import DOSE_PERCENT_MAX, dose_colormap
from minibeam.analysis.dose_comparison import DosePair
from minibeam.analysis.dose_view import DoseResult
from .background import LatestRead
from .slice_scroll import bind_slice_scroll


MODES = {'Dmax (Body when available)': 'dmax', 'Scored Dmax': 'scored-dmax',
         'Relative · shared point': 'relative', 'Saved values · same scale': 'saved'}


class DoseComparisonView(ttk.Frame):
    def __init__(self, parent, viewer, file_types):
        super().__init__(parent, padding=6)
        self.viewer, self.file_types = viewer, file_types
        self.reader = LatestRead(self)
        self.pair = None
        self.anchor = None
        toolbar = ttk.Frame(self)
        toolbar.pack(fill='x')
        ttk.Button(toolbar, text='Image…', command=self.open_candidate).pack(side='left', padx=3)
        ttk.Button(toolbar, text='Run…', command=lambda: self.open_candidate(folder=True)).pack(side='left', padx=3)
        self.mode = tk.StringVar(value=next(iter(MODES)))
        ttk.Label(toolbar, text='Normalization').pack(side='left', padx=(12, 3))
        mode = ttk.Combobox(toolbar, textvariable=self.mode, values=tuple(MODES), state='readonly', width=27)
        mode.pack(side='left')
        mode.bind('<<ComboboxSelected>>', self.draw)
        self.anchor_button = ttk.Button(toolbar, text='Set anchor', command=self.set_anchor, state='disabled')
        self.anchor_button.pack(side='left', padx=5)
        self.axis = tk.StringVar(value='z')
        ttk.Label(toolbar, text='Slice axis').pack(side='left', padx=(8, 3))
        axis = ttk.Combobox(toolbar, textvariable=self.axis, values=tuple('xyz'), state='readonly', width=3)
        axis.pack(side='left')
        axis.bind('<<ComboboxSelected>>', self.draw)
        self.status = tk.StringVar()
        ttk.Label(self, textvariable=self.status, wraplength=920).pack(fill='x', pady=4)
        self.figure = Figure(layout='constrained')
        self.canvas = FigureCanvasTkAgg(self.figure, master=self)
        NavigationToolbar2Tk(self.canvas, self).update()
        self.canvas.get_tk_widget().pack(fill='both', expand=True)
        bind_slice_scroll(self.canvas, lambda _, step: viewer.scroll_slice('xyz'.index(self.axis.get()), step), zoom=True)
        self.reset()

    def reset(self):
        self.reader.cancel()
        self.pair = None
        self.anchor = None
        self.plots = None
        self.figure.clear()
        self.canvas.draw_idle()
        self.status.set('Open a candidate dose to compare with the current reference.')

    def open_candidate(self, folder=False):
        if not self.viewer.ready:
            return
        options = dict(parent=self.winfo_toplevel(), initialdir=self.viewer.data.path.parent)
        path = (filedialog.askdirectory(**options) if folder
                else filedialog.askopenfilename(**options, filetypes=self.file_types))
        if not path:
            return
        reference, repo = self.viewer.data, self.viewer.repo
        self.status.set(f'Loading candidate  ·  {path}')

        def read():
            data = DoseResult(path, repo, load_anatomy=False, structure_names=(),
                              load_structure_masks=reference.body is None)
            pair = DosePair(reference, data)
            if pair.body is not None:
                # The default normalization scans the common mask once.
                try:
                    pair.body_dmax()
                except ValueError:
                    pass  # Other normalization modes may still be useful.
            return pair

        def apply(pair):
            self.pair = pair
            self.anchor = pair.display.TransformIndexToPhysicalPoint(self.indices())
            self.draw()

        self.reader.submit(read, apply, self.status.set)

    def indices(self):
        size = self.pair.display.GetSize()
        return [min(max(round(slider.get()), 0), n - 1) for slider, n in zip(self.viewer.sliders, size)]

    def set_anchor(self):
        if self.pair is not None:
            anchor = self.pair.display.TransformIndexToPhysicalPoint(self.indices())
            try:
                self.pair.scales('relative', anchor)
            except (ValueError, RuntimeError) as error:
                self.status.set(str(error))
                return
            self.anchor = anchor
            self.draw()

    def draw(self, event=None):
        self.anchor_button.state(['!disabled' if MODES[self.mode.get()] == 'relative' else 'disabled'])
        if self.pair is None:
            return
        try:
            self.draw_pair()
        except (ValueError, OSError, RuntimeError) as error:
            self.figure.clear()
            self.plots = None
            self.canvas.draw_idle()
            self.status.set(str(error))

    def setup_plots(self, h, v, extent, has_anatomy, units, delta_units):
        self.figure.clear()
        axes = self.figure.subplots(1, 3)
        anatomy_images, dose_images, cursors = [], [], []
        for i, (ax, title) in enumerate(zip(axes, ('Reference', 'Candidate', 'Candidate − reference'))):
            if has_anatomy:
                anatomy_images.append(ax.imshow([[0.]], origin='lower', extent=extent,
                                                 cmap='gray', vmin=-1000, vmax=1500))
            dose_images.append(ax.imshow([[0.]], origin='lower', extent=extent,
                                         cmap='coolwarm' if i == 2 else dose_colormap(),
                                         vmin=-1. if i == 2 else 0., vmax=1.,
                                         interpolation='nearest', alpha=.65 if has_anatomy else 1.))
            cursors.append((ax.axvline(0., color='gray', linewidth=.6, linestyle=':'),
                            ax.axhline(0., color='gray', linewidth=.6, linestyle=':')))
            ax.set(xlim=extent[:2], ylim=extent[2:], title=title,
                   xlabel=f'Image {"xyz"[h]} (mm)', ylabel=f'Image {"xyz"[v]} (mm)')
            ax.set_gid(f'ct-{i}')
            if h == 1:
                ax.invert_xaxis()
            if v == 1:
                ax.invert_yaxis()
        self.figure.colorbar(dose_images[0], ax=axes[:2], label=units, shrink=.8)
        self.figure.colorbar(dose_images[2], ax=axes[2], label=delta_units, shrink=.8)
        self.plots = (anatomy_images, dose_images, cursors)
        self.plotted_plane = None

    def draw_pair(self):
        reference, candidate = self.pair.results
        mode = MODES[self.mode.get()]
        body = self.pair.body
        if mode == 'dmax':
            ct = any(result.native_ct is not None or result.metadata.get('ct') or result.metadata.get('target_kind') == 'ct'
                     for result in self.pair.results)
            mode = 'body-dmax' if body is not None or ct else 'scored-dmax'
        scales, units = self.pair.scales(mode, self.anchor)
        display = self.pair.display
        indices = self.indices()
        axis, h, v = next(view for view in VIEWS if view[0] == 'xyz'.index(self.axis.get()))
        mask = body['native_mask'] if body is not None and not self.viewer.show_air.get() else None
        left, right, difference, stats = self.pair.plane(axis, indices[axis], scales, mask)
        spacing = display.GetSpacing()
        x = (np.arange(left.shape[1]) - (left.shape[1] - 1) / 2) * spacing[h]
        y = (np.arange(left.shape[0]) - (left.shape[0] - 1) / 2) * spacing[v]
        extent = [x[0] - spacing[h]/2, x[-1] + spacing[h]/2, y[0] - spacing[v]/2, y[-1] + spacing[v]/2]
        delta_units = units if mode == 'saved' else 'percentage points'
        plot_key = (id(self.pair), id(display), axis, units, delta_units)
        if self.plots is None or self.plot_key != plot_key:
            self.setup_plots(h, v, extent, reference.native_ct is not None, units, delta_units)
            self.plot_key = plot_key
        anatomy_images, dose_images, cursors = self.plots
        if self.plotted_plane is not difference:
            if anatomy_images:
                anatomy = np.moveaxis(sitk.GetArrayViewFromImage(reference.native_ct), 2-axis, 0)[indices[axis]]
                for image in anatomy_images:
                    image.set_data(anatomy)
            maximum = max(reference.maximum * scales[0], candidate.maximum * scales[1], 1e-20)
            if mode == 'scored-dmax' or mode == 'body-dmax' and mask is not None:
                maximum = DOSE_PERCENT_MAX
            delta_max = np.nanmax(np.abs(difference), initial=0.) or 1.
            for image, values, limits in zip(dose_images, (left, right, difference),
                                             ((0., maximum), (0., maximum), (-delta_max, delta_max))):
                image.set_data(values)
                image.set_clim(*limits)
            self.plotted_plane = difference
        for vertical, horizontal in cursors:
            vertical.set_xdata([x[indices[h]]] * 2)
            horizontal.set_ydata([y[indices[v]]] * 2)
        rmse = 'no shared dose samples' if stats['rmse'] is None else f'RMSE {stats["rmse"]:.4g} {delta_units}'
        scale_note = ''
        if mode == 'relative':
            scale_note = f' · Anchor {tuple(round(x, 3) for x in self.anchor)} mm'
        elif mode == 'body-dmax':
            maxima, shared = self.pair.body_dmax()
            scale_note = f' · Body Dmax {maxima[0]:.4g} / {maxima[1]:.4g} · Shared Body coverage {shared:.1%}'
        self.status.set(f'{reference.path}  ↔  {candidate.path}\n'
                        f'Slice overlap {stats["common_samples"]:,}/{stats["reference_samples"]:,} reference samples'
                        f' · {rmse}{scale_note}')
        self.canvas.draw_idle()
