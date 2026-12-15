"""Browse saved dose without starting transport or editing simulation settings."""
from copy import copy
from pathlib import Path
import tkinter as tk
from tkinter import ttk, filedialog, messagebox

import numpy as np
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure

from minibeam.analysis.dose_view import DoseResult, plot_slices, plot_dvhs
from .background import LatestRead
from .theme import fit_window
from .slice_scroll import bind_slice_scroll, next_slice


FILE_TYPES = (("3D dose images", "*.mhd *.mha *.nii *.nii.gz *.nrrd *.nhdr"), ("All files", "*"))
DVH_METHODS={'Native structures · linear dose':('structure','linear'),
             'Native structures · nearest dose':('structure','nearest'),
             'Dose grid · legacy mask sampling':('dose','nearest')}


def peak_point(data):
    """Locate the initial cursor without allocating another full dose volume."""
    body = data.body
    if body is None:
        index = np.unravel_index(data.dose.argmax(), data.dose.shape)
    else:
        best = -1.
        index = (0, 0, 0)
        for z, (dose, mask) in enumerate(zip(data.dose, body['mask'])):
            if not mask.any():
                continue
            plane = np.where(mask, dose, -1.)
            maximum = plane.max()
            if maximum > best:
                best = maximum
                index = (z, *np.unravel_index(plane.argmax(), plane.shape))
    return data.image.TransformIndexToPhysicalPoint([int(i) for i in reversed(index)])


class DoseViewer:
    def __init__(self, parent, path, repo):
        self.repo = Path(repo)
        self.data = None
        self.ready = False
        self.window = tk.Toplevel(parent)
        self.window.title('Saved dose · isodoses & DVH')
        fit_window(self.window, 1450, 900)
        self.reader = LatestRead(self.window)
        self.dvh_reader = LatestRead(self.window)
        self.status = tk.StringVar()
        bar = self.actions = ttk.Frame(self.window, padding=6)
        bar.pack(fill='x')
        for title, action in (('Open dose…', self.open_dose), ('Open run folder…', lambda: self.open_dose(folder=True)),
                              ('Compare dose…', self.open_comparison),
                              ('Load CT…', self.load_ct), ('Load structures…', self.load_structures),
                              ('Load mask folder…', lambda: self.load_structures(folder=True))):
            ttk.Button(bar, text=title, command=action).pack(side='left', padx=3)
        status = ttk.Label(self.window, textvariable=self.status, padding=(12, 0, 12, 4))
        status.pack(fill='x')
        status.bind('<Configure>', lambda event: status.configure(wraplength=max(100, event.width-24)))
        controls = ttk.Frame(self.window, padding=(12, 0))
        controls.pack(fill='x')
        self.relative = tk.BooleanVar(value=True)
        self.reference = tk.StringVar()
        self.reference_region = tk.StringVar()
        self.levels = tk.StringVar(value='10 20 50 80 95')
        self.show_isodoses = tk.BooleanVar(value=True)
        ttk.Checkbutton(controls, text='Relative dose (%)', variable=self.relative, command=self.redraw).pack(side='left')
        ttk.Label(controls, text='Reference (saved units)').pack(side='left', padx=(12, 4))
        self.reference_entry = ttk.Entry(controls, textvariable=self.reference, width=14)
        self.reference_entry.pack(side='left')
        ttk.Checkbutton(controls, text='Isodoses (%)', variable=self.show_isodoses,
                        command=self.isodoses_changed).pack(side='left', padx=(12, 4))
        self.levels_entry = ttk.Entry(controls, textvariable=self.levels, width=22)
        self.levels_entry.pack(side='left')
        ttk.Button(controls, text='Apply', command=self.redraw).pack(side='left', padx=8)
        reference_bar = ttk.Frame(self.window, padding=(12, 5))
        reference_bar.pack(fill='x')
        ttk.Label(reference_bar, text='Normalize to').pack(side='left')
        self.reference_menu = ttk.Combobox(reference_bar, textvariable=self.reference_region,
                                           state='readonly', width=42)
        self.reference_menu.pack(side='left', padx=8)
        self.reference_menu.bind('<<ComboboxSelected>>', self.reference_changed)
        self.show_air = tk.BooleanVar(value=False)
        self.air_toggle = ttk.Checkbutton(reference_bar, text='Include air outside Body',
                                          variable=self.show_air, command=self.redraw)
        self.air_toggle.pack(side='left', padx=8)
        self.build_delivery()
        slices = ttk.Frame(self.window, padding=(12, 4))
        slices.pack(fill='x')
        self.sliders, self.slice_labels = [], []
        for axis in 'xyz':
            row = ttk.Frame(slices)
            row.pack(side='left', fill='x', expand=True, padx=4)
            label = ttk.Label(row, width=16)
            label.pack(side='left')
            slider = ttk.Scale(row, command=self.slice_changed)
            slider.pack(side='left', fill='x', expand=True)
            self.sliders.append(slider)
            self.slice_labels.append(label)
        self.comparison = None
        self.notebook = notebook = ttk.Notebook(self.window)
        notebook.pack(fill='both', expand=True, padx=10, pady=8)
        notebook.bind('<<NotebookTabChanged>>', lambda event: self.redraw())
        views = ttk.Frame(notebook)
        self.dvh_tab = dvh = ttk.Frame(notebook)
        notebook.add(views, text='Dose & isodoses')
        notebook.add(dvh, text='DVH & structure statistics')
        self.figure, self.dvh_figure = Figure(layout='constrained'), Figure(layout='constrained')
        self.canvas = FigureCanvasTkAgg(self.figure, master=views)
        NavigationToolbar2Tk(self.canvas, views).update()
        self.canvas.get_tk_widget().pack(fill='both', expand=True)
        bind_slice_scroll(self.canvas, self.scroll_slice, zoom=True)
        sidebar = ttk.Frame(dvh, padding=8)
        sidebar.pack(side='left', fill='y')
        ttk.Label(sidebar, text='Select structures / regions').pack(anchor='w')
        self.dvh_method=tk.StringVar(value=next(iter(DVH_METHODS)))
        ttk.Label(sidebar,text='DVH evaluation').pack(anchor='w',pady=(8,2))
        method=ttk.Combobox(sidebar,textvariable=self.dvh_method,values=tuple(DVH_METHODS),state='readonly',width=38)
        method.pack(fill='x');method.bind('<<ComboboxSelected>>',self.region_changed)
        self.regions = tk.Listbox(sidebar, selectmode='multiple', exportselection=False, width=42, height=12)
        self.regions.pack(fill='y', expand=True, pady=6)
        self.regions.bind('<<ListboxSelect>>', self.region_changed)
        ttk.Label(sidebar, text='Native masks preserve small structures. Dose is sampled from the saved grid; interpolation adds no scored detail. Regions outside that grid have no complete DVH.',
                  wraplength=300).pack(fill='x')
        chart = ttk.Frame(dvh)
        chart.pack(side='left', fill='both', expand=True)
        self.dvh_canvas = FigureCanvasTkAgg(self.dvh_figure, master=chart)
        NavigationToolbar2Tk(self.dvh_canvas, chart).update()
        columns = ('region', 'volume', 'mean', 'd95', 'max', 'status')
        self.stats = ttk.Treeview(chart, columns=columns, show='headings', height=4)
        for name, heading in zip(columns, ('Region', 'Volume (cc)', 'Mean', 'D95', 'Maximum', 'Coverage / status')):
            self.stats.heading(name, text=heading)
            self.stats.column(name, width=79 if name != 'status' else 195, minwidth=52)
        self.stats.pack(fill='x', padx=5, pady=5)
        scroll = ttk.Scrollbar(chart, orient='horizontal', command=self.stats.xview)
        scroll.pack(fill='x', padx=5)
        self.stats.configure(xscrollcommand=scroll.set)
        self.dvh_note=tk.StringVar()
        ttk.Label(chart,textvariable=self.dvh_note,wraplength=950).pack(fill='x',padx=5,pady=5)
        self.dvh_canvas.get_tk_widget().pack(fill='both', expand=True)
        ttk.Label(self.window, text='Scroll for slices · Ctrl+scroll to zoom · Body clipping is display only. '
                  'Pulses and absolute Gy come only from the output calibration (Results → Output calibration…).',
                  padding=5, wraplength=950).pack(side='bottom', before=notebook, fill='x')
        self.records = None
        self.read_data(path)

    def read_data(self, path, kind='dose'):
        self.ready = False
        self.dvh_reader.cancel()
        if self.comparison is not None:
            self.comparison.reader.cancel()
        for button in self.actions.winfo_children():
            button.state(['disabled'])
        self.status.set(f'Loading {kind}  ·  {path}')
        repo, original = self.repo, self.data

        def read():
            if kind == 'dose':
                data = DoseResult(path, repo)
                data.normalization_references()
                return data, peak_point(data)
            # Apply changes on a separate object so a failed load keeps the previous view.
            data = copy(original)
            if kind == 'CT':
                data.load_ct(path)
            else:
                data.load_structures(path)
                data.normalization_references()
            return data, peak_point(data)

        def finish():
            for button in self.actions.winfo_children():
                button.state(['!disabled'])
            self.ready = self.data is not None

        def failed(error):
            finish()
            self.status.set(str(error))
            messagebox.showerror(f'Cannot load {kind}', error, parent=self.window)
            if self.data is None:
                self.window.destroy()
            else:
                self.redraw()

        def apply(result):
            data, self.peak = result
            self.data = data
            finish()
            if kind == 'dose':
                self.reset()
                return
            if self.comparison is not None and self.comparison.pair is not None:
                from minibeam.analysis.dose_comparison import DosePair
                self.comparison.pair = DosePair(data, self.comparison.pair.results[1])
            if kind == 'CT':
                self.figure.clear()
                self.configure_slices()
            else:
                self.rx_menu.configure(values=list(self.reference_options()))
                self.configure_references()
                self.populate_regions()
            self.redraw()

        self.reader.submit(read, apply, failed)

    def reset(self):
        self.ready = False
        self.dvh_reader.cancel()
        self.figure.clear()
        if self.comparison is not None:
            self.comparison.reset()
        self.show_air.set(False)
        self.configure_delivery()
        self.configure_references()
        self.configure_slices()
        self.populate_regions()
        self.ready = True
        self.redraw()

    def configure_slices(self):
        ready=self.ready
        self.ready=False
        display=self.data.display_image
        for axis, slider in enumerate(self.sliders):
            count = display.GetSize()[axis]
            slider.configure(from_=0, to=max(1, count-1), state='disabled' if count == 1 else 'normal')
        point = self.peak
        indices=np.clip(np.rint(display.TransformPhysicalPointToContinuousIndex(point)),0,np.asarray(display.GetSize())-1)
        for slider, index in zip(self.sliders, indices):
            slider.set(int(index))
        self.ready=ready

    def populate_regions(self):
        self.regions.delete(0, 'end')
        self.names = ['Scored volume', *[entry['name'] for entry in self.data.structures]]
        self.regions.insert('end', 'Scored volume (all scored voxels)')
        for entry in self.data.structures:
            text = entry['name']
            if entry['status'] != 'Covered':
                text += f" — {100*entry['coverage_fraction']:.1f}% covered; DVH unavailable"
            elif not entry['dose_grid_voxels']:
                text += ' — native sampling needed'
            self.regions.insert('end', text)
        self.regions.selection_set(1 if self.data.structures else 0, 'end')
        self.records = None

    def selected(self):
        return [self.names[index] for index in self.regions.curselection()]

    def parameters(self):
        if self.reference_region.get() != 'Custom value':
            choices = self.references()
            if self.reference_region.get() not in choices:
                self.reference_region.set(next(iter(choices)))
            self.reference.set(f'{choices[self.reference_region.get()] or 1.:.12g}')
        reference = float(self.reference.get())
        levels = [float(value) for value in self.levels.get().replace(',', ' ').split()] if self.show_isodoses.get() else []
        if not np.isfinite(reference) or reference <= 0 or not np.isfinite(levels).all() or any(level <= 0 for level in levels):
            raise ValueError('Reference and isodose percentages must be finite positive numbers')
        return reference, levels

    def isodoses_changed(self):
        self.levels_entry.state(['!disabled' if self.show_isodoses.get() else 'disabled'])
        self.redraw()

    def configure_references(self):
        choices = self.references()
        self.reference_menu.configure(values=list(choices) if self.data.body is not None else [*choices, 'Custom value'])
        default = self.PRESCRIPTION_REFERENCE if self.PRESCRIPTION_REFERENCE in choices else self.data.default_reference
        self.reference_region.set(default)
        self.reference.set(f'{choices[default] or 1.:.12g}')
        self.reference_entry.configure(state='readonly')
        self.air_toggle.configure(state='normal' if self.data.body is not None else 'disabled')

    def reference_changed(self, event=None):
        self.reference_entry.configure(state='normal' if self.reference_region.get() == 'Custom value' else 'readonly')
        self.redraw()

    # ------------------------------------------------------------ delivery

    PRESCRIPTION_REFERENCE = 'Prescription (100 %)'

    def build_delivery(self):
        """Pulses at a Wp give the absolute dose; a prescription only chooses the pulses."""
        from .commands import WORKING_POINTS
        box = ttk.LabelFrame(self.window, text='Delivery', padding=(10, 4))
        box.pack(fill='x', padx=12, pady=(2, 4))
        first, second = ttk.Frame(box), ttk.Frame(box)
        first.pack(fill='x')
        second.pack(fill='x', pady=(4, 0))
        self.calibration = dict(status='relative', reason='no dose loaded')
        self.scaling = 'saved'
        self.rx = None
        self.rx_dose = tk.StringVar(value='2')
        self.rx_reference = tk.StringVar()
        self.rx_depth = tk.StringVar(value='12.42')
        self.abs_wp = tk.StringVar(value='1.6')
        self.abs_pulses = tk.StringVar(value='1')
        self.delivery_note = tk.StringVar()
        ttk.Label(first, text='Prescribe').pack(side='left')
        ttk.Entry(first, textvariable=self.rx_dose, width=7).pack(side='left', padx=(4, 2))
        ttk.Label(first, text='Gy to').pack(side='left', padx=(0, 4))
        self.rx_menu = ttk.Combobox(first, textvariable=self.rx_reference, state='readonly', width=34)
        self.rx_menu.pack(side='left')
        self.rx_menu.bind('<<ComboboxSelected>>', lambda event: self.reference_kind_changed())
        self.depth_label = ttk.Label(first, text='depth (mm)')
        self.depth_entry = ttk.Entry(first, textvariable=self.rx_depth, width=7)
        self.compute_button = ttk.Button(first, text='Compute pulses', command=self.compute_delivery)
        self.compute_button.pack(side='right')
        ttk.Label(second, text='Wp').pack(side='left')
        self.wp_menu = ttk.Combobox(second, textvariable=self.abs_wp, values=WORKING_POINTS, width=6)
        self.wp_menu.pack(side='left', padx=(4, 10))
        self.wp_menu.bind('<<ComboboxSelected>>', lambda event: self.redraw())
        ttk.Label(second, text='Pulses').pack(side='left')
        self.pulses_entry = ttk.Entry(second, textvariable=self.abs_pulses, width=8)
        self.pulses_entry.pack(side='left', padx=(4, 6))
        self.pulses_entry.bind('<Return>', lambda event: self.redraw())
        self.show_button = ttk.Button(second, text='Show dose', command=self.show_pulses)
        self.show_button.pack(side='left')
        note = ttk.Label(second, textvariable=self.delivery_note, wraplength=900, justify='left')
        note.pack(side='left', padx=10, fill='x', expand=True)

    def reference_options(self):
        """Prescription references for this dose: recorded target and isocentre, loaded structures, point."""
        from minibeam.analysis.prescription import REFERENCES, available
        options = {}
        for key in available(self.data.metadata, self.data.path.parent):
            if key == 'dmax':
                continue
            options['Cursor point (slice intersection)' if key == 'point' else REFERENCES[key]] = ('recorded', key)
        if not any(kind == 'target-mean' for _, kind in options.values()):
            for entry in self.data.structures:
                if entry['name'].strip().casefold() == 'body' or entry['status'] != 'Covered':
                    continue
                for key, text in (('target-mean', 'mean'), ('target-d50', 'D50'), ('target-d95', 'D95')):
                    options[f"{entry['name']} {text}"] = ('structure', (entry['name'], key))
        point = options.pop('Cursor point (slice intersection)', None)
        if point:
            options['Cursor point (slice intersection)'] = point
        return options

    def reference_kind_changed(self):
        option = self.reference_options().get(self.rx_reference.get())
        depth = option == ('recorded', 'axis-depth')
        for widget in (self.depth_label, self.depth_entry):
            if depth:
                widget.pack(side='left', padx=(8, 2), before=self.compute_button)
            else:
                widget.pack_forget()

    def configure_delivery(self):
        """Read the run's calibration, prescription and delivery when a dose opens."""
        from minibeam.analysis.output_calibration import for_dose, DEFAULT_WORKING_POINT
        from minibeam.analysis.prescription import REFERENCES
        metadata = self.data.metadata
        self.calibration = for_dose(self.data.path, metadata)
        calibrated = self.calibration['status'] == 'calibrated'
        for widget in (self.wp_menu, self.pulses_entry, self.show_button):
            widget.state(['!disabled'] if calibrated else ['disabled'])
        self.abs_wp.set(str((metadata.get('delivery_request') or {}).get('working_point', DEFAULT_WORKING_POINT)))
        self.abs_pulses.set('1')
        options = self.reference_options()
        self.rx_menu.configure(values=list(options))
        self.rx_reference.set(next(iter(options), ''))
        self.rx = None
        rx = metadata.get('prescription') or {}
        if rx.get('dose_filename') == self.data.path.name and rx.get('reference') != 'dmax' and rx.get('saved_reference_value'):
            self.rx_dose.set(f"{rx['dose_gy']:g}")
            label = REFERENCES.get(rx.get('reference'))
            if label in options:
                self.rx_reference.set(label)
            self.rx = dict(dose_gy=rx['dose_gy'], saved_value=rx['saved_reference_value'], label=rx.get('reference_label', label))
        self.reference_kind_changed()
        record = ((metadata.get('absolute_dose') or {}).get('prescription') or {})
        if calibrated and record.get('pulses'):
            self.abs_pulses.set(str(record['pulses']))
        self.scaling = 'absolute' if calibrated else ('relative-rx' if self.rx else 'saved')
        if self.scaling != 'saved':
            self.relative.set(False)

    def prescription_value(self):
        """Saved-unit dose at the chosen prescription reference."""
        from minibeam.analysis.prescription import reference_value, sample_point, target_statistic
        option = self.reference_options().get(self.rx_reference.get())
        if option is None:
            raise ValueError('Choose where the prescription applies')
        kind, key = option
        if kind == 'structure':
            name, statistic = key
            entry = next(e for e in self.data.structures if e['name'] == name)
            return target_statistic(entry['samples']['linear'], statistic), f'{name} {statistic.split("-")[1]}'
        if key == 'point':
            display = self.data.display_image
            indices = np.clip([round(slider.get()) for slider in self.sliders], 0, np.asarray(display.GetSize())-1)
            point = display.TransformIndexToPhysicalPoint([int(v) for v in indices])
            return sample_point(self.data.image, point), 'point ' + ', '.join(f'{v:.1f}' for v in point) + ' mm'
        depth = float(self.rx_depth.get()) if key == 'axis-depth' else None
        found = reference_value(self.data.image, self.data.metadata, self.data.path.parent, key, depth_mm=depth)
        return found['value'], found['label']

    def compute_delivery(self):
        try:
            dose = float(self.rx_dose.get())
            if not np.isfinite(dose) or dose <= 0:
                raise ValueError('Prescription dose must be a positive number of Gy')
            value, label = self.prescription_value()
            if value <= 0:
                raise ValueError(f'No dose at {label}')
            self.rx = dict(dose_gy=dose, saved_value=value, label=label)
            if self.calibration.get('status') == 'calibrated':
                from minibeam.analysis.output_calibration import pulses_for
                result = pulses_for(self.calibration, self.abs_wp.get(), dose / value)
                if self.calibration.get('per_unit_weight'):
                    self.abs_pulses.set(f"{result['exact_pulses']:.4g}")
                else:
                    self.abs_pulses.set(str(result['pulses']))
                self.scaling = 'absolute'
            else:
                self.scaling = 'relative-rx'
        except (ValueError, KeyError, StopIteration) as error:
            messagebox.showerror('Prescription', str(error), parent=self.window)
            return
        self.relative.set(False)
        self.configure_references()
        self.redraw()

    def show_pulses(self):
        self.scaling = 'absolute'
        self.relative.set(False)
        self.redraw()

    def current_scale(self):
        """Saved dose -> displayed dose, its units, and the absolute details when calibrated."""
        if self.scaling == 'absolute' and self.calibration.get('status') == 'calibrated':
            from minibeam.analysis.output_calibration import absolute
            try:
                pulses = float(self.abs_pulses.get())
            except ValueError:
                raise ValueError('Pulses must be a positive number') from None
            scale = absolute(self.calibration, self.abs_wp.get(), pulses)
            unit = ' per unit field weight' if self.calibration.get('per_unit_weight') else ''
            return scale['gy_per_saved_unit'], f"Gy · {pulses:g} pulses{unit} at Wp {scale['working_point']}", scale
        if self.scaling == 'relative-rx' and self.rx:
            return self.rx['dose_gy'] / self.rx['saved_value'], 'Gy (relative: scaled to the prescription, not a delivery)', None
        return 1., self.data.units, None

    def dose_scaling(self):
        scale, units, details = self.current_scale()
        self.delivery_note.set(self.delivery_text(scale, details))
        return scale, units

    def delivery_text(self, scale, details):
        maximum = self.data.normalization_maximum
        region = 'Body' if self.data.body is not None else 'scored'
        parts = []
        if details is not None:
            parts.append(f"{details['gy_per_pulse']:.3g} Gy/pulse at the calibration point")
            if self.rx:
                at = self.rx['saved_value'] * scale
                parts.append(f"{self.rx['label']}: {at:.3g} Gy ({100 * at / self.rx['dose_gy']:.1f} % of {self.rx['dose_gy']:g} Gy)")
            if self.calibration.get('per_unit_weight') and self.data.metadata.get('fields'):
                pulses = float(self.abs_pulses.get())
                parts.append('per field: ' + ', '.join(f"{f['name']} {max(1, round(pulses * f['weight']))}"
                                                       for f in self.data.metadata['fields']))
            parts.append(f"{region} maximum {maximum * scale:.3g} Gy"
                         + (f" ({100 * maximum * scale / self.rx['dose_gy']:.0f} %)" if self.rx else ''))
            if details.get('warning'):
                parts.append(details['warning'])
            if self.calibration.get('collimation_note'):
                parts.append('shaper/applicator effect predicted, not validated')
            return ' · '.join(parts)
        if self.calibration.get('status') != 'calibrated':
            text = f"Relative only: {self.calibration.get('reason')}"
            if self.rx and self.scaling == 'relative-rx':
                text += (f" · {self.rx['dose_gy']:g} Gy to {self.rx['label']} · {region} maximum "
                         f"{maximum * scale:.3g} Gy ({100 * maximum * scale / self.rx['dose_gy']:.0f} %)")
            return text
        return ''

    def references(self):
        """Isodose/percentage references, plus the prescription when one is set."""
        choices = dict(self.data.normalization_references())
        if self.rx and self.scaling != 'saved':
            scale = self.current_scale()[0]
            choices = {self.PRESCRIPTION_REFERENCE: self.rx['dose_gy'] / scale, **choices}
        return choices

    def update_cursor(self, display=None):
        display = self.data.display_image if display is None else display
        indices = np.clip([round(slider.get()) for slider in self.sliders], 0, np.asarray(display.GetSize())-1)
        for axis, label in enumerate(self.slice_labels):
            label.configure(text=f'{"XYZ"[axis]}  {indices[axis]+1} / {display.GetSize()[axis]}')
        point = display.TransformIndexToPhysicalPoint([int(value) for value in indices])
        note = ' · '.join(self.data.notes)
        self.status.set(f'{self.data.path.name} · scored dose: {self.data.image.GetSize()} · anatomy: {display.GetSize()} · units: {self.data.units}\n'
                        f'Slice intersection physical coordinates: {tuple(round(v, 3) for v in point)} mm. {note}')
        return indices

    def draw_slices(self):
        indices = self.update_cursor()
        reference, levels = self.parameters()
        scale, units = self.dose_scaling()
        _,interpolation=DVH_METHODS[self.dvh_method.get()]
        plot_slices(self.data, indices, levels, reference, self.relative.get(), self.selected(), self.figure, scale, units,interpolation,
                    clip_to_body=not self.show_air.get(), preserve_view=True)
        self.canvas.draw_idle()

    def draw_dvh(self):
        reference, _ = self.parameters()
        if self.records is None:
            sampling, interpolation = DVH_METHODS[self.dvh_method.get()]
            data, selected = self.data, self.selected()
            self.dvh_note.set('Computing statistics…')
            self.stats.delete(*self.stats.get_children())
            self.dvh_figure.clear()
            self.dvh_canvas.draw_idle()

            def apply(records):
                self.records = records
                self.redraw()

            self.dvh_reader.submit(lambda: data.dvhs(selected, sampling, interpolation),
                                   apply, self.dvh_note.set)
            return
        scale, units = self.dose_scaling()
        plot_dvhs(self.records, reference, self.relative.get(), units, self.dvh_figure, scale)
        self.dvh_canvas.draw_idle()
        factor = 100/reference if self.relative.get() else scale
        for name in ('mean', 'd95', 'max'):
            self.stats.heading(name, text={'mean': 'Mean', 'd95': 'D95', 'max': 'Maximum'}[name]+(' (%)' if self.relative.get() else (' (Gy)' if self.scaling != 'saved' else ' (saved units)')))
        self.stats.delete(*self.stats.get_children())
        for record in self.records:
            if 'curve' in record:
                status=record['status']+' · '+record['interpolation']+' / '+record['sampling']
                values = (record['name'], f"{record['volume_cc']:.4g}", f"{record['mean']*factor:.4g}",
                          f"{record['D95']*factor:.4g}", f"{record['maximum']*factor:.4g}", status)
            else:
                values = (record['name'], '—', '—', '—', '—', f"{100*record['coverage_fraction']:.1f}%: {record['status']}")
            self.stats.insert('', 'end', values=values)
        notes=[record['name']+': '+record['quality_note'] for record in self.records if record.get('quality_note')]
        self.dvh_note.set('\n'.join(notes))

    def redraw(self):
        if not self.ready:
            return
        try:
            if self.comparison_active():
                self.draw_comparison()
            elif self.notebook.select() == str(self.dvh_tab):
                self.update_cursor()
                self.draw_dvh()
            else:
                self.draw_slices()
        except (ValueError, OSError, RuntimeError) as error:
            messagebox.showerror('Check dose viewing settings', str(error), parent=self.window)

    def slice_changed(self, event=None):
        if self.ready:
            try:
                if self.comparison_active():
                    self.draw_comparison()
                elif self.notebook.select() == str(self.dvh_tab):
                    self.update_cursor()
                else:
                    self.draw_slices()
            except ValueError as error:
                self.status.set(str(error))

    def scroll_slice(self, axis, step):
        if not self.ready:
            return
        slider = self.sliders[axis]
        index = next_slice(slider.get(), step, self.data.display_image.GetSize()[axis])
        if index == round(slider.get()):
            return
        self.ready = False
        slider.set(index)
        self.ready = True
        self.slice_changed()

    def region_changed(self, event=None):
        self.dvh_reader.cancel()
        self.records = None
        self.redraw()

    def open_comparison(self):
        if self.comparison is None:
            from .dose_comparison import DoseComparisonView
            self.comparison = DoseComparisonView(self.notebook, self, FILE_TYPES)
            self.notebook.add(self.comparison, text='Compare dose')
        self.notebook.select(self.comparison)

    def comparison_active(self):
        return self.comparison is not None and self.notebook.select() == str(self.comparison)

    def draw_comparison(self):
        pair = self.comparison.pair
        self.update_cursor(pair.display if pair is not None else None)
        self.comparison.draw()

    def open_dose(self, folder=False):
        options = dict(parent=self.window, initialdir=self.data.path.parent)
        path = filedialog.askdirectory(**options) if folder else filedialog.askopenfilename(**options, filetypes=FILE_TYPES)
        if not path:
            return
        self.read_data(path)

    def load_ct(self):
        path = filedialog.askopenfilename(parent=self.window,
                                         filetypes=(("CT volumes", FILE_TYPES[0][1]),), title='Select CT volume')
        if path:
            self.read_data(path, 'CT')

    def load_structures(self, folder=False):
        options = dict(parent=self.window, title='Select aligned masks' if folder else 'Select structure manifest')
        path = filedialog.askdirectory(**options) if folder else filedialog.askopenfilename(**options, filetypes=(("Structure manifest", "*.json"),))
        if path:
            self.read_data(path, 'structures')
