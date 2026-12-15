"""Show the output measurement and make the absolute-dose calibration from a finished run."""
from pathlib import Path
import tkinter as tk
from tkinter import ttk, filedialog, messagebox

from minibeam.analysis import output_calibration as oc


class CalibrationWindow:
    def __init__(self, parent, initial_folder=None):
        self.initial = initial_folder
        self.window = tk.Toplevel(parent)
        self.window.title('Output calibration')
        body = ttk.Frame(self.window, padding=12)
        body.pack(fill='both', expand=True)
        m = oc.load_measurement()
        ref = m['reference_point']
        ttk.Label(body, style='Heading.TLabel', text='Absolute dose from the ElectronFlash output measurement').pack(anchor='w')
        ttk.Label(body, style='Muted.TLabel', wraplength=620, justify='left', text=(
            f"Measured {m['measured']} · {m['energy_MeV']} MeV · open applicator {m['applicator_mm']} mm · "
            f"central axis at {ref['depth_mm']:g} mm water depth · diamond {m['detector']['calibration_gy_per_nC']} Gy/nC "
            "(uncertainty not recorded). Runs with the same beam model are shown in Gy; others stay relative.")
        ).pack(anchor='w', pady=(2, 8))
        self.table = ttk.Treeview(body, columns=('gy', 'sd', 'primaries'), show='tree headings', height=9)
        for key, text, width in (('#0', 'Wp', 70), ('gy', 'Gy / pulse', 110), ('sd', 'SD of 3 readings', 130),
                                 ('primaries', 'Primaries / pulse', 140)):
            self.table.heading(key, text=text)
            self.table.column(key, width=width, anchor='w' if key == '#0' else 'e')
        self.table.pack(fill='x')
        self.status = tk.StringVar()
        ttk.Label(body, textvariable=self.status, wraplength=620, justify='left').pack(anchor='w', pady=8)
        buttons = ttk.Frame(body)
        buttons.pack(fill='x')
        ttk.Button(buttons, text='Calibrate from run folder…', command=self.calibrate).pack(side='left')
        ttk.Button(buttons, text='Close', command=self.window.destroy).pack(side='right')
        self.refresh()

    def refresh(self):
        m = oc.load_measurement()
        found = oc.calibrations()
        path, current = found[-1] if found else (None, None)
        per_primary = current['reference']['gy_per_primary'] if current else None
        self.table.delete(*self.table.get_children())
        for point in m['points'] + ([m['conventional']] if m.get('conventional') else []):
            sd = point['gy_per_pulse_sd']
            self.table.insert('', 'end', text=str(point['working_point']), values=(
                f"{point['gy_per_pulse_mean']:.4g}", '—' if sd is None else f'{sd:.2g}',
                f"{point['gy_per_pulse_mean'] / per_primary:.4g}" if per_primary else '—'))
        if current:
            reference = current['reference']
            self.status.set(f"Calibrated: {current['label']} · created {current['created']} from "
                            f"{current['reference_run']['path']} · {reference['gy_per_primary']:.4g} Gy per primary at "
                            f"{reference['depth_mm']:g} mm (±{100 * reference['relative_uncertainty']:.2f}% statistical) · {path.name}")
        else:
            self.status.set('No calibration yet. Run a full-beamline water simulation at the measured energy with the '
                            'open 70 mm applicator, then calibrate from its folder.')

    def calibrate(self):
        folder = filedialog.askdirectory(parent=self.window, title='Finished open-field water run', mustexist=True,
                                         initialdir=self.initial or str(oc.REPO / 'runs'))
        if not folder:
            return
        try:
            try:
                path, _ = oc.create(Path(folder))
            except FileExistsError:
                if not messagebox.askyesno('Replace calibration', 'A calibration for this energy exists. Replace it?',
                                           parent=self.window):
                    return
                path, _ = oc.create(Path(folder), replace=True)
        except (ValueError, OSError, KeyError) as error:
            messagebox.showerror('Cannot calibrate', str(error), parent=self.window)
            return
        self.refresh()
        messagebox.showinfo('Calibration saved', f'Saved {path}', parent=self.window)
