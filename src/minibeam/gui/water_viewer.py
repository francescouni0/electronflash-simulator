"""Preview the current water target without launching Gate."""
from pathlib import Path
import tkinter as tk
from tkinter import messagebox, ttk
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

from minibeam.analysis.water_box import plot_setup
from minibeam.simulation.beam_placement import reference_position
from .angles import BeamDirection
from .theme import fit_window


class WaterGeometryViewer:
    def __init__(self, parent, form, repo):
        self.form, self.repo = form, Path(repo)
        report = self.preview()
        self.window = tk.Toplevel(parent)
        self.window.title(form.workflow.label + " · geometry")
        fit_window(self.window, 1320, 780)
        self.window.transient(parent)
        self.summary = tk.StringVar()
        ttk.Label(self.window, textvariable=self.summary, padding=8, wraplength=930).pack(fill="x")
        self.coordinates = []
        if form.key=='water-box':
            controls=ttk.Frame(self.window,padding=12);controls.pack(fill='x')
            values=form.values()
            self.beam_direction=BeamDirection(controls,values)
            self.beam_direction.pack(side='left',fill='x',expand=True)
            self.isocentre=tk.StringVar(value=values.get('beam-target-mm',''))
            self.gap=tk.StringVar(value=values.get('clearance-mm','1'))
            for label,variable in [('Isocentre X Y Z (mm; blank = centre)',self.isocentre),('Water gap (mm)',self.gap)]:
                cell=ttk.Frame(controls);cell.pack(side='left',padx=10)
                ttk.Label(cell,text=label).pack(anchor='w')
                ttk.Entry(cell,textvariable=variable,width=24 if variable is self.isocentre else 9).pack(fill='x')
            ttk.Button(controls,text='Apply geometry',command=self.apply_geometry,style='Run.TButton').pack(side='left',padx=8)
        if form.key == "water-box" and "beam-start-mm" in form.variables and not report.get('water_placement'):
            controls = ttk.Frame(self.window, padding=(12, 0))
            controls.pack(fill="x")
            ttk.Label(controls, text="Beam start (mm):").pack(side="left")
            for axis in "XYZ":
                ttk.Label(controls, text=axis, padding=(8, 0, 2, 0)).pack(side="left")
                variable = tk.StringVar()
                self.coordinates.append(variable)
                ttk.Entry(controls, textvariable=variable, width=12).pack(side="left")
            ttk.Button(controls, text="Apply to settings and preview", command=self.apply).pack(side="left", padx=12)
            ttk.Button(controls, text="Use original placement", command=self.reset).pack(side="left")
            ttk.Label(self.window, text="Origin: water entrance centre. Negative Z is upstream; direction stays +z. "
                      "Click the entrance view to select X/Y, then Apply.", padding=8).pack(fill="x")
        self.show_head=tk.BooleanVar(value=True)
        ttk.Checkbutton(self.window,text='Show complete head and applicator (uncheck to inspect downstream geometry)',
            variable=self.show_head,command=self.refresh).pack(anchor='w',padx=12)
        self.figure = plot_setup(report,show_head=self.show_head.get())
        self.canvas = FigureCanvasTkAgg(self.figure, master=self.window)
        self.canvas.mpl_connect("button_press_event", self.select_xy)
        NavigationToolbar2Tk(self.canvas, self.window).update()
        ttk.Button(self.window, text="Refresh from simulation settings", command=self.refresh).pack(side='bottom', pady=4)
        ttk.Label(self.window, text="Drag to rotate. The aperture is nominal. Transport computes scattering.",
                  padding=4).pack(side='bottom', fill="x")
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self.update(report)

    def update(self, report):
        g = report["geometry"]
        material = report.get('target_material', {}).get('label', 'Water')
        target = "CT image" if report["kind"] in ("ct_replay","ct_direct") else f"{material} box" if g.get("target_present",True) else "Target-free phase space"
        block = "Tungsten included" if report["components"]["collimator_present"] else "No tungsten in this transport stage"
        score=f"Size: {g['phantom_size_mm']} mm. Voxels: {g['dose_spacing_mm']} mm." if g.get('target_present',True) else 'No water/CT target is present.'
        adaptation=report['components'].get('energy_geometry',{})
        app = report['components']['applicator_settings']
        dimensions = (f" Applicator: {2 * app['radius_mm']:g} mm bore × {adaptation['resolved_applicator_length_mm']:.1f} mm length"
                      f" · {app.get('wall_material_label', 'Reference PMMA')}.") if adaptation else ''
        jaws=report['components'].get('jaw_settings')
        if jaws:dimensions+=' Tungsten X/Y: '+', '.join(f"{p['z_max_mm']-p['z_min_mm']:.2f}" for p in jaws['pairs'])+' mm.'
        if adaptation.get('validation_status')=='unvalidated geometry modification':dimensions+=' Provisional geometry; attenuation and field shape need verification.'
        self.summary.set(f'{target}. {score} {block}.{dimensions}')
        if self.coordinates:
            start = reference_position(report).copy()
            start[2] -= g["phantom_z_mm"]-g["phantom_size_mm"][2]/2
            for variable, value in zip(self.coordinates, start):
                variable.set(f"{value:.10g}")
        self.canvas.draw_idle()

    def select_xy(self, event):
        if (self.coordinates and event.inaxes is self.figure.axes[2] and event.button == 1
                and not self.canvas.toolbar.mode):
            for variable, value in zip(self.coordinates, (event.xdata, event.ydata)):
                variable.set(f"{value:.6g}")

    def apply(self):
        try:
            if self.form.key != "water-box":
                raise ValueError("Select the water-box task before applying beam coordinates")
            value = " ".join(variable.get().strip() for variable in self.coordinates)
            from minibeam.simulation.workflow import preview
            report = preview(dict(self.form.values(), **{"beam-start-mm": value}), self.repo)
            self.form.variables["beam-start-mm"].set(value)
            plot_setup(report, self.figure,show_head=self.show_head.get())
            self.update(report)
        except (ValueError, OSError, RuntimeError) as error:
            messagebox.showerror("Check beam coordinates", str(error), parent=self.window)

    def apply_geometry(self):
        try:
            from minibeam.simulation.workflow import preview
            values=dict(self.form.values(),**self.beam_direction.settings(),**{'beam-target-mm':self.isocentre.get().strip(),'clearance-mm':self.gap.get(),'beam-start-mm':''})
            report=preview(values,self.repo)
            self.form.render(values)
            plot_setup(report,self.figure,show_head=self.show_head.get());self.update(report)
        except (ValueError,OSError,RuntimeError) as error:
            messagebox.showerror('Check beam geometry',str(error),parent=self.window)

    def reset(self):
        if self.form.key == "water-box":
            self.form.variables["beam-start-mm"].set("")
            self.refresh()

    def refresh(self):
        try:
            if self.form.key not in ("beam", "ct", "mouse", "egg", "water-box", "slab", "article"):
                raise ValueError("Select a simulation task before refreshing this preview")
            report = self.preview()
            self.window.title(self.form.workflow.label + " · geometry")
            plot_setup(report, self.figure,show_head=self.show_head.get())
            self.update(report)
        except (ValueError, OSError, RuntimeError) as error:
            messagebox.showerror("Check water geometry", str(error), parent=self.window)

    def preview(self):
        from minibeam.simulation.workflow import preview
        return preview(self.form.values(),self.repo)
