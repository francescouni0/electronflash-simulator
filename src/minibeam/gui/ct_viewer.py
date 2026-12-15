"""CT structures, beam angles and physical isocentre editing."""
import json
from pathlib import Path
import tkinter as tk
from tkinter import filedialog, messagebox, ttk
from .theme import BG, BORDER, CT_STRUCTURE_COLORS, CT_VIEWPORT, TEXT, fit_window
from .angles import BeamDirection, projected_direction
from .slice_scroll import bind_slice_scroll, next_slice
from minibeam.config import runs_dir
from minibeam.io.ct import load_ct
from minibeam.io.structures import structure_definitions,read_structure

import numpy as np
import SimpleITK as sitk
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

from minibeam.analysis.ct_validation import VIEWS, plot_geometry
from minibeam.simulation.ct_geometry import DIRECTIONS, placement, angular_direction, patient_placement, mask_properties, beams_eye_slice, align_saved_axis
from minibeam.simulation.phase_space_source import input_metadata, phase_plane_metadata


def disc_report(values, repo):
    from minibeam.simulation.workflow import arguments,normalize,configuration_tokens,geometry_report
    import argparse
    parser=argparse.ArgumentParser();arguments(parser)
    args=normalize(parser.parse_args(configuration_tokens(values,repo)))
    return geometry_report(args)


def preview_beam(values, repo):
    """Read nominal beam dimensions and plane location from small metadata files."""
    if values['source-model']=='exit-disc' or values.get('beam-input')=='new-beam':
        # A disc, or a beam generated with the run: its planned geometry, before any file exists.
        report=disc_report(values,repo)
        return 2*report['geometry']['source_radius_mm'],report['components']['collimator_settings']['downstream_z_mm'],True
    if values["source-model"] == "phase-space":
        path = Path(values["phase-space"]).expanduser()
        path = path if path.is_absolute() else repo / path
        if not path.is_file():
            raise FileNotFoundError(f"Saved beam not found: {path}")
        _, stage = input_metadata(path)
        from minibeam.simulation.workflow import saved_metadata
        upstream = saved_metadata(path)
        geometry = upstream.get("geometry", {})
        components = upstream.get("components", {})
        radius = components.get("applicator_settings", {}).get("radius_mm")
        if radius is None:
            radius = geometry.get('source_radius_mm')
        if radius is None and components.get('applicator_mm'):
            radius = components['applicator_mm'] / 2
        applicator = components.get('applicator', '').removeprefix('disc')
        if radius is None and applicator.isdigit():
            radius = int(applicator) / 2
        source_report = upstream.get("source", {})
        machine=source_report
        while radius is None and machine:
            if machine.get('applicator_mm') is not None:
                radius=machine['applicator_mm']/2
                break
            machine=machine.get('upstream_run',{}).get('source',{})
        plane = phase_plane_metadata(path, upstream)
        if plane is not None:
            return (2*radius if radius else 10.), plane['z_mm'] + plane['thickness_mm'] / 2, radius is not None
        phase_z = geometry.get("phase_plane_z_mm")
        if phase_z is not None:
            phase_z += geometry.get("phase_plane_thickness_mm", .1)/2
        else:
            phase_z = source_report.get("phase_space_geometry", {}).get("z_max",51.55)
        # A summary next to a previously exported forward beam gives actual bounds.
        summary_path = path.parent / "summary.json"
        if summary_path.is_file():
            phase_z = json.loads(summary_path.read_text()).get("z_max", phase_z)
        if stage == "applicator-exit" and components.get("applicator_settings"):
            phase_z = components["applicator_settings"].get("exit_z_mm", 42.5) + .105
        return (2*radius if radius else 10.), phase_z, radius is not None
    raise ValueError('CT positioning requires an existing saved phase space')


def anatomy_key(values, repo):
    """Beam edits and calculation bounds do not change the loaded image."""
    keys = ('ct', 'ct-series-id', 'structures', 'body-mask', 'target-mask', 'ct-air-keep-mask',
            'ct-exterior-air', 'ct-egg-enclosure')
    return (Path(repo), *(values.get(key, '') for key in keys))


class Anatomy:
    """Load immutable image data without creating Tk objects or reading live form state."""
    def __init__(self, values, repo):
        self.key = anatomy_key(values, repo)
        self.image, self.info = load_ct(repo / Path(values['ct']).expanduser(), values.get('ct-series-id') or None)
        self.masks = {}
        def mask(key):
            if not values.get(key):
                return None
            path = str((repo / Path(values[key]).expanduser()).resolve())
            if path not in self.masks:
                self.masks[path] = read_structure({'path': path, 'name': key}, self.image)
            return self.masks[path]

        self.body = mask('body-mask')
        self.target = mask('target-mask')
        self.target_info = mask_properties(self.image, self.target, 'Target') if self.target is not None else None
        self.body_info = mask_properties(self.image, self.body, 'Body') if self.body is not None else None
        self.keep = mask('ct-air-keep-mask') if (values.get('ct-egg-enclosure') == 'water'
                                               and values.get('ct-exterior-air') == 'body') else None
        self.definitions = (structure_definitions(repo / Path(values['structures']).expanduser())
                            if values.get('structures') else [])
        self.visible = set()
        for entry in self.definitions:
            path = str(Path(entry['path']).resolve())
            if entry['name'].upper() in ('BODY', 'PTV', 'GTVP') or path in self.masks:
                self.visible.add(entry['name'])
                if path not in self.masks:
                    self.masks[path] = read_structure(entry, self.image)


class CTViewer:
    def __init__(self, parent, form, repo, preview_only=False, anatomy=None):
        self.form = form
        self.repo = Path(repo)
        values = form.values()
        self.analytical = form.workflow.analytical
        path = Path(values["ct"]).expanduser()
        self.path = path if path.is_absolute() else repo / path
        if anatomy is None or anatomy.key != anatomy_key(values, repo):
            anatomy = Anatomy(values, repo)
        self.anatomy = anatomy
        self.image, self.ct_input = anatomy.image, anatomy.info
        self.configure_preview_beam(values)
        self.requested_patient = values.get('ct-positioning') == 'patient'
        self.patient = self.requested_patient
        self.body_path=values.get('body-mask','');self.target_path=values.get('target-mask','')
        self.structure_path=values.get('structures','')
        self.definitions = anatomy.definitions
        self.mask_cache = anatomy.masks.copy()
        self.visible = anatomy.visible.copy()
        self.body, self.target_mask = anatomy.body, anatomy.target
        self.enclosure_mode = values.get('ct-egg-enclosure', 'off')
        self.enclosure = None
        self.water_keep = anatomy.keep
        self.target_info = anatomy.target_info
        self.patient = self.requested_patient and self.body is not None and self.target_mask is not None
        self.region_mode=tk.StringVar(master=parent,value=values.get('ct-region','full'))
        self.region_bounds=tk.StringVar(master=parent,value=values.get('ct-region-mm',''))
        self.region_margin=tk.StringVar(master=parent,value=values.get('ct-region-margin-mm','5'))
        if preview_only:return
        initial_plan = self.preview_plan(values)
        target_text = (values.get('beam-target-mm') or '').strip() or ' '.join(
            f'{v:.10g}' for v in initial_plan['beam_target_mm'])
        self.window = tk.Toplevel(parent)
        self.window.title("CT geometry and beam placement")
        fit_window(self.window, 1480, 900)
        self.window.configure(background=BG)
        self.window.transient(parent)
        self.window.grab_set()
        components=(self.upstream or {}).get('components',{})
        jaws=components.get('jaw_settings') or {}
        self.jaws=' '.join(str(v) for v in jaws['positions_mm']) if jaws else None
        self.jaw_angle=float(jaws.get('rotation_deg',0))
        self.pattern=components.get('pattern_settings')
        self.pattern_angle=float(components.get('collimator_settings',{}).get('rotation_deg',0))
        self.clearance = tk.StringVar(value=values.get('clearance-mm','1'))
        self.target = tk.StringVar(value=target_text)
        heading=ttk.Frame(self.window,padding=(16,6));heading.pack(fill='x')
        ttk.Label(heading,text='CT & structures',style='Heading.TLabel').pack(side='left')
        info=f"{self.image.GetSize()} voxels · {tuple(round(v,3) for v in self.image.GetSpacing())} mm · {self.ct_input['format']}"
        ttk.Label(heading,text=info,style='Muted.TLabel').pack(side='left',padx=20)
        controls = ttk.Frame(self.window, padding=12)
        controls.pack(fill="x")
        self.direction_controls=BeamDirection(controls,values,command=self.redraw)
        self.direction_controls.pack(side='left',fill='x',expand=True,padx=8)
        for label,variable in (("Body entry gap (mm)" if self.patient else "CT box gap (mm)",self.clearance),
                               ("Isocentre · CT physical X Y Z (mm)",self.target)):
            if self.analytical and variable is self.clearance:
                continue
            cell=ttk.Frame(controls);cell.pack(side='left',padx=8)
            ttk.Label(cell,text='Enclosure transport box gap (mm)' if self.enclosure and variable is self.clearance else label).pack(anchor='w')
            entry=ttk.Entry(cell,textvariable=variable,width=40 if variable is self.target else 10)
            entry.pack(fill='x');entry.bind('<Return>',self.redraw)
        if not self.analytical:
            self.build_region_controls()
        interaction=ttk.Frame(self.window,padding=(20,0));interaction.pack(fill='x')
        self.interaction=tk.StringVar(value='Browse')
        ttk.Label(interaction,text='Mouse action').pack(side='left')
        ttk.Combobox(interaction,textvariable=self.interaction,values=('Browse','Move isocentre','Rotate beam'),state='readonly',width=20).pack(side='left',padx=8)
        ttk.Button(interaction,text='Update preview',command=self.redraw).pack(side='right')
        ttk.Label(interaction, text='Scroll for slices · Ctrl+scroll to zoom · Dashed cyan = applicator',
                  style='Muted.TLabel').pack(side='left', padx=8)
        self.indices = np.clip(np.rint(initial_plan["target_index_xyz"]), 0, np.asarray(self.image.GetSize())-1).astype(int)
        self.build_preview(initial_plan)

    def build_region_controls(self):
        region=ttk.LabelFrame(self.window,text='Calculation zone · transport and dose scoring',padding=8)
        region.pack(fill='x',padx=20,pady=4)
        choice=ttk.Combobox(region,textvariable=self.region_mode,values=('full','body','box'),state='readonly',width=9)
        choice.pack(side='left',padx=5);choice.bind('<<ComboboxSelected>>',self.region_changed)
        ttk.Label(region,text='Body margin (mm)').pack(side='left')
        entry=ttk.Entry(region,textvariable=self.region_margin,width=7);self.margin_entry=entry;entry.pack(side='left',padx=5);entry.bind('<Return>',self.redraw)
        ttk.Label(region,text='Box X / Y / Z min and max (physical mm)').pack(side='left')
        entry=ttk.Entry(region,textvariable=self.region_bounds,width=36);self.bounds_entry=entry;entry.pack(side='left',padx=5,fill='x',expand=True);entry.bind('<Return>',self.redraw)
        outside = {
            'off': 'Outside the orange boundary is air; surrounding scatter is omitted.',
            'on': 'Outside the orange boundary, the acrylic enclosure and air are simulated.',
            'water': 'Outside the orange boundary, the water-filled enclosure and air are simulated.',
        }[self.enclosure_mode]
        self.region_choice = choice
        self.outside = ttk.Label(region, text=outside, style='Muted.TLabel')
        self.update_region_controls()

    def update_region_controls(self):
        mode = self.region_mode.get()
        self.bounds_entry.configure(state='normal' if mode == 'box' else 'disabled')
        self.margin_entry.configure(state='normal' if mode == 'body' else 'disabled')
        if mode == 'full':
            self.outside.pack_forget()
        else:
            self.outside.pack(side='bottom', before=self.region_choice,
                              anchor='w', pady=(3, 0))

    def build_preview(self, initial_plan):
        self.footer=ttk.Frame(self.window);self.footer.pack(side='bottom',fill='x')
        content=ttk.Panedwindow(self.window,orient='horizontal');content.pack(fill='both',expand=True,padx=14,pady=8)
        structure_panel=ttk.Frame(content,padding=10);content.add(structure_panel,weight=1)
        viewer=ttk.Frame(content);content.add(viewer,weight=5)
        self.build_structure_panel(structure_panel)
        self.window_preset=tk.StringVar(value='Soft tissue')
        self.custom_hu = tk.StringVar(value='-160 240')
        self.view_preset=tk.StringVar(value='Target region' if self.target_mask is not None else 'Full CT')
        presetbar=ttk.Frame(viewer);presetbar.pack(fill='x',pady=(0,6))
        ttk.Label(presetbar,text='CT window',style='Muted.TLabel').pack(side='left')
        presets=ttk.Combobox(presetbar,textvariable=self.window_preset,values=('Soft tissue','Bone','Lung','Full range','Custom HU'),state='readonly',width=13)
        presets.pack(side='left',padx=8);presets.bind('<<ComboboxSelected>>',self.redraw)
        custom = ttk.Entry(presetbar, textvariable=self.custom_hu, width=14)
        custom.pack(side='left')
        custom.bind('<Return>', self.apply_hu)
        ttk.Button(presetbar, text='Apply HU', command=self.apply_hu).pack(side='left', padx=4)
        ttk.Label(presetbar,text='View',style='Muted.TLabel').pack(side='left',padx=(18,4))
        view=ttk.Combobox(presetbar,textvariable=self.view_preset,values=('Target region','Full CT'),state='readonly',width=16)
        view.pack(side='left');view.bind('<<ComboboxSelected>>',lambda event: self.redraw(reset_view=True))
        self.figure, self.axes = plot_geometry(self.image, initial_plan, self.diameter_mm, self.indices,
            structures=self.visible_structures(),window_hu=self.window_range(),show_beam=not self.anatomy_only,
            view_radius_mm=60. if self.view_preset.get()=='Target region' else None, viewport=CT_VIEWPORT)
        self.canvas = FigureCanvasTkAgg(self.figure, master=viewer)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self.toolbar = NavigationToolbar2Tk(self.canvas, viewer, pack_toolbar=False)
        self.toolbar.pack(side="bottom", before=self.canvas.get_tk_widget(), fill="x")
        self.canvas.mpl_connect("button_press_event", self.aim)
        self.canvas.mpl_connect("motion_notify_event", self.drag)
        bind_slice_scroll(self.canvas, self.scroll_slice, zoom=True)
        self.sliders = []
        sliders = ttk.Frame(self.footer, padding=(6, 2))
        sliders.pack(fill="x")
        for axis, n in enumerate(self.image.GetSize()):
            cell = ttk.Frame(sliders)
            cell.pack(side="left", fill="x", expand=True, padx=8)
            ttk.Label(cell, text=f"Image {'xyz'[axis]} slice").pack(anchor="w")
            slider = ttk.Scale(cell, from_=0, to=n-1)
            slider.set(self.indices[axis])
            slider.configure(command=lambda value, a=axis: self.slice_changed(a, value))
            slider.pack(fill="x")
            self.sliders.append(slider)
        self.status = tk.StringVar()
        ttk.Label(self.footer, textvariable=self.status, padding=(8, 3), wraplength=960).pack(fill="x")
        buttons = ttk.Frame(self.footer, padding=(10, 5))
        buttons.pack(fill="x")
        if self.patient or self.analytical and self.target_info:
            ttk.Button(buttons,text="Isocentre at target centre",command=self.aim_at_target).pack(side="left",padx=5)
        if not self.analytical:
            ttk.Button(buttons,text="Beam’s-eye view…",command=self.show_bev,state="disabled" if self.anatomy_only else "normal").pack(side="left",padx=5)
        ttk.Button(buttons,text="Reset zoom",command=lambda: self.redraw(reset_view=True)).pack(side="left",padx=5)
        ttk.Button(buttons, text="Save placement JSON…", command=self.save).pack(side="left")
        ttk.Button(buttons, text="Apply geometry", command=self.apply,style="Run.TButton").pack(side="right")
        self.redraw()

    def window_range(self):
        if self.window_preset.get() == 'Custom HU':
            values = [float(value) for value in self.custom_hu.get().replace(',', ' ').split()]
            if len(values) != 2 or not np.isfinite(values).all() or values[0] >= values[1]:
                raise ValueError('Enter increasing lower and upper CT window limits in HU')
            return values
        return {'Soft tissue':(-160,240),'Bone':(-500,1500),'Lung':(-1000,400),'Full range':(-1000,3000)}[self.window_preset.get()]

    def apply_hu(self, event=None):
        self.window_preset.set('Custom HU')
        self.redraw()

    def configure_preview_beam(self, values):
        """Keep anatomy and beam orientation available while choosing a saved beam."""
        self.diameter_mm, self.phase_z_mm, self.anatomy_only = 10., 0., True
        self.upstream, self.beam_note = {}, ''
        if self.analytical:
            self.anatomy_only = False
            return
        direct = values.get('source-model') == 'exit-disc' or values.get('beam-input') == 'new-beam'
        phase = values.get('phase-space', '').strip()
        if not direct and not phase:
            self.beam_note = 'Choose a saved phase space to show its nominal aperture.'
            return
        try:
            self.diameter_mm, self.phase_z_mm, known = preview_beam(values, self.repo)
            self.upstream = disc_report(values, self.repo) if direct else input_metadata(
                self.repo / Path(phase).expanduser())[0]
            self.anatomy_only = not known
            if not known:
                self.beam_note = 'Saved nominal aperture is unavailable.'
        except (ValueError, OSError) as error:
            if direct:
                raise
            self.beam_note = str(error)

    def region_changed(self,event=None):
        self.update_region_controls()
        if self.region_mode.get()=='box' and not self.region_bounds.get().strip():
            from minibeam.simulation.ct_resources import calculation_zone
            _,zone=calculation_zone(self.image)
            bounds=np.array(zone['physical_bounds_mm']).T.ravel()
            # Keep limits just inside the CT to tolerate decimal entry rounding.
            bounds[::2]+=1e-5;bounds[1::2]-=1e-5
            self.region_bounds.set(' '.join(f'{v:.10g}' for v in bounds))
        self.redraw()

    def sync_region(self, values):
        self.region_mode.set(values.get('ct-region', 'full'))
        self.region_bounds.set(values.get('ct-region-mm', ''))
        self.region_margin.set(values.get('ct-region-margin-mm', '5'))

    def calculation_settings(self):
        return {'ct-region':self.region_mode.get(),'ct-region-margin-mm':self.region_margin.get(),
                'ct-region-mm':self.region_bounds.get() if self.region_mode.get()=='box' else ''}

    def calculation_preview(self):
        from minibeam.simulation.ct_resources import calculation_zone
        if self.region_mode.get()=='body' and self.body is None and self.body_path:
            path=Path(self.body_path).expanduser()
            self.body=sitk.ReadImage(str(path if path.is_absolute() else self.repo/path))
        bounds=[float(v) for v in self.region_bounds.get().replace(',',' ').split()] if self.region_mode.get()=='box' else None
        key=(self.region_mode.get(),tuple(bounds or []),self.region_margin.get(),self.body_path)
        if getattr(self,'_zone_cache',None) and self._zone_cache[0]==key:return self._zone_cache[1]
        info = self.anatomy.body_info if self.body is self.anatomy.body else None
        _, zone = calculation_zone(self.image, self.region_mode.get(), bounds, self.body,
                                   float(self.region_margin.get()) if self.region_mode.get() == 'body' else 0., extract=False, body_info=info)
        self._zone_cache=(key,zone)
        return zone

    def build_structure_panel(self,parent):
        ttk.Label(parent,text='Structures',style='Heading.TLabel').pack(anchor='w',pady=(0,8))
        ttk.Label(parent,text='Circle toggles visibility. Select a row to set its role.',style='Muted.TLabel',wraplength=192).pack(anchor='w',pady=(0,10))
        footer=ttk.Frame(parent);footer.pack(side='bottom',fill='x')
        holder=ttk.Frame(parent);holder.pack(fill='both',expand=True)
        self.structure_list=ttk.Treeview(holder,columns=('visible','name'),show='tree headings',selectmode='browse',height=8)
        self.structure_list.heading('#0',text='');self.structure_list.column('#0',width=38,stretch=False)
        self.structure_list.heading('visible',text='');self.structure_list.column('visible',width=22,stretch=False)
        self.structure_list.heading('name',text='Structure');self.structure_list.column('name',width=145)
        self.structure_list.pack(side='left',fill='both',expand=True)
        scroll=ttk.Scrollbar(holder,orient='vertical',command=self.structure_list.yview);scroll.pack(side='right',before=self.structure_list,fill='y')
        self.structure_list.configure(yscrollcommand=scroll.set)
        self.structure_list.bind('<ButtonRelease-1>',self.toggle_structure)
        self.populate_structures()
        actions=ttk.Frame(footer);actions.pack(fill='x',pady=10)
        ttk.Button(actions,text='Use as target',command=lambda:self.assign_structure('target')).pack(fill='x',pady=3)
        ttk.Button(actions,text='Use as Body',command=lambda:self.assign_structure('body')).pack(fill='x',pady=3)
        ttk.Button(footer,text='Load structures…',command=self.load_structures).pack(fill='x',pady=3)
        ttk.Button(footer,text='Load mask folder…',command=lambda:self.load_structures(folder=True)).pack(fill='x',pady=3)

    def populate_structures(self):
        for row in self.structure_list.get_children():self.structure_list.delete(row)
        self.swatches={}
        for i,entry in enumerate(self.definitions):
            self.structure_list.tag_configure(str(i),foreground=TEXT)
            role = self.structure_role(entry)
            color = CT_STRUCTURE_COLORS.get(role, entry['color'])
            image=tk.PhotoImage(master=self.window,width=12,height=12)
            image.put(BORDER,to=(0,0,12,12));image.put(color,to=(1,1,11,11))
            self.swatches[str(i)]=image
            suffix=' (clipped)' if entry.get('clipped_contours') else ''
            if role:suffix += f' [{role}]'
            self.structure_list.insert('','end',iid=str(i),image=self.swatches[str(i)],values=('●' if entry['name'] in self.visible else '○',entry['name']+suffix),tags=(str(i),))

    def cached_mask(self,entry):
        path=str(Path(entry['path']).resolve())
        if path not in self.mask_cache:
            self.mask_cache[path]=read_structure(entry,self.image)
        return self.mask_cache[path]

    def visible_structures(self):
        return [dict(entry, color=CT_STRUCTURE_COLORS.get(self.structure_role(entry), entry['color']),
                     image=self.cached_mask(entry)) for entry in self.definitions if entry['name'] in self.visible]

    def structure_role(self, entry):
        path = Path(entry['path']).resolve()
        for role, value in (('Target', self.target_path), ('Body', self.body_path)):
            if value and path == (self.repo / Path(value).expanduser()).resolve():
                return role
        return None

    def toggle_structure(self,event):
        if self.structure_list.identify_column(event.x)!='#1':return
        row=self.structure_list.identify_row(event.y)
        if not row:return
        name=self.definitions[int(row)]['name']
        if name in self.visible:self.visible.remove(name)
        else:self.visible.add(name)
        self.structure_list.set(row,'visible','●' if name in self.visible else '○');self.redraw()

    def assign_structure(self,role):
        try:
            selected=self.structure_list.selection()
            if not selected:raise ValueError('Select a structure first')
            entry=self.definitions[int(selected[0])]
            if entry.get('clipped_contours'):raise ValueError('A structure clipped by the CT cannot be used as Body or target')
            mask=self.cached_mask(entry);properties=mask_properties(self.image,mask,role)
            if role=='target':
                self.target_mask=mask;self.target_path=entry['path'];self.target_info=properties
                self.target.set(' '.join(f'{v:.10g}' for v in properties['centroid_mm']))
                self.indices=np.clip(np.rint(self.image.TransformPhysicalPointToContinuousIndex(properties['centroid_mm'])),0,np.asarray(self.image.GetSize())-1).astype(int)
                for slider,index in zip(self.sliders,self.indices):slider.set(index)
            else:
                self.body=mask;self.body_path=entry['path'];self.enclosure=None
            self.requested_patient=True;self.patient=self.body is not None and self.target_mask is not None
            self._zone_cache = None
            self.visible.add(entry['name']);self.populate_structures();self.redraw()
        except (ValueError,RuntimeError) as error:messagebox.showerror('Cannot assign structure',str(error),parent=self.window)

    def load_structures(self,folder=False):
        path=filedialog.askdirectory(parent=self.window) if folder else filedialog.askopenfilename(parent=self.window,filetypes=(('Structures','*.json *.dcm'),))
        if not path:return
        try:
            source=Path(path)
            if source.suffix.lower()=='.dcm':
                from minibeam.io.structures import convert_rtstruct
                from uuid import uuid4
                source=convert_rtstruct(source,self.image,runs_dir(self.repo)/'structure-imports'/uuid4().hex[:12])
            self.definitions=structure_definitions(source);self.structure_path=str(source)
            self.visible={e['name'] for e in self.definitions if e['name'].upper() in ('BODY','PTV','GTVP')}
            self.mask_cache={};self.populate_structures();self.redraw()
        except (ValueError,OSError,RuntimeError) as error:messagebox.showerror('Cannot load structures',str(error),parent=self.window)

    def make_plan(self, direction, target, clearance, vector):
        if self.analytical:
            from .analytical_dose import geometry_plan
            from minibeam.simulation.ct_geometry import unit_direction
            values = dict(self.form.values(), **{'beam-direction': direction})
            plan = geometry_plan(self.image, values, target, unit_direction(direction, vector))
            self.diameter_mm = plan['applicator_mm']
            return plan
        if self.patient:
            plan=patient_placement(self.image,self.body,self.target_mask,direction,target,
                self.phase_z_mm,clearance,vector,target_properties=self.target_info)
        else:plan=placement(self.image,direction,target,self.phase_z_mm,clearance,beam_vector=vector)
        from minibeam.simulation.ct_geometry import aperture_settings
        plan=align_saved_axis(plan,self.upstream)
        plan.update(aperture_settings(self.upstream.get('components')))
        if self.enclosure_mode != 'off':
            if self.enclosure is None:
                from minibeam.simulation.egg_enclosure import ENCLOSURE_STL, fit_enclosure, read_enclosure
                if self.body is None:
                    raise ValueError('The acrylic enclosure requires the aligned egg Body mask')
                cad = read_enclosure(ENCLOSURE_STL)
                self.enclosure = (cad, fit_enclosure(self.image, self.body, cad))
            plan['enclosure_preview'] = self.enclosure
            if self.enclosure_mode == 'water':
                plan['enclosure_water_masks'] = tuple(mask for mask in (self.body, self.water_keep) if mask is not None)
            plan['clearance_reference'] = 'upstream face of the egg and enclosure transport box'
        return plan

    def aim_at_target(self):
        centre=self.target_info['centroid_mm']
        self.target.set(' '.join(f'{v:.10g}' for v in centre))
        self.indices=np.clip(np.rint(self.image.TransformPhysicalPointToContinuousIndex(centre)),0,np.asarray(self.image.GetSize())-1).astype(int)
        for slider,index in zip(self.sliders,self.indices):slider.set(index)
        self.redraw()

    def show_bev(self):
        try:
            from matplotlib.figure import Figure
            ct,_,extent=beams_eye_slice(self.image,self.plan(),width_mm=max(60.,1.5*self.diameter_mm))
            window=tk.Toplevel(self.window);window.title('Beam’s-eye view at isocentre')
            figure=Figure(figsize=(7,6),layout='constrained');axis=figure.subplots()
            axis.imshow(ct,extent=extent,origin='lower',cmap='gray',vmin=-1000,vmax=1000)
            for entry in self.visible_structures():
                _,mask,_=beams_eye_slice(self.image,self.plan(),entry['image'],width_mm=max(60.,1.5*self.diameter_mm))
                if mask.any() and not mask.all():axis.contour(mask,levels=[.5],extent=extent,origin='lower',colors=[entry['color']])
            from matplotlib.patches import Circle,Polygon
            axis.add_patch(Circle((0,0),self.diameter_mm/2,fill=False,edgecolor='cyan',linestyle='--'))
            def aperture(x,y,width,height,angle):
                theta=np.radians(angle);rotation=np.array([[np.cos(theta),-np.sin(theta)],[np.sin(theta),np.cos(theta)]])
                vertices=np.array([[x,y],[x+width,y],[x+width,y+height],[x,y+height]])@rotation.T
                axis.add_patch(Polygon(vertices,fill=False,edgecolor='cyan'))
            if self.jaws:
                low,high,bottom,top=[float(v) for v in self.jaws.split()]
                aperture(low,bottom,high-low,top-bottom,self.jaw_angle)
            if self.pattern:
                p=self.pattern
                for x in (np.arange(p['count'])-(p['count']-1)/2)*p['pitch_mm']:
                    aperture(x-p['width_mm']/2,-p['length_mm']/2,p['width_mm'],p['length_mm'],self.pattern_angle)
            axis.axhline(0,color='yellow',lw=.6);axis.axvline(0,color='yellow',lw=.6)
            axis.set(xlabel='Beam transverse x (mm)',ylabel='Beam transverse y (mm)',
                title='CT slice perpendicular to beam · coloured structures · cyan: nominal aperture')
            canvas=FigureCanvasTkAgg(figure,master=window);canvas.get_tk_widget().pack(fill='both',expand=True)
            NavigationToolbar2Tk(canvas,window).update();canvas.draw_idle()
        except (ValueError,RuntimeError) as error:
            messagebox.showerror('Check beam’s-eye view',str(error),parent=self.window)

    @staticmethod
    def parse_target(text):
        try:
            target = [float(v) for v in text.replace(',', ' ').split()]
        except ValueError:
            target = []
        if len(target) != 3 or not np.isfinite(target).all():
            raise ValueError('Enter three finite isocentre coordinates X Y Z in mm')
        return target

    def preview_plan(self, values):
        text = (values.get('beam-target-mm') or '').strip()
        if text:
            target = self.parse_target(text)
        elif self.target_info:
            target = self.target_info['centroid_mm']
        else:
            target = self.image.TransformContinuousIndexToPhysicalPoint([(n-1)/2 for n in self.image.GetSize()])
        return self.make_plan(values['beam-direction'], target, float(values.get('clearance-mm', 1)),
                              self.direction_override(values))

    def plan(self):
        settings=self.direction_controls.settings()
        vector=self.direction_controls.unit_vector()
        return self.make_plan(settings['beam-direction'],
            self.parse_target(self.target.get()),
            float(self.clearance.get()), vector)

    @staticmethod
    def direction_override(values):
        if values.get('preset'):
            from .analytical_dose import direction_vector
            return direction_vector(values)
        if values.get("beam-vector"):
            return [float(v) for v in values["beam-vector"].replace(","," ").split()]
        if values.get("gantry-angle-deg"):
            return angular_direction(float(values["gantry-angle-deg"]),float(values.get("couch-angle-deg",0)))
        return None

    def redraw(self, event=None, *, reset_view=False, slice_axis=None):
        try:
            previous = None
            if (slice_axis is not None and not self.figure.stale and self.canvas.supports_blit
                    and self.figure._slice_state is not None):
                ax = next(a for a in self.axes if a.get_gid() == f'ct-{slice_axis}')
                previous = (ax, ax.get_tightbbox(self.canvas.get_renderer()),
                            self.figure._suptitle.get_text(), getattr(self, '_zone_cache', None))
            plan = self.plan()
            self.figure, self.axes = plot_geometry(
                self.image, plan, self.diameter_mm, self.indices, self.figure,
                structures=self.visible_structures(), window_hu=self.window_range(), show_beam=not self.anatomy_only,
                view_radius_mm=60. if self.view_preset.get()=='Target region' else None, viewport=CT_VIEWPORT,
                preserve_view=not reset_view)
            zone = self.calculation_preview() if not self.analytical else None
            for ax in self.axes:
                for patch in list(ax.patches):
                    if patch.get_gid() == 'calculation-zone':
                        patch.remove()
            if zone and zone['mode']!='full':
                from matplotlib.patches import Rectangle
                size=np.asarray(self.image.GetSize());spacing=np.asarray(self.image.GetSpacing())
                lo=(np.asarray(zone['index_xyz'])-size/2)*spacing
                extent=np.asarray(zone['size_xyz'])*spacing
                for ax,(s,h,v) in zip(self.axes,VIEWS):
                    ax.add_patch(Rectangle((lo[h],lo[v]),extent[h],extent[v],fill=False,
                                           edgecolor='orange',linewidth=1.5, gid='calculation-zone'))
                self.figure._suptitle.set_text(
                    f"{self.figure._geometry_title}\nCalculation zone: {zone['voxels']:,} / {zone['native_voxels']:,} CT voxels")
                self.figure._suptitle.set_fontsize(10)
            elif not self.analytical:
                self.figure._suptitle.set_fontsize(9)
            if (previous and previous[0] in self.axes and previous[2] == self.figure._suptitle.get_text()
                    and previous[3] is getattr(self, '_zone_cache', None)):
                self.draw_panel(*previous[:2])
            else:
                self.canvas.draw_idle()
            reference=plan.get('clearance_reference','CT bounding box')
            entry=f" Entry xyz: {np.round(plan['body_entry_native_mm'],2).tolist()} mm." if 'body_entry_native_mm' in plan else ''
            def role_name(path):
                return next((entry['name'] for entry in self.definitions if path and Path(entry['path']).resolve()==Path(path).resolve()),Path(path).name if path else 'unassigned')
            roles=f"Body: {role_name(self.body_path)} · Target: {role_name(self.target_path)}"
            if self.analytical:
                self.status.set(roles + ' · Nominal field projection in native CT coordinates.')
                return
            if self.anatomy_only:
                self.status.set(f'{roles} · {len(self.visible)} visible structures · {self.beam_note}')
                return
            self.status.set(roles+f" · Nominal diameter: {self.diameter_mm:g} mm. Gap: {plan['clearance_mm']:g} mm to {reference}.{entry} Native CT physical coordinates.")
        except (ValueError, RuntimeError) as error:
            messagebox.showerror("Check placement", str(error), parent=self.window)

    def draw_panel(self, ax, old_bounds):
        """Repaint one CT panel including its labels, leaving the other two untouched."""
        from matplotlib.transforms import Bbox

        renderer = self.canvas.get_renderer()
        new_bounds = ax.get_tightbbox(renderer)
        bounds = Bbox.union([old_bounds, new_bounds]).padded(2)
        # Repaint on a clean surround. Restore the rest of the renderer so
        # subsequent toolbar operations see the complete figure.
        frame = self.canvas.copy_from_bbox(self.figure.bbox)
        self.figure.draw_artist(self.figure.patch)
        self.figure.draw_artist(ax)
        panel = self.canvas.copy_from_bbox(bounds)
        self.canvas.restore_region(frame)
        self.canvas.restore_region(panel)
        self.canvas.blit(bounds)
        self.figure.stale = False

    def slice_changed(self, axis, value):
        index = int(round(float(value)))
        if self.indices[axis] == index:
            return
        self.indices[axis] = index
        self.redraw(slice_axis=axis)

    def scroll_slice(self, axis, step):
        index = next_slice(self.indices[axis], step, self.image.GetSize()[axis])
        self.sliders[axis].set(index)
        self.slice_changed(axis, index)

    def drag(self,event):
        if event.button==1:self.aim(event)

    def aim(self, event):
        if event.inaxes not in self.axes or self.toolbar.mode or event.button != 1 or self.interaction.get()=='Browse':return
        try:
            s,h,v=VIEWS[list(self.axes).index(event.inaxes)]
            size,spacing=np.asarray(self.image.GetSize()),np.asarray(self.image.GetSpacing())
            if self.interaction.get()=='Rotate beam':
                point=[float(v) for v in self.target.get().replace(',',' ').split()]
                index=np.asarray(self.image.TransformPhysicalPointToContinuousIndex(point))
                target=(index-(size-1)/2)*spacing
                matrix=np.asarray(self.image.GetDirection()).reshape(3,3)
                direction=projected_direction(matrix.T@self.direction_controls.unit_vector(),target,(event.xdata,event.ydata),h,v)
                self.direction_controls.set_vector(matrix@direction)
            else:
                index=self.indices.astype(float)
                index[h]=event.xdata/spacing[h]+(size[h]-1)/2
                index[v]=event.ydata/spacing[v]+(size[v]-1)/2
                point=self.image.TransformContinuousIndexToPhysicalPoint(np.clip(index,0,size-1).tolist())
                self.target.set(' '.join(f'{v:.10g}' for v in point))
            self.redraw()
        except (ValueError,RuntimeError) as error:self.status.set(str(error))

    def apply(self):
        try:
            plan = self.plan()
            if not self.analytical:
                self.calculation_preview()
                if self.requested_patient and not self.patient:raise ValueError('Assign a Body and target structure for patient positioning')
            values = dict(self.form.values(), **{'body-mask':self.body_path,'target-mask':self.target_path,
                'structures':self.structure_path,'ct-series-id':self.ct_input.get('series_id',''),'ct-positioning':'patient' if self.patient else 'mouse',"beam-direction": plan["beam_direction"],
                "beam-target-mm": " ".join(f"{v:.10g}" for v in plan["beam_target_mm"]),
                "clearance-mm": self.clearance.get()})
            if self.form.key in ("ct","mouse","egg","article"):
                values.update(self.direction_controls.settings())
            if self.analytical:
                values['beam-direction-mode'] = self.direction_controls.mode.get()
            if not self.analytical:
                values.update(self.calculation_settings())
            self.form.render(values)
            self.window.destroy()
        except (ValueError, RuntimeError) as error:
            messagebox.showerror("Check placement", str(error), parent=self.window)

    def save(self):
        try:
            plan = self.plan()
            path = filedialog.asksaveasfilename(parent=self.window, defaultextension=".json",
                                                initialfile="patient-placement.json" if self.patient else "mouse-placement.json", filetypes=(("JSON", "*.json"),))
            if path:
                from .geometry_plan import plan_record
                plan.pop('enclosure_preview', None)
                plan.pop('enclosure_water_masks', None)
                values = {**self.form.values(), **self.direction_controls.settings(),
                          'beam-direction-mode': self.direction_controls.mode.get(),
                          'beam-target-mm': self.target.get(), 'body-mask': self.body_path,
                          'target-mask': self.target_path, 'structures': self.structure_path,
                          'ct': str(self.path.resolve()), 'ct-series-id': self.ct_input.get('series_id', '')}
                if self.analytical:
                    settings = {'preset': values['preset']}
                else:
                    values.update(self.calculation_settings(), **{'clearance-mm': self.clearance.get(),
                                  'ct-positioning': 'patient' if self.patient else 'mouse'})
                    settings = dict(calculation_settings=self.calculation_settings(),
                                    ct_calculation_zone=self.calculation_preview())
                Path(path).write_text(json.dumps(dict(schema_version=1, ct=str(self.path.resolve()),
                    nominal_diameter_mm=self.diameter_mm, ct_series_id=self.ct_input.get('series_id') or None,
                    structures=self.structure_path,body_mask=self.body_path,target_mask=self.target_path,display_ct_y_reversed=True,
                    geometry_plan=plan_record(self.form.key, self.analytical, values, self.repo), **settings, **plan), indent=2) + "\n")
        except (ValueError, OSError, RuntimeError) as error:
            messagebox.showerror("Cannot save placement", str(error), parent=self.window)
