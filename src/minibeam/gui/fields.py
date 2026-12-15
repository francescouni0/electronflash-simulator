"""Edit named fields while reusing the existing target and positioning viewers."""
from copy import deepcopy
import json
import math
import time
from pathlib import Path
import tkinter as tk
from tkinter import filedialog,messagebox,ttk

from minibeam.config import runs_dir
from .angles import BeamDirection, projected_direction
from .slice_scroll import bind_slice_scroll, next_slice
from .theme import ACCENT, CT_VIEWPORT, MUTED, TINT, fit_window
from minibeam.simulation.multifield import FIELD_KEYS,PATH_KEYS,field_settings,prepare


def text(value):
    return ' '.join(map(str,value)) if isinstance(value,(tuple,list)) else str(value or '')


class FieldForm:
    """Adapter allowing the CT viewer to apply placement to one field."""
    def __init__(self,editor,index):
        self.editor,self.field=editor,editor.fields[index]
        self.key=editor.task;self.workflow=editor.form.workflow;self.variables={}

    @property
    def index(self):
        index=next((i for i,field in enumerate(self.editor.fields) if field is self.field),None)
        if index is None:raise ValueError('This field has been removed from the plan')
        return index

    def values(self):
        values={**{key:value for key,value in self.editor.base().items() if key not in FIELD_KEYS},
            **self.editor.fields[self.index]['settings']}
        if self.key=='water-box' and not values.get('beam-start-mm'):values['water-native-placement']=True
        return values

    def render(self,values):
        shared={key:value for key,value in values.items() if key not in FIELD_KEYS}
        self.editor.form.render({**self.editor.form.values(),**shared})
        self.editor.sync_shared_grid(shared)
        self.editor.fields[self.index]['settings']=field_settings(values)
        self.editor.refresh(self.index)


class FieldEditor(tk.Toplevel):
    def __init__(self,app,form,fields):
        super().__init__(app.root)
        self.app,self.form,self.fields,self.task=app,form,fields,form.key
        self.repo=Path(app.repo.get()).resolve();self.selected=None
        self.preview_job=None;self.loading=False;self.plot_cache=None;self.plot_targets=[]
        self.title(form.workflow.label+' · fields · electronFLASH Simulator')
        fit_window(self, 1480, 940)
        self.transient(app.root)
        body=ttk.Frame(self,padding=16);body.pack(fill='both',expand=True)
        ttk.Label(body,text=form.workflow.label+' · fields & weights',style='Heading.TLabel').pack(anchor='w')
        ttk.Label(body,text='Select a field in the list or drawing. Edit its weight and direction; drag in the view to rotate the beam or move its isocentre.',
            wraplength=1400,style='Muted.TLabel').pack(anchor='w',pady=(5,10))
        self.name=tk.StringVar();self.weight=tk.StringVar(value='1')
        self.isocentre=tk.StringVar();self.phase=tk.StringVar()
        self.normalization=tk.StringVar(value='Per original primary')
        self.output=tk.StringVar(value=str(form.values().get('output','runs/gui-dose'))+'-fields')
        footer=ttk.Frame(body);footer.pack(side='bottom',fill='x',pady=(10,0))
        ttk.Label(footer,text='Normalization').grid(row=0,column=0,sticky='w')
        ttk.Combobox(footer,textvariable=self.normalization,state='readonly',width=28,
            values=('Per original primary','Accumulated simulation dose')).grid(row=0,column=1,sticky='ew',padx=8)
        ttk.Label(footer,text='Weights are used as entered, without rescaling.',style='Muted.TLabel').grid(row=0,column=2,sticky='w')
        ttk.Label(footer,text='Output folder').grid(row=1,column=0,sticky='w',pady=8)
        ttk.Entry(footer,textvariable=self.output).grid(row=1,column=1,columnspan=2,sticky='ew',padx=8)
        footer.columnconfigure(2,weight=1)
        controls=ttk.Frame(footer);controls.grid(row=2,column=0,columnspan=3,sticky='ew')
        ttk.Button(controls,text='Save plan…',command=self.save).pack(side='left')
        ttk.Button(controls,text='Load plan…',command=self.load).pack(side='left',padx=8)
        ttk.Button(controls,text='Run fields',style='Run.TButton',command=self.run).pack(side='right')
        ttk.Button(controls,text='Resume unfinished fields',command=lambda:self.run(resume=True)).pack(side='right',padx=8)
        ttk.Button(controls,text='Prepare for cluster…',command=lambda:self.run(for_cluster=True)).pack(side='right')
        ttk.Button(controls,text='Load run…',command=self.load_run).pack(side='left',padx=8)
        ttk.Button(controls,text='Close',command=self.close).pack(side='right',padx=8)
        shared=ttk.LabelFrame(body,text='Shared image grids · apply to every field',padding=10)
        shared.pack(fill='x',pady=(0,10))
        self.shared_grid={}
        self.grid_entries = {}
        definitions=[('dose-spacing-mm','Dose voxel XYZ (mm)')]
        if self.task in ('ct','mouse','egg'):
            definitions.insert(0,('ct-voxel-mm','CT voxel XYZ (mm)'))
            definitions.extend((('ct-region','Calculation zone'),
                ('ct-region-margin-mm','Body margin (mm)'),
                ('ct-region-mm','Box XYZ min and max (mm)')))
        for column,(key,label) in enumerate(definitions):
            cell=ttk.Frame(shared);cell.grid(row=0,column=column,sticky='ew',padx=(0,12))
            shared.columnconfigure(column,weight=1)
            ttk.Label(cell,text=label).pack(anchor='w')
            variable=tk.StringVar(value=text(form.values().get(key,'')))
            self.shared_grid[key]=variable
            if key == 'ct-region':
                entry = ttk.Combobox(cell, textvariable=variable, values=('full', 'body', 'box'),
                                     state='readonly', width=12)
                entry.bind('<<ComboboxSelected>>', lambda event: self.apply_shared_grid())
            else:
                entry = ttk.Entry(cell, textvariable=variable, width=23 if key == 'ct-region-mm' else 14)
            self.grid_entries[key] = entry
            entry.pack(fill='x',pady=(4,0))
            entry.bind('<FocusOut>',lambda event:self.apply_shared_grid())
            entry.bind('<Return>',lambda event:self.apply_shared_grid())
        if 'ct-region' in self.shared_grid:
            self.shared_grid['ct-region'].trace_add('write', lambda *_: self.update_grid_controls())
            self.update_grid_controls()
            ttk.Label(shared, text='Blank CT spacing uses the native image. For a box enter X min, X max, Y min, Y max, Z min, Z max in physical mm.',
                      wraplength=900, style='Muted.TLabel').grid(row=1, column=0, columnspan=len(definitions),
                                                                 sticky='w', pady=(5, 0))
        panes=ttk.Panedwindow(body,orient='horizontal');panes.pack(fill='both',expand=True)
        left=ttk.Frame(panes,padding=(0,0,12,0));panes.add(left,weight=2)
        right=ttk.Frame(panes);panes.add(right,weight=5)
        toolbar=ttk.Frame(left);toolbar.pack(fill='x',pady=(0,8))
        ttk.Button(toolbar,text='Add field',command=self.add).pack(side='left')
        ttk.Button(toolbar,text='Duplicate',command=self.duplicate).pack(side='left',padx=5)
        ttk.Button(toolbar,text='Remove',command=self.remove).pack(side='left')
        holder=ttk.Frame(left);holder.pack(fill='x')
        self.table=ttk.Treeview(holder,columns=('name','weight'),show='headings',selectmode='browse',height=3)
        for key,label,width in [('name','Field',220),('weight','Weight',90)]:
            self.table.heading(key,text=label);self.table.column(key,width=width,minwidth=60)
        scroll=ttk.Scrollbar(holder,command=self.table.yview);self.table.configure(yscrollcommand=scroll.set)
        scroll.pack(side='right',fill='y');self.table.pack(fill='x',expand=True)
        self.table.bind('<<TreeviewSelect>>',self.select);self.table.bind('<Double-1>',self.edit_weight)
        frame=ttk.LabelFrame(left,text='Selected field',padding=8);frame.pack(fill='both',expand=True,pady=(10,0))
        panel_canvas=tk.Canvas(frame,highlightthickness=0,background='white')
        panel_scroll=ttk.Scrollbar(frame,command=panel_canvas.yview);panel_scroll.pack(side='right',fill='y')
        panel_canvas.configure(yscrollcommand=panel_scroll.set);panel_canvas.pack(side='left',fill='both',expand=True)
        panel=ttk.Frame(panel_canvas);window=panel_canvas.create_window((0,0),window=panel,anchor='nw')
        panel.bind('<Configure>',lambda event:panel_canvas.configure(scrollregion=panel_canvas.bbox('all')))
        panel_canvas.bind('<Configure>',lambda event:panel_canvas.itemconfigure(window,width=event.width))
        def scroll_panel(event):
            widget=event.widget
            while widget is not None:
                if widget is frame:
                    direction=-1 if getattr(event,'num',None)==4 or getattr(event,'delta',0)>0 else 1
                    panel_canvas.yview_scroll(3*direction,'units');return 'break'
                widget=getattr(widget,'master',None)
        for event in ('<MouseWheel>','<Button-4>','<Button-5>'):self.bind(event,scroll_panel,add='+')
        for label,variable in [('Name',self.name),('Weight',self.weight)]:
            row=ttk.Frame(panel);row.pack(fill='x',pady=3)
            ttk.Label(row,text=label,width=9).pack(side='left')
            entry=ttk.Entry(row,textvariable=variable);entry.pack(side='left',fill='x',expand=True)
            entry.bind('<Return>',self.apply);entry.bind('<FocusOut>',self.apply)
        self.weight.trace_add('write',self.weight_changed)
        self.direction_controls=BeamDirection(panel,form.values(),command=self.apply)
        self.direction_controls.pack(fill='x',pady=8)
        ttk.Label(panel,text='Isocentre X Y Z (mm; blank = target centre)').pack(anchor='w')
        entry=ttk.Entry(panel,textvariable=self.isocentre);entry.pack(fill='x',pady=(4,8))
        entry.bind('<Return>',self.apply);entry.bind('<FocusOut>',self.apply)
        ttk.Label(panel,textvariable=self.phase,wraplength=380,style='Muted.TLabel').pack(fill='x',pady=(0,8))
        ttk.Button(panel,text='Choose phase space…',command=self.choose_phase).pack(fill='x',pady=3)
        ttk.Button(panel,text='Beam settings…',command=self.edit_settings).pack(fill='x',pady=3)
        ttk.Button(panel,text='Structures & positioning…' if self.task in ('ct','mouse','egg') else 'Complete geometry & positioning…',command=self.position).pack(fill='x',pady=3)
        interaction=ttk.Frame(right);interaction.pack(fill='x')
        self.interaction=tk.StringVar(value='Select field')
        ttk.Label(interaction,text='Mouse action').pack(side='left')
        ttk.Combobox(interaction,textvariable=self.interaction,values=('Select field','Rotate beam','Move isocentre'),state='readonly',width=20).pack(side='left',padx=8)
        ttk.Button(interaction,text='Refresh view',command=self.preview_all).pack(side='right')
        ttk.Label(right,text='Native angles: polar from +Z; azimuth +X → +Y. Drag on the incoming side to set incidence.',style='Muted.TLabel',wraplength=850).pack(fill='x',pady=6)
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg,NavigationToolbar2Tk
        self.figure=Figure(figsize=(9,6),layout='constrained')
        self.canvas=FigureCanvasTkAgg(self.figure,master=right);self.canvas.get_tk_widget().pack(fill='both',expand=True)
        self.canvas.get_tk_widget().bind('<Configure>',self.resize_plot,add='+')
        self.toolbar=NavigationToolbar2Tk(self.canvas,right,pack_toolbar=False);self.toolbar.pack(side='bottom', before=self.canvas.get_tk_widget(), fill='x')
        self.canvas.mpl_connect('pick_event',self.pick_field)
        self.canvas.mpl_connect('button_press_event',self.manipulate)
        self.canvas.mpl_connect('motion_notify_event',self.drag)
        bind_slice_scroll(self.canvas, self.scroll_slice, zoom=True)
        self.plot_status=tk.StringVar()
        ttk.Label(right,textvariable=self.plot_status,style='Muted.TLabel',wraplength=690).pack(side='bottom', before=self.canvas.get_tk_widget(), fill='x',pady=5)
        self.protocol('WM_DELETE_WINDOW',self.close)
        if not fields:
            settings=field_settings(form.values());settings['seed']=str(int(settings.get('seed',20261102))+1)
            fields.append(dict(name='Field 1',weight=1.,settings=settings))
        self.refresh(0)

    def base(self):
        if self.form.key!=self.task:raise ValueError('Keep the same target workflow selected while editing these fields')
        if Path(self.app.repo.get()).resolve()!=self.repo:raise ValueError('Reopen the field editor after changing the repository')
        values = {**self.form.values(), **{key:var.get().strip() for key,var in self.shared_grid.items()}}
        if 'ct-region' in values and values['ct-region'] != 'box':
            values['ct-region-mm'] = ''
        return values

    def update_grid_controls(self):
        if 'ct-region' in self.shared_grid:
            mode = self.shared_grid['ct-region'].get()
            for key, enabled in (('ct-region-mm', 'box'), ('ct-region-margin-mm', 'body')):
                self.grid_entries[key].configure(state='normal' if mode == enabled else 'disabled')

    def sync_shared_grid(self,values):
        for key,variable in self.shared_grid.items():
            if key in values:variable.set(text(values[key]))

    def apply_shared_grid(self):
        values = self.base()
        if values != self.form.values():
            self.form.render(values)

    def store(self):
        if self.selected is None:return
        weight=float(self.weight.get())
        if not math.isfinite(weight) or weight<=0:raise ValueError('Field weight must be finite and positive')
        name=self.name.get().strip()
        if not name:raise ValueError('Give the field a name')
        direction=self.direction_controls.settings()
        field=self.fields[self.selected];field['name']=name;field['weight']=weight
        settings=field['settings']
        settings.update(direction)
        settings['beam-target-mm']=self.isocentre.get().strip()

    def row_values(self,field):
        return field['name'],field.get('weight',1)

    def refresh(self,selected=None):
        self.loading=True;self.selected=selected
        self.table.delete(*self.table.get_children())
        for index,field in enumerate(self.fields):self.table.insert('','end',iid=str(index),values=self.row_values(field))
        if selected is not None:
            field=self.fields[selected];settings=field['settings']
            self.name.set(field['name']);self.weight.set(str(field.get('weight',1)))
            self.direction_controls.set_values(settings)
            self.isocentre.set(text(settings.get('beam-target-mm','')))
            label={'full-machine':'Full beamline','egs-machine':'Full beamline','exit-disc':'Disc'}.get(settings.get('source-model'),'beam source')
            self.phase.set(settings.get('phase-space','') if settings.get('source-model')=='phase-space' else 'Generated by '+label)
            self.table.selection_set(str(selected));self.table.see(str(selected))
        else:
            self.name.set('');self.weight.set('1');self.isocentre.set('');self.phase.set('')
        self.loading=False
        self.schedule_preview()

    def weight_changed(self,*args):
        if self.loading or self.selected is None:return
        try:
            weight=float(self.weight.get())
            if not math.isfinite(weight) or weight<=0:return
            self.fields[self.selected]['weight']=weight
            self.table.set(str(self.selected),'weight',weight)
            self.schedule_preview()
        except ValueError:return

    def edit_weight(self,event):
        if self.table.identify_column(event.x)!='#2':return
        row=self.table.identify_row(event.y)
        if not row:return
        self.table.selection_set(row);self.select()
        x,y,w,h=self.table.bbox(row,'weight')
        entry=ttk.Entry(self.table,textvariable=self.weight);entry.place(x=x,y=y,width=w,height=h)
        entry.focus_set();entry.select_range(0,'end')
        def done(event=None):
            self.apply();entry.destroy()
        entry.bind('<Return>',done);entry.bind('<FocusOut>',lambda event:entry.destroy())

    def schedule_preview(self):
        if self.preview_job:self.after_cancel(self.preview_job)
        self.preview_job=self.after(250,self.preview_all)

    def resize_plot(self,event):
        stacked=event.width<800
        if stacked!=getattr(self,'plot_stacked',None):
            self.plot_stacked=stacked;self.schedule_preview()

    def select(self,event=None):
        selection=self.table.selection()
        if not selection:return
        index=int(selection[0])
        if index==self.selected:return
        try:self.store();self.refresh(index)
        except (ValueError,TypeError) as error:
            messagebox.showerror('Field settings',str(error),parent=self)
            if self.selected is not None:self.table.selection_set(str(self.selected))

    def apply(self,event=None):
        if self.loading:return
        try:
            self.store()
            if self.selected is not None:self.table.item(str(self.selected),values=self.row_values(self.fields[self.selected]))
            self.schedule_preview()
        except (ValueError,TypeError) as error:messagebox.showerror('Field settings',str(error),parent=self)

    def add(self):
        try:
            self.store();settings=field_settings(self.base())
            used={field['name'] for field in self.fields};index=1
            while f'Field {index}' in used:index+=1
            settings['seed']=str(int(settings.get('seed',20261102))+index)
            self.fields.append(dict(name=f'Field {index}',weight=1.,settings=settings));self.refresh(len(self.fields)-1)
        except (ValueError,TypeError) as error:messagebox.showerror('Cannot add field',str(error),parent=self)

    def duplicate(self):
        if self.selected is None:return
        try:
            self.store();field=deepcopy(self.fields[self.selected]);suffix=1;names={f['name'] for f in self.fields}
            while field['name']+f' copy {suffix}' in names:suffix+=1
            field['name']+=f' copy {suffix}';field['settings']['seed']=str(int(field['settings'].get('seed',20261102))+suffix)
            self.fields.append(field);self.refresh(len(self.fields)-1)
        except (ValueError,TypeError) as error:messagebox.showerror('Cannot duplicate field',str(error),parent=self)

    def remove(self):
        if self.selected is not None:
            del self.fields[self.selected];self.refresh(0 if self.fields else None)

    def choose_phase(self):
        if self.selected is None:return
        from .input_library import InputLibrary
        field=self.fields[self.selected]
        def select(item):
            try:
                if item['kind']!='Phase space':raise ValueError('Choose a phase-space file for this field')
                index=next((i for i,item in enumerate(self.fields) if item is field),None)
                if index is None:raise ValueError('This field has been removed from the plan')
                self.store();settings=field['settings']
                settings.update({'source-model':'phase-space','beam-input':'phase-space','phase-space':item['path'],
                    'events':'','replay-threads':'1','physics':'','world-cut-mm':'','collimator-cut-mm':'','phantom-cut-mm':'',
                    'field-mode':'open','pattern':'open','geometry-profile':'estimated-energy','applicator-length-mm':'',
                    'jaw-thickness-mm':'','spectrum':'','source-radius-mm':''})
                self.refresh(index);return True
            except (ValueError,TypeError) as error:messagebox.showerror('Cannot select beam',str(error),parent=self);return False
        InputLibrary(self,self.repo,getattr(self.app,'input_library_roots',[self.repo]),select,'Phase space')

    def edit_settings(self):
        if self.selected is None:return
        try:self.store();proxy=FieldForm(self,self.selected)
        except ValueError as error:messagebox.showerror('Field settings',str(error),parent=self);return
        from types import SimpleNamespace
        from .app import WorkflowForm
        from .commands import SIMULATIONS
        dialog=tk.Toplevel(self);dialog.title(self.name.get()+' · beam settings')
        fit_window(dialog, 620, 850, minimum=(480, 520))
        dialog.transient(self)
        footer=ttk.Frame(dialog,padding=12);footer.pack(side='bottom',fill='x')
        def choose(kind):
            from .input_library import InputLibrary
            def selected(item):
                try:
                    key='phase-space'
                    field=next(field for field in editor.workflow.fields if field.key==key)
                    editor.accept_path(field,editor.variables[key],Path(item['path']))
                    return True
                except (ValueError,OSError) as error:messagebox.showerror('Cannot select beam',str(error),parent=dialog);return False
            InputLibrary(dialog,self.repo,getattr(self.app,'input_library_roots',[self.repo]),selected,kind)
        adapter=SimpleNamespace(repo=self.app.repo,root=dialog,open_input_library=choose,refresh_setup_preview=lambda:None)
        editor=WorkflowForm(dialog,adapter,{self.task:SIMULATIONS[self.task]},field_only=True)
        editor.pack(fill='both',expand=True);editor.render(proxy.values())
        def apply():
            try:
                proxy.render(editor.values());dialog.destroy()
            except (ValueError,OSError) as error:messagebox.showerror('Field settings',str(error),parent=dialog)
        ttk.Button(footer,text='Apply beam settings',style='Run.TButton',command=apply).pack(side='right')
        ttk.Button(footer,text='Cancel',command=dialog.destroy).pack(side='right',padx=8)

    def position(self):
        if self.selected is None:return
        try:
            self.store();proxy=FieldForm(self,self.selected)
            if self.task in ('ct','mouse','egg'):
                from .ct_viewer import CTViewer
                anatomy = self.plot_cache[1].anatomy if self.plot_cache else None
                CTViewer(self, proxy, self.repo, anatomy=anatomy)
            else:
                from .water_viewer import WaterGeometryViewer
                WaterGeometryViewer(self,proxy,self.repo)
        except (ValueError,OSError,RuntimeError) as error:messagebox.showerror('Cannot position field',str(error),parent=self)

    def preview_all(self):
        if self.preview_job:self.after_cancel(self.preview_job)
        self.preview_job=None
        try:
            self.store()
            if not self.fields:
                self.figure.clear();self.canvas.draw_idle();self.plot_status.set('Add a field to begin.');return
            import numpy as np
            from minibeam.analysis.ct_validation import VIEWS,plot_geometry
            from minibeam.simulation.ct_geometry import angular_direction,unit_direction
            values=[FieldForm(self,i).values() for i in range(len(self.fields))]
            selected=self.selected if self.selected is not None else 0
            self.plot_targets=[];self.plot_directions=[];self.artist_fields={}
            self.plot_image=None
            if self.task in ('ct','mouse','egg'):
                from .ct_viewer import CTViewer
                base=self.base()
                key=tuple(base.get(k,'') for k in ('ct','ct-series-id','structures','body-mask','target-mask','ct-egg-enclosure','ct-exterior-air','ct-air-keep-mask'))
                changed = not self.plot_cache or self.plot_cache[0] != key
                if changed:
                    anatomy=dict(base,**{'phase-space':'','source-model':'phase-space'})
                    class AnatomyForm:
                        workflow = self.form.workflow
                        def values(self):return anatomy
                    shared = getattr(self.app, 'anatomy_preview', None)
                    viewer=CTViewer(self, AnatomyForm(), self.repo, preview_only=True,
                                    anatomy=shared.anatomy if shared else None)
                    self.plot_cache=(key,viewer)
                    self.plot_indices = None
                viewer=self.plot_cache[1];image=viewer.image;self.plot_image=image
                size=np.asarray(image.GetSize());spacing=np.asarray(image.GetSpacing());matrix=np.asarray(image.GetDirection()).reshape(3,3)
                plans=[];diameters=[];known=[]
                for field_values in values:
                    viewer.configure_preview_beam(field_values)
                    target=field_values.get('beam-target-mm')
                    if target:target=[float(v) for v in text(target).replace(',',' ').split()]
                    elif viewer.target_info:target=viewer.target_info['centroid_mm']
                    else:target=image.TransformContinuousIndexToPhysicalPoint(((size-1)/2).tolist())
                    plan=viewer.make_plan(field_values.get('beam-direction','+y'),target,float(field_values.get('clearance-mm',1)),CTViewer.direction_override(field_values))
                    plans.append(plan);diameters.append(viewer.diameter_mm);known.append(not viewer.anatomy_only)
                if self.plot_indices is None:
                    self.plot_indices = np.clip(np.rint(plans[selected]['target_index_xyz']), 0, size-1).astype(int)
                self.figure,_=plot_geometry(
                    image, plans[selected], diameters[selected], indices=self.plot_indices, figure=self.figure,
                    show_beam=known[selected], structures=viewer.visible_structures(), window_hu=(-160,240),
                    view_radius_mm=60. if self.task in ('ct','egg') else None,
                    stacked=getattr(self,'plot_stacked',False), viewport=CT_VIEWPORT, preserve_view=not changed)
                self.plot_targets=[(np.asarray(plan['target_index_xyz'])-(size-1)/2)*spacing for plan in plans]
                self.plot_directions=[matrix.T@np.asarray(plan['beam_native_physical_direction']) for plan in plans]
                length=float(np.linalg.norm(size*spacing))
            else:
                from matplotlib.patches import Rectangle
                self.figure.clear();axes=self.figure.subplots(3,1) if getattr(self,'plot_stacked',False) else self.figure.subplots(1,3)
                size=np.asarray([float(v) for v in text(self.base()['water-size-mm']).split()]);length=float(np.linalg.norm(size))
                lower=np.array([-size[0]/2,-size[1]/2,0.])
                for axis,(_,h,v) in zip(axes,VIEWS):
                    axis.add_patch(Rectangle((lower[h],lower[v]),size[h],size[v],facecolor=TINT,edgecolor=MUTED))
                    axis.set(xlim=(lower[h]-.1*length,lower[h]+size[h]+.1*length),ylim=(lower[v]-.1*length,lower[v]+size[v]+.1*length),xlabel='XYZ'[h]+' (mm)',ylabel='XYZ'[v]+' (mm)')
                for field_values in values:
                    target=field_values.get('beam-target-mm')
                    self.plot_targets.append(np.asarray([float(v) for v in text(target).split()]) if target else np.array([0,0,size[2]/2]))
                    vector=field_values.get('beam-vector')
                    vector=[float(v) for v in text(vector).split()] if vector else None
                    if field_values.get('gantry-angle-deg') not in ('',None):vector=angular_direction(float(field_values['gantry-angle-deg']),float(field_values.get('couch-angle-deg') or 0))
                    self.plot_directions.append(unit_direction(field_values.get('beam-direction','+z'),vector))
            for axis in self.figure.axes[:3]:
                for item in (*axis.lines, *axis.texts):
                    if item.get_gid() == 'field-overlay':
                        item.remove()
            self.plot_length=length
            colors=[ACCENT,'#f97316','#16a34a','#a855f7','#dc2626']
            for i,(field,target,direction) in enumerate(zip(self.fields,self.plot_targets,self.plot_directions)):
                for axis,(_,h,v) in zip(self.figure.axes[:3],VIEWS):
                    color=colors[i%len(colors)];line=np.array([target-direction*length,target+direction*length])
                    limits=(axis.get_xlim(),axis.get_ylim())
                    artist,=axis.plot(line[:,h],line[:,v],color=color,alpha=1 if i==selected else .45,lw=2.5 if i==selected else 1.2,picker=6,gid='field-overlay',label=field['name']+f" · w={field['weight']:g}")
                    self.artist_fields[artist]=i
                    marker,=axis.plot(target[h],target[v],marker='o',mfc='white',mec=color,ms=7,picker=6,gid='field-overlay')
                    self.artist_fields[marker]=i
                    if np.hypot(direction[h],direction[v])>1e-8:
                        axis.annotate('',gid='field-overlay',clip_on=True,xy=(target[h],target[v]),xytext=(target[h]-.25*length*direction[h],target[v]-.25*length*direction[v]),arrowprops=dict(arrowstyle='->',color=color,lw=2 if i==selected else 1,clip_on=True,clip_box=axis.bbox))
                    axis.set_xlim(limits[0]);axis.set_ylim(limits[1])
            active = self.fields[selected]
            title = f"{active['name']}  ·  weight {active['weight']:g}  ·  selected field highlighted"
            if self.plot_image is not None:
                self.figure._suptitle.set_text(title)
            else:
                self.figure.suptitle(title, fontsize=10)
            self.canvas.draw_idle()
            if self.plot_image is not None:
                self.plot_status.set('Scroll for slices · Ctrl+scroll to zoom · Dashed cyan = selected applicator')
            else:
                self.plot_status.set('Select a field in the table or click its beam axis in the drawing.')
        except (ValueError,OSError,RuntimeError,KeyError,TypeError) as error:
            self.figure.clear();self.canvas.draw_idle();self.plot_status.set(str(error))

    def scroll_slice(self, axis, step):
        if self.task not in ('ct', 'mouse', 'egg') or self.plot_image is None:
            return
        index = next_slice(self.plot_indices[axis], step, self.plot_image.GetSize()[axis])
        if index != self.plot_indices[axis]:
            self.plot_indices[axis] = index
            self.preview_all()

    def pick_field(self,event):
        if self.interaction.get()!='Select field' or self.toolbar.mode:return
        index=self.artist_fields.get(event.artist)
        if index is None:return
        try:self.store();self.refresh(index)
        except ValueError as error:self.plot_status.set(str(error))

    def drag(self,event):
        if event.button==1:self.manipulate(event)

    def manipulate(self,event):
        if self.selected is None or event.button!=1 or self.toolbar.mode or self.interaction.get()=='Select field':return
        if event.inaxes not in self.figure.axes[:3] or event.xdata is None or event.ydata is None:return
        if len(self.plot_targets)!=len(self.fields):return
        try:
            import numpy as np
            from minibeam.analysis.ct_validation import VIEWS
            _,h,v=VIEWS[self.figure.axes[:3].index(event.inaxes)]
            target=np.asarray(self.plot_targets[self.selected]).copy()
            if self.interaction.get()=='Rotate beam':
                direction=projected_direction(self.plot_directions[self.selected],target,(event.xdata,event.ydata),h,v)
                if self.plot_image is not None:direction=np.asarray(self.plot_image.GetDirection()).reshape(3,3)@direction
                self.direction_controls.set_vector(direction)
            else:
                target[h]=event.xdata;target[v]=event.ydata
                if self.plot_image is not None:
                    size=np.asarray(self.plot_image.GetSize());spacing=np.asarray(self.plot_image.GetSpacing())
                    index=np.clip(target/spacing+(size-1)/2,0,size-1)
                    target=self.plot_image.TransformContinuousIndexToPhysicalPoint(index.tolist())
                else:
                    size=np.asarray([float(v) for v in text(self.base()['water-size-mm']).split()])
                    target=np.clip(target,[-size[0]/2,-size[1]/2,0],[size[0]/2,size[1]/2,size[2]])
                self.isocentre.set(' '.join(f'{v:.8g}' for v in target))
            self.store();self.preview_all()
        except (ValueError,RuntimeError) as error:self.plot_status.set(str(error))

    def destroy(self):
        if self.preview_job:self.after_cancel(self.preview_job);self.preview_job=None
        super().destroy()

    def document(self):
        self.store();settings={key:deepcopy(value) for key,value in self.base().items() if key not in FIELD_KEYS and key!='output'}
        def portable(values):
            for key in PATH_KEYS:
                if values.get(key):
                    path=Path(str(values[key])).expanduser()
                    if path.is_absolute() and path.is_relative_to(self.repo):values[key]=str(path.relative_to(self.repo))
            return values
        fields=deepcopy(self.fields)
        for field in fields:portable(field['settings'])
        return dict(schema_version=1,task=self.task,settings=portable(settings),fields=fields,
            normalization='per-original-primary' if self.normalization.get()=='Per original primary' else 'accumulated-dose',
            output=self.output.get(),path_convention='Relative input paths are relative to the selected repository')

    def save(self):
        path=filedialog.asksaveasfilename(parent=self,initialdir=self.repo/'configs',defaultextension='.json',initialfile=f'{self.task}-fields.json')
        if path:
            try:Path(path).write_text(json.dumps(self.document(),indent=2)+'\n')
            except (ValueError,OSError,TypeError) as error:messagebox.showerror('Cannot save plan',str(error),parent=self)

    def load(self,path=None):
        if path is None:path=filedialog.askopenfilename(parent=self,initialdir=self.repo/'configs',filetypes=[('Field plans','*.json')])
        if not path:return
        try:
            doc=json.loads(Path(path).read_text())
            if (not isinstance(doc,dict) or doc.get('schema_version')!=1 or not isinstance(doc.get('fields'),list)
                    or not isinstance(doc.get('settings'),dict) or doc['settings'].get('target')!=self.base().get('target')):
                raise ValueError('Choose a field plan for this target type')
            if any(not isinstance(field,dict) or not isinstance(field.get('name'),str) or not isinstance(field.get('settings'),dict) for field in doc['fields']):
                raise ValueError('Each field needs a name and beam settings')
            if doc.get('normalization') not in ('per-original-primary','accumulated-dose'):raise ValueError('Plan dose normalization is missing')
            settings=deepcopy(doc['settings'])
            from .commands import defaults
            for key in self.shared_grid:
                settings.setdefault(key,defaults(self.form.workflow).get(key,''))
            self.fields[:]=deepcopy(doc['fields']);self.form.render(settings)
            self.sync_shared_grid(self.form.values())
            self.normalization.set('Per original primary' if doc['normalization']=='per-original-primary' else 'Accumulated simulation dose')
            self.output.set(doc.get('output',self.output.get()));self.refresh(0 if self.fields else None)
            return True
        except (ValueError,OSError,TypeError,KeyError) as error:messagebox.showerror('Cannot load plan',str(error),parent=self)

    def load_run(self):
        folder=filedialog.askdirectory(parent=self,initialdir=runs_dir(self.repo),title='Load an existing field-plan run')
        if folder and self.load(Path(folder)/'plan.json'):
            self.output.set(folder)

    def run(self,resume=False,for_cluster=False):
        try:
            if self.app.runner.busy:raise ValueError('A simulation is already running')
            doc=self.document();output=Path(self.output.get()).expanduser()
            if not output.is_absolute():output=self.repo/output
            if (output/'run.json').exists() and not resume:raise FileExistsError('Choose a fresh output folder, or use Resume unfinished fields')
            new_beam=any(field['settings'].get('beam-input')=='new-beam' for field in doc['fields'])
            if new_beam:
                self.run_new_beam(doc,output,resume,for_cluster)
                return
            prepared=prepare(doc,self.repo,output)
            if resume:
                from minibeam.simulation.resume import inspect_resume,active_processes
                if active_processes(output):raise RuntimeError('This run still has an active simulation process')
                inspect_resume(doc,prepared,output,self.repo,verify_inputs=False)
            output.mkdir(parents=True,exist_ok=True)
            path=output/(f'resume-request-{time.time_ns()}.json' if resume else 'requested-plan.json')
            path.write_text(json.dumps(doc,indent=2)+'\n')
            command=[self.app.python.get(),str(self.repo/'simulations/multifield.py'),'--plan',str(path),'--repo',str(self.repo),'--output',str(output)]
            if resume:command.append('--resume')
            if for_cluster:command.append('--prepare-only')
            self.app.run(command,output,'cluster' if for_cluster else 'multi-field')
            if self.app.runner.busy:self.destroy()
        except (ValueError,OSError,RuntimeError,TypeError,KeyError) as error:messagebox.showerror('Cannot run fields',str(error),parent=self)

    def run_new_beam(self,doc,output,resume,for_cluster):
        """Fields that generate their beam: beams first, then every field's replay."""
        from minibeam.simulation import beam_chain
        from minibeam.simulation.multifield import resolve_settings
        if resume:raise ValueError('A plan that generates its beam resumes from a terminal: efsim-run run '+str(output))
        if (output/'chain.json').exists():raise FileExistsError('Choose a fresh output folder')
        for field in doc['fields']:
            values=resolve_settings({**doc['settings'],**field['settings']},self.repo)
            if values.get('beam-input')=='new-beam':beam_chain.check(values,self.repo,field['name'])
        output.mkdir(parents=True,exist_ok=True)
        path=output/'requested-plan.json'
        path.write_text(json.dumps(doc,indent=2)+'\n')
        command=[self.app.python.get(),str(self.repo/'simulations/beam_chain.py'),'--plan',str(path),
                 '--repo',str(self.repo),'--output',str(output)]
        if for_cluster:command.append('--prepare-only')
        self.app.run(command,output,'cluster' if for_cluster else 'multi-field')
        if self.app.runner.busy:self.destroy()

    def close(self):
        try:self.store();self.apply_shared_grid();self.destroy()
        except (ValueError,TypeError) as error:messagebox.showerror('Field settings',str(error),parent=self)
