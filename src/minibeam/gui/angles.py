"""Shared native-coordinate beam direction controls for single and multiple fields."""
import tkinter as tk
from tkinter import ttk
import numpy as np
from minibeam.simulation.ct_geometry import DIRECTIONS, angular_direction, unit_direction


class BeamDirection(ttk.Frame):
    def __init__(self,parent,values,command=None):
        super().__init__(parent)
        self.command=command
        self.mode=tk.StringVar(value='Axis')
        self.axis=tk.StringVar(value='+y')
        self.polar=tk.StringVar(value='90')
        self.azimuth=tk.StringVar(value='90')
        self.vector=tk.StringVar()
        row=ttk.Frame(self);row.pack(fill='x')
        ttk.Label(row,text='Direction').pack(side='left')
        box=ttk.Combobox(row,textvariable=self.mode,values=('Axis','Angles','Vector'),state='readonly',width=9)
        box.pack(side='left',padx=8);box.bind('<<ComboboxSelected>>',self.mode_changed)
        self.controls=ttk.Frame(self);self.controls.pack(fill='x',pady=(6,0))
        self.set_values(values)

    def destroy(self):
        super().destroy()
        # The controls frame points back to its master. Break the cycle on
        # Tk's thread so a background CT read cannot finalize our StringVars.
        self.controls = None
        self.command = None

    def set_values(self,values):
        self.axis.set(values.get('beam-direction') or '+y')
        self.vector.set(values.get('beam-vector') or '')
        if values.get('gantry-angle-deg') not in ('',None) or values.get('beam-direction-mode') == 'Angles':
            self.mode.set('Angles');self.polar.set(str(values['gantry-angle-deg']))
            self.azimuth.set(str(values.get('couch-angle-deg') or 0))
        elif self.vector.get():self.mode.set('Vector')
        else:self.mode.set('Axis')
        if values.get('beam-direction-mode'):
            self.mode.set(values['beam-direction-mode'])
        if self.mode.get()!='Angles':
            try:d=self.unit_vector()
            except ValueError:d=np.asarray(DIRECTIONS[self.axis.get()])
            self.polar.set(f'{np.degrees(np.arccos(np.clip(d[2],-1,1))):.6g}')
            self.azimuth.set(f'{np.degrees(np.arctan2(d[1],d[0]))%360:.6g}')
        self.previous_mode=self.mode.get()
        self.render()

    def render(self):
        for child in self.controls.winfo_children():child.destroy()
        if self.mode.get()=='Axis':
            box=ttk.Combobox(self.controls,textvariable=self.axis,values=tuple(DIRECTIONS),state='readonly',width=7)
            box.pack(anchor='w');box.bind('<<ComboboxSelected>>',self.changed)
        else:
            pairs=[('Polar from +Z (°)',self.polar),('Azimuth +X → +Y (°)',self.azimuth)] if self.mode.get()=='Angles' else [('Native direction X Y Z',self.vector)]
            for label,variable in pairs:
                row=ttk.Frame(self.controls);row.pack(fill='x',pady=2)
                ttk.Label(row,text=label).pack(side='left')
                entry=ttk.Entry(row,textvariable=variable,width=18);entry.pack(side='right',fill='x',expand=True,padx=(8,0))
                entry.bind('<Return>',self.changed);entry.bind('<FocusOut>',self.changed)

    def changed(self,event=None):
        if self.command:self.command()

    def mode_changed(self,event=None):
        try:d=self.unit_vector(self.previous_mode)
        except ValueError:
            self.mode.set(self.previous_mode);self.changed();return
        if self.mode.get()=='Vector':self.vector.set(' '.join(f'{v:.8g}' for v in d))
        elif self.mode.get()=='Angles':
            self.polar.set(f'{np.degrees(np.arccos(np.clip(d[2],-1,1))):.8g}')
            self.azimuth.set(f'{np.degrees(np.arctan2(d[1],d[0]))%360:.8g}')
        else:self.axis.set(max(DIRECTIONS,key=lambda key:np.dot(d,DIRECTIONS[key])))
        self.previous_mode=self.mode.get()
        self.render();self.changed()

    def input_values(self, mode=None):
        mode=mode or self.mode.get()
        values={'beam-direction':self.axis.get(),'beam-vector':'','gantry-angle-deg':'','couch-angle-deg':'0'}
        if mode=='Angles':
            values.update({'gantry-angle-deg':self.polar.get(), 'couch-angle-deg':self.azimuth.get()})
        elif mode=='Vector':
            values['beam-vector']=self.vector.get()
        return values

    def settings(self,mode=None):
        mode=mode or self.mode.get()
        values=self.input_values(mode)
        if mode=='Angles':
            polar,azimuth=float(values['gantry-angle-deg']),float(values['couch-angle-deg'])
            angular_direction(polar,azimuth)
            values.update({'gantry-angle-deg':str(polar),'couch-angle-deg':str(azimuth)})
        elif mode=='Vector':
            vector=[float(v) for v in values['beam-vector'].replace(',',' ').split()]
            unit_direction(self.axis.get(),vector)
            values['beam-vector']=' '.join(map(str,vector))
        return values

    def unit_vector(self,mode=None):
        values=self.settings(mode)
        if values['gantry-angle-deg']!='':return np.asarray(angular_direction(float(values['gantry-angle-deg']),float(values['couch-angle-deg'])))
        vector=[float(v) for v in values['beam-vector'].split()] if values['beam-vector'] else None
        return unit_direction(values['beam-direction'],vector)

    def set_vector(self,vector):
        d=unit_direction(vector=vector)
        self.mode.set('Angles')
        self.previous_mode='Angles'
        self.polar.set(f'{np.degrees(np.arccos(np.clip(d[2],-1,1))):.8g}')
        self.azimuth.set(f'{np.degrees(np.arctan2(d[1],d[0]))%360:.8g}')
        self.render()


def projected_direction(direction,target,point,h,v):
    """Point marks the incoming side of the beam; keep the out-of-plane component."""
    d=np.asarray(direction,dtype=float).copy()
    delta=np.asarray([target[h]-point[0],target[v]-point[1]])
    if np.linalg.norm(delta)<1e-8:raise ValueError('Drag away from the isocentre to rotate the beam')
    component=np.linalg.norm(d[[h,v]])
    if component<1e-6:d[:]=0.;component=1.
    d[[h,v]]=delta/np.linalg.norm(delta)*component
    return unit_direction(vector=d)
