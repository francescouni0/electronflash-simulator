"""Explicit DICOM-series selection and RTSTRUCT import for the desktop workspace."""
from pathlib import Path
import tkinter as tk
from tkinter import ttk
from uuid import uuid4


def select_series(parent,folder):
    from minibeam.io.ct import dicom_series
    series=dicom_series(folder)
    if not series:raise ValueError('No CT DICOM series found in this folder')
    if len(series)==1:return series[0]['uid']
    selected=[];window=tk.Toplevel(parent);window.title('Select CT series');window.geometry('760x320')
    window.transient(parent);window.grab_set()
    ttk.Label(window,text='Choose the CT acquisition to import',style='Heading.TLabel',padding=14).pack(anchor='w')
    table=ttk.Treeview(window,columns=('description','slices','uid'),show='headings',selectmode='browse')
    for name,width in [('description',220),('slices',60),('uid',390)]:
        table.heading(name,text=name.capitalize());table.column(name,width=width)
    for i,item in enumerate(series):table.insert('','end',iid=str(i),values=(item['description'],item['slices'],item['uid']))
    table.pack(fill='both',expand=True,padx=14)
    def apply():
        if table.selection():selected.append(series[int(table.selection()[0])]['uid']);window.destroy()
    ttk.Button(window,text='Use selected series',command=apply).pack(anchor='e',padx=14,pady=12)
    table.bind('<Double-1>',lambda event:apply());parent.wait_window(window)
    return selected[0] if selected else None


def import_structures(ct_path,series_id,rtstruct,repo):
    from minibeam.io.ct import read_ct
    from minibeam.io.structures import convert_rtstruct
    image=read_ct(ct_path,series_id or None)
    from minibeam.config import runs_dir
    output=runs_dir(repo)/'structure-imports'/uuid4().hex[:12]
    return convert_rtstruct(rtstruct,image,output)
