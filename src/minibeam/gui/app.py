"""Tk desktop application. Simulations run in separate processes; analysis lives in notebooks."""
import argparse
import json
import math
import os
from pathlib import Path
import queue
import shlex
import sys
import tkinter as tk
from tkinter import filedialog, messagebox, ttk
from tkinter.scrolledtext import ScrolledText

from .commands import (PHASE_PLANE_FIELDS, SIMULATIONS, build_command, defaults, input_file_types,
                       result_folder, selected_workflow, validate_input_format)
from .analytical_dose import ANALYTICAL, PRESETS, TARGET_LABELS
from .jobs import JobRunner
from .background import LatestRead
from .results import main_result, read_preview, result_paths
from .theme import (
    BG, CT_VIEWPORT, CYAN, FIELD, MONO_FONT, SURFACE, TEXT, TITLE_BG, TITLE_TEXT, UI_FONT,
    apply_theme, fit_window,
)
from minibeam.simulation.setups import PATTERNS
CHAIN_FIELDS = ('beam-events', 'beam-jobs', 'replay-jobs')
from minibeam.simulation.materials import APPLICATOR_MATERIALS, TARGET_MATERIALS


def runs_folder(repo):
    """This user's results folder: <repo>/runs unless configured or read-only."""
    from minibeam import config
    return config.runs_dir(repo)


def runs_output(repo, name):
    """Keep the familiar relative runs/<name> whenever results go to <repo>/runs."""
    folder = runs_folder(repo)
    return f'runs/{name}' if folder == Path(repo)/'runs' else str(folder/name)


def user_defaults(workflow, repo):
    """Built-in form defaults with this user's run folder and install-time tuning."""
    from minibeam import config
    values = defaults(workflow)
    try:
        settings = config.load()
    except ValueError:
        settings = dict(config.DEFAULTS)
    for key, name in (('threads', 'threads'), ('job-workers', 'job_workers')):
        # Form values are text; replace only an untouched built-in default.
        if key in values and str(values[key]) == str(config.DEFAULTS[name]):
            values[key] = str(settings[name])
    output = values.get('output')
    if isinstance(output, str) and output.startswith('runs/'):
        values['output'] = runs_output(repo, output.removeprefix('runs/'))
    return values


def default_python(repo=None):
    """Use the first installed Gate environment, in the same order as the launcher."""
    for name in ('efsim', 'native-jobs'):
        native = Path(repo or find_repo()) / '.venv' / name / 'bin/python'
        if native.is_file() and os.access(native, os.X_OK):
            return str(native.absolute())
    for folder in ("TPS", "gate"):
        interpreter = Path.home() / folder / "opengate_env" / "bin" / "python"
        if interpreter.is_file():
            return str(interpreter)
    return sys.executable


def choice_label(key, value):
    if key == 'preset':
        return PRESETS[value]
    if key in ('applicator-material', 'target-material'):
        choices = APPLICATOR_MATERIALS if key == 'applicator-material' else TARGET_MATERIALS
        return choices.get(value, (value,))[0]
    if key=='ct-egg-enclosure':
        return {'off':'Egg only','on':'Seat egg in acrylic enclosure',
                'water':'Seat egg in water-filled acrylic enclosure'}.get(value,value)
    if key=='ct-exterior-air':
        return {'body':'Body exterior → G4_AIR','off':'Original CT material mapping'}.get(value,value)
    if key=='ct-region':
        return {'full':'Full CT','body':'Body bounding box + margin','box':'Custom calculation box'}.get(value,value)
    if key=='geometry-profile':
        return {'estimated-energy':'Energy-adjusted estimate above 9 MeV','reference':'Reference dimensions at every energy'}.get(value,value)
    if key == "case":
        return {"film17": "GAF target · 0.5 mm water", "mouse5": "Mouse · five slits", "mouse10": "Mouse · 10 mm open field"}.get(value, value)
    if key == "applicator":
        return {"disc10": "10 mm diameter · effective disc", "disc70": "70 mm diameter", "disc40": "40 mm diameter", "disc100": "100 mm diameter"}.get(value, value)
    if key == "source-model":
        return {"exit-disc": "Disc",
                "egs-machine": "Full beamline",
                "full-machine": "Full beamline",
                "phase-space": "Saved phase space"}.get(value, value)
    if key == "physics":
        return {"livermore": "Livermore", "standard": "Standard electromagnetic · option 4"}.get(value, value)
    if key == "field-mode":
        return {"open": "Open field", "jaws": "Adjustable rectangular collimator", "template": "Minibeam template"}.get(value, value)
    if key == "beam-input":
        return {"direct":"Direct simulation","phase-space":"Saved phase space","exit-disc":"Direct disc · effective source",
                "new-beam":"New beam · generated, then replayed"}.get(value,value)
    if key == "ct-positioning":
        return {"mouse":"Mouse · manual slice positioning","patient":"Patient · target-guided positioning"}.get(value,value)
    if key == "target":
        return {"beam": "Save beam phase space", "water": "Box · 3D dose", "ct": "Patient CT dose"}.get(value, value)
    if key == "ct-calibration":
        return {"egs-ge-provisional": "GE scanner · provisional density/tissue mapping",
                "schneider": "Standard Schneider tissue mapping"}.get(value,value)
    if key == "phase-space-stage":
        return {"auto": "Detect from saved metadata", "post-collimator": "After collimation · replay the recorded beam",
                "applicator-exit": "Applicator exit · before external collimation"}.get(value, value)
    if key == "particle":
        return {"e-": "Electrons", "e+": "Positrons", "gamma": "Photons"}.get(value, value)
    if key == "pattern" and value == "open":
        return "Open field · no tungsten"
    if key == "pattern" and value in PATTERNS:
        pattern = PATTERNS[value]
        return f"{pattern.count} slits · {pattern.pitch_mm:g} mm pitch"
    return value


def absolute_lines(data):
    from minibeam.analysis.output_calibration import summary_lines
    return summary_lines(data.get('absolute_dose'))


def report_text(data):
    """Put the common scientific results before the complete saved report."""
    if not isinstance(data, dict):
        return json.dumps(data, indent=2)
    if data.get('kind')=='multi_field':
        return '\n'.join(['Multiple-field dose',f"Status: {data.get('status')}",
            f"Fields: {data.get('run',{}).get('fields')}",f"Units: {data.get('dose_units','pending')}",
            'Field weights are used as entered; no automatic renormalization.',*absolute_lines(data),'',json.dumps(data,indent=2)])

    def number(value):
        return "undefined" if value is None else f"{value:.4g}"

    summary = []
    if data.get('kind') == 'analytical_dose':
        calibration = data.get('calibration', {})
        grid = data.get('scoring_grid', {})
        summary = ['Analytical dose', '', f"Status: {data.get('status')}",
                   f"Calibration: {calibration.get('label') or PRESETS.get(calibration.get('preset'), 'Unknown')}",
                   f"Target: {data.get('dose_frame')}", f"Units: {data.get('dose_units')}",
                   f"Dose grid: {' × '.join(map(str, grid.get('size', [])))} voxels",
                   f"Depth of reference maximum: {number(calibration.get('depth_at_maximum_mm'))} mm",
                   *data.get('analytical_notes', [])]
    elif "pvdr_point" in data:
        summary = ["Beam measurements", "",
                   f"PVDR · point samples: {number(data['pvdr_point'])}",
                   f"PVDR · averaging windows: {number(data.get('pvdr_window'))}",
                   f"Detected peaks: {data.get('peak_count', '—')}",
                   f"Mean peak spacing: {number(data.get('pitch_mean_mm'))} mm", "",
                   "Beam widths (FWHM above local valley baseline, mm):",
                   ", ".join(number(v) for v in data.get("fwhm_above_local_baseline_mm", []))]
    elif "status" in data and "run" in data:
        run = data["run"]
        summary = ["Simulation report", "", f"Status: {data['status']}",
                   f"Transported events: {data.get('actual_events', 'not available')}",
                   f"Requested events: {run.get('events')}", f"Seed: {run.get('seed')}"]
        jobs = data.get('execution', {}).get('native_jobs')
        if jobs:
            summary.append(f"Jobs: {jobs.get('number_of_jobs')} · {jobs.get('workers')} simultaneous "
                           f"· {jobs.get('threads_per_job')} threads per job")
        target = {"water_box": "Water box · 3D dose", "slab": "GAF / thin-slab dose",
                  "ct_replay": "CT dose", "ct_direct": "CT dose · direct disc"}.get(data.get("kind"))
        if target:
            summary.insert(2, f"Target: {target}")
        summary.extend(absolute_lines(data))
    elif "rmse" in data and "shift_mm" in data:
        summary = ["Profile comparison", "", f"RMSE: {number(data['rmse'])}",
                   f"Mean absolute error: {number(data.get('mae'))}",
                   f"Error units: {data.get('error_units', 'input units')}",
                   f"Candidate shift: {number(data['shift_mm'])} mm"]
    text = json.dumps(data, indent=2)
    return "\n".join(summary) + "\n\nFull saved report\n\n" + text if summary else text


class WorkflowForm(ttk.Frame):
    """Render the selected task/source directly from its command fields."""
    CT_LINKS = ('structures', 'body-mask', 'target-mask', 'beam-target-mm', 'ct-air-keep-mask')

    def __init__(self, parent, app, workflows, field_only=False):
        super().__init__(parent, padding=(8, 7))
        self.app, self.workflows = app, workflows
        self.analytical = next(iter(workflows.values())).analytical
        self.field_only=field_only
        self.saved = {}
        self.last_generated_model = "full-machine"
        self.key = next(iter(workflows))
        self.variables = {}
        self.editable_choices = {}
        self.expanded = tk.BooleanVar(value=False)
        self.navigation_path = ttk.Label(self, style='Heading.TLabel')
        if self.analytical:
            row = ttk.Frame(self)
            row.pack(fill='x', pady=(0, 6))
            ttk.Label(row, text='Target').pack(side='left', padx=(0, 8))
            self.target_task = tk.StringVar()
            targets = {label: task for task, label in TARGET_LABELS.items()}
            self.target_selector = ttk.Combobox(row, textvariable=self.target_task, values=tuple(targets), state='readonly')
            self.target_selector.pack(side='left', fill='x', expand=True)
            self.target_selector.bind('<<ComboboxSelected>>', lambda event: self.select_task(targets[self.target_task.get()]))
        elif not field_only:
            self.navigation_path.pack(fill='x', pady=(0, 6))
        holder = ttk.Frame(self)
        holder.pack(fill="both", expand=True)
        self.canvas = tk.Canvas(holder, highlightthickness=0, background=SURFACE)
        scroll = ttk.Scrollbar(holder, orient="vertical", command=self.canvas.yview)
        self.canvas.configure(yscrollcommand=scroll.set)
        scroll.pack(side="right", fill="y")
        self.canvas.pack(side="left", fill="both", expand=True)
        self.fields = ttk.Frame(self.canvas)
        self.window = self.canvas.create_window((0, 0), window=self.fields, anchor="nw")
        self.fields.bind("<Configure>", lambda e: self.canvas.configure(scrollregion=self.canvas.bbox("all")))
        self.canvas.bind("<Configure>", lambda e: self.canvas.itemconfigure(self.window, width=e.width))
        self.render(user_defaults(workflows[self.key], self.app.repo.get()))

    @property
    def workflow(self):
        return self._workflow

    def update_navigation(self):
        if self.field_only:
            return
        if self.analytical:
            self.target_task.set(TARGET_LABELS[self.key])
            return
        section = {'ct': 'Planning / Clinical', 'mouse': 'Planning / Preclinical',
                   'egg': 'Planning / Preclinical'}.get(self.key, 'Physics')
        self.navigation_path.configure(text=f'{section} / {self.workflows[self.key].label}')

    def values(self):
        values = {key: variable.get() for key, variable in self.variables.items()}
        if self.analytical:
            values.update(self.direction.input_values(), **{'beam-direction-mode': self.direction.mode.get()})
        for key, (shown, choices) in self.editable_choices.items():
            value = shown.get().strip()
            values[key] = choices.get(value, value)
        return values

    def select_task(self, key, *, use_bundled=True):
        self.remember()
        self.key = key
        values = self.saved.get((key, 'all'))
        if values is None:
            values = user_defaults(self.workflows[key], self.app.repo.get())
            if self.analytical and key == 'ct' and use_bundled and self.patient_manifest().is_file():
                try:
                    values.update(self.patient_inputs())
                except (OSError, ValueError, KeyError) as error:
                    messagebox.showerror('Cannot load patient P01', str(error), parent=self)
        self.render(values)
        self.canvas.yview_moveto(0)
        if not self.field_only:
            self.app.views.select(self.app.setup_view)

    def remember(self):
        values=self.values()
        self.saved[(self.key,"all")]={**self.saved.get((self.key,"all"),{}),**values}

    def render(self, values):
        previous_ct = getattr(self, 'ct_selection', None)
        values={**self.saved.get((self.key,"all"),{}),**values}
        if self.key not in ('ct','mouse','egg') and values.get("beam-input","direct")=="direct" and values.get("source-model")=="phase-space":
            values["source-model"]=self.last_generated_model
        self._workflow = selected_workflow(self.workflows[self.key], values, self.app.repo.get())
        values = {**user_defaults(self._workflow, self.app.repo.get()), **values}
        for field in self._workflow.fields:
            if field.kind=="hidden" or field.choices and field.kind!="choice-or-text" and values.get(field.key) not in field.choices:
                values[field.key]=field.default
        self.saved[(self.key,"all")]=dict(values)
        self.last_phase_path = values.get("phase-space", "")
        for widget in self.fields.winfo_children():
            widget.destroy()
        self.variables, self.editable_choices = {}, {}
        self.update_navigation()
        basic = ttk.Frame(self.fields)
        basic.pack(fill="x")
        if not self.analytical:
            ttk.Checkbutton(self.fields, text="Advanced options", variable=self.expanded,
                            command=self.toggle_advanced).pack(anchor="w", pady=4)
            self.advanced = ttk.LabelFrame(self.fields, text='Physics & execution overrides', padding=7)
        groups={}
        titles = ('Calibration & collimation', 'Beam orientation', 'Target & scoring', 'Output') if self.analytical else (
            'Beam input', 'Collimation', 'Target & scoring', 'Execution')
        if self.analytical and self.key != 'water-box':
            titles = ('CT input', *titles)
        for title in titles:
            group=ttk.LabelFrame(basic, text=title, padding=7)
            group.pack(fill='x',pady=(0,6));groups[title]=group
        if self.analytical:
            from .angles import BeamDirection
            ttk.Label(groups['Calibration & collimation'], text='Relative dose from a water calibration.',
                      style='Muted.TLabel').pack(fill='x', pady=(0, 4))
            self.direction = BeamDirection(groups['Beam orientation'], values, command=self.refresh_preview)
            self.direction.pack(fill='x', pady=(0, 5))
        elif not self.field_only:
            ttk.Label(groups['Execution'], text='Events count across all jobs.',
                      style='Muted.TLabel').pack(fill='x',pady=(0,4))
        input_group = groups.get('CT input', groups['Target & scoring'])
        if self.key=='ct' and not self.field_only and self.patient_manifest().is_file():
            ttk.Button(input_group,text='Load bundled patient P01',command=self.load_patient).pack(fill='x',pady=(0,6))
        if self.key=='mouse' and not self.field_only:
            ttk.Button(input_group,text='Import mouse CT · slices & automatic Body…',command=self.import_mouse).pack(fill='x',pady=(0,6))
        primary = {"source-model", "case", "applicator", "pattern", "events", "phase-space", "ct", "replay-events", "output", "water-size-mm", "beam-start-mm", "target", "field-mode", "energy-mev", "applicator-mm", "jaw-positions-mm", "body-mask", "beam-input", "ct-positioning", "target-mask", "structures", "beam-direction", "clearance-mm", "dose-spacing-mm", "geometry-profile", "applicator-length-mm", "jaw-thickness-mm", "prescription-gy", "prescription-reference", "working-point", "ct-voxel-mm"}
        primary.update(('ct-region','ct-region-mm','ct-region-margin-mm','ct-exterior-air','ct-air-keep-mask','ct-egg-enclosure'))
        primary.update(('applicator-bore-mm', 'applicator-material', 'target-material',
                        'extra-phase-planes', *PHASE_PLANE_FIELDS))
        if self.key in ("water-box","article"):
            primary.add("dose-spacing-mm")
        fields = sorted(self._workflow.fields, key=lambda field: field.key != 'ct-egg-enclosure')
        for field in fields:
            variable = tk.StringVar(value=values[field.key])
            self.variables[field.key] = variable
            if field.kind=="hidden":continue
            if field.key == 'ct-region-mm' and values.get('ct-region') != 'box':
                variable.set('')
                continue
            if field.key == 'ct-region-margin-mm' and values.get('ct-region') != 'body':
                continue
            if self.analytical and field.key in ('beam-direction','beam-vector','gantry-angle-deg','couch-angle-deg'):
                continue
            if self.field_only:
                from minibeam.simulation.multifield import FIELD_KEYS
                if field.key not in FIELD_KEYS:continue
            if not self.analytical and field.key in ('beam-direction','beam-vector','gantry-angle-deg','couch-angle-deg','beam-target-mm','beam-start-mm','clearance-mm'):
                continue
            if self.analytical:
                title = ('Calibration & collimation' if field.key in ('preset', 'fermi-eyges-calibration', 'field-mode', 'applicator-mm',
                         'pattern', 'jaw-positions-mm', 'collimator-angle-deg') else 'Output' if field.key == 'output' else
                         'Beam orientation' if field.key.startswith('beam-') or field.key.endswith('-deg') else
                         'Target & scoring')
                parent = input_group if field.key in ('ct', 'ct-series-id') else groups[title]
            else:
                title=('Beam input' if field.key in ('source-model','beam-input','energy-mev','applicator-mm','phase-space',
                                                    'geometry-profile','applicator-length-mm','applicator-bore-mm',
                                                    'applicator-material','extra-phase-planes',*PHASE_PLANE_FIELDS) else
                       'Collimation' if field.key in ('field-mode','pattern','jaw-positions-mm','collimator-gap-mm','collimator-angle-deg','jaw-thickness-mm') else
                       'Execution' if field.key in ('events','output','threads','replay-threads','jobs','job-workers',*CHAIN_FIELDS) else 'Target & scoring')
                parent = groups[title] if field.key in primary or field.key in ('threads','replay-threads','jobs','job-workers','collimator-gap-mm','collimator-angle-deg',*CHAIN_FIELDS) else self.advanced
            row = ttk.Frame(parent)
            row.pack(fill="x", pady=(0, 4))
            if field.kind == 'toggle':
                ttk.Checkbutton(row, text=field.label, variable=variable, onvalue='1', offvalue='0',
                    command=lambda key=field.key, value=variable: self.select_choice(key, value.get())).pack(anchor='w')
                continue
            choices = {choice_label(field.key, choice): choice for choice in field.choices}
            numeric = field.kind in ('count', 'number', 'positive', 'nonnegative')
            compact_choices = choices and all(len(label) <= 19 for label in choices)
            compact = (numeric or compact_choices) and len(field.label) <= 30
            label = ttk.Label(row, text='Mode' if field.key == 'beam-input' else field.label, style='Muted.TLabel')
            entryrow = ttk.Frame(row)
            if compact:
                row.columnconfigure(0, minsize=146)
                row.columnconfigure(1, weight=1)
                label.configure(wraplength=138)
                label.grid(row=0, column=0, sticky='w', padx=(0, 6))
                entryrow.grid(row=0, column=1, sticky='ew')
            else:
                label.pack(fill='x', pady=(0, 2))
                label.bind('<Configure>', lambda event: event.widget.configure(wraplength=event.width))
                entryrow.pack(fill="x")
            if choices:
                shown = tk.StringVar(value=choice_label(field.key, variable.get()))
                widget = ttk.Combobox(entryrow, textvariable=shown, values=tuple(choices), width=1,
                                      state="normal" if field.kind == "choice-or-text" else "readonly")
                self.editable_choices[field.key] = (shown, choices)
                widget.bind("<<ComboboxSelected>>", lambda e, k=field.key, v=shown, labels=choices:
                            self.select_choice(k, labels[v.get()]))
            else:
                widget = ttk.Entry(entryrow, textvariable=variable, width=1,
                                   style='Number.TEntry' if numeric else 'TEntry')
            widget.pack(side="left", fill="x", expand=True)
            if self.analytical and field.key == 'spacing-mm':
                default_spacing = 'CT spacing with a 0.5 mm minimum' if self.key != 'water-box' else '0.25 × 0.25 × 1 mm'
                ttk.Label(row, text=f'Blank uses {default_spacing}.', style='Muted.TLabel').pack(anchor='w')
            actions = entryrow
            if field.key in ('phase-space', 'ct'):
                actions = ttk.Frame(row)
                actions.pack(fill='x', pady=(5, 0))
                ttk.Button(actions, text='Search library…',
                    command=lambda k=field.key: self.app.open_input_library('CT' if k=='ct' else 'Phase space')).pack(side='left')
            if field.kind in ("file", "outdir", "ct-input", "structures-input"):
                ttk.Button(actions, text="File…" if field.key in ('phase-space', 'ct') else "Browse",
                           width=5 if field.key in ('phase-space','ct') else 9,
                           command=lambda f=field, v=variable: self.browse(f, v)).pack(side="left", padx=5)
            if field.kind in ('ct-input','structures-input'):
                ttk.Button(actions,text='Series…' if field.kind=='ct-input' else 'Folder…',
                    width=7,
                    command=lambda f=field,v=variable:self.browse_folder(f,v)).pack(side='left')
            if field.key == "phase-space":
                widget.bind("<FocusOut>", self.refresh_fields)
                if values.get("phase-space"):
                    from .phase_space import add_count_controls
                    phase_path = Path(values["phase-space"]).expanduser()
                    if not phase_path.is_absolute(): phase_path = Path(self.app.repo.get()) / phase_path
                    add_count_controls(row, phase_path,
                        set_events=lambda value: self.variables['events'].set(value),
                        get_threads=lambda: self.variables['replay-threads'].get())
            elif not self.analytical and not choices and field.key not in (
                    'events', 'threads', 'replay-threads', 'jobs', 'job-workers', 'output', 'seed', 'batch-size'):
                widget.bind('<FocusOut>', self.refresh_preview)
                widget.bind('<Return>', self.refresh_preview)
            elif field.key == 'fermi-eyges-calibration':
                widget.bind('<Return>', self.refresh_calibration)
                widget.bind('<FocusOut>', self.refresh_calibration)
            elif self.analytical and not choices and field.key != 'output':
                widget.bind('<Return>', self.refresh_preview)
                widget.bind('<FocusOut>', self.refresh_preview)
        if 'jobs' in self.variables and 'Execution' in groups:
            ttk.Label(groups['Execution'], style='Muted.TLabel', wraplength=310,
                      text='Auto sizes jobs by target and event count. For recovery on a short run, '
                           'set Jobs to 2 or more. Events are the total.').pack(fill='x', pady=(3, 5))
        for title,group in groups.items():
            if not group.winfo_children():group.pack_forget()
        if not self.analytical:
            self.toggle_advanced()
        self.ct_selection = (values.get('ct', ''), values.get('ct-series-id', ''))
        if self.analytical and 'ct' in self.variables:
            for name in ('ct', 'ct-series-id'):
                self.variables[name].trace_add('write', self.ct_edited)
        if not self.field_only and hasattr(self.app, 'setup_canvas_holder'):
            if self.app.current_form() is self and values.get('ct') and previous_ct != self.ct_selection:
                self.app.views.select(self.app.setup_view)
            self.app.schedule_preview()

    def ct_edited(self, *_):
        """Pasted paths and series IDs must invalidate the same links as the file picker."""
        from .input_library import IMAGE_SUFFIXES
        path, uid = (self.variables[key].get() for key in ('ct', 'ct-series-id'))
        if (path, uid) == self.ct_selection:
            return
        if path != self.ct_selection[0]:
            uid = ''
        self.ct_selection = (path, uid)
        if self.variables['ct-series-id'].get() != uid:
            self.variables['ct-series-id'].set(uid)
        for key in self.CT_LINKS:
            if key in self.variables:
                self.variables[key].set('')
        if self.app.current_form() is self:
            self.app.views.select(self.app.setup_view)
            # Do not recursively scan a partial directory while the user is
            # typing. Enter or leaving the entry commits a DICOM folder.
            if not path or path.lower().endswith(IMAGE_SUFFIXES):
                self.refresh_preview()
            else:
                self.app.cancel_preview()
                self.app.release_anatomy()
                self.app.show_setup_message('Press Enter to load the CT file or DICOM series.')

    def refresh_preview(self, event=None):
        if not self.field_only and self.app.current_form() is self:
            self.app.schedule_preview()

    def refresh_calibration(self, event=None):
        values = self.values()
        path = values['fermi-eyges-calibration'].strip()
        previous = self.saved[(self.key, 'all')].get('fermi-eyges-calibration', '').strip()
        if bool(path) != bool(previous):
            self.render(values)
        else:
            self.refresh_preview()

    def select_choice(self, key, value):
        self.remember()
        values=self.values()
        if key in ('preset', 'field-mode') and self.analytical:
            old = self.variables['field-mode'].get()
            if key == 'field-mode':
                mode = value
            else:
                mode = 'template' if value == 'minibeam-11mc' else 'open' if old == 'template' else old
            if mode != old:
                shape_keys = ('applicator-mm', 'pattern')
                self.saved[(self.key, old)] = {name: values.get(name, '') for name in shape_keys}
                previous = self.saved.get((self.key, mode), {})
                for name in shape_keys:
                    values[name] = previous.get(name, '')
            values.update({'field-mode': mode, 'preset': 'minibeam-11mc' if mode == 'template' else 'open-app100'})
        if key=="source-model" and value in ("full-machine","exit-disc"):
            self.last_generated_model=value
        if key=='beam-input':
            previous=values.get('source-model')
            if value=='direct':values['source-model']=self.last_generated_model
            mode='replay' if value=='phase-space' else 'direct'
            # Keep counts/physics independent when changing the transport source.
            scoped=('events','physics','world-cut-mm','collimator-cut-mm','phantom-cut-mm')
            stash=self.saved.setdefault((self.key,'replay' if previous=='phase-space' else 'direct'),{})
            stash.update({k:values[k] for k in scoped if k in values})
            restored=self.saved.get((self.key,mode),{})
            for k in scoped:
                values[k]=restored.get(k,'' if mode=='replay' else {'events':'10000','physics':'standard','world-cut-mm':'.1','collimator-cut-mm':'.01','phantom-cut-mm':'.01'}[k])
        values[key]=value
        self.render(values)

    def refresh_fields(self, event=None):
        if self.values().get("phase-space", "") == self.last_phase_path:
            return
        try:
            self.render(self.values())
        except (ValueError, OSError) as error:
            messagebox.showerror("Cannot read beam metadata", str(error), parent=self)

    def toggle_advanced(self):
        if self.expanded.get():
            self.advanced.pack(fill="x")
        else:
            self.advanced.pack_forget()

    def patient_manifest(self):
        return Path(self.app.repo.get()) / 'data/patients/P01/patient.json'

    def patient_inputs(self):
        manifest = self.patient_manifest()
        case = json.loads(manifest.read_text())
        root = manifest.parent.relative_to(Path(self.app.repo.get()))
        return {'ct': str(root/case['ct']), 'ct-series-id': '',
                'body-mask': str(root/case['body_mask']), 'target-mask': str(root/case['target_mask']),
                'structures': str(root/case['structures']), 'ct-positioning': 'patient',
                'beam-target-mm': '', 'ct-air-keep-mask': ''}

    def load_patient(self):
        try:
            self.render({**self.values(), **self.patient_inputs()})
        except (OSError, ValueError, KeyError) as error:
            messagebox.showerror('Cannot load patient P01', str(error), parent=self)

    def import_mouse(self):
        from .mouse_import import MouseImport
        MouseImport(self, self, Path(self.app.repo.get()))

    def accept_path(self,field,variable,path,series_id=None,linked=None):
        path=Path(path)
        if field.kind=='ct-input' and path.is_dir():
            if series_id:
                from minibeam.io.ct import dicom_series
                if not any(item['uid']==series_id for item in dicom_series(path)):
                    raise ValueError('Selected CT series is no longer present in this folder')
                uid=series_id
            else:
                from .ct_import import select_series
                uid=select_series(self,path)
            if uid is None:return
        elif field.kind=='ct-input':uid=''
        if field.kind=='structures-input' and path.suffix.lower()=='.dcm':
            from .ct_import import import_structures
            values=self.values();ct=Path(values['ct']).expanduser()
            if not ct.is_absolute():ct=Path(self.app.repo.get())/ct
            path=import_structures(ct,values.get('ct-series-id'),path,self.app.repo.get())
        validate_input_format(self.workflow,field,path)
        values=self.values()
        if field.key == 'fermi-eyges-calibration':
            from minibeam.analysis.fermi_eyges import FermiEygesWater
            FermiEygesWater.load(path)
            values['applicator-mm'] = '70'
        if field.kind=='ct-input':
            if values.get('ct')!=str(path) or values.get('ct-series-id','')!=uid:
                values.update(dict.fromkeys(self.CT_LINKS, ''))
            values['ct-series-id']=uid
            values.update(linked or {})
            if linked and linked.get('target-mask'):values['ct-positioning']='patient'
        values[field.key]=str(path)
        self.render(values)

    def browse_folder(self,field,variable):
        path=filedialog.askdirectory(parent=self,initialdir=self.app.repo.get())
        if path:
            try:self.accept_path(field,variable,path)
            except (ValueError,OSError,RuntimeError) as error:messagebox.showerror('Cannot import input',str(error),parent=self)

    def browse(self, field, variable):
        options={'parent':self,'initialdir':self.app.repo.get()}
        path=filedialog.askdirectory(**options,mustexist=False) if field.kind=='outdir' else filedialog.askopenfilename(
            **options,filetypes=(*input_file_types(self.workflow,field),('All files','*')))
        if path:
            try:self.accept_path(field,variable,path)
            except (ValueError,OSError,RuntimeError) as error:messagebox.showerror('Cannot import input',str(error),parent=self)


class App(ttk.Frame):
    def __init__(self, root, repo, python=None):
        super().__init__(root,style="App.TFrame")
        self.root = root
        self.pack(fill="both", expand=True)
        self.repo = tk.StringVar(value=str(repo))
        self.python = tk.StringVar(value=str(python) if python is not None else default_python(repo))
        self.status = tk.StringVar(value="Ready")
        self.runner = JobRunner()
        self.active_folder = None
        self.active_phase_only = False
        self.closing = False
        self.paths = {}
        self.imported_apertures = {}
        self.figure = self.plot_canvas = self.volume = None
        self.volume_owner = self.slice_artist = None
        self.results_read = LatestRead(self)
        self.volume_read = LatestRead(self)
        self.anatomy_read = LatestRead(self)
        self.anatomy_pending = None
        self.spacing = None
        self.image_coordinates = "mm"
        self.image_name = ""
        self._style()
        header = tk.Frame(self, background=TITLE_BG, padx=7, pady=3)
        header.pack(fill="x")
        tk.Frame(header, width=3, background=CYAN).pack(side='left', fill='y', pady=2)
        tk.Label(header, text="electronFLASH Simulator", background=TITLE_BG, foreground=TITLE_TEXT,
                 font=(*UI_FONT, 'bold'), padx=6).pack(side="left")
        toolbar = ttk.Frame(self, style='Toolbar.TFrame', padding=(5, 3))
        toolbar.pack(fill='x')
        self.transport_actions = []
        for title, groups in (
            ('Physics', (('', ('water-box', 'beam')),)),
            ('Planning', (('Clinical', ('ct',)), ('Preclinical', ('mouse', 'egg')))),
        ):
            button = ttk.Menubutton(toolbar, text=title)
            menu = tk.Menu(button, tearoff=False)
            for section, keys in groups:
                group = menu
                if section:
                    group = tk.Menu(menu, tearoff=False)
                    menu.add_cascade(label=section, menu=group)
                for key in keys:
                    group.add_command(label=SIMULATIONS[key].label,
                                      command=lambda task=key: self.simulation.select_task(task))
            button.configure(menu=menu)
            button.pack(side='left', padx=2)
            self.transport_actions.append(button)
        for text, command in (
            ('Settings', self.open_settings),
            ('Resume native jobs…', self.resume_native_jobs),
            ('Open dose…', self.open_dose_viewer),
            ('Input library…', self.open_input_library),
        ):
            button = ttk.Button(toolbar, text=text, command=command)
            button.pack(side='right', padx=2)
            if command == self.resume_native_jobs:
                self.transport_actions.append(button)

        panes = tk.PanedWindow(self, orient="horizontal", background=BG, borderwidth=0,
                               sashwidth=6, sashrelief='raised', showhandle=False)
        self.panes=panes
        panes.pack(fill="both", expand=True, padx=5, pady=(5, 0))
        left = ttk.Frame(panes)
        self.workflows = ttk.Notebook(left)
        self.simulation = WorkflowForm(self.workflows, self, SIMULATIONS)
        self.analytical = WorkflowForm(self.workflows, self, ANALYTICAL)
        self.workflows.add(self.simulation, text='Monte Carlo')
        self.workflows.add(self.analytical, text='Analytical dose')
        self.workflows.pack(fill='both', expand=True)
        self.workflows.enable_traversal()
        self.workflows.bind('<<NotebookTabChanged>>', self.workflow_changed)
        panes.add(left, minsize=330, width=390, stretch="never")
        right = ttk.Frame(panes)
        panes.add(right, minsize=500, stretch="always")
        self.views = ttk.Notebook(right)
        self.setup_view = ttk.Frame(self.views, padding=6)
        self.results = ttk.Frame(self.views, padding=6)
        self.run_log = ttk.Frame(self.views, padding=6)
        self.views.add(self.setup_view, text="Geometry")
        self.views.add(self.results, text="Results")
        self.views.add(self.run_log, text="Run log")
        self.views.pack(fill="both", expand=True)
        self.views.enable_traversal()
        self.views.bind('<<NotebookTabChanged>>', self.refresh_geometry_tab)
        setup_actions = ttk.Frame(self.setup_view)
        setup_actions.pack(fill='x', pady=(0, 5))
        self.geometry_button=ttk.Button(setup_actions,text='Edit geometry…',command=self.open_geometry)
        self.geometry_button.pack(side='left',padx=(0,5))
        self.fields_button=ttk.Button(setup_actions,text='Fields & weights…',command=self.open_fields)
        self.fields_button.pack(side='left',padx=5)
        ttk.Button(setup_actions, text='Save plan…', command=self.save_geometry_plan).pack(side='left', padx=3)
        ttk.Button(setup_actions, text='Load plan…', command=self.load_geometry_plan).pack(side='left', padx=3)
        ttk.Button(setup_actions, text='Refresh', command=self.refresh_setup_preview).pack(side='right')
        self.setup_canvas_holder = ttk.Frame(self.setup_view, style='Viewport.TFrame')
        self.setup_canvas_holder.pack(fill='both', expand=True)
        self.setup_canvas=None;self.setup_figure=None
        self.preview_layout_job=None
        self.setup_canvas_holder.bind('<Configure>',self.resize_preview)
        self.setup_note=tk.StringVar(value='Configure the beam and target on the left.')
        self.setup_message = tk.Label(self.setup_view, textvariable=self.setup_note, wraplength=400,
                                      font=UI_FONT, background=TITLE_BG, foreground=TITLE_TEXT, padx=14, pady=10)
        setup_help = ttk.Label(self.setup_view, textvariable=self.setup_note, style='Status.TLabel', wraplength=750)
        setup_help.pack(side='bottom', before=self.setup_canvas_holder, fill='x', pady=(4, 0))
        setup_help.bind('<Configure>', lambda event: setup_help.configure(wraplength=max(100, event.width-16)))
        self.log = ScrolledText(self.run_log, wrap="word", height=20, background=TITLE_BG,
                                foreground=TITLE_TEXT, insertbackground=TITLE_TEXT,
                                font=MONO_FONT, relief="sunken", borderwidth=2, state="disabled")
        self.log.pack(fill="both", expand=True)
        ttk.Button(self.run_log, text="Save log…", command=self.save_log).pack(side="bottom", before=self.log.frame, anchor="e", pady=(8, 0))
        resultbar = ttk.Frame(self.results)
        resultbar.pack(fill="x")
        self.folder = tk.StringVar(value=str(runs_folder(repo)))
        ttk.Entry(resultbar, textvariable=self.folder).pack(side="left", fill="x", expand=True)
        ttk.Button(resultbar, text="Browse", command=self.browse_results).pack(side="left", padx=5)
        ttk.Button(resultbar, text="Refresh", command=self.refresh).pack(side="left")
        ttk.Button(resultbar, text="Dose / isodoses / DVH…", command=self.open_dose_viewer).pack(side="left", padx=5)
        ttk.Button(resultbar, text="Reuse geometry…", command=self.reuse_result_geometry).pack(side="left", padx=3)
        ttk.Button(resultbar, text="Output calibration…", command=self.open_calibration).pack(side="left", padx=3)
        listframe = ttk.Frame(self.results)
        listframe.pack(fill="x", pady=8)
        self.file_list = ttk.Treeview(listframe, columns=("type",), show="tree headings", height=6)
        self.file_list.heading("#0", text="Result file")
        self.file_list.heading("type", text="Type")
        self.file_list.column("type", width=70, stretch=False)
        self.file_list.pack(side="left", fill="both", expand=True)
        scroll = ttk.Scrollbar(listframe, orient="vertical", command=self.file_list.yview)
        scroll.pack(side="right", fill="y")
        self.file_list.configure(yscrollcommand=scroll.set)
        self.file_list.bind("<<TreeviewSelect>>", self.preview)
        self.slice_controls = ttk.Frame(self.results)
        self.axis = tk.StringVar(value="z")
        axisbox = ttk.Combobox(self.slice_controls, textvariable=self.axis, values=("x", "y", "z"), state="readonly", width=3)
        ttk.Label(self.slice_controls, text="Slice axis").pack(side="left")
        axisbox.pack(side="left", padx=8)
        axisbox.bind("<<ComboboxSelected>>", self.axis_changed)
        self.slice = ttk.Scale(self.slice_controls, command=self.draw_slice)
        self.slice.pack(side="left", fill="x", expand=True)
        self.slice_label = ttk.Label(self.slice_controls, width=12)
        self.slice_label.pack(side="left", padx=5)
        self.preview_area = ttk.Frame(self.results)
        self.preview_area.pack(fill="both", expand=True)
        self.report = ScrolledText(self.preview_area, wrap="word", height=14, relief="sunken", borderwidth=2,
                                   background=FIELD, foreground=TEXT, state="disabled", font=MONO_FONT)
        self.report.pack(fill="both", expand=True)
        self.set_report("Select a dose image or run report to preview simulation outputs.\n\n"
                        "Use Dose / isodoses / DVH… for saved-dose overlays and structure histograms.")
        bottom = ttk.Frame(self, style='Toolbar.TFrame', padding=(5, 4))
        bottom.pack(side="bottom", before=panes, fill="x", padx=5, pady=(4, 5))
        ttk.Label(bottom, textvariable=self.status, style='Status.TLabel', width=34).pack(side="left")
        self.monitor = None
        self.compact_run = tk.BooleanVar(value=True)
        ttk.Checkbutton(bottom, text="Compact monitor during run", variable=self.compact_run).pack(side="left", padx=8)
        self.progress = ttk.Progressbar(bottom, mode="indeterminate", length=110)
        self.cancel_button = ttk.Button(bottom, text="Stop run", command=self.cancel, state="disabled",style="Danger.TButton")
        self.cancel_button.pack(side="right", padx=(8, 0))
        self.run_button = ttk.Button(bottom, text="Run simulation", style="Run.TButton", command=self.run)
        self.run_button.pack(side="right", padx=8)
        self.cluster_button = ttk.Button(bottom, text="Prepare for cluster…", command=self.prepare_for_cluster)
        self.cluster_button.pack(side="right")
        self.transport_actions.append(self.cluster_button)
        self.update_run_label()
        self.after_idle(self.refresh_setup_preview)
        for event in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
            root.bind(event, self.scroll_form)
        root.protocol("WM_DELETE_WINDOW", self.close)
        self.poll_id = self.after(100, self.poll)

    def workflow_changed(self, event=None):
        self.update_run_label()
        self.views.select(self.setup_view)
        self.refresh_setup_preview()

    def refresh_geometry_tab(self, event=None):
        if self.views.select() == str(self.results) and not hasattr(self, 'results_folder'):
            self.refresh()
        if self.views.select() == str(self.setup_view) and (self.setup_figure is None or not self.setup_figure.axes):
            self.refresh_setup_preview()

    def update_run_label(self):
        analytical = self.current_form().analytical
        self.run_button.configure(text='Calculate dose' if analytical else 'Run simulation')
        for action in self.transport_actions:
            action.state(['disabled' if analytical else '!disabled'])

    def cancel_preview(self):
        if self.preview_layout_job:
            self.after_cancel(self.preview_layout_job)
            self.preview_layout_job = None

    def schedule_preview(self):
        self.cancel_preview()
        self.preview_layout_job = self.after(90, self.refresh_setup_preview)

    def resize_preview(self,event):
        if getattr(self,"monitor",None) is not None:return
        stacked=event.width<610
        if stacked==getattr(self,'preview_stacked',None):return
        self.preview_stacked=stacked
        self.schedule_preview()

    def refresh_setup_preview(self):
        if getattr(self,"monitor",None) is not None:return
        self.cancel_preview()
        try:
            form=self.current_form()
            planning=form.key in ('ct','mouse','egg')
            self.geometry_button.pack_forget()
            if not form.analytical or planning:
                self.geometry_button.configure(text='Angles & structures…' if planning else 'Edit geometry…')
                self.geometry_button.pack(side='left',padx=(0,5))
            self.fields_button.pack_forget()
            if not form.analytical and form.key!='beam':self.fields_button.pack(side='left',padx=5)
            if not planning:
                self.release_anatomy()
            if planning:
                self.show_planning_preview(form)
                return
            if form.analytical:
                self.show_analytical_water(form.values())
                return
            from minibeam.simulation.workflow import preview
            from minibeam.analysis.water_box import plot_setup
            report=preview(form.values(),Path(self.repo.get()))
            self.setup_figure = plot_setup(report, self.setup_figure,
                                          stacked=self.setup_canvas_holder.winfo_width() < 610, large_3d=True)
            self.setup_figure.set_facecolor(SURFACE)
            for axis,title in zip(self.setup_figure.axes,('3D beamline','Side view','Front view')):
                axis.set_facecolor(FIELD)
                axis.set_title(title,fontsize=10);axis.tick_params(labelsize=8)
                axis.xaxis.label.set_size(8);axis.yaxis.label.set_size(8)
                if hasattr(axis,'zaxis'):axis.zaxis.label.set_size(8)
                legend=axis.get_legend()
                if legend:
                    legend.remove()
            if self.setup_figure._suptitle:self.setup_figure._suptitle.set_fontsize(11)
            self.draw_setup_canvas()
            adaptation=report['components'].get('energy_geometry',{})
            applicator = report['components']['applicator_settings']
            details = (f"Applicator: {2 * applicator['radius_mm']:g} mm bore × "
                       f"{adaptation['resolved_applicator_length_mm']:.1f} mm length"
                       f" · {applicator.get('wall_material_label', 'Reference PMMA')}. ") if adaptation else ''
            jaws=report['components'].get('jaw_settings')
            if jaws:details+='Tungsten X/Y: '+', '.join(f"{p['z_max_mm']-p['z_min_mm']:.2f}" for p in jaws['pairs'])+' mm. '
            if adaptation.get('validation_status')=='unvalidated geometry modification':details+='Provisional geometry estimate. '
            if form.key == 'beam' and form.values().get('extra-phase-planes') == '1':
                details += 'Side planes  ·  purple X, pink Y. '
            self.setup_note.set(details+'Drag the 3D view to rotate. Particle transport determines the dose.')
        except (ValueError,OSError,RuntimeError) as error:
            self.show_setup_message(str(error))

    def show_setup_message(self, message):
        if self.setup_canvas and self.setup_figure.axes:
            self.setup_figure.clear()
            self.setup_canvas.draw_idle()
        self.setup_note.set(message)
        self.setup_message.place(in_=self.setup_canvas_holder, relx=.5, rely=.5, anchor='center')
        self.setup_message.lift()

    def open_geometry(self):
        if self.current_form().key in ('ct','mouse','egg'):self.open_ct_viewer()
        else:self.open_water_viewer()

    def show_analytical_water(self, values):
        from .analytical_dose import water_geometry
        from minibeam.analysis.ct_validation import plot_geometry
        image, plan = water_geometry(values)
        self.setup_figure, _ = plot_geometry(image, plan, plan['applicator_mm'], figure=self.setup_figure,
            window_hu=(-1, 3), viewport=CT_VIEWPORT, stacked=self.setup_canvas_holder.winfo_width()<610)
        self.draw_setup_canvas()
        self.show_analytical_grid(image, values)

    def draw_setup_canvas(self):
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
        self.setup_message.place_forget()
        if self.setup_canvas is None:
            for widget in self.setup_canvas_holder.winfo_children():widget.destroy()
            self.setup_canvas = FigureCanvasTkAgg(self.setup_figure, master=self.setup_canvas_holder)
            NavigationToolbar2Tk(self.setup_canvas, self.setup_canvas_holder).update()
            self.setup_canvas.get_tk_widget().pack(fill='both', expand=True)
        self.setup_canvas.draw_idle()

    def show_analytical_grid(self, image, values):
        from .analytical_dose import scoring_grid
        try:
            size, spacing = scoring_grid(image, values)
        except ValueError as error:
            # Dose sampling does not invalidate the CT or beam projection.
            self.setup_note.set(f'Check dose spacing. {error}')
            return
        shape = ' × '.join(map(str, size))
        voxel = ' × '.join(f'{step:.3g}' for step in spacing)
        fermi = values.get('fermi-eyges-calibration', '').strip()
        label = f'Fermi–Eyges · {Path(fermi).stem}' if fermi else PRESETS[values['preset']]
        source = ''
        if values.get('ct'):
            path = Path(values['ct'])
            source = f'{path.parent.name} / {path.name}  ·  '
        self.setup_note.set(f'{source}{label}  ·  {shape} dose voxels at {voxel} mm  ·  Nominal field projection')

    def release_anatomy(self):
        self.anatomy_read.cancel()
        self.anatomy_pending = self.anatomy_data = self.anatomy_preview = None
        self.anatomy_preview_key = self.anatomy_slice_indices = None
        self.geometry_button.state(['!disabled'])
        self.fields_button.state(['!disabled'])

    def show_planning_preview(self,form):
        from .slice_scroll import bind_slice_scroll
        from .ct_viewer import Anatomy, CTViewer, anatomy_key
        from minibeam.analysis.ct_validation import plot_geometry
        values=form.values()
        if not values.get('ct'):
            self.release_anatomy()
            self.show_setup_message('Choose a CT file or DICOM series on the left to preview the anatomy.')
            return
        repo = Path(self.repo.get())
        key = anatomy_key(values, repo)
        anatomy = getattr(self, 'anatomy_data', None)
        if anatomy is None or anatomy.key != key:
            if self.anatomy_pending == key:
                return
            self.release_anatomy()
            self.anatomy_pending = key
            self.geometry_button.state(['disabled'])
            self.fields_button.state(['disabled'])
            self.show_setup_message(f'Loading {form.workflow.label} and aligned structures…')

            def ready(data):
                self.anatomy_pending = None
                self.anatomy_data = data
                self.geometry_button.state(['!disabled'])
                self.fields_button.state(['!disabled'])
                self.refresh_setup_preview()

            def failed(error):
                self.release_anatomy()
                self.show_setup_message(f'Cannot load CT or structures. {error}')

            self.anatomy_read.submit(lambda: Anatomy(values, repo), ready, failed)
            return
        beam_keys = ('phase-space', 'beam-input', 'source-model', 'applicator-mm', 'source-radius-mm',
                     'field-mode', 'pattern', 'jaw-positions-mm', 'jaw-thickness-mm',
                     'collimator-gap-mm', 'collimator-angle-deg', 'ct-positioning')
        preview_key = (form.analytical, form.key, key, *(values.get(k, '') for k in beam_keys))
        changed = getattr(self, 'anatomy_preview_key', None) != preview_key
        if changed:
            self.anatomy_preview = CTViewer(self.root, form, repo, preview_only=True, anatomy=anatomy)
            self.anatomy_preview_key = preview_key
        viewer = self.anatomy_preview
        viewer.sync_region(values)
        try:
            plan = viewer.preview_plan(values)
            position = tuple(plan['target_index_xyz'])
        except ValueError as error:
            if not form.analytical:
                raise
            # Incomplete beam edits must never show a stale field or erase valid anatomy.
            plan = None
            position = tuple((n-1)/2 for n in viewer.image.GetSize())
            beam_error = str(error)
        if self.anatomy_slice_indices is None or position != self.anatomy_preview_position:
            import numpy as np
            self.anatomy_slice_indices = np.clip(np.rint(position), 0, np.asarray(viewer.image.GetSize())-1).astype(int)
        self.anatomy_preview_position = position
        self.setup_figure,_=plot_geometry(viewer.image,plan,viewer.diameter_mm,indices=self.anatomy_slice_indices,figure=self.setup_figure,
            structures=viewer.visible_structures(),window_hu=(-160,240),show_beam=not viewer.anatomy_only,
            stacked=self.setup_canvas_holder.winfo_width()<610, viewport=CT_VIEWPORT, preserve_view=not changed,
            view_radius_mm=72. if form.key == 'egg' else None)
        self.draw_setup_canvas()
        bind_slice_scroll(self.setup_canvas, self.scroll_planning_slice, zoom=True)
        if plan is None:
            self.setup_note.set(f'Beam hidden. {beam_error}')
            return
        if form.analytical:
            self.show_analytical_grid(viewer.image, values)
            return
        from minibeam.simulation.ct_resources import grid_geometry
        requested = values.get('ct-voxel-mm','')
        spacing = [float(v) for v in requested.replace(',',' ').split()] if requested else None
        zone=viewer.calculation_preview()
        grid = grid_geometry(viewer.image,spacing,zone['index_xyz']+zone['size_xyz'])
        native_voxels = math.prod(viewer.image.GetSize())
        note = f"CT voxels  {native_voxels:,} native / {zone['voxels']:,} in zone / {grid['voxels']:,} transport at "
        note += ' × '.join(f'{v:.3g}' for v in grid['spacing_mm']) + ' mm'
        if viewer.enclosure:
            from minibeam.simulation.egg_enclosure import transport_padding
            _, lo, hi = transport_padding(viewer.image, grid, *viewer.enclosure)
            note += f"  ·  {math.prod(hi-lo):,} with enclosure"
        self.setup_note.set(note + ' · Ctrl+scroll to zoom · Dashed cyan shows the projected applicator. ' + viewer.beam_note)

    def scroll_planning_slice(self, axis, step):
        from .slice_scroll import next_slice
        form = self.current_form()
        if form.key not in ('ct', 'mouse', 'egg') or not form.values().get('ct') or getattr(self,'anatomy_slice_indices',None) is None:
            return
        index = next_slice(self.anatomy_slice_indices[axis], step, self.anatomy_preview.image.GetSize()[axis])
        if index != self.anatomy_slice_indices[axis]:
            self.anatomy_slice_indices[axis] = index
            self.refresh_setup_preview()

    def open_water_viewer(self):
        from .water_viewer import WaterGeometryViewer
        try:
            WaterGeometryViewer(self.root, self.current_form(), Path(self.repo.get()))
        except (ValueError, OSError, RuntimeError) as error:
            messagebox.showerror("Cannot preview geometry", str(error), parent=self.root)

    def open_ct_viewer(self):
        if self.current_form().key not in ('ct','mouse','egg'):return
        if not self.current_form().values().get('ct'):
            bundled = ', or click Load bundled patient P01' if self.current_form().patient_manifest().is_file() else ''
            messagebox.showinfo('CT & structures',f'Choose a CT volume or DICOM series{bundled}.',parent=self.root)
            return
        from .ct_viewer import CTViewer
        try:
            CTViewer(self.root, self.current_form(), Path(self.repo.get()),
                     anatomy=getattr(self, 'anatomy_data', None))
        except (ValueError, OSError, RuntimeError) as error:
            messagebox.showerror("Cannot preview CT", str(error), parent=self.root)

    def open_input_library(self,kind='All inputs'):
        from .input_library import InputLibrary
        if self.current_form().analytical:
            kind = 'CT'
        existing=getattr(self,'input_library',None)
        if existing is not None and existing.winfo_exists():
            existing.kind.set(kind);existing.lift();existing.focus_force();return
        repo=Path(self.repo.get()).expanduser().resolve()
        if getattr(self,'input_library_repo',None)!=repo:
            self.input_library_repo=repo;self.input_library_roots=[repo]
        self.input_library=InputLibrary(self.root,repo,self.input_library_roots,self.select_library_input,kind)

    def select_library_input(self,item):
        form=self.current_form()
        try:
            path=Path(item['path'])
            if not path.exists():raise ValueError('This input has moved or been removed. Refresh the library.')
            if item['kind']=='Phase space':
                if form.analytical:raise ValueError('Select a CT input for analytical dose. Phase space is available in Monte Carlo.')
                if form.key=='beam':form.select_task('water-box')
                if form.values().get('beam-input')!='phase-space':form.select_choice('beam-input','phase-space')
                key='phase-space'
            else:
                if form.key not in ('ct','mouse','egg'):form.select_task('ct', use_bundled=False)
                key='ct'
            field=next(field for field in form.workflow.fields if field.key==key)
            form.accept_path(field,form.variables[key],path,item.get('series_id'),item.get('values'))
            self.status.set('Selected '+item['name'])
            return True
        except (ValueError,OSError,RuntimeError) as error:
            messagebox.showerror('Cannot select input',str(error),parent=self.input_library)
            return False

    def open_settings(self):
        dialog = tk.Toplevel(self.root)
        dialog.title("Settings")
        dialog.transient(self.root)
        body = ttk.Frame(dialog, padding=20)
        body.pack(fill="both", expand=True)
        ttk.Label(body, text="Run environment", style="Heading.TLabel").pack(anchor="w", pady=(0, 6))
        ttk.Label(body, text="Choose another repository folder or Python environment here if needed.",
                  wraplength=540).pack(anchor="w", pady=(0, 16))
        for label, variable, directory in (("Lab repository folder", self.repo, True), ("Python interpreter", self.python, False)):
            ttk.Label(body, text=label).pack(anchor="w")
            row = ttk.Frame(body)
            row.pack(fill="x", pady=(4, 14))
            ttk.Entry(row, textvariable=variable, width=55).pack(side="left", fill="x", expand=True)
            ttk.Button(row, text="Choose…", command=lambda v=variable, d=directory: self.choose_setting(v, d)).pack(side="left", padx=(8, 0))
        ttk.Button(body, text="Show command in run log", command=self.preview_command).pack(anchor="w", pady=(4, 14))
        ttk.Button(body, text="Done", command=dialog.destroy).pack(anchor="e")

    def resume_native_jobs(self):
        if self.runner.busy:
            return
        value=filedialog.askdirectory(parent=self.root,initialdir=str(runs_folder(self.repo.get())),
                                      title='Select the native run folder (or individual field folder)')
        if not value:
            return
        if not (Path(value)/'campaign/jobs_manifest.json').is_file():
            messagebox.showerror('Native jobs','This folder has no native campaign.',parent=self.root)
            return
        try:
            report=json.loads((Path(value)/'run.json').read_text())
            workers=int(report['execution']['native_jobs']['workers'])
        except (OSError,ValueError,KeyError,TypeError) as error:
            messagebox.showerror('Native jobs',f'Cannot read native run settings: {error}',parent=self.root)
            return
        command=[self.python.get(),'-m','minibeam.simulation.native_jobs','resume','--output',value,
                 '--job-workers',str(workers)]
        self.run(command=command,folder=value,task='native-jobs')

    def open_fields(self):
        from .fields import FieldEditor
        form=self.current_form()
        current=getattr(self,'field_editor',None)
        if current is not None and current.winfo_exists():
            if current.task==form.key:current.lift();return
            current.close()
            if current.winfo_exists():return
        self.field_plans=getattr(self,'field_plans',{})
        self.field_editor=FieldEditor(self,form,self.field_plans.setdefault(form.key,[]))

    def _style(self):
        apply_theme(self.root)

    def scroll_form(self, event):
        widget = event.widget
        while widget is not None:
            if isinstance(widget, WorkflowForm):
                direction = -1 if getattr(event, "num", None) == 4 or event.delta > 0 else 1
                widget.canvas.yview_scroll(direction * 3, "units")
                return "break"
            widget = getattr(widget, "master", None)

    def choose_setting(self, variable, directory):
        chooser = filedialog.askdirectory if directory else filedialog.askopenfilename
        value = chooser(parent=self.root, initialdir=self.repo.get())
        if value:
            variable.set(value)

    def current_form(self):
        return self.analytical if self.workflows.select() == str(self.analytical) else self.simulation

    def save_geometry_plan(self):
        from .geometry_plan import save_plan, TASKS
        form = self.current_form()
        if form.key not in TASKS:
            messagebox.showinfo('Save geometry plan', 'Select a box or CT dose task first.', parent=self.root)
            return
        path = filedialog.asksaveasfilename(parent=self.root, defaultextension='.json',
            initialfile=f'{form.key}-geometry.json', filetypes=(('Geometry JSON', '*.json'),))
        if path:
            try:
                save_plan(path, form.key, form.analytical, form.values(), self.repo.get())
                self.status.set('Geometry plan saved')
            except (ValueError, OSError, RuntimeError) as error:
                messagebox.showerror('Cannot save geometry plan', str(error), parent=self.root)

    def load_geometry_plan(self, path=None, *, other_workflow=False):
        from .geometry_plan import APERTURE_FIELDS, read_plan, transfer_geometry
        path = path or filedialog.askopenfilename(parent=self.root, initialdir=self.folder.get(),
            filetypes=(('Geometry and run reports', '*.json'),))
        if not path:
            return
        try:
            task, engine, values = read_plan(path, self.repo.get())
            form = self.current_form()
            if other_workflow:
                form = self.simulation if engine == 'analytical' else self.analytical
            values, messages = transfer_geometry(task, engine, values, form.analytical)
            repo = Path(self.repo.get())
            stem = f'{task}-from-plan-' + ('analytical' if form.analytical else 'mc')
            output = Path(runs_output(repo, stem))
            number = 2
            while (repo / output).exists():
                output = Path(runs_output(repo, f'{stem}-{number}'))
                number += 1
            values['output'] = str(output)
            form.remember()
            form.key = task
            form.saved[(task, 'all')] = {}
            form.render(values)
            if not form.analytical:
                self.imported_apertures[task] = {key: values[key] for key in APERTURE_FIELDS if key in values}
            self.workflows.select(form)
            self.views.select(self.setup_view)
            self.status.set('Loaded geometry plan')
            if messages:
                messagebox.showinfo('Imported geometry', '\n\n'.join(messages), parent=self.root)
        except (ValueError, OSError, RuntimeError, KeyError, TypeError) as error:
            messagebox.showerror('Cannot load geometry plan', str(error), parent=self.root)

    def reuse_result_geometry(self):
        selected = self.selected_result()
        folder = selected.parent if selected is not None else Path(self.repo.get()) / Path(self.folder.get()).expanduser()
        self.load_geometry_plan(folder, other_workflow=True)

    def command(self, check_paths=True):
        form = self.current_form()
        values = form.values()
        command = build_command(form.workflow, values, self.repo.get(), self.python.get(), check_paths)
        expected = self.imported_apertures.get(form.key)
        if check_paths and not form.analytical and expected and values.get('source-model') == 'phase-space':
            from .geometry_plan import check_replay_aperture
            check_replay_aperture(Path(self.repo.get()) / Path(values['phase-space']).expanduser(), expected)
        return command

    def append_log(self, text):
        from .monitor import clean_output
        text = clean_output(text)
        if getattr(self, 'monitor', None) is not None:
            self.monitor.append(text)
        self.log.configure(state="normal")
        self.log.insert("end", text)
        # Bound retained text for long production runs.
        if int(self.log.index("end-1c").split(".")[0]) > 12000:
            self.log.delete("1.0", "1001.0")
        self.log.see("end")
        self.log.configure(state="disabled")

    def preview_command(self):
        try:
            command = self.command(check_paths=False)
            self.append_log("\nCommand preview (no execution):\n" + shlex.join(command) + "\n")
            self.views.select(self.run_log)
        except ValueError as error:
            messagebox.showerror("Check settings", str(error), parent=self.root)

    def run(self,command=None,folder=None,task=None):
        if self.runner.busy:
            return
        try:
            command = command or self.command()
            form = self.current_form()
            self.active_task = task or ('analytical' if form.analytical else form.key)
            label = f'Analytical dose · {form.workflow.label}' if self.active_task == 'analytical' else form.workflow.label
            if self.active_task == 'native-jobs':
                label = 'Resume native jobs'
            elif self.active_task == 'multi-field':
                label = f'Fields · {form.workflow.label}'
            elif self.active_task == 'cluster':
                label = f'Prepare for cluster · {form.workflow.label}'
            self.active_phase_only = self.active_task == 'beam'
            self.active_folder = Path(folder) if folder is not None else result_folder(form.workflow, form.values(), Path(self.repo.get()))
            self.append_log("\n" + label + "\n" + shlex.join(command) + "\n")
            self.runner.start(command, self.repo.get())
        except (ValueError, OSError, RuntimeError) as error:
            messagebox.showerror("Cannot start run", str(error), parent=self.root)
            return
        self.status.set(f"Running · {label}")
        self.run_button.configure(state="disabled")
        self.cancel_button.configure(state="normal")
        self.progress.pack(side="left", padx=12)
        self.progress.start(12)
        self.views.select(self.run_log)
        if self.compact_run.get() and self.active_task != 'cluster':
            self.after_idle(self.start_compact_monitor)

    def prepare_for_cluster(self):
        """Split the current simulation into native jobs to finish on a cluster or shared machine."""
        if self.runner.busy:
            return
        try:
            command = [*self.command(), '--prepare-only']
        except (ValueError, OSError, RuntimeError) as error:
            messagebox.showerror("Cannot prepare run", str(error), parent=self.root)
            return
        self.run(command, task='cluster')

    def show_cluster_steps(self, folder):
        readme = Path(folder)/'cluster'/'README.txt'
        try:
            text = readme.read_text()
        except OSError:
            return
        window = tk.Toplevel(self.root)
        window.title('Run prepared for a cluster')
        view = ScrolledText(window, width=92, height=30, wrap='word')
        view.insert('1.0', text)
        view.configure(state='disabled')
        view.pack(fill='both', expand=True, padx=10, pady=(10, 4))
        buttons = ttk.Frame(window, padding=(10, 0, 10, 10))
        buttons.pack(fill='x')
        def copy_path():
            self.root.clipboard_clear()
            self.root.clipboard_append(str(folder))
        ttk.Button(buttons, text='Copy folder path', command=copy_path).pack(side='left')
        ttk.Button(buttons, text='Close', command=window.destroy).pack(side='right')

    def start_compact_monitor(self):
        if not self.runner.busy or self.monitor is not None:
            return
        import gc
        from .monitor import RunMonitor
        self.cancel_preview()
        self.clear_volume()
        self.release_anatomy()
        editor = getattr(self, 'field_editor', None)
        if editor is not None and not editor.winfo_exists():
            self.field_editor = None
        if self.setup_figure:
            self.setup_figure.clear()
        if self.figure:
            self.figure.clear()
        # Closing read-only visualizers drops their CT/dose arrays and Tk callbacks.
        for window in list(self.root.winfo_children()):
            if isinstance(window, tk.Toplevel) and ("geometry" in window.title().lower() or "saved dose" in window.title().lower()):
                window.destroy()
        gc.collect()
        self.monitor = RunMonitor(self)

    def cancel(self):
        if not self.runner.busy:
            return
        self.runner.cancel()
        if self.monitor is not None:
            self.monitor.stop.configure(state='disabled')
        self.cancel_button.configure(state="disabled")
        self.status.set("Stopping run…")

    def poll(self):
        done = False
        chunks = []
        for _ in range(300):
            try:
                kind, value = self.runner.messages.get_nowait()
            except queue.Empty:
                break
            if kind == "log":
                chunks.append(value)
            else:
                if chunks:
                    self.append_log(''.join(chunks))
                    chunks.clear()
                code, cancelled = value
                self.progress.stop()
                self.progress.pack_forget()
                self.run_button.configure(state="normal")
                self.cancel_button.configure(state="disabled")
                result = "Stopped" if cancelled else "Completed" if code == 0 else "Failed · See Run log"
                self.status.set(result)
                if self.monitor is not None:
                    self.monitor.completed()
                self.append_log(f"\n{result} (exit code {code})\n")
                if self.active_folder:
                    self.folder.set(str(self.active_folder))
                    self.refresh(select_main=not cancelled and code == 0)
                if not cancelled and code == 0 and self.active_task == 'cluster' and not self.closing:
                    self.show_cluster_steps(self.active_folder)
                elif not cancelled and code == 0 and self.active_task == 'analytical' and not self.closing:
                    if self.monitor is not None:
                        self.monitor.restore(refresh_preview=False)
                    self.views.select(self.results)
                    self.open_dose_viewer(self.active_folder / 'analytical_dose.mha')
                elif not cancelled and code == 0 and self.monitor is None:
                    self.views.select(self.results)
                done = True
        if chunks:
            self.append_log(''.join(chunks))
        if self.closing and (done or not self.runner.busy):
            self.root.destroy()
            return
        self.poll_id = self.after(100, self.poll)

    def close(self):
        if self.runner.busy:
            if not messagebox.askyesno("Run in progress", "Stop the current run and close?", parent=self.root):
                return
            self.closing = True
            self.cancel()
        else:
            self.after_cancel(self.poll_id)
            self.cancel_preview()
            self.root.destroy()

    def save_log(self):
        path = filedialog.asksaveasfilename(parent=self.root, defaultextension=".txt", initialfile="workflow-log.txt")
        if path:
            try:
                Path(path).write_text(self.log.get("1.0", "end-1c"))
            except OSError as error:
                messagebox.showerror("Cannot save log", str(error), parent=self.root)

    def browse_results(self):
        value = filedialog.askdirectory(parent=self.root, initialdir=self.repo.get())
        if value:
            self.folder.set(value)
            self.refresh()

    def clear_volume(self):
        self.volume_read.cancel()
        self.volume = self.volume_owner = self.slice_artist = None
        if self.figure is not None:
            self.figure.clear()

    def refresh(self, *, select_main=False):
        self.results_read.cancel()
        self.file_list.delete(*self.file_list.get_children())
        self.paths = {}
        self.clear_volume()
        self.slice_controls.pack_forget()
        if self.figure is not None:
            self.plot_canvas.get_tk_widget().pack_forget()
            self.toolbar.pack_forget()
        self.report.pack(fill="both", expand=True)
        self.set_report("Select a result to view a profile, image, dose slice or JSON report.")
        folder = Path(self.folder.get()).expanduser()
        if not folder.is_absolute():
            folder = Path(self.repo.get()) / folder
        self.results_folder = folder
        if not folder.is_dir():
            self.set_report('Choose an existing results folder.')
            return

        def display(result):
            files, truncated = result
            for index, path in enumerate(files):
                item = str(index)
                self.paths[item] = path
                self.file_list.insert('', 'end', iid=item, text=str(path.relative_to(folder)),
                                      values=(path.suffix[1:],))
            self.set_report('No results found.' if not files else
                            'Showing the first 1,000 results. Browse a run folder to narrow the list.'
                            if truncated else 'Select a file to preview it.')
            if select_main:
                self.show_main_result()

        self.set_report('Reading results…')
        self.results_read.submit(lambda: result_paths(folder), display, self.set_report)

    def selected_result(self):
        selection = self.file_list.selection()
        return self.paths.get(selection[0]) if selection else None

    def open_calibration(self):
        from .calibration import CalibrationWindow
        selected = self.selected_result()
        folder = Path(selected).parent if selected is not None else None
        try:
            CalibrationWindow(self.root, str(folder) if folder else None)
        except (ValueError, OSError) as error:
            messagebox.showerror('Output calibration', str(error), parent=self.root)

    def open_dose_viewer(self, path=None):
        from .dose_viewer import DoseViewer, FILE_TYPES
        from minibeam.analysis.dose_view import DOSE_NAMES, IMAGE_TYPES
        path = path or self.selected_result()
        if path is not None and Path(path).name == 'run.json':
            folder = Path(path).parent
            path = next((folder/name for name in DOSE_NAMES if (folder/name).is_file()), None)
        if path is None or not str(path).lower().endswith(IMAGE_TYPES):
            initial = Path(self.folder.get()).expanduser()
            if not initial.is_absolute():
                initial = Path(self.repo.get())/initial
            path = filedialog.askopenfilename(parent=self.root, title='Open existing dose',
                                             initialdir=initial, filetypes=FILE_TYPES)
        if not path:
            return
        try:
            DoseViewer(self.root, path, self.repo.get())
        except (ValueError, OSError, RuntimeError) as error:
            messagebox.showerror('Cannot open dose', str(error), parent=self.root)

    def show_main_result(self):
        item = main_result(self.paths, self.results_folder, self.active_phase_only)
        if item is not None:
            self.file_list.selection_set(item)  # TreeviewSelect handles preview once.
            self.file_list.see(item)

    def set_report(self, text):
        self.report.configure(state="normal")
        self.report.delete("1.0", "end")
        self.report.insert("1.0", text)
        self.report.configure(state="disabled")

    def plot(self):
        if self.figure is None:
            from matplotlib.figure import Figure
            from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
            self.figure = Figure(figsize=(6, 4), dpi=100, layout="constrained")
            self.plot_canvas = FigureCanvasTkAgg(self.figure, master=self.preview_area)
            self.toolbar = NavigationToolbar2Tk(self.plot_canvas, self.preview_area, pack_toolbar=False)
            from .slice_scroll import bind_slice_scroll
            bind_slice_scroll(self.plot_canvas, self.scroll_result_slice,
                              single_axis=lambda: {'x': 0, 'y': 1, 'z': 2}[self.axis.get()], zoom=True)
        self.report.pack_forget()
        self.toolbar.pack(side="bottom", fill="x")
        self.plot_canvas.get_tk_widget().pack(fill="both", expand=True)
        self.figure.clear()
        self.toolbar.update()
        return self.figure.add_subplot(111)

    def preview(self, event=None):
        path = self.selected_result()
        if path is None:
            return
        self.clear_volume()
        self.slice_controls.pack_forget()
        if self.figure is not None:
            self.plot_canvas.get_tk_widget().pack_forget()
            self.toolbar.pack_forget()
        self.report.pack(fill="both", expand=True)
        self.set_report(f'Loading {path.name}…')

        def failed(error):
            if self.figure is not None:
                self.plot_canvas.get_tk_widget().pack_forget()
                self.toolbar.pack_forget()
            self.slice_controls.pack_forget()
            self.report.pack(fill="both", expand=True)
            self.set_report(f"Cannot preview {path.name}\n\n{error}")

        def display(data):
            try:
                if isinstance(data, str):
                    self.set_report(data)
                elif path.suffix.lower() == '.csv':
                    names = data.dtype.names
                    ax = self.plot()
                    for name in names[1:]:
                        ax.plot(data[names[0]], data[name], label=name)
                    ax.set(xlabel=names[0].replace("_", " "), ylabel="Dose / profile value", title=path.name)
                    ax.legend()
                    ax.grid(alpha=.2)
                    self.plot_canvas.draw_idle()
                elif path.suffix.lower() == '.png':
                    ax = self.plot()
                    ax.imshow(data)
                    ax.set_axis_off()
                    self.plot_canvas.draw_idle()
                else:
                    self.display_volume(path, data)
            except (TypeError, ValueError, RuntimeError) as error:
                failed(error)

        self.volume_read.submit(lambda: read_preview(path, report_text), display, failed)

    def display_volume(self, path, result):
        self.volume_owner, array, self.spacing, self.image_coordinates = result
        self.image_name = path.name
        if array.ndim == 3:
            self.volume = array
            self.slice_controls.pack(fill='x', before=self.preview_area, pady=5)
            self.axis_changed()
        else:
            ax = self.plot()
            im = ax.imshow(array, origin='lower', cmap='inferno', aspect=self.spacing[1]/self.spacing[0])
            ax.set(title=path.name, xlabel='Pixel x', ylabel='Pixel y')
            self.figure.colorbar(im, ax=ax, label='Array value')
            self.plot_canvas.draw_idle()

    def scroll_result_slice(self, axis, step):
        from .slice_scroll import next_slice
        if self.volume is None:
            return
        index = next_slice(float(self.slice.get()), step, self.volume.shape[2-axis])
        if index != round(float(self.slice.get())):
            self.slice.set(index)
            self.draw_slice()

    def axis_changed(self, event=None):
        if self.volume is None:
            return
        axis = {"x": 2, "y": 1, "z": 0}[self.axis.get()]
        count = self.volume.shape[axis]
        self.slice_artist = None
        self.slice.configure(from_=0, to=max(0, count - 1))
        self.slice.set((count - 1) // 2)
        self.draw_slice()

    def draw_slice(self, value=None):
        if self.volume is None:
            return
        import numpy as np
        axis = {"x": 2, "y": 1, "z": 0}[self.axis.get()]
        index = min(self.volume.shape[axis] - 1, round(float(self.slice.get())))
        if self.slice_artist is not None and index == self.slice_index:
            return
        self.slice_index = index
        self.slice_label.configure(text=f"{index + 1} / {self.volume.shape[axis]}")
        plane = np.moveaxis(self.volume, axis, 0)[index]
        title = f"{self.image_name} · {self.axis.get().upper()} slice {index + 1}"
        if self.slice_artist is not None:
            self.slice_artist.set_data(plane)
            self.slice_artist.autoscale()
            self.slice_artist.axes.set_title(title)
            self.plot_canvas.draw_idle()
            return
        remaining = [a for a in (0, 1, 2) if a != axis]
        horizontal, vertical = remaining[1], remaining[0]
        sx, sy = self.spacing[2 - horizontal], self.spacing[2 - vertical]
        extent = [-plane.shape[1] * sx / 2, plane.shape[1] * sx / 2,
                  -plane.shape[0] * sy / 2, plane.shape[0] * sy / 2]
        ax = self.plot()
        im = ax.imshow(plane, origin="lower", extent=extent, cmap="inferno", interpolation="nearest")
        ax.set_gid(f'ct-{2-axis}')
        if self.image_coordinates == 'mm':
            if horizontal == 1:
                ax.invert_xaxis()
            if vertical == 1:
                ax.invert_yaxis()
        self.slice_artist = im
        ax.set(title=title,
               xlabel=f"Image {'zyx'[horizontal]} axis ({self.image_coordinates} from center)",
               ylabel=f"Image {'zyx'[vertical]} axis ({self.image_coordinates} from center)")
        self.figure.colorbar(im, ax=ax, label="Image value (file units)")
        self.plot_canvas.draw_idle()


def find_repo():
    cwd = Path.cwd()
    if (cwd / "simulations/slab.py").is_file():
        return cwd
    for parent in Path(__file__).resolve().parents:
        if (parent / "simulations/slab.py").is_file():
            return parent
    return cwd


def main():
    parser = argparse.ArgumentParser(description="electronFLASH Simulator — simulation GUI")
    parser.add_argument("--repo", type=Path, default=find_repo(), help="Lab repository root")
    parser.add_argument("--python",type=Path,help="Python interpreter for transport; GUI Settings can also change it")
    args = parser.parse_args()
    try:
        root = tk.Tk()
    except tk.TclError as error:
        parser.exit(1, f"Cannot open desktop GUI: {error}\nRun in a graphical desktop session.\n")
    root.title("electronFLASH Simulator")
    fit_window(root, 1380, 870)
    App(root, args.repo.resolve(), args.python.expanduser().absolute() if args.python else None)
    root.mainloop()
