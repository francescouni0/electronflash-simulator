"""Search local input metadata without reading particle records or image pixels."""
import json
import os
from pathlib import Path
import queue
import threading
import tkinter as tk
from tkinter import filedialog, ttk

from .theme import fit_window


IMAGE_SUFFIXES = ('.mhd', '.mha', '.nii', '.nii.gz', '.nrrd', '.nhdr')
SKIP_DIRS = {'.git', '.venv', 'venv', '__pycache__', 'node_modules', '.ipynb_checkpoints',
             'EGS', 'structures', 'masks', 'site-packages', 'campaign', 'recovery-history', 'resume-history'}


def patient_inputs(folder):
    """Only associate structures through the case's explicit mapping."""
    path = Path(folder) / 'patient.json'
    if not path.is_file():
        return {}
    case = json.loads(path.read_text())
    values = {}
    for source, key in [('structures', 'structures'), ('body_mask', 'body-mask'), ('target_mask', 'target-mask')]:
        if case.get(source):
            candidate = (path.parent / case[source]).resolve()
            if candidate.exists():
                values[key] = str(candidate)
    return dict(case=case, values=values, folder=path.parent)


def discover_inputs(roots):
    from minibeam.simulation.phase_space_source import input_metadata
    from minibeam.simulation.workflow import saved_metadata
    import pydicom

    entries, cases, dicom, errors, seen = [], [], {}, [], set()
    for root in roots:
        for folder, directories, filenames in os.walk(root, followlinks=False, onerror=lambda error: errors.append(str(error))):
            directories[:] = sorted(d for d in directories if d not in SKIP_DIRS and not d.startswith('.'))
            directory = Path(folder)
            if 'patient.json' in filenames:
                try:
                    cases.append(patient_inputs(directory))
                except (ValueError, OSError) as error:
                    errors.append(f'{directory}: {error}')
            for name in sorted(filenames):
                lower = name.lower()
                if not (lower.endswith(('.root', '.dcm', *IMAGE_SUFFIXES))
                        or lower.startswith(('im', 'ct')) or not Path(name).suffix):
                    continue
                path = directory / name
                identity = path.resolve()
                if identity in seen:
                    continue
                seen.add(identity)
                if lower.endswith('.root'):
                    metadata, stage = None, None
                    try:
                        metadata, stage = input_metadata(path)
                        saved_metadata(path)
                        status, usable = 'Replay metadata ready', True
                    except (ValueError, OSError, TypeError, AttributeError) as error:
                        status, usable = str(error), False
                    metadata = metadata if isinstance(metadata, dict) else {}
                    source = metadata.get('source', {})
                    components = metadata.get('components', {})
                    source = source if isinstance(source, dict) else {}
                    components = components if isinstance(components, dict) else {}
                    model = source.get('model', source.get('source_model', 'Unknown model'))
                    applicator = components.get('applicator', source.get('applicator_mm', ''))
                    info = f'{model} · {applicator} · {stage or "unknown stage"}'
                    if usable:
                        try:
                            from .phase_space import particle_counts
                            info += f" · {particle_counts(path)['total']:,} stored records"
                        except (OSError, ValueError, KeyError):
                            pass
                    summary = {key: source[key] for key in ('model', 'source_model', 'energy_mev', 'spectrum',
                               'applicator_mm', 'original_source_histories') if key in source}
                    entries.append(dict(kind='Phase space', name=directory.name + ' / ' + name,
                        path=str(identity), info=info, status=status, usable=usable,
                        details='Metadata checked only; particle records are validated at replay.\n' + json.dumps(summary, indent=2)))
                elif lower.endswith(IMAGE_SUFFIXES):
                    if any(word in lower for word in ('dose', 'edep', 'uncertainty', 'mask', 'density', 'material')):
                        continue
                    if lower.split('.')[0] in ('body', 'ptv', 'gtv', 'labels', 'segmentation'):
                        continue
                    entries.append(dict(kind='CT image', name=directory.name + ' / ' + name,
                        path=str(identity), info='Volume image', status='Inspect CT before transport', usable=True))
                elif lower.endswith('.dcm') or lower.startswith(('im', 'ct')) or not path.suffix:
                    try:
                        header = pydicom.dcmread(path, stop_before_pixels=True,
                            specific_tags=['Modality', 'SeriesInstanceUID', 'SeriesDescription'])
                        if header.get('Modality') == 'CT':
                            uid = str(header.SeriesInstanceUID)
                            item = dicom.setdefault(uid, dict(description=str(header.get('SeriesDescription', 'CT')),
                                                              folders=set(), count=0))
                            item['folders'].add(str(directory.resolve()))
                            item['count'] += 1
                    except (pydicom.errors.InvalidDicomError, OSError, ValueError, AttributeError):
                        continue
    for uid, item in dicom.items():
        folder = os.path.commonpath(sorted(item['folders']))
        entries.append(dict(kind='CT series', name=Path(folder).name + ' / ' + item['description'],
            path=folder, series_id=uid, info=f'{item["count"]} DICOM slices',
            status='Geometry checked when selected', usable=True))
    for entry in entries:
        if not entry['kind'].startswith('CT'):
            continue
        for bundle in cases:
            case, folder = bundle['case'], bundle['folder']
            target = case.get('ct') if entry['kind'] == 'CT image' else case.get('dicom_directory')
            if target and (folder / target).resolve() == Path(entry['path']):
                if entry['kind'] == 'CT series' and case.get('ct_series_id') != entry['series_id']:
                    continue
                entry['values'] = bundle['values']
                entry['info'] += ' · ' + str(case.get('case', folder.name)) + ' · linked structures'
    return sorted(entries, key=lambda item: (item['kind'], item['name'].lower())), errors


class InputLibrary(tk.Toplevel):
    def __init__(self, parent, repo, roots, select, kind='All inputs'):
        super().__init__(parent)
        self.title('Input library · electronFLASH Simulator')
        fit_window(self, 1120, 700, minimum=(860, 560))
        self.transient(parent)
        self.roots, self.select, self.entries = roots, select, []
        self.repo = repo
        self.messages = queue.Queue()
        self.closed = False
        self.protocol('WM_DELETE_WINDOW', self.close)
        body = ttk.Frame(self, padding=18)
        body.pack(fill='both', expand=True)
        ttk.Label(body, text='Choose an available input', style='Heading.TLabel').pack(anchor='w')
        ttk.Label(body, text='Search names, folders, models or series. Selecting an input never starts a simulation.',
                  style='Muted.TLabel').pack(anchor='w', pady=(5, 14))
        controls = ttk.Frame(body)
        controls.pack(fill='x')
        self.search = tk.StringVar()
        entry = ttk.Entry(controls, textvariable=self.search)
        entry.pack(side='left', fill='x', expand=True)
        self.kind = tk.StringVar(value=kind)
        ttk.Combobox(controls, textvariable=self.kind, values=('All inputs', 'Phase space', 'CT'),
                     state='readonly', width=16).pack(side='left', padx=8)
        self.refresh = ttk.Button(controls, text='Refresh', command=self.scan)
        self.refresh.pack(side='left')
        self.add = ttk.Button(controls, text='Search another folder…', command=self.add_folder)
        self.add.pack(side='left', padx=(8, 0))
        self.locations = ttk.Label(body, style='Muted.TLabel', wraplength=1020)
        self.locations.pack(anchor='w', pady=(10, 12))
        columns = ('kind', 'name', 'info', 'status')
        holder = ttk.Frame(body)
        holder.pack(fill='both', expand=True)
        self.table = ttk.Treeview(holder, columns=columns, show='headings', selectmode='browse')
        for key, label, width in [('kind', 'Input', 100), ('name', 'Name / run', 230),
                                  ('info', 'Setup', 260), ('status', 'Replay / import status', 280)]:
            self.table.heading(key, text=label)
            self.table.column(key, width=width, minwidth=80)
        scroll = ttk.Scrollbar(holder, command=self.table.yview)
        self.table.configure(yscrollcommand=scroll.set)
        scroll.pack(side='right', fill='y')
        self.table.pack(fill='both', expand=True)
        self.details = tk.Text(body, height=6, wrap='word', relief='flat', font=('DejaVu Sans', 10))
        self.details.pack(fill='x', pady=12)
        self.details.configure(state='disabled')
        footer = ttk.Frame(body)
        footer.pack(fill='x')
        self.status = tk.StringVar()
        ttk.Label(footer, textvariable=self.status, style='Muted.TLabel').pack(side='left')
        self.use = ttk.Button(footer, text='Use selected input', style='Run.TButton', command=self.apply,
                              state='disabled')
        self.use.pack(side='right')
        ttk.Button(footer, text='Cancel', command=self.close).pack(side='right', padx=8)
        self.search.trace_add('write', lambda *_: self.filter())
        self.kind.trace_add('write', lambda *_: self.filter())
        self.table.bind('<<TreeviewSelect>>', self.show_details)
        self.table.bind('<Double-1>', lambda _: self.apply())
        self.table.bind('<Return>', lambda _: self.apply())
        entry.focus_set()
        self.scan()

    def close(self):
        self.closed = True
        if getattr(self, 'poll', None):
            self.after_cancel(self.poll)
        self.destroy()

    def scan(self):
        self.refresh.configure(state='disabled')
        self.add.configure(state='disabled')
        self.status.set('Searching input metadata…')
        self.locations.configure(text='Searching: ' + ' · '.join(map(str, self.roots)))
        def worker():
            try:
                self.messages.put(discover_inputs(list(self.roots)))
            except Exception as error:
                self.messages.put(([], [str(error)]))
        threading.Thread(target=worker, daemon=True).start()
        self.poll = self.after(100, self.receive)

    def receive(self):
        if self.closed:
            return
        try:
            self.entries, errors = self.messages.get_nowait()
        except queue.Empty:
            self.poll = self.after(100, self.receive)
            return
        self.refresh.configure(state='normal')
        self.add.configure(state='normal')
        self.filter()
        if errors:
            self.status.set(f'{len(self.entries)} inputs · {len(errors)} scan issues')
            self.set_details('\n'.join(errors))

    def add_folder(self):
        path = filedialog.askdirectory(parent=self, initialdir=self.repo, title='Search for phase spaces and CT inputs')
        if path:
            path = Path(path).resolve()
            if path not in self.roots:
                self.roots.append(path)
            self.scan()

    def filter(self):
        self.table.delete(*self.table.get_children())
        tokens = self.search.get().lower().split()
        for index, item in enumerate(self.entries):
            if self.kind.get() != 'All inputs' and not item['kind'].startswith(self.kind.get()):
                continue
            text = ' '.join(str(item.get(key, '')) for key in ('kind', 'name', 'path', 'info', 'status', 'series_id', 'details')).lower()
            if all(token in text for token in tokens):
                self.table.insert('', 'end', iid=str(index), values=[item[key] for key in ('kind', 'name', 'info', 'status')])
        count = len(self.table.get_children())
        self.status.set(f'{count} matching inputs' if self.entries else 'No inputs found. Try another folder.')
        self.use.configure(state='disabled')
        self.set_details('Select a row to see its full path and metadata.')

    def selected(self):
        selection = self.table.selection()
        return self.entries[int(selection[0])] if selection else None

    def set_details(self, text):
        self.details.configure(state='normal')
        self.details.delete('1.0', 'end')
        self.details.insert('1.0', text)
        self.details.configure(state='disabled')

    def show_details(self, event=None):
        item = self.selected()
        if item:
            text = item['path'] + '\n' + item['status']
            if item.get('series_id'):
                text += '\nSeries UID: ' + item['series_id']
            if item.get('values'):
                text += '\nLinked structures and Body/target masks will be loaded.'
            self.set_details(text + '\n' + item.get('details', ''))
            self.use.configure(state='normal' if item['usable'] else 'disabled')

    def apply(self):
        item = self.selected()
        if item and item['usable']:
            if self.select(item):
                self.close()
