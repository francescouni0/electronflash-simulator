"""Exchange single-field dose geometry between the workstation workflows."""
import json
import math
from pathlib import Path

from minibeam.analysis.dose_view import resolve_path
from minibeam.simulation.ct_geometry import DIRECTIONS
from minibeam.simulation.egs_machine import APPLICATORS_MM
from minibeam.simulation.setups import PATTERNS


PATH_FIELDS = ('ct', 'body-mask', 'target-mask', 'structures', 'phase-space', 'spectrum', 'ct-air-keep-mask',
               'fermi-eyges-calibration')
POSE_FIELDS = ('beam-direction', 'beam-direction-mode', 'beam-vector', 'beam-target-mm', 'gantry-angle-deg', 'couch-angle-deg')
APERTURE_FIELDS = ('field-mode', 'applicator-mm', 'pattern', 'jaw-positions-mm', 'collimator-angle-deg',
                   'applicator-bore-mm', 'source-radius-mm')
GEOMETRY_FIELDS = {*PATH_FIELDS, *POSE_FIELDS, *APERTURE_FIELDS, 'preset', 'water-size-mm', 'dose-spacing-mm',
    'spacing-mm', 'ct-series-id', 'ct-positioning', 'beam-input', 'source-model', 'energy-mev', 'particle',
    'geometry-profile', 'applicator-length-mm', 'applicator-bore-mm', 'applicator-material', 'source-radius-mm',
    'collimator-gap-mm', 'jaw-thickness-mm', 'beam-start-mm', 'clearance-mm', 'target-material',
    'ct-region', 'ct-region-mm', 'ct-region-margin-mm', 'ct-voxel-mm', 'ct-calibration', 'ct-exterior-air',
    'ct-air-support-hu', 'ct-air-support-min-mm3', 'ct-egg-enclosure'}
TASKS = ('water-box', 'ct', 'mouse', 'egg')


def geometry_settings(values):
    return {key: value for key, value in values.items() if key in GEOMETRY_FIELDS}


def plan_record(task, analytical, values, repo):
    if task not in TASKS:
        raise ValueError('Select a box or CT dose task to save its geometry')
    settings = geometry_settings(values)
    for key in PATH_FIELDS:
        if settings.get(key):
            settings[key] = str((Path(repo) / Path(settings[key]).expanduser()).resolve())
    phase = settings.get('phase-space')
    if settings.get('source-model') == 'phase-space' and phase and Path(phase).is_file():
        settings.update(replay_aperture(settings['phase-space']))
    return dict(kind='geometry_plan', schema_version=1, task=task,
                engine='analytical' if analytical else 'monte-carlo', settings=settings)


def save_plan(path, task, analytical, values, repo):
    Path(path).write_text(json.dumps(plan_record(task, analytical, values, repo), indent=2) + '\n')


def tokens(value):
    if isinstance(value, (list, tuple)):
        return ' '.join(str(item) for item in value)
    return '' if value is None else str(value)


def aperture_values(components, placement=None):
    """Read the nominal aperture from either engine's recorded geometry."""
    placement = placement or {}
    coll = components.get('collimator_settings') or components
    mode = coll.get('mode') or components.get('field_mode')
    pattern = coll.get('pattern') or components.get('pattern')
    jaws = (coll.get('jaws') or components.get('jaw_settings') or {}).get('positions_mm')
    if not jaws:
        jaws = placement.get('jaw_positions_mm')
    slit = placement.get('slit_pattern')
    if not pattern and slit:
        keys = ('count', 'width_mm', 'length_mm', 'pitch_mm')
        pattern = next((name for name, candidate in PATTERNS.items() if candidate
                        and all(slit.get(key) == getattr(candidate, key) for key in keys)), None)
        if pattern is None:
            raise ValueError('The saved slit dimensions do not match a supported template')
    mode = mode or ('jaws' if jaws else 'template' if pattern and pattern != 'open' else 'open')
    diameter = coll.get('applicator_mm') or components.get('applicator_mm') or placement.get('nominal_diameter_mm')
    if diameter is None:
        diameter = 10 if pattern == 'slits5' else 70 if mode == 'template' else 100
    rotation = coll.get('rotation_deg', placement.get('collimator_angle_deg', 0))
    if mode not in ('open', 'jaws', 'template') or mode == 'template' and not PATTERNS.get(pattern):
        raise ValueError('The saved aperture does not identify a supported field shape')
    if mode == 'jaws' and not jaws:
        raise ValueError('The saved rectangular field is missing its jaw limits')
    if float(diameter) not in APPLICATORS_MM:
        raise ValueError('The saved plan uses an unsupported applicator diameter')
    values = {'field-mode': mode, 'applicator-mm': tokens(int(diameter)), 'pattern': pattern or 'open',
              'jaw-positions-mm': tokens(jaws), 'collimator-angle-deg': tokens(rotation)}
    app = components.get('applicator_settings') or {}
    radius = app.get('radius_mm')
    if radius is not None and not math.isclose(radius * 2, float(diameter)):
        model = (components.get('inherited_beam_components') or components).get('source_model')
        if model == 'exit-disc':
            values['source-radius-mm'] = tokens(radius)
        else:
            values['applicator-bore-mm'] = tokens(radius * 2)
    return values


def read_plan(path, repo):
    path = Path(path).expanduser().resolve()
    if path.is_dir():
        path = path / 'run.json'
    report = json.loads(path.read_text())
    if not isinstance(report, dict):
        raise ValueError('Choose a geometry plan or a single-field run.json')
    if isinstance(report.get('geometry_plan'), dict):
        report = report['geometry_plan']
    if report.get('status') == 'running':
        raise ValueError('Wait for the run to finish before importing its geometry')
    kind = report.get('kind')
    if kind == 'geometry_plan':
        task, engine, settings = report.get('task'), report.get('engine'), report.get('settings')
        if (report.get('schema_version') != 1 or task not in TASKS
                or engine not in ('analytical', 'monte-carlo') or not isinstance(settings, dict)):
            raise ValueError('Unsupported geometry plan')
        values = {key: tokens(value) for key, value in geometry_settings(settings).items()}
    else:
        engine = 'analytical' if kind == 'analytical_dose' or report.get('preset') else 'monte-carlo'
        if kind == 'multi_field' or kind is None and 'fields' in report:
            raise ValueError('Select run.json in an individual field folder')
        if kind not in ('analytical_dose', 'water_box', 'slab', 'ct_direct', 'ct_replay') and not (
                kind is None and report.get('ct') and report.get('beam_target_mm')):
            raise ValueError('Choose a geometry plan, CT placement JSON or a single-field dose run.json')
        task, values = run_geometry(report, path)
    for key in PATH_FIELDS:
        value = values.get(key)
        if value:
            found = resolve_path(value, path.parent, repo)
            values[key] = str(found or (path.parent / Path(value).expanduser()).resolve())
    return task, engine, values


def replay_aperture(path):
    from minibeam.simulation.workflow import saved_metadata
    upstream = saved_metadata(Path(path))
    components = upstream.get('components') or upstream.get('beam_components')
    if not components:
        raise ValueError('The saved phase space has no aperture metadata')
    return aperture_values(components)


def check_replay_aperture(path, expected):
    actual = replay_aperture(path)
    for key in ('field-mode', 'applicator-mm', 'pattern', 'jaw-positions-mm', 'collimator-angle-deg'):
        first, second = expected.get(key), actual.get(key)
        if not first or key == 'collimator-angle-deg' and expected['field-mode'] == 'open':
            continue
        if key == 'collimator-angle-deg':
            match = math.isclose(math.remainder(float(first) - float(second), 360.), 0., abs_tol=1e-7)
        elif key == 'jaw-positions-mm':
            match = list(map(float, first.replace(',', ' ').split())) == list(map(float, second.split()))
        else:
            match = first == second
        if not match:
            raise ValueError(f'Saved phase space does not match the imported {key}. Select a matching phase space.')
    def opening(values):
        radius = values.get('source-radius-mm')
        return float(radius) * 2 if radius else float(values.get('applicator-bore-mm') or values['applicator-mm'])

    if expected.get('applicator-mm') and not math.isclose(opening(expected), opening(actual), abs_tol=1e-6):
        raise ValueError('Saved phase space does not match the imported exit opening. Select a matching phase space.')


def run_geometry(report, path):
    ct = report.get('ct')
    geometry = report.get('geometry') or {}
    placement = report.get('water_placement') or report.get('beam_placement') or report
    inputs = report.get('geometry_inputs') or {}
    ct_path = ct.get('path', '') if isinstance(ct, dict) else ct
    parts = Path(ct_path).parts if ct_path else ()
    task = 'egg' if 'egg' in parts or report.get('egg_enclosure') else (
        'mouse' if 'mouse' in parts or report.get('kind') == 'ct_direct' else 'ct' if ct else 'water-box')
    components = report.get('aperture') or report.get('beam_components') or report.get('components') or {}
    calibration = report.get('calibration') or {}
    if not components and calibration.get('preset') == 'minibeam-11mc':
        components = {'mode': 'template', 'pattern': 'slits23_1_1', 'applicator_mm': 70}
    values = aperture_values(components, placement)
    values['preset'] = report.get('preset') or calibration.get('preset') or (
        'minibeam-11mc' if values['field-mode'] == 'template' else 'open-app100')
    if calibration.get('preset') == 'fermi-eyges-water' and calibration.get('inputs'):
        values['fermi-eyges-calibration'] = calibration['inputs'][0]['path']
    target = placement.get('native_target_mm') or placement.get('beam_target_mm')
    axis = placement.get('beam_direction') or ('+y' if ct else '+z')
    vector = placement.get('beam_native_physical_direction') or report.get('beam_native_physical_direction')
    if not ct and not target and geometry.get('phantom_size_mm'):
        x, y = geometry.get('beam_center_xy_mm', [0., 0.])
        target = [x, y, geometry['phantom_size_mm'][2]/2]
    if axis not in DIRECTIONS:
        raise ValueError('Invalid beam axis in the saved plan')
    values.update({'beam-direction': axis, 'beam-vector': tokens(vector) if vector and tuple(vector) != tuple(DIRECTIONS[axis]) else '',
                   'beam-target-mm': tokens(target), 'clearance-mm': tokens(placement.get('clearance_mm') or report.get('clearance_mm'))})
    grid = report.get('scoring_grid') or {}
    values['dose-spacing-mm'] = tokens(grid.get('spacing_mm') or report.get('dose_spacing_mm') or geometry.get('dose_spacing_mm'))
    if ct:
        def input_path(value):
            return value.get('path', '') if isinstance(value, dict) else value or ''

        entries = report.get('structures')
        masks = {entry['name'].casefold(): input_path(entry.get('path') or entry.get('mask'))
                 for entry in entries if isinstance(entry, dict) and entry.get('name')} if isinstance(entries, list) else {}
        structures = inputs.get('structures') or (str(path) if masks else input_path(entries))
        values.update({'ct': ct_path, 'ct-series-id': report.get('ct_series_id') or (ct.get('series_id') if isinstance(ct, dict) else '') or '',
                       'body-mask': input_path(inputs.get('body_mask') or placement.get('body_mask')) or masks.get('body', ''),
                       'target-mask': input_path(inputs.get('target_mask') or placement.get('target_mask')) or masks.get('target', ''),
                       'structures': structures, 'ct-positioning': placement.get('positioning') or ('mouse' if task == 'mouse' else 'patient')})
        values.update(geometry_settings(report.get('calculation_settings') or {}))
    else:
        size = geometry.get('phantom_size_mm')
        if not size and grid.get('size') and grid.get('spacing_mm'):
            size = [round(n * spacing, 10) for n, spacing in zip(grid['size'], grid['spacing_mm'])]
        values['water-size-mm'] = tokens(size)
        values['beam-start-mm'] = tokens(placement.get('start_mm'))
        material = report.get('target_material') or {}
        values['target-material'] = material.get('id', 'water')
    source_info = report.get('source') or {}
    phase = report.get('phase_space') or source_info.get('phase_space')
    source = (report.get('components') or {}).get('source_model')
    if phase:
        values.update({'source-model': 'phase-space', 'beam-input': 'phase-space',
                       'phase-space': phase.get('path', '') if isinstance(phase, dict) else phase})
    elif source in ('full-machine', 'exit-disc'):
        values.update({'source-model': source, 'beam-input': 'exit-disc' if ct and source == 'exit-disc' else 'direct'})
    app = components.get('applicator_settings') or {}
    coll = components.get('collimator_settings') or {}
    adaptation = components.get('energy_geometry') or {}
    if source_info.get('nominal_energy_MeV') is not None:
        values['energy-mev'] = tokens(source_info['nominal_energy_MeV'])
    if adaptation.get('profile'):
        values['geometry-profile'] = adaptation['profile']
    if adaptation.get('applicator_length_override_mm') is not None:
        values['applicator-length-mm'] = tokens(adaptation['applicator_length_override_mm'])
    from minibeam.simulation.materials import APPLICATOR_MATERIALS
    values['applicator-material'] = next((key for key, (_, material) in APPLICATOR_MATERIALS.items()
                                          if material == app.get('wall_material')), 'reference')
    if coll.get('gap_mm'):
        values['collimator-gap-mm'] = tokens(coll['gap_mm'])
    return task, values


def transfer_geometry(task, engine, values, analytical):
    """Translate shared settings and return any engine-specific choices still needed."""
    values = dict(values)
    messages = []
    for key in ('ct', 'body-mask', 'target-mask', 'structures'):
        if values.get(key) and not Path(values[key]).exists():
            raise ValueError(f'Saved {key} is unavailable: {values[key]}')
    if task == 'water-box' and values.get('beam-start-mm') and not values.get('beam-target-mm'):
        start = [float(item) for item in values['beam-start-mm'].split()]
        depth = float(values['water-size-mm'].split()[2])
        values['beam-target-mm'] = tokens([*start[:2], depth / 2])
    if analytical:
        if values.get('target-material') not in ('water', None, ''):
            messages.append('Analytical dose uses water for this imported box. The original material is saved in the Monte Carlo report.')
        if values.get('applicator-bore-mm') or values.get('source-radius-mm'):
            messages.append('The analytical calculation uses the nominal aperture for this custom bore or disc.')
        if values.get('energy-mev') not in (None, '', '9'):
            messages.append('Analytical dose uses its fitted reference spectrum response for the imported geometry.')
        mode = values.get('field-mode', 'open')
        if not values.get('field-mode'):
            messages.append('Choose the aperture for this placement. The saved plan has no beam shape.')
        values['preset'] = 'minibeam-11mc' if mode == 'template' else 'open-app100'
        values['spacing-mm'] = values.get('spacing-mm') or values.get('dose-spacing-mm', '')
    else:
        values['dose-spacing-mm'] = values.get('dose-spacing-mm') or values.get('spacing-mm', '')
        if values.get('beam-start-mm'):
            values.update(dict.fromkeys(('beam-target-mm', 'beam-vector', 'gantry-angle-deg'), ''))
        if engine == 'analytical' or not values.get('source-model'):
            source = 'full-machine' if task == 'water-box' else 'phase-space' if task == 'ct' else 'exit-disc'
            values.update({'source-model': source, 'beam-input': 'direct' if source == 'full-machine' else source, 'phase-space': ''})
        if values.get('source-model') == 'phase-space' and not (values.get('phase-space') and Path(values['phase-space']).is_file()):
            values['phase-space'] = ''
            messages.append('Select a saved phase space matching the imported aperture.')
        if task != 'water-box' and not values.get('body-mask'):
            messages.append('Select an aligned Body mask for Monte Carlo.')
        if task in ('ct', 'egg') and not values.get('target-mask'):
            messages.append('Select an aligned target mask for patient positioning.')
    if not values.get('dose-spacing-mm'):
        values.pop('dose-spacing-mm', None)
    if not values.get('clearance-mm'):
        values.pop('clearance-mm', None)
    if values.get('applicator-mm') and int(values['applicator-mm']) not in APPLICATORS_MM:
        raise ValueError('The saved plan uses an unsupported applicator diameter')
    return values, messages
