"""Absolute dose: tie simulated Gy per primary to the measured ElectronFlash Gy per pulse.

The measured dose per pulse at the reference point (open applicator 70, central
axis, 12.42 mm water depth) divided by the simulated dose per primary at the
same point gives primaries per pulse. Any later run made with the same beam
model (energy, spectrum, beamline revision, physics and cuts) can then be shown
in Gy for a number of pulses. The reference is always the open field: the
calibration fixes electrons per pulse, which the shaper cannot change, while the
dose those electrons give through a shaper, another applicator or a template is
the simulation's prediction. Such runs carry a note until that collimation is
validated against measurements. Runs from another beam model stay relative. Transport output is never rescaled on
disk; the absolute scale is a recorded factor, like the prescription.
"""
import hashlib
import json
import math
from datetime import date
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
WORKBOOK = REPO / 'data/Campi_EF/Shaper_9MeV/Shaper+Template_110425.xlsx'
MEASUREMENT = REPO / 'data/reference/electronflash-output-9mev.json'
CALIBRATIONS = REPO / 'configs/output-calibration'
FULL_MACHINE = 'electronFLASH full beamline'
REPLAY = 'saved phase-space replay'
DIAMOND_GY_PER_NC = 3.99
# 9.1 mm build-up in tank coordinates + 1 mm water gap + 1.32 mm carbon window
# + 1 mm effective point of measurement (Campi_EF/Shaper_9MeV/README.txt).
REFERENCE_DEPTH_MM = 12.42
CONVENTIONAL = 'conv'
DEFAULT_WORKING_POINT = '1.6'
DOSE_KINDS = ('water_box', 'ct_direct', 'ct_replay')
# 2: compare the beamline as built (not the geometry-profile name); EGS input
# transport cuts are recorded metadata that Gate does not use.
BEAM_MODEL_VERSION = 2


def _sha256(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


def _portable(path):
    path = Path(path).resolve()
    try:
        return path.relative_to(REPO).as_posix()
    except ValueError:
        return str(path)


def _resolve(value, folder=None):
    path = Path(value).expanduser()
    if path.is_absolute():
        return path
    return next((p for p in ((folder / path) if folder else None, REPO / path) if p is not None and p.exists()), REPO / path)


# ---------------------------------------------------------------- measurement

def measurement_from_workbook(path=WORKBOOK):
    """Extract the 'Appl 70' dose-per-pulse table and check it against the workbook's own formula."""
    from minibeam.io.xlsx import read_sheet
    cells = read_sheet(path, 'Appl 70')
    value = lambda ref: cells.get(ref, (None, None))[0]
    if [value(f'{c}2') for c in 'CDEFGH'] != ['Wp', 'n', 'Ch_D', 'Ch_Mark', 'UM', 'Dpp']:
        raise ValueError(f'{path}: unexpected "Appl 70" header')
    groups, current = {}, None
    for row in range(3, 200):
        if value(f'D{row}') is None:
            continue
        current = value(f'C{row}') if value(f'C{row}') is not None else current
        pulses, diamond, markus, monitor, dpp = (value(f'{c}{row}') for c in 'DEFGH')
        expected = diamond * DIAMOND_GY_PER_NC / pulses
        if not math.isclose(dpp, expected, rel_tol=1e-9):
            raise ValueError(f'{path} row {row}: Dpp {dpp} is not Ch_D x {DIAMOND_GY_PER_NC} / n')
        groups.setdefault(current, []).append(dict(pulses=pulses, diamond=diamond, markus=markus, monitor=monitor, dpp=dpp))
    points, conventional = [], None
    for wp, rows in groups.items():
        try:
            wp = float(wp)  # the workbook stores most working points as text
        except ValueError:
            pass
        dose = np.array([r['dpp'] for r in rows])
        entry = dict(pulses_per_reading=int(rows[0]['pulses']), diamond_nC=[r['diamond'] for r in rows],
                     markus_nC=[r['markus'] for r in rows], monitor_units=[r['monitor'] for r in rows],
                     gy_per_pulse=dose.tolist(), gy_per_pulse_mean=float(dose.mean()),
                     gy_per_pulse_sd=float(dose.std(ddof=1)) if dose.size > 1 else None)
        if isinstance(wp, str):
            if wp.strip().lower() != CONVENTIONAL:
                raise ValueError(f'{path}: unknown working point {wp!r}')
            conventional = dict(working_point=CONVENTIONAL, **entry)
        else:
            points.append(dict(working_point=float(wp), **entry))
    points.sort(key=lambda p: p['working_point'])
    return dict(
        schema_version=1, kind='electronflash_output_measurement', machine='ElectronFlash',
        energy_MeV=9, applicator_mm=70, field='open', prf_hz=100,
        reference_point=dict(depth_mm=REFERENCE_DEPTH_MM, axis='central axis', medium='water',
                             note='9.1 mm build-up in tank coordinates + 1 mm water gap + 1.32 mm carbon window '
                                  '+ 1 mm effective point of measurement; confirmed by the user on 2026-12-14'),
        detector=dict(name='diamond detector (fD)', calibration_gy_per_nC=DIAMOND_GY_PER_NC, calibration_uncertainty=None,
                      note='Diamond calibration factor used in the workbook; its uncertainty is not recorded'),
        measured='2025-04-11',
        source=dict(workbook=_portable(path), sha256=_sha256(path), sheet='Appl 70',
                    formula='Gy per pulse = Ch_D (nC) x 3.99 Gy/nC / pulses', prf_note='PRF 100 Hz is stated once for the whole table'),
        points=points, conventional=conventional)


def load_measurement(path=MEASUREMENT):
    return json.loads(Path(path).read_text())


def gy_per_pulse(measurement, working_point):
    """Measured Gy per pulse at a working point; interpolate between measured points with a warning."""
    if isinstance(working_point, str) and working_point.strip().lower() in (CONVENTIONAL, 'conventional'):
        entry = measurement.get('conventional')
        if not entry:
            raise ValueError('No conventional-mode measurement is recorded')
        return dict(working_point=CONVENTIONAL, gy_per_pulse=entry['gy_per_pulse_mean'], sd=entry['gy_per_pulse_sd'],
                    interpolated=False, warning=None)
    wp = float(working_point)
    points = measurement['points']
    measured = [p['working_point'] for p in points]
    if not math.isfinite(wp) or not measured[0] - 1e-9 <= wp <= measured[-1] + 1e-9:
        raise ValueError(f'Working point {working_point} is outside the measured range {measured[0]:g}–{measured[-1]:g}')
    for p in points:
        if math.isclose(p['working_point'], wp, abs_tol=1e-9):
            return dict(working_point=wp, gy_per_pulse=p['gy_per_pulse_mean'], sd=p['gy_per_pulse_sd'],
                        interpolated=False, warning=None)
    upper = next(i for i, value in enumerate(measured) if value > wp)
    a, b = points[upper - 1], points[upper]
    t = (wp - a['working_point']) / (b['working_point'] - a['working_point'])
    value = (1 - t) * a['gy_per_pulse_mean'] + t * b['gy_per_pulse_mean']
    return dict(working_point=wp, gy_per_pulse=value, sd=None, interpolated=True,
                warning=f"Wp {wp:g} was not measured; Gy per pulse interpolated between Wp {a['working_point']:g} and {b['working_point']:g}")


def working_point(value, measurement_path=MEASUREMENT):
    """Normalize a requested working point ('conv' or a number inside the measured range)."""
    text = str(value).strip()
    if text.lower() in (CONVENTIONAL, 'conventional'):
        return CONVENTIONAL
    try:
        number = float(text)
    except ValueError:
        raise ValueError(f'Working point must be a number or "conv", not {value!r}') from None
    if Path(measurement_path).is_file():
        gy_per_pulse(load_measurement(measurement_path), number)
    return number


# ---------------------------------------------------------------- beam model

def origin(metadata):
    """The run that generated the particles: follow phase-space replays upstream."""
    run = metadata
    for _ in range(20):
        source = run.get('source') or {}
        if source.get('model') != REPLAY and run.get('kind') != 'ct_replay':
            return run
        run = source.get('upstream_run')
        if not run:
            return None
    return None


def beam_model(metadata):
    """Identity of the beam (not the applicator or target); (model, None) or (None, reason)."""
    run = origin(metadata)
    if run is None:
        return None, 'the replayed phase space has no saved generation record'
    source = run.get('source') or {}
    if source.get('model') != FULL_MACHINE:
        return None, f"the {source.get('model') or 'source'} is not the full beamline the calibration uses"
    spectrum = source.get('spectrum') or {}
    shape = json.dumps([spectrum.get('edges_MeV'), spectrum.get('probabilities')])
    physics = run.get('physics') or {}
    geometry = source.get('energy_geometry') or {}
    # The geometry profile only rescales the beamline above 9 MeV; compare what was built.
    scaled = bool(geometry.get('provisional'))
    return dict(
        version=BEAM_MODEL_VERSION, model=source.get('model'), model_revision=source.get('model_revision'),
        nominal_energy_MeV=source.get('nominal_energy_MeV'), spectrum_sha256=hashlib.sha256(shape.encode()).hexdigest(),
        source_fwhm_mm=source.get('source_fwhm_mm'),
        beamline_scaled=scaled, source_exit_distance_scale=geometry.get('source_exit_distance_scale', 1.) if scaled else 1.,
        material_profile=source.get('material_profile'), materials_sha256=(source.get('materials_file') or {}).get('sha256'),
        particle=source.get('particle', 'e-'),
        physics=physics.get('name'), world_cut_mm=physics.get('world_cut_mm'), collimator_cut_mm=physics.get('collimator_cut_mm'),
    ), None


def _same(a, b):
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(_same(a[k], b[k]) for k in a)
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        return len(a) == len(b) and all(_same(x, y) for x, y in zip(a, b))
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        return math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-12)
    return a == b


def _differences(a, b):
    return [key for key in sorted(set(a) | set(b)) if not _same(a.get(key), b.get(key))]


def original_histories(metadata):
    """(histories, None) or (None, reason) for an accumulated-dose run."""
    source = metadata.get('source') or {}
    if source.get('model') == REPLAY or metadata.get('kind') == 'ct_replay':
        if not source.get('replay_all_forward_records'):
            return None, 'only part of the phase space was replayed; replay all records for absolute dose'
        count = source.get('original_source_histories') or metadata.get('original_source_histories')
    else:
        count = metadata.get('actual_events')
    if not count or not math.isfinite(count) or count <= 0:
        return None, 'the original source-history count is missing'
    return float(count), None


# ---------------------------------------------------------------- calibrations

def calibrations(folder=None):
    folder = Path(folder or CALIBRATIONS)
    found = []
    for path in sorted(folder.glob('*.json')) if folder.is_dir() else ():
        try:
            data = json.loads(path.read_text())
        except (OSError, ValueError):
            continue
        if data.get('kind') == 'electronflash_output_calibration':
            found.append((path, data))
    return found


def find(model, folder=None):
    """(path, calibration, None) for the newest matching calibration, else (None, None, reason)."""
    found = calibrations(folder)
    if not found:
        return None, None, 'no output calibration has been made yet'
    matches = [(p, c) for p, c in found if _same(c['beam_model'], model)]
    if matches:
        return (*max(matches, key=lambda item: item[1].get('created', '')), None)
    current = [(p, c) for p, c in found if c['beam_model'].get('version') == model.get('version')]
    if not current:
        return None, None, ('the calibration was made with an older version of the simulator; '
                            'calibrate again from the same water run (Output calibration… → Calibrate, then Replace)')
    found = current
    nearest = min(found, key=lambda item: len(_differences(item[1]['beam_model'], model)))
    return None, None, 'the beam model differs from the calibration in ' + ', '.join(_differences(nearest[1]['beam_model'], model))


COLLIMATION_NOTE = ('Collimation differs from the open-field reference; its effect on the dose is predicted by '
                    'the simulation and not yet validated against measurements')


def collimation_note(runs, measurement):
    """Note for runs whose beam collimation differs from the measured open-field reference."""
    for run in runs:
        beam = origin(run) or {}
        settings = (beam.get('components') or {}).get('collimator_settings') or {}
        if (settings.get('mode') != 'open' or settings.get('pattern') != 'open'
                or not _same(settings.get('applicator_mm'), measurement['applicator_mm'])):
            return COLLIMATION_NOTE
    return None


def _field_runs(metadata, folder):
    for record in metadata.get('fields', ()):
        path = Path(record['run']['path'])
        if not path.is_file() and folder is not None:
            path = Path(folder) / path.parent.name / 'run.json'
        if not path.is_file():
            raise FileNotFoundError(f"Field run record not found: {record['run']['path']}")
        yield record, json.loads(path.read_text())


def for_dose(dose_path, metadata=None, folder=None):
    """How a saved dose file becomes Gy per pulse.

    Returns dict(status='calibrated', gy_per_primary_per_saved_unit, per_unit_weight, calibration, ...)
    or dict(status='relative', reason=...). Never raises for an uncalibrated run.
    """
    dose_path = Path(dose_path)
    run_folder = dose_path.parent
    try:
        if not metadata:
            report = run_folder / 'run.json'
            if not report.is_file():
                return dict(status='relative', reason='no run record (run.json) next to this dose file')
            metadata = json.loads(report.read_text())
        sidecar = dose_path.with_suffix('.json')
        sidecar = json.loads(sidecar.read_text()) if sidecar.is_file() else {}
        per_unit_weight = False
        if metadata.get('kind') == 'multi_field':
            if metadata.get('normalization') != 'per-original-primary':
                return dict(status='relative', reason='the fields were combined as accumulated dose, not per original primary')
            models, runs = [], []
            for _, run in _field_runs(metadata, run_folder):
                runs.append(run)
                model, reason = beam_model(run)
                if model is None:
                    return dict(status='relative', reason=reason)
                models.append(model)
            if any(not _same(m, models[0]) for m in models[1:]):
                return dict(status='relative', reason='the fields use different beam models')
            model, factor, per_unit_weight = models[0], 1., True
        else:
            model, reason = beam_model(metadata)
            if model is None:
                return dict(status='relative', reason=reason)
            runs = [metadata]
            if sidecar.get('normalization') == 'per-original-primary':
                factor = 1.
            else:
                histories, reason = original_histories(metadata)
                if histories is None:
                    return dict(status='relative', reason=reason)
                factor = 1. / histories
        path, calibration, reason = find(model, folder)
        if calibration is None:
            return dict(status='relative', reason=reason)
    except (OSError, ValueError, KeyError) as error:
        return dict(status='relative', reason=f'calibration check failed: {error}')
    return dict(status='calibrated', gy_per_primary_per_saved_unit=factor, per_unit_weight=per_unit_weight,
                calibration=dict(path=_portable(path), sha256=_sha256(path), label=calibration['label']),
                reference_gy_per_primary=calibration['reference']['gy_per_primary'],
                measurement=calibration['measurement'], dose_filename=dose_path.name,
                collimation_note=collimation_note(runs, calibration['measurement']))


def per_pulse(info, working_point):
    """Gy per pulse per saved dose unit at a working point (with any interpolation warning)."""
    pulse = gy_per_pulse(info['measurement'], working_point)
    primaries = pulse['gy_per_pulse'] / info['reference_gy_per_primary']
    return dict(pulse, primaries_per_pulse=primaries,
                gy_per_pulse_per_saved_unit=info['gy_per_primary_per_saved_unit'] * primaries)


def absolute(info, working_point, pulses):
    """Scale from saved dose to Gy for a number of pulses."""
    if not (isinstance(pulses, (int, float)) and math.isfinite(pulses) and pulses > 0):
        raise ValueError('Pulses must be a positive number')
    scale = per_pulse(info, working_point)
    return dict(scale, pulses=pulses, gy_per_saved_unit=scale['gy_per_pulse_per_saved_unit'] * pulses)


def pulses_for(info, working_point, gy_per_saved_unit, weights=None):
    """Whole pulses that deliver a prescription scale, and the dose actually delivered after rounding."""
    scale = per_pulse(info, working_point)
    exact = gy_per_saved_unit / scale['gy_per_pulse_per_saved_unit']
    result = dict(scale, exact_pulses=exact)
    if weights is None:
        pulses = max(1, round(exact))
        result.update(pulses=pulses, delivered_gy_per_saved_unit=pulses * scale['gy_per_pulse_per_saved_unit'],
                      delivered_fraction=pulses / exact)
    else:
        fields = [dict(name=name, weight=weight, exact_pulses=exact * weight, pulses=max(1, round(exact * weight)))
                  for name, weight in weights]
        result.update(fields=fields)
    return result


def delivered_at(rx, gy_per_saved_unit):
    """Dose at the prescription reference and at the maximum for the rounded pulses."""
    result = dict(prescribed_gy=rx.get('dose_gy'), reference_label=rx.get('reference_label'))
    if rx.get('saved_reference_value') is not None:
        result['delivered_reference_gy'] = rx['saved_reference_value'] * gy_per_saved_unit
    if rx.get('saved_dose_maximum') is not None:
        result['maximum_gy'] = rx['saved_dose_maximum'] * gy_per_saved_unit
        if rx.get('dose_gy'):
            result['maximum_percent_of_prescription'] = 100 * result['maximum_gy'] / rx['dose_gy']
    return result


def describe(info, working_point, pulses=None, prescription_scale=None, weights=None):
    """Recorded delivery block for run.json and reports."""
    if info.get('status') != 'calibrated':
        return dict(status='relative', reason=info.get('reason'))
    record = dict(status='calibrated', calibration=info['calibration'], dose_filename=info.get('dose_filename'),
                  collimation_note=info.get('collimation_note'))
    if prescription_scale is not None:
        record.update(prescription=pulses_for(info, working_point, prescription_scale, weights))
    else:
        record.update(per_pulse(info, working_point))
    return record


def run_record(dose_path, metadata, folder=None):
    """Absolute-dose block stored in run.json when a run or plan finishes; never fails the run."""
    wp = (metadata.get('delivery_request') or {}).get('working_point', DEFAULT_WORKING_POINT)
    try:
        info = for_dose(dose_path, metadata, folder)
        rx = metadata.get('prescription') or {}
        scale = rx.get('scale_gy_per_saved_unit') if rx.get('dose_filename') == Path(dose_path).name else None
        weights = [(f['name'], f['weight']) for f in metadata.get('fields', ())] if info.get('per_unit_weight') else None
        record = describe(info, wp, prescription_scale=scale, weights=weights if scale is not None else None)
        delivered = (record.get('prescription') or {}).get('delivered_gy_per_saved_unit')
        if delivered is not None:
            record['prescription'].update(delivered_at(rx, delivered))
        return record
    except (ValueError, KeyError, OSError) as error:
        return dict(status='relative', reason=str(error))


def summary_lines(block):
    """Short human-readable lines for run summaries."""
    if not block:
        return []
    if block.get('status') != 'calibrated':
        return [f"Absolute dose: not available, dose is relative ({block.get('reason')})"]
    lines = [f"Absolute dose: calibrated · {block['calibration']['label']}"]
    detail = block.get('prescription') or block
    wp = detail.get('working_point')
    if 'fields' in detail:
        lines.append(f'Pulses at Wp {wp}: ' + ', '.join(f"{f['name']} {f['pulses']}" for f in detail['fields']))
    elif 'pulses' in detail:
        text = f"Delivery: {detail['pulses']} pulses at Wp {wp}"
        if detail.get('delivered_reference_gy') is not None:
            text += f" → {detail['delivered_reference_gy']:.3g} Gy to {(detail.get('reference_label') or 'the reference').lower()}"
            if detail.get('prescribed_gy'):
                text += f" (prescribed {detail['prescribed_gy']:g} Gy)"
        if detail.get('maximum_gy') is not None:
            text += f" · maximum {detail['maximum_gy']:.3g} Gy"
            if detail.get('maximum_percent_of_prescription') is not None:
                text += f" ({detail['maximum_percent_of_prescription']:.0f} %)"
        lines.append(text)
    else:
        lines.append(f"Wp {wp}: {detail['gy_per_pulse']:.4g} Gy/pulse at the reference point · "
                     f"{detail['primaries_per_pulse']:.4g} primaries per pulse")
    if detail.get('warning'):
        lines.append('Warning: ' + detail['warning'])
    if block.get('collimation_note'):
        lines.append('Note: ' + block['collimation_note'])
    return lines


# ---------------------------------------------------------------- creating a calibration

def reference_dose(run_folder, depth_mm, lateral_mm):
    """Gy per primary on the central axis at depth_mm, averaged over a lateral square; with statistical uncertainty."""
    import SimpleITK as sitk
    from .water_box import depth_sample, roi_weights
    run_folder = Path(run_folder)
    metadata = json.loads((run_folder / 'run.json').read_text())
    image = sitk.ReadImage(str(run_folder / 'phantom_dose.mhd'))
    uncertainty = sitk.ReadImage(str(run_folder / 'phantom_edep_uncertainty.mhd'))
    if not np.allclose(image.GetDirection(), np.eye(3).ravel()):
        raise ValueError('The reference dose grid must be axis aligned')
    dose = sitk.GetArrayViewFromImage(image).astype(float)
    relative = sitk.GetArrayViewFromImage(uncertainty).astype(float)
    spacing, origin_mm, size = (np.asarray(v, dtype=float) for v in (image.GetSpacing(), image.GetOrigin(), image.GetSize()))
    centers = [origin_mm[a] + spacing[a] * np.arange(int(size[a])) for a in range(3)]
    entrance = float(metadata['geometry']['water_entrance_mm'][2])
    half = lateral_mm / 2
    wx = roi_weights([-half, half], centers[0], spacing[0], 'Lateral X')
    wy = roi_weights([-half, half], centers[1], spacing[1], 'Lateral Y')
    sample = depth_sample(centers[2] - entrance, depth_mm, np.arange(int(size[2])))
    weights = np.zeros(int(size[2]))
    weights[sample['source_indices']] = sample['weights']
    w = weights[:, None, None] * wy[None, :, None] * wx[None, None, :]
    mean = float((w * dose).sum())
    sigma = float(np.sqrt(((w * dose * relative) ** 2).sum()))
    if mean <= 0:
        raise ValueError('No dose was scored at the reference point')
    return dict(saved_dose=mean, relative_uncertainty=sigma / mean, depth_mm=float(depth_mm),
                depth_sampling=sample['method'], lateral_roi_mm=float(lateral_mm),
                voxels_used=int(np.count_nonzero(w)), dose_spacing_mm=spacing.tolist())


def create(run_folder, measurement_path=MEASUREMENT, output=None, lateral_mm=5., replace=False):
    """Make a calibration from a finished open-field water run that matches the measurement setup."""
    run_folder = Path(run_folder).expanduser().resolve()
    metadata = json.loads((run_folder / 'run.json').read_text())
    measurement = load_measurement(measurement_path)
    problems = []
    if metadata.get('status') != 'complete':
        problems.append('the run is not complete')
    if metadata.get('kind') != 'water_box' or (metadata.get('target_material') or {'id': 'water'}).get('id') != 'water':
        problems.append('it must be a water-box run in water')
    if metadata.get('water_placement') or metadata.get('beam_placement'):
        problems.append('the water box must not be rotated or moved')
    model, reason = beam_model(metadata)
    if model is None:
        problems.append(reason)
    else:
        if not _same(model['nominal_energy_MeV'], measurement['energy_MeV']):
            problems.append(f"the beam is {model['nominal_energy_MeV']} MeV, the measurement {measurement['energy_MeV']} MeV")
        beam = origin(metadata)
        settings = (beam.get('components') or {}).get('collimator_settings') or {}
        if settings.get('mode') != 'open' or settings.get('pattern') != 'open':
            problems.append('the field must be the open applicator (no jaws, shaper or template)')
        if not _same(settings.get('applicator_mm'), measurement['applicator_mm']):
            problems.append(f"the applicator is {settings.get('applicator_mm')} mm, the measurement used {measurement['applicator_mm']} mm")
    histories, reason = original_histories(metadata)
    if histories is None:
        problems.append(reason)
    if problems:
        raise ValueError('This run cannot calibrate the output: ' + '; '.join(problems))
    point = reference_dose(run_folder, measurement['reference_point']['depth_mm'], lateral_mm)
    gy_per_primary = point['saved_dose'] / histories
    energy = measurement['energy_MeV']
    output = Path(output) if output else Path(CALIBRATIONS) / f'electronflash-{energy:g}mev.json'
    if output.exists() and not replace:
        raise FileExistsError(f'{output} exists; pass --replace to supersede it')
    table = [dict(working_point=p['working_point'], gy_per_pulse=p['gy_per_pulse_mean'], gy_per_pulse_sd=p['gy_per_pulse_sd'],
                  primaries_per_pulse=p['gy_per_pulse_mean'] / gy_per_primary)
             for p in measurement['points'] + ([measurement['conventional']] if measurement.get('conventional') else [])]
    calibration = dict(
        schema_version=1, kind='electronflash_output_calibration', created=date.today().isoformat(),
        label=f"{energy:g} MeV ElectronFlash, open applicator {measurement['applicator_mm']} mm, measured {measurement['measured']}",
        beam_model=model, measurement=measurement,
        measurement_file=dict(path=_portable(measurement_path), sha256=_sha256(measurement_path)),
        reference_run=dict(path=_portable(run_folder), run_sha256=_sha256(run_folder / 'run.json'),
                           dose_sha256=_sha256(run_folder / 'phantom_dose.raw'), original_histories=histories),
        reference=dict(point, gy_per_primary=gy_per_primary),
        primaries_per_pulse=table,
        uncertainty=dict(simulation_statistical=point['relative_uncertainty'],
                         note='Simulation statistics and the spread of repeated readings only; '
                              'the diamond calibration factor uncertainty is not recorded'),
        applies_to='Runs with the same beam model; applicator, shaper, templates, water and CT may differ')
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(calibration, indent=2) + '\n')
    return output, calibration


# ---------------------------------------------------------------- command line

def add_arguments(parser):
    actions = parser.add_subparsers(dest='action', required=True)
    extract = actions.add_parser('extract', help='write the measurement record from the workbook')
    extract.add_argument('--workbook', type=Path, default=WORKBOOK)
    extract.add_argument('--output', type=Path, default=MEASUREMENT)
    make = actions.add_parser('create', help='calibrate from a finished open-field water run')
    make.add_argument('run', type=Path)
    make.add_argument('--measurement', type=Path, default=MEASUREMENT)
    make.add_argument('--output', type=Path)
    make.add_argument('--lateral-mm', type=float, default=5., help='side of the square averaged around the axis')
    make.add_argument('--replace', action='store_true')
    status = actions.add_parser('status', help='show the calibrations, or whether a run can be shown in Gy')
    status.add_argument('run', type=Path, nargs='?')
    status.add_argument('--working-point', default='1.6')


def main(args):
    try:
        _main(args)
    except (ValueError, FileExistsError, FileNotFoundError) as error:
        raise SystemExit(f'error: {error}')


def _main(args):
    if args.action == 'extract':
        record = measurement_from_workbook(args.workbook)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(record, indent=2) + '\n')
        print(f'Wrote {args.output} ({len(record["points"])} working points)')
    elif args.action == 'create':
        path, calibration = create(args.run, args.measurement, args.output, args.lateral_mm, args.replace)
        ref = calibration['reference']
        print(f"Wrote {path}\nReference: {ref['gy_per_primary']:.4e} Gy per primary at {ref['depth_mm']:g} mm "
              f"(±{100*ref['relative_uncertainty']:.2f}% statistical)")
        for row in calibration['primaries_per_pulse']:
            print(f"  Wp {row['working_point']}: {row['gy_per_pulse']:.4g} Gy/pulse = {row['primaries_per_pulse']:.4e} primaries/pulse")
    else:
        if args.run is None:
            found = calibrations()
            print('\n'.join(f'{p}: {c["label"]} (created {c["created"]})' for p, c in found) or 'No output calibration yet')
            return
        folder = args.run if args.run.is_dir() else args.run.parent
        dose = args.run if args.run.is_file() else next(
            (folder / name for name in ('combined_dose.mhd', 'ct_dose.mhd', 'phantom_dose.mhd') if (folder / name).is_file()), None)
        if dose is None:
            raise SystemExit(f'No dose file in {folder}')
        info = for_dose(dose)
        if info['status'] != 'calibrated':
            print(f"Relative only: {info['reason']}")
            return
        scale = per_pulse(info, args.working_point)
        print(f"Calibrated with {info['calibration']['label']}\n"
              f"Wp {scale['working_point']}: {scale['primaries_per_pulse']:.4e} primaries/pulse"
              + (f"\nWarning: {scale['warning']}" if scale['warning'] else ''))
