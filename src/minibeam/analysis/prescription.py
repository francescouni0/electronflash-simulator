"""Prescription: a dose at a reference (target statistic or point) sets the delivery.

The dose map is never renormalized to its maximum. The prescription gives one
scale, prescribed Gy / dose at the reference; with an output calibration that
scale becomes a whole number of pulses (see output_calibration), so hotspots
keep their true value, e.g. 107 % of the prescription. The old maximum/isodose
normalization stays available only as the explicit 'dmax' reference.
"""
import math
from pathlib import Path

import numpy as np

REFERENCES = {
    'target-mean': 'Target mean dose',
    'target-d50': 'Target median dose (D50)',
    'target-d95': 'Target D95',
    'isocentre': 'Isocentre (beam target point)',
    'point': 'Chosen point',
    'axis-depth': 'Beam axis at depth',
    'dmax': 'Maximum dose (legacy isodose normalization)',
}
AUTO = 'auto'
TARGET_STATISTICS = {'target-mean': 'mean', 'target-d50': 50., 'target-d95': 95.}


def validate_prescription(dose_gy, isodose_percent=100., reference=AUTO):
    if dose_gy is None:
        return
    if not math.isfinite(float(dose_gy)) or float(dose_gy) <= 0:
        raise ValueError('Prescription dose must be finite and positive (Gy)')
    if reference != AUTO and reference not in REFERENCES:
        raise ValueError(f'Prescription reference must be auto or one of {", ".join(REFERENCES)}')
    if not math.isfinite(float(isodose_percent)) or not 0 < float(isodose_percent) <= 100:
        raise ValueError('Prescription isodose must be above 0 and at most 100%')
    if reference != 'dmax' and not math.isclose(float(isodose_percent), 100.):
        raise ValueError('The isodose percentage applies only to the legacy dmax reference; '
                         'prescribe to the target or the isocentre instead')


def requested_prescription(settings):
    """Read optional shared plan settings, accepting GUI strings or JSON numbers."""
    dose = settings.get('prescription-gy')
    if dose in ('', None):
        return None
    percent = settings.get('prescription-isodose-percent')
    reference = settings.get('prescription-reference') or AUTO
    request = dict(dose_gy=float(dose), isodose_percent=100. if percent in ('', None) else float(percent),
                   reference=str(reference))
    validate_prescription(**request)
    return request


def prescription(reference_value, dose_gy, reference='dmax', isodose_percent=100., maximum=None, label=None, basis=None):
    """Scale from saved dose to Gy that gives dose_gy at the reference."""
    validate_prescription(dose_gy, isodose_percent, reference)
    if dose_gy is None or not math.isfinite(reference_value) or reference_value <= 0:
        raise ValueError('The prescription reference has no positive dose')
    at_reference = reference_value * (float(isodose_percent) / 100. if reference == 'dmax' else 1.)
    scale = float(dose_gy) / at_reference
    record = dict(dose_gy=float(dose_gy), reference=reference, reference_label=label or REFERENCES[reference],
                  saved_reference_value=float(reference_value), scale_gy_per_saved_unit=scale,
                  basis=basis or REFERENCES[reference],
                  interpretation='The prescription sets the delivery; the dose map keeps its shape and hotspots')
    if maximum is not None and math.isfinite(maximum) and maximum > 0:
        record.update(saved_dose_maximum=float(maximum), maximum_gy=float(maximum) * scale,
                      maximum_percent_of_prescription=100. * float(maximum) * scale / float(dose_gy))
    if reference == 'dmax':
        record.update(isodose_percent=float(isodose_percent), prescribed_dmax_gy=float(dose_gy) * 100 / float(isodose_percent))
    return record


# ---------------------------------------------------------------- references

def sample_point(image, point_mm):
    """Trilinear dose at a physical point; refuse points outside the scored grid."""
    import SimpleITK as sitk
    index = np.asarray(image.TransformPhysicalPointToContinuousIndex([float(v) for v in point_mm]))
    size = np.asarray(image.GetSize())
    if np.any(index < -.5) or np.any(index > size - .5):
        raise ValueError(f'Point {tuple(round(float(v), 2) for v in point_mm)} mm is outside the scored dose grid')
    index = np.clip(index, 0, size - 1)
    low = np.floor(index).astype(int)
    high = np.minimum(low + 1, size - 1)
    t = index - low
    dose = sitk.GetArrayViewFromImage(image)
    value = 0.
    for corner in range(8):
        pick = [(high if corner >> axis & 1 else low)[axis] for axis in range(3)]
        weight = np.prod([t[a] if corner >> a & 1 else 1 - t[a] for a in range(3)])
        value += weight * float(dose[pick[2], pick[1], pick[0]])
    return value


def _path(value, folder):
    if isinstance(value, dict):
        value = value.get('path')
    if not value:
        return None
    path = Path(value).expanduser()
    if not path.is_absolute():
        path = next((p for p in (Path(folder) / path, path) if p.is_file()), path)
    return path if path.is_file() else None


def _field_runs(metadata, folder):
    from .output_calibration import _field_runs as runs
    return [run for _, run in runs(metadata, folder)]


def body_mask(metadata, folder):
    body = (metadata.get('body_scoring_crop') or {}).get('mask')
    body = body or (metadata.get('beam_placement') or {}).get('body_mask')
    body = body or (metadata.get('geometry_inputs') or {}).get('body_mask')
    body = body or (metadata.get('plan') or {}).get('settings', {}).get('body-mask')
    return _path(body, folder)


def target_mask(metadata, folder):
    target = (metadata.get('geometry_inputs') or {}).get('target_mask')
    target = target or (metadata.get('beam_placement') or {}).get('target_mask')
    target = target or (metadata.get('plan') or {}).get('settings', {}).get('target-mask')
    return _path(target, folder)


def isocentre(metadata, folder):
    """Beam target point in dose coordinates; one shared point for a multi-field plan."""
    if metadata.get('kind') == 'multi_field':
        try:
            points = [(run.get('beam_placement') or {}).get('beam_target_mm') for run in _field_runs(metadata, folder)]
        except (OSError, ValueError, KeyError):
            return None
        if not points or any(p is None for p in points):
            return None
        if any(not np.allclose(p, points[0], atol=1e-3) for p in points[1:]):
            return None
        return points[0]
    return (metadata.get('beam_placement') or {}).get('beam_target_mm')


def axis_point(metadata, depth_mm):
    """Central axis at depth in an unrotated water box, in the dose image's coordinates."""
    if metadata.get('kind') != 'water_box' or metadata.get('water_placement') or metadata.get('beam_placement'):
        raise ValueError('Beam axis depth is available for unrotated water boxes; choose a point instead')
    entrance = float(metadata['geometry']['water_entrance_mm'][2])
    return [0., 0., entrance + float(depth_mm)]


def available(metadata, folder):
    """References this run supports, in order of preference."""
    options = []
    if target_mask(metadata, folder) is not None:
        options += ['target-mean', 'target-d50', 'target-d95']
    if isocentre(metadata, folder) is not None:
        options.append('isocentre')
    if metadata.get('kind') == 'water_box' and not metadata.get('water_placement') and not metadata.get('beam_placement'):
        options.append('axis-depth')
    return options + ['point', 'dmax']


def resolve(reference, metadata, folder):
    if reference != AUTO:
        return reference
    options = available(metadata, folder)
    choice = next((option for option in options if option in ('target-mean', 'isocentre')), None)
    if choice is None:
        raise ValueError('No target mask or isocentre is recorded for this run; choose a point or depth instead')
    return choice


def target_statistic(values, reference):
    from .article_metrics import dose_at_volume
    statistic = TARGET_STATISTICS[reference]
    return float(np.mean(values)) if statistic == 'mean' else dose_at_volume(values, statistic)


def reference_value(image, metadata, folder, reference=AUTO, point_mm=None, depth_mm=None):
    """Saved-unit dose at the prescription reference: dict(value, reference, label, details)."""
    import SimpleITK as sitk
    reference = resolve(reference, metadata, folder)
    if reference in TARGET_STATISTICS:
        path = target_mask(metadata, folder)
        if path is None:
            raise ValueError('No target mask is recorded for this run')
        from .dose_view import sample_structure
        values, count = sample_structure(image, sitk.ReadImage(str(path)))
        if not values.size:
            raise ValueError('The target is outside the scored dose')
        return dict(value=target_statistic(values, reference), reference=reference, label=REFERENCES[reference],
                    details=dict(target_mask=str(path.resolve()), target_coverage_fraction=values.size / count))
    if reference == 'isocentre':
        point = isocentre(metadata, folder)
        if point is None:
            raise ValueError('No single isocentre is recorded for this run')
        return dict(value=sample_point(image, point), reference=reference, label=REFERENCES[reference],
                    details=dict(point_mm=[float(v) for v in point]))
    if reference == 'axis-depth':
        if depth_mm is None:
            raise ValueError('Enter the depth on the beam axis (mm)')
        point = axis_point(metadata, depth_mm)
        return dict(value=sample_point(image, point), reference=reference, label=f'Beam axis at {float(depth_mm):g} mm',
                    details=dict(point_mm=point, depth_mm=float(depth_mm)))
    if reference == 'point':
        if point_mm is None:
            raise ValueError('Choose the prescription point')
        return dict(value=sample_point(image, point_mm), reference=reference,
                    label='Point ' + ', '.join(f'{float(v):.1f}' for v in point_mm) + ' mm',
                    details=dict(point_mm=[float(v) for v in point_mm]))
    maximum, details = maximum_dose(image, metadata, folder)
    return dict(value=maximum, reference='dmax', label=REFERENCES['dmax'], details=details)


def maximum_dose(image, metadata, folder):
    """Body maximum for CT (air never counts), otherwise the scored maximum."""
    import SimpleITK as sitk
    path = body_mask(metadata, folder)
    if path is not None:
        from .dose_view import sample_structure
        values, count = sample_structure(image, sitk.ReadImage(str(path)))
        return (float(values.max()) if values.size else 0.), dict(
            normalization_region='Body', body_mask=str(path.resolve()), body_coverage_fraction=values.size / count if count else 0.)
    return float(sitk.GetArrayViewFromImage(image).max()), dict(normalization_region='Scored volume')


def prescription_for_image(image, request, metadata, folder):
    """Record the prescription for a finished run or plan; never rescale the saved dose."""
    is_ct = bool(metadata.get('ct')) or metadata.get('kind') in ('ct_direct', 'ct_replay')
    request = dict(request)
    reference = request.pop('reference', AUTO)
    if reference == 'dmax' and is_ct and body_mask(metadata, folder) is None:
        return dict(prescription_note='Body mask required for a maximum-based CT prescription; not applied')
    try:
        found = reference_value(image, metadata, folder, reference)
    except ValueError as error:
        return dict(prescription_note=f'Prescription not applied: {error}')
    maximum, _ = maximum_dose(image, metadata, folder)
    if found['value'] <= 0:
        return dict(prescription_note='No positive dose at the prescription reference; not applied')
    record = prescription(found['value'], request['dose_gy'], found['reference'], request.get('isodose_percent', 100.),
                          maximum=maximum, label=found['label'])
    return dict(prescription=dict(record, **found['details']))
