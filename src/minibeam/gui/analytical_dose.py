"""Analytical dose planning fields and nominal field geometry."""
import numpy as np
import SimpleITK as sitk

from minibeam.analysis.analytical_dose import APPLICATORS_MM, PRESETS, aperture_settings, grid_size
from minibeam.simulation.collimation import TEMPLATES, template_options
from minibeam.simulation.ct_geometry import DIRECTIONS, angular_direction, get_ct_rotation, unit_direction
from .commands import SIMULATIONS, Workflow, f, numeric_tokens


TARGET_LABELS = {
    'water-box': 'Water box',
    'ct': 'Patient CT',
    'mouse': 'Mouse CT',
    'egg': 'Egg CT',
}


def workflow(task, values=None):
    values = values or {}
    ct = task != 'water-box'
    common = {field.key: field for field in SIMULATIONS[task].fields}
    mode = values.get('field-mode') or ('template' if values.get('preset') == 'minibeam-11mc' else 'open')
    minibeam = mode == 'template'
    fermi = str(values.get('fermi-eyges-calibration', '')).strip()
    diameters = ('70',) if fermi else tuple(map(str, TEMPLATES if minibeam else APPLICATORS_MM))
    default_diameter = '70' if minibeam or fermi else '100'
    diameter = values.get('applicator-mm')
    size = diameter if diameter in diameters else default_diameter
    fields = [
        f('target', 'Target', 'ct' if ct else 'water', 'hidden'),
        f('preset', 'Built-in calibration', 'minibeam-11mc' if minibeam else 'open-app100',
          kind='hidden' if fermi else 'text', choices=PRESETS),
        f('fermi-eyges-calibration', 'APP70 Fermi–Eyges model JSON', kind='file', optional=True),
        f('field-mode', 'Field shape', mode, choices=('open', 'jaws', 'template')),
        f('applicator-mm', 'Applicator diameter (mm)', size, choices=diameters),
        f('beam-direction', 'Native beam axis', '+y' if ct else '+z', choices=DIRECTIONS),
        f('gantry-angle-deg', 'Polar angle from +Z (°)', kind='number', optional=True),
        f('couch-angle-deg', 'Azimuth +X toward +Y (°)', 0, 'number'),
        f('beam-vector', 'Direction vector X Y Z', kind='triplet', optional=True),
        f('collimator-angle-deg', 'Collimator rotation (°)', 0, 'number'),
        f('beam-target-mm', 'Physical isocentre X Y Z (mm)', kind='triplet', optional=True),
    ]
    if minibeam:
        patterns = template_options(int(size))
        default = 'slits23_1_1' if 'slits23_1_1' in patterns else patterns[0]
        fields.append(f('pattern', 'Minibeam collimator', default, choices=patterns))
    elif mode == 'jaws':
        fields.append(f('jaw-positions-mm', 'Rectangle Xmin Xmax Ymin Ymax (mm)', '-5 5 -5 5', 'quad'))
    if ct:
        fields.extend([common['ct'], common['ct-series-id'],
                       f('body-mask', 'Aligned Body mask (optional)', common['body-mask'].default,
                         'file', optional=True),
                       f('target-mask', 'Aligned target / lesion mask (optional)', common['target-mask'].default,
                         'file', optional=True),
                       common['structures']])
    else:
        fields.append(f('water-size-mm', 'Water size X Y Z (mm)', '120 120 70', 'triplet'))
    fields.extend([
        f('spacing-mm', 'Dose voxel X Y Z (mm)', kind='triplet', optional=True),
        f('output', 'New results folder', 'runs/analytical-'+task, 'outdir'),
    ])
    return Workflow(task, TARGET_LABELS[task], ('-m', 'minibeam', 'analytical-dose'), tuple(fields),
                    'Calculate relative dose from the selected water calibration.', analytical=True)


ANALYTICAL = {task: workflow(task) for task in TARGET_LABELS}


def direction_vector(values):
    axis = values.get('beam-direction') or '+z'
    vector, polar = (str(values.get(key) or '').strip() for key in ('beam-vector', 'gantry-angle-deg'))
    mode = values.get('beam-direction-mode')
    if mode == 'Vector' and not vector:
        raise ValueError('Enter the direction vector X Y Z')
    if mode == 'Angles' and (not polar or not str(values.get('couch-angle-deg', '')).strip()):
        raise ValueError('Enter both beam angles')
    if vector and polar:
        raise ValueError('Enter either a direction vector or beam angles')
    if vector:
        vector = [float(v) for v in vector.replace(',', ' ').split()]
    elif polar:
        vector = angular_direction(float(polar), float(values.get('couch-angle-deg') or 0))
    return unit_direction(axis, vector or None)


def field_aperture(values):
    mode = values.get('field-mode')
    jaws = values.get('jaw-positions-mm')
    if jaws and mode == 'jaws':
        _, jaws = numeric_tokens(f('jaw-positions-mm', 'Rectangle', kind='quad'), jaws)
    aperture = aperture_settings(
        values.get('preset', 'open-app100'), mode, int(values['applicator-mm']) if values.get('applicator-mm') else None,
        values.get('pattern') if mode in (None, 'template') else None, jaws if mode == 'jaws' else None,
        float(values.get('collimator-angle-deg', 0)))
    footprint = {'collimator_angle_deg': aperture['rotation_deg']}
    if aperture.get('template'):
        footprint['slit_pattern'] = aperture['template']
    if aperture.get('jaws'):
        footprint['jaw_positions_mm'] = aperture['jaws']['positions_mm']
        footprint['clip_jaws_to_applicator'] = True
    return aperture['applicator_mm'], footprint


def geometry_plan(image, values, target, vector):
    index = np.asarray(image.TransformPhysicalPointToContinuousIndex(target))
    if not np.isfinite(index).all() or np.any(index < -.5) or np.any(index > np.asarray(image.GetSize()) - .5):
        raise ValueError('Beam isocentre must lie inside the target volume')
    diameter, aperture = field_aperture(values)
    native_direction = np.asarray(image.GetDirection()).reshape(3, 3)
    frame = get_ct_rotation(values['beam-direction'], native_direction, vector)
    return dict(beam_direction=values['beam-direction'], beam_target_mm=list(target),
                beam_native_physical_direction=vector.tolist(), target_index_xyz=index.tolist(),
                ct_rotation=frame.tolist(), applicator_mm=diameter, **aperture)


def water_geometry(values):
    _, extent = numeric_tokens(f('water-size-mm', 'Water size', kind='triplet'), values['water-size-mm'])
    if min(extent) <= 0:
        raise ValueError('Water dimensions must be positive')
    size = np.clip(np.ceil(np.asarray(extent)*2), 2, 256).astype(int)
    step = np.asarray(extent)/size
    image = sitk.Image(size.tolist(), sitk.sitkUInt8)
    image.SetSpacing(step.tolist())
    image.SetOrigin(((step - [extent[0], extent[1], 0.])/2).tolist())
    target = values.get('beam-target-mm', '').strip()
    _, target = numeric_tokens(f('beam-target-mm', 'Isocentre', kind='triplet'), target) if target else (None, [0., 0., extent[2]/2])
    plan = geometry_plan(image, values, target, direction_vector(values))
    return image, plan


def scoring_grid(image, values):
    from minibeam.analysis.analytical_dose import DEFAULT_CT_SPACING_MM, DEFAULT_WATER_SPACING_MM
    spacing = values.get('spacing-mm', '').strip()
    if spacing:
        try:
            _, spacing = numeric_tokens(f('spacing-mm', 'Dose spacing', kind='triplet'), spacing)
            if min(spacing) <= 0:
                raise ValueError
        except (ValueError, OverflowError):
            raise ValueError('Enter three positive dose voxel sizes X Y Z in mm, or leave the field blank.') from None
    elif values['target'] == 'ct':
        spacing = np.maximum(image.GetSpacing(), DEFAULT_CT_SPACING_MM)
    else:
        spacing = DEFAULT_WATER_SPACING_MM
    return grid_size(np.asarray(image.GetSize()) * image.GetSpacing(), spacing)
