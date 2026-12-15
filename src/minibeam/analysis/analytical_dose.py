"""Relative electron dose from water calibrations on water or CT grids."""
from pathlib import Path

import numpy as np
import SimpleITK as sitk
from scipy.interpolate import PchipInterpolator
from scipy.integrate import trapezoid
from scipy.optimize import least_squares
from scipy.special import ndtr

from minibeam.io.ct import load_ct
from minibeam.io.phase_space_cache import write_json
from minibeam.io.runs import fingerprint
from minibeam.io.structures import convert_rtstruct, structure_definitions
from minibeam.simulation.ct_calibration import ANCHORS, ge_density
from minibeam.simulation.ct_geometry import (
    DIRECTIONS, aligned_mask, angular_direction, get_ct_rotation, mask_properties, read_image_geometry,
    transformed_bounds,
)
from minibeam.simulation.collimation import settings as collimator_settings
from minibeam.simulation.egs_machine import APPLICATORS_MM
from minibeam.simulation.setups import PATTERNS
from .article_profiles import distal_range
from .dose_view import resample
from .metrics import measure


REPO = Path(__file__).resolve().parents[3]
PRESETS = {
    'open-app100': 'Open field · 9 MeV · APP100',
    'minibeam-11mc': 'Minibeam · 23 slits · 11MC',
}
DEFAULT_CT_SPACING_MM = .5
DEFAULT_WATER_SPACING_MM = (.25, .25, 1.)
UNITS = 'Relative dose (water reference ROI maximum = 1)'
MAX_GRID_VOXELS = 128_000_000


def load_columns(path, *names):
    data = np.atleast_1d(np.genfromtxt(path, delimiter=',', names=True))
    x, *values = [data[name] for name in names]
    if (len(x) < 3 or not np.isfinite([x, *values]).all() or np.any(np.diff(x) <= 0)
            or any(np.any(y < 0) or y.max() == 0 for y in values)):
        raise ValueError(f'Expected increasing coordinates and finite nonnegative dose in {path}')
    return (x, *values)


def depth_response(depth, dose):
    # shortcut: the entrance is held to the first measured value and the tail
    # tapers over one sample interval, replace when matched end-point data exist.
    if depth[0] < 0:
        raise ValueError('Calibration depth must be measured from the water entrance')
    knots = np.r_[depth, depth[-1] + (depth[-1] - depth[-2])]
    values = np.r_[dose, 0.] / dose.max()
    if depth[0] > 0:
        knots, values = np.r_[0., knots], np.r_[values[0], values]
    curve = PchipInterpolator(knots, values, extrapolate=False)
    return lambda values: np.nan_to_num(curve(values), nan=0.)


def open_profile(radius, parameters):
    edge, width, halo, halo_sigma = parameters
    return ndtr((edge - radius) / width) + halo * np.exp(-.5 * (radius / halo_sigma)**2)


SLITS = PATTERNS['slits23_1_1']
LATERAL_DEPTH = np.linspace(1., 8., 57)


def aperture_settings(preset, mode=None, diameter=None, pattern=None, jaws=None, angle=0.):
    """Resolve the fitted aperture or a compatible nominal beam shape."""
    minibeam = preset == 'minibeam-11mc'
    mode = mode or ('template' if minibeam else 'open')
    if (mode == 'template') != minibeam:
        raise ValueError('Use the 11MC calibration for minibeam templates and APP100 for open or rectangular fields')
    diameter = diameter if diameter is not None else (10 if pattern == 'slits5' else 70 if minibeam else 100)
    if diameter not in APPLICATORS_MM:
        raise ValueError(f'Choose an applicator diameter from {APPLICATORS_MM} mm')
    if mode == 'template' and pattern is None:
        pattern = 'slits5' if diameter == 10 else 'slits23_1_1'
    if pattern and mode != 'template' or jaws is not None and mode != 'jaws':
        raise ValueError('Choose the matching field shape for template or rectangular limits')
    return collimator_settings(diameter, mode, pattern, angle_deg=angle,
                               positions_mm=jaws if jaws is not None else (-5., 5., -5., 5.))


def slit_response(x, sigma, centres, width):
    delta = np.asarray(x)[..., None] - centres
    return (ndtr((delta + width / 2) / sigma) - ndtr((delta - width / 2) / sigma)).sum(axis=-1)


def minibeam_components(x, y, depth, parameters, pattern=SLITS):
    initial, scatter, halo, radius, projected_pitch = parameters
    sigma = np.hypot(initial, scatter * depth)
    offsets = np.arange(pattern.count) - (pattern.count - 1) / 2
    pitch = pattern.pitch_mm * (projected_pitch / SLITS.pitch_mm)
    along_x = slit_response(x, sigma, offsets * pitch, pattern.width_mm)
    along_y = slit_response(y, sigma, np.array([0.]), pattern.length_mm)
    return along_x, along_y, halo, radius


def minibeam_profile(x, depth, parameters, y_bounds):
    # Sample the same transverse averaging band used by the reference export.
    y = np.linspace(*y_bounds, 81)
    along_x, along_y, halo, radius = minibeam_components(x, y, depth, parameters)
    envelope_y = np.exp(-.5 * (y / radius)**2)
    return np.exp(-.5 * (x / radius)**2) * (
        along_x * trapezoid(along_y * envelope_y, y) + halo * trapezoid(envelope_y, y)
    ) / (y[-1] - y[0])


def unit_peak(values):
    return values / values.max()


def fit_preset(name, repo=REPO):
    """Fit the selected reference and record the calibration and its support."""
    repo = Path(repo)
    if name == 'open-app100':
        pdd = repo / 'data/reference/flashdiamond-PDD9MeV.csv'
        profile = repo / 'data/reference/flashdiamond-profile9-app100.csv'
        provenance = pdd.with_suffix('.json')
        depth, dose = load_columns(pdd, 'depth_mm', 'relative_dose')
        x, measured = load_columns(profile, 'position_mm', 'relative_dose')
        r, measured = abs(x), unit_peak(measured)

        def residual(parameters):
            return open_profile(r, parameters) / open_profile(0., parameters) - measured

        def open_fit(selected):
            return least_squares(lambda p: residual(p)[selected], [50., 3., .15, 35.],
                                 bounds=([30., .2, 0., 5.], [65., 15., .4, 200.]))

        fit = open_fit(slice(None))
        opposite_half = np.empty_like(measured)
        for half in (x <= 0, x > 0):
            held_fit = open_fit(half)
            if not held_fit.success:
                raise RuntimeError(f'Open profile half-scan fit did not converge: {held_fit.message}')
            opposite_half[~half] = residual(held_fit.x)[~half]
        report = dict(energy_MeV=9, applicator_mm=100, field='open',
                      pdd_quantity='FlashDiamond relative depth dose, corrected physical depth',
                      applicator_provenance='APP100 selected for PDD; workbook PDD tab does not state the applicator',
                      lateral_fit_parameters=dict(zip(('edge_mm', 'width_mm', 'halo_weight', 'halo_sigma_mm'),
                                                       fit.x.tolist())),
                      profile_rmse_pp=float(np.sqrt(np.mean(fit.fun**2)) * 100),
                      opposite_half_profile_rmse_pp=float(np.sqrt(np.mean(opposite_half**2)) * 100),
                      lateral_support='Measured APP100 profile at R100, radial and fixed with depth',
                      inputs=[fingerprint(path) for path in (pdd, provenance, profile)])
    elif name == 'minibeam-11mc':
        folder = repo / 'export/11MC'
        pdd = folder / 'depth_dose_roi.csv'
        depth, dose, _ = load_columns(pdd, 'depth_from_entrance_mm', 'central_roi_dose_Gy', 'profile_field_dose_Gy')
        profile_paths = [folder / f'profile_{i:02}_depth_{i}mm.csv' for i in range(1, 9)]
        profiles = [load_columns(path, 'position_mm', 'dose_Gy') for path in profile_paths]

        def residual(parameters, index):
            x, measured = profiles[index]
            predicted = minibeam_profile(x, index + 1, parameters, (-2., 2.))
            return unit_peak(predicted) - unit_peak(measured)

        held_out = 3
        fit = least_squares(lambda p: np.concatenate([residual(p, i) for i in range(8) if i != held_out]),
                            [.2, .12, .025, 20., SLITS.pitch_mm],
                            bounds=([.02, .01, 0., 5., 1.95], [1., .5, .3, 100., 2.1]))
        x, measured = profiles[held_out]
        predicted = minibeam_profile(x, held_out + 1, fit.x, (-2., 2.))
        held_out_metrics = {}
        for label, values in (('reference', measured), ('model', predicted)):
            roi = abs(x) <= 15.
            metrics = measure(x[roi], values[roi], SLITS.pitch_mm, valley_window_mm=.2)
            widths = [width for width in metrics['fwhm_above_local_baseline_mm'] if width is not None]
            held_out_metrics[label] = dict(pvdr=metrics['pvdr_window'],
                                           mean_fwhm_mm=float(np.mean(widths)) if widths else None)
        centre = np.linspace(-.5, .5, 41)
        measured_centre = np.interp(held_out + 1, depth, dose)
        predicted_centre = trapezoid(minibeam_profile(centre, held_out + 1, fit.x, (-.5, .5)), centre)
        report = dict(field='slits23_1_1', nominal_pitch_mm=SLITS.pitch_mm,
                      calibration='Saved 11MC water export, 23 peaks at 2 mm pitch; nominal energy unverified',
                      pdd_quantity='Mean dose in a central 1 × 1 mm water ROI',
                      lateral_fit_parameters=dict(zip(('entrance_sigma_mm', 'sigma_growth_per_mm',
                                                       'halo_weight', 'envelope_sigma_mm', 'projected_pitch_mm'),
                                                       fit.x.tolist())),
                      profile_rmse_pp=float(np.sqrt(np.mean(fit.fun**2)) * 100),
                      held_out_profile_depth_mm=held_out + 1,
                      held_out_profile_rmse_pp=float(np.sqrt(np.mean(residual(fit.x, held_out)**2)) * 100),
                      held_out_profile_roi_mm=[-15., 15.],
                      held_out_profile_metrics=held_out_metrics,
                      held_out_field_mean_to_central_roi=dict(reference=float(measured.mean() / measured_centre),
                                                              model=float(predicted.mean() / predicted_centre)),
                      lateral_support='Fitted over 1–8 mm; the spread is held at these endpoints outside that interval',
                      inputs=[fingerprint(path) for path in (pdd, pdd.with_suffix('.json'), *profile_paths)])
    else:
        raise ValueError(f'Unknown analytical dose preset: {name}')
    if not fit.success:
        raise RuntimeError(f'Analytical calibration did not converge: {fit.message}')
    report.update(preset=name, measured_depth_range_mm=[float(depth[0]), float(depth[-1])],
                  depth_at_maximum_mm=float(depth[dose.argmax()]), distal_r80_mm=distal_range(depth, dose, .8),
                  depth_endpoint_policy='Hold first value to entrance; taper to zero over one final sample interval')
    return fit.x, depth_response(depth, dose), report


def lateral_response(preset, parameters, x, y, aperture=None):
    x, y = np.asarray(x), np.asarray(y)
    if preset == 'open-app100':
        diameter = aperture['applicator_mm'] if aperture else 100.
        r = np.hypot(x[None, :], y[:, None]) * (100. / diameter)
        shape = open_profile(r, parameters) / open_profile(0., parameters)
        if aperture and aperture.get('jaws'):
            lo_x, hi_x, lo_y, hi_y = aperture['jaws']['positions_mm']
            _, width, _, _ = parameters
            across = slit_response(x, width, np.array([(lo_x + hi_x) / 2]), hi_x - lo_x)
            along = slit_response(y, width, np.array([(lo_y + hi_y) / 2]), hi_y - lo_y)
            shape *= along[:, None] * across[None, :]
        return lambda depth: shape

    pattern = PATTERNS[aperture['pattern']] if aperture else SLITS
    components = [minibeam_components(x, y, depth, parameters, pattern) for depth in LATERAL_DEPTH]
    x_table = np.stack([item[0] for item in components])
    y_table = np.stack([item[1] for item in components])
    _, _, halo, radius = components[0]
    sample = np.linspace(-.5, .5, 41)
    normalizers = np.array([trapezoid(minibeam_profile(sample, depth, parameters, (-.5, .5)), sample)
                            for depth in LATERAL_DEPTH])
    cols, rows = np.arange(x.size)[None, :], np.arange(y.size)[:, None]
    x_delta = np.diff(x_table, axis=0, append=x_table[-1:])
    y_delta = np.diff(y_table, axis=0, append=y_table[-1:])
    normalizer_delta = np.diff(normalizers, append=normalizers[-1])
    span = (pattern.count - 1) * pattern.pitch_mm + pattern.width_mm
    reference_span = (SLITS.count - 1) * SLITS.pitch_mm + SLITS.width_mm
    envelope = np.exp(-.5 * ((x[None, :] * (reference_span / span))**2 +
                            (y[:, None] * (SLITS.length_mm / pattern.length_mm))**2) / radius**2)
    if aperture and np.hypot(span, pattern.length_mm) > aperture['applicator_mm']:
        edge = aperture['applicator_mm'] / 2 - np.hypot(x[None, :], y[:, None])
        envelope *= ndtr(edge / parameters[0])

    def lateral(depth):
        index = (np.clip(depth, LATERAL_DEPTH[0], LATERAL_DEPTH[-1]) - LATERAL_DEPTH[0]) / (LATERAL_DEPTH[1] - LATERAL_DEPTH[0])
        lower = np.asarray(index, dtype=np.intp)
        fraction = index - lower
        u = x_table[lower, cols] + fraction * x_delta[lower, cols]
        v = y_table[lower, rows] + fraction * y_delta[lower, rows]
        return envelope * (u * v + halo) / (normalizers[lower] + fraction * normalizer_delta[lower])
    return lateral


def grid_size(extent, spacing):
    extent, spacing = np.asarray(extent, dtype=float), np.asarray(spacing, dtype=float)
    if spacing.shape != (3,) or not np.isfinite([*extent, *spacing]).all() or np.any(spacing <= 0) or np.any(extent <= 0):
        raise ValueError('Image extent and dose spacing require three finite positive dimensions')
    size = np.maximum(1, np.ceil(extent / spacing - 1e-9))
    if np.prod(size) > MAX_GRID_VOXELS:
        raise ValueError('Analytical dose grid is too large. Choose a coarser dose spacing.')
    return size.astype(int), extent / size


def image_grid(size, spacing, origin, direction, pixel=sitk.sitkUInt8):
    image = sitk.Image(np.asarray(size).tolist(), pixel)
    image.SetSpacing(np.asarray(spacing).tolist())
    image.SetOrigin(np.asarray(origin).tolist())
    image.SetDirection(np.ravel(direction).tolist())
    return image


def hu_density_converter(dtype):
    """Reuse the GE16 interpolation for both dense and on-demand CT samples."""
    water = ge_density(0.)
    if np.issubdtype(dtype, np.integer):
        limits = np.iinfo(dtype)
        low, high = max(-1000, int(limits.min)), min(3000, int(limits.max))
        lookup = (ge_density(np.arange(-1000, 3001)) / water).astype(np.float32)
        return lambda values: lookup[np.clip(values, low, high).astype(np.int32) + 1000]
    return lambda values: (ge_density(np.clip(values, -1000, 3000)) / water).astype(np.float32)


def ct_density(ct):
    if ct.GetNumberOfComponentsPerPixel() != 1:
        raise ValueError('Analytical CT dose requires a scalar HU image')
    hu = sitk.GetArrayViewFromImage(ct)
    convert = hu_density_converter(hu.dtype)
    density = np.empty(hu.shape, dtype=np.float32)
    for start in range(0, hu.shape[0], 16):
        density[start:start + 16] = convert(hu[start:start + 16])
    image = sitk.GetImageFromArray(density)
    image.CopyInformation(ct)
    return image


def ct_ray_sampler(ct, origin, step, basis, size):
    """Interpolate native voxel densities without allocating a full float CT."""
    hu = sitk.GetArrayViewFromImage(ct)
    convert = hu_density_converter(hu.dtype)
    direction = np.array(ct.GetDirection()).reshape(3, 3)
    physical_to_index = np.linalg.inv(direction) / np.array(ct.GetSpacing())[:, None]
    offset = physical_to_index @ (origin - np.array(ct.GetOrigin()))
    transform = (physical_to_index @ basis.T) * step
    base = (offset[:, None, None]
            + transform[:, 0, None, None] * np.arange(size[0])[None, None, :]
            + transform[:, 1, None, None] * np.arange(size[1])[None, :, None])
    limit = np.asarray(ct.GetSize())[:, None, None] - 1

    def sample(index):
        points = base + index * transform[:, 2, None, None]
        inside = ((points >= -.5) & (points < limit + .5)).all(axis=0)
        # SimpleITK linear interpolation extends edge centres to their voxel faces.
        np.clip(points, 0., limit, out=points)
        lower = points.astype(np.intp)
        upper = np.minimum(lower + 1, limit)
        dx, dy, dz = points - lower
        x0, y0, z0 = lower
        x1, y1, z1 = upper

        def at_xy(y, z):
            a, b = convert(hu[z, y, x0]), convert(hu[z, y, x1])
            return a + (b.astype(float) - a) * dx

        near = at_xy(y0, z0) * (1. - dy) + at_xy(y1, z0) * dy
        far = at_xy(y0, z1) * (1. - dy) + at_xy(y1, z1) * dy
        return np.where(inside, near + (far - near) * dz, 0.).astype(np.float32)

    return sample


def calculate(medium, scoring, target, basis, preset, parameters, response, *, hounsfield=False, water=False,
              aperture=None, fermi_model=None):
    """Calculate dose on a beam-aligned grid and return it in scoring coordinates."""
    native = read_image_geometry(medium)
    if hounsfield and medium.GetNumberOfComponentsPerPixel() != 1:
        raise ValueError('Analytical CT dose requires a scalar HU image')
    direction = native['direction']
    centre = np.asarray(medium.TransformContinuousIndexToPhysicalPoint(((native['size'] - 1) / 2).tolist()))
    low, high = transformed_bounds(basis @ (centre - target), basis @ direction, native['extent'])
    score_spacing = np.asarray(scoring.GetSpacing())
    projected = 1. / np.linalg.norm(np.asarray(scoring.GetDirection()).reshape(3, 3).T @ basis.T /
                                    score_spacing[:, None], axis=0)
    native_longitudinal = 1. / np.linalg.norm(direction.T @ basis[2] / native['spacing'])
    projected[2] = min(projected[2], native_longitudinal)
    size, step = grid_size(high - low, projected)
    x, y, z = [start + (np.arange(n) + .5) * s for start, n, s in zip(low, size, step)]
    origin = np.asarray(target) + basis.T @ [x[0], y[0], z[0]]
    aligned = (list(size) == list(medium.GetSize()) and np.allclose(step, medium.GetSpacing(), rtol=0, atol=1e-8)
               and np.allclose(origin, medium.GetOrigin(), rtol=0, atol=1e-8)
               and np.allclose(basis.T, direction, rtol=0, atol=1e-8))
    output = np.empty(tuple(size[::-1]), dtype=np.float32)
    ct_fermi = hounsfield and fermi_model is not None
    if fermi_model is None:
        lateral = lateral_response(preset, parameters, x, y, aperture)
    elif not ct_fermi:
        from .fermi_eyges import water_lateral_factory
        lateral = water_lateral_factory(fermi_model, aperture)(x, y)
    if ct_fermi:
        from .fermi_eyges_ct import transport
        transport(output, medium, origin, step, basis, x, y, fermi_model, aperture, response, aligned=aligned)
    elif water and aligned:
        for k in range(len(z)):
            depth = (k + .5) * step[2]
            output[k] = response(depth) * lateral(depth)
    else:
        # Each trilinear ray point uses at most eight native voxels.
        sparse_ct = (hounsfield and output.size * 8 < np.prod(native['size'])
                     and np.issubdtype(sitk.GetArrayViewFromImage(medium).dtype, np.integer))
        if sparse_ct:
            sample = ct_ray_sampler(medium, origin, step, basis, size)
        else:
            density = medium + 1 if water else medium
            if hounsfield:
                density = ct_density(medium)
            if aligned:
                sample = sitk.GetArrayViewFromImage(density).__getitem__
            else:
                plane = image_grid([*size[:2], 1], step, origin, basis.T)

                def sample(index):
                    plane.SetOrigin((origin + (z[index] - z[0]) * basis[2]).tolist())
                    return sitk.GetArrayFromImage(resample(density, plane))[0]

        traversed = np.zeros(output.shape[1:], dtype=np.float32)
        for k in range(len(z)):
            path = sample(k) * step[2]
            depth = traversed + path / 2
            output[k] = response(depth) * lateral(depth)
            traversed += path
    result = sitk.GetImageFromArray(output)
    result.SetOrigin(origin.tolist())
    result.SetSpacing(step.tolist())
    result.SetDirection(basis.T.ravel().tolist())
    if (result.GetSize() == scoring.GetSize()
            and np.allclose(result.GetSpacing(), scoring.GetSpacing(), rtol=0, atol=1e-8)
            and np.allclose(result.GetOrigin(), scoring.GetOrigin(), rtol=0, atol=1e-8)
            and np.allclose(result.GetDirection(), scoring.GetDirection(), rtol=0, atol=1e-8)):
        result.CopyInformation(scoring)
    else:
        result = resample(result, scoring)
    return result, dict(beam_grid_size=size.tolist(), beam_spacing_mm=step.tolist())


def add_arguments(parser):
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--preset', choices=tuple(PRESETS))
    source.add_argument('--fermi-eyges-calibration', type=Path,
                        help='A fitted APP70 model JSON from fit-ef-fields, for water or CT transport')
    parser.add_argument('--ct', type=Path, help='CT volume or DICOM series folder; omit for water')
    parser.add_argument('--ct-series-id')
    parser.add_argument('--body-mask', type=Path)
    parser.add_argument('--target-mask', type=Path)
    parser.add_argument('--structures', type=Path, help='Aligned masks folder or structures.json')
    parser.add_argument('--water-size-mm', type=float, nargs=3, default=(120., 120., 70.))
    parser.add_argument('--spacing-mm', type=float, nargs=3,
                        help='Dose voxel sizes; defaults target 0.5 mm on fine CT axes or 0.25 × 0.25 × 1 mm in water')
    parser.add_argument('--beam-direction', choices=tuple(DIRECTIONS))
    parser.add_argument('--beam-vector', type=float, nargs=3)
    parser.add_argument('--gantry-angle-deg', type=float)
    parser.add_argument('--couch-angle-deg', type=float, default=0.)
    parser.add_argument('--beam-target-mm', type=float, nargs=3)
    parser.add_argument('--collimator-angle-deg', type=float, default=0.)
    parser.add_argument('--field-mode', choices=('open', 'jaws', 'template'))
    parser.add_argument('--applicator-mm', type=int, choices=APPLICATORS_MM)
    parser.add_argument('--pattern', choices=tuple(key for key in PATTERNS if PATTERNS[key] is not None))
    parser.add_argument('--jaw-positions-mm', type=float, nargs=4, metavar=('XMIN', 'XMAX', 'YMIN', 'YMAX'))
    parser.add_argument('--repo', type=Path, default=REPO)
    parser.add_argument('--output', type=Path, required=True)


def main(args):
    if args.beam_vector is not None and args.gantry_angle_deg is not None:
        raise ValueError('Choose beam vector or gantry and couch angles')
    ct = args.ct is not None
    fermi_path = args.fermi_eyges_calibration
    beam_direction = args.beam_direction or ('+y' if ct else '+z')
    beam_vector = args.beam_vector if args.gantry_angle_deg is None else angular_direction(args.gantry_angle_deg, args.couch_angle_deg)
    basis = get_ct_rotation(beam_direction, np.eye(3), beam_vector)
    preset, diameter = args.preset, args.applicator_mm
    if fermi_path is not None:
        if diameter not in (None, 70):
            raise ValueError('This Fermi–Eyges calibration uses the 70 mm applicator')
        diameter = 70
        preset = 'minibeam-11mc' if args.field_mode == 'template' or args.pattern else 'open-app100'
    aperture = aperture_settings(preset, args.field_mode, diameter, args.pattern,
                                 args.jaw_positions_mm, args.collimator_angle_deg)
    angle = np.radians(args.collimator_angle_deg)
    c, s = np.cos(angle), np.sin(angle)
    basis = np.array([[c, s, 0.], [-s, c, 0.], [0., 0., 1.]]) @ basis

    model = None
    if fermi_path is None:
        parameters, response, calibration = fit_preset(preset, args.repo)
        title = PRESETS[preset]
    else:
        from .fermi_eyges import FermiEygesWater
        model = FermiEygesWater.load(fermi_path)
        parameters, response = None, model.depth_curve()
        title = 'Fermi–Eyges · APP70 · ' + fermi_path.stem
        calibration = dict(preset='fermi-eyges-water', label=title, inputs=[fingerprint(fermi_path)],
                           distal_r80_mm=distal_range(np.asarray(model.depth_mm), np.asarray(model.open_pdd), .8),
                           depth_at_maximum_mm=model.depth_mm[int(np.argmax(model.open_pdd))])
    units = UNITS if fermi_path is None else 'Relative dose (APP70 open reference maximum = 1)'
    metadata = dict(schema_version=1, kind='analytical_dose', target_kind='ct' if ct else 'water', dose_units=units,
                    dose_frame='native CT' if ct else 'native water', calibration=calibration, aperture=aperture,
                    calculation_implementation=fingerprint(__file__))
    body = None
    if ct:
        anatomy, ct_input = load_ct(args.ct, args.ct_series_id)
        geometry = read_image_geometry(anatomy)
        spacing = args.spacing_mm if args.spacing_mm is not None else np.maximum(geometry['spacing'], DEFAULT_CT_SPACING_MM)
        size, step = grid_size(geometry['extent'], spacing)
        origin = np.asarray(anatomy.GetOrigin()) + geometry['direction'] @ ((step - geometry['spacing']) / 2)
        scoring = image_grid(size, step, origin, geometry['direction'])
        metadata.update(ct=ct_input, density_calibration=fingerprint(ANCHORS))
        if model is not None:
            from . import fermi_eyges_ct
            metadata['transport'] = dict(method='fermi-eyges-ct', implementation=fingerprint(fermi_eyges_ct.__file__),
                                         material_mapping='GE16 with air, water and cortical bone composition anchors',
                                         dose_quantity='relative dose to medium')
        metadata['geometry_inputs'] = {key: str(path.resolve()) for key, path in (
            ('body_mask', args.body_mask), ('target_mask', args.target_mask), ('structures', args.structures)) if path}
        if args.body_mask:
            body = sitk.ReadImage(str(args.body_mask))
            aligned_mask(anatomy, body, 'Body')
            if body.GetNumberOfComponentsPerPixel() != 1 or not any(np.any(row > 0) for row in sitk.GetArrayViewFromImage(body)):
                raise ValueError('Body mask must be scalar and nonempty')
        target = args.beam_target_mm
        if args.target_mask:
            target_info = mask_properties(anatomy, sitk.ReadImage(str(args.target_mask)), 'Target')
            if target is None:
                target = target_info['centroid_mm']
    else:
        if args.body_mask or args.target_mask or args.structures or args.ct_series_id:
            raise ValueError('CT and structure inputs require a CT volume')
        size, step = grid_size(args.water_size_mm, args.spacing_mm or DEFAULT_WATER_SPACING_MM)
        origin = (step - [args.water_size_mm[0], args.water_size_mm[1], 0.]) / 2
        scoring = image_grid(size, step, origin, np.eye(3))
        target = args.beam_target_mm
    if target is None:
        target = scoring.TransformContinuousIndexToPhysicalPoint(((size - 1) / 2).tolist())
    if not np.isfinite(target).all():
        raise ValueError('Beam isocentre must be finite')
    target_index = np.asarray(scoring.TransformPhysicalPointToContinuousIndex(target))
    if np.any(target_index < -.5 - 1e-7) or np.any(target_index > size - .5 + 1e-7):
        raise ValueError('Beam isocentre must lie inside the target volume')

    output = args.output.expanduser().resolve()
    output.mkdir(parents=True, exist_ok=False)
    report = output / 'run.json'
    metadata.update(status='running', beam_target_mm=list(target),
                    beam_native_physical_direction=basis[2].tolist(), beam_basis=basis.tolist(),
                    collimator_angle_deg=args.collimator_angle_deg,
                    scoring_grid=dict(size=size.tolist(), spacing_mm=step.tolist(),
                                      origin_mm=list(scoring.GetOrigin()), direction=list(scoring.GetDirection())))
    write_json(report, metadata)
    print(f'Calculating {title} on {tuple(size)} dose voxels', flush=True)
    name = 'analytical_dose.mha'
    temporary = output / ('.' + name)
    try:
        if args.structures:
            path = args.structures
            if path.suffix.lower() == '.dcm' and path.is_file():
                path = convert_rtstruct(path, anatomy, output / 'structures')
            metadata['structures'] = structure_definitions(path)
        if body is not None:
            entries = [e for e in metadata.get('structures', []) if e['name'].strip().casefold() != 'body']
            metadata['structures'] = [dict(name='Body', path=str(args.body_mask.resolve()), color='#9aa5b4'), *entries]
        if args.target_mask:
            path = args.target_mask.resolve()
            entries = metadata.setdefault('structures', [])
            if all(Path(entry['path']).resolve() != path for entry in entries):
                label = path.name if any(entry['name'] == 'Target' for entry in entries) else 'Target'
                entries.append(dict(name=label, path=str(path), color='#f574c6'))
        medium = anatomy if ct else scoring
        dose, grid = calculate(medium, scoring, target, basis, preset, parameters, response,
                               hounsfield=ct, water=not ct, aperture=aperture, fermi_model=model)
        if body is not None:
            mask = resample(body, scoring, nearest=True, pixel_type=body.GetPixelID())
            dose = sitk.Mask(dose, mask > 0)
        sitk.WriteImage(dose, str(temporary))
        temporary.replace(output / name)
    except Exception as error:
        metadata.update(status='failed', error=str(error))
        write_json(report, metadata)
        raise
    finally:
        temporary.unlink(missing_ok=True)
    metadata.update(status='complete', dose_filename=name, **grid)
    notes = []
    reference_aperture = ((aperture['mode'] == 'open' and aperture['applicator_mm'] == 100) or
                         aperture['pattern'] == 'slits23_1_1')
    if fermi_path is not None:
        notes.append('APP70 Fermi–Eyges research model fitted to open and rectangular fields in water.')
        if ct:
            notes.append('CT pencil beams use separate stopping and scattering histories along straight rays and '
                         'estimate relative dose to medium. Air, soft tissue, and bone are approximate HU mixtures. '
                         'Heterogeneous dose has yet to be validated against measurements.')
        if aperture['mode'] == 'template':
            notes.append('The slit field is an extrapolation from measured open and rectangular fields.')
    else:
        if ct:
            notes.append('CT density scales water depth. Lateral scatter follows the water fit.')
        if not reference_aperture:
            notes.append('Aperture is a geometric adaptation of the water calibration. Output factors and scatter for this aperture are unverified.')
    if preset == 'minibeam-11mc' and grid['beam_spacing_mm'][0] > .5:
        notes.append('Dose spacing across the slits exceeds 0.5 mm and may under-resolve the 1 mm slits.')
    metadata['analytical_notes'] = notes
    write_json(report, metadata)
    print(f'Completed: {output}', flush=True)
