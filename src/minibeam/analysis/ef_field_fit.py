"""Fit and compare the APP70 Fermi–Eyges water model against Campi_EF scans."""

import csv
from dataclasses import asdict, dataclass
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import numpy as np
from scipy.optimize import least_squares

from .article_profiles import distal_range
from .fermi_eyges import FermiEygesWater


DEPTH_OFFSET_MM = 3.32
HOLDOUT = {'2x5', '3x3'}
CAMPAIGNS = ('7mev-july', '9mev-april', '9mev-july')
FIELD = re.compile(r'(\d+)x(\d+)')
DEFAULT_MEASUREMENTS = Path('data/Campi_EF')


@dataclass
class Scan:
    campaign: str
    field: str
    opening: tuple | None
    axis: str
    depth_mm: float | None
    coordinate: np.ndarray
    reading: np.ndarray
    source: Path
    centre_mm: float = 0.


def scan_blocks(path):
    metadata = None
    rows = None
    for line in path.read_text(encoding='utf-8-sig', errors='replace').splitlines():
        line = line.strip()
        if line.startswith('BEGIN_SCAN ') or line.startswith('BEGIN_SCAN\t'):
            metadata = {}
        elif line == 'BEGIN_DATA':
            rows = []
        elif line == 'END_DATA' and rows is not None:
            yield metadata, np.asarray(rows, dtype=float)
            rows = None
        elif rows is not None and line:
            rows.append([float(value) for value in line.split()])
        elif metadata is not None and '=' in line:
            key, value = line.split('=', 1)
            metadata[key.strip()] = value.strip()


def crossings(coordinate, profile):
    above = np.flatnonzero(profile >= .5 * profile.max())
    if not above.size:
        return None
    first, last = above[[0, -1]]
    if first == 0 or last == profile.size - 1:
        return None
    left = np.interp(.5 * profile.max(), profile[first-1:first+1], coordinate[first-1:first+1])
    right = np.interp(.5 * profile.max(), profile[last:last+2][::-1], coordinate[last:last+2][::-1])
    return left, right


def classify(path):
    if path.parts[0] == 'Shaper_9MeV':
        campaign = '9mev-april'
        key = next((FIELD.fullmatch(part) for part in path.parent.parts if FIELD.fullmatch(part)), None)
        if key is None and len(path.parts) > 2:
            key = FIELD.search(path.stem)
    elif path.parts[0] == 'Shaper7MeV+diagonali':
        energy = re.search(r'[79](?=MeV)', path.stem)
        if energy is None:
            raise ValueError(f'Cannot infer the acquisition energy from {path}')
        campaign = energy.group() + 'mev-july'
        key = FIELD.match(path.stem) if path.parts[1] == 'Shaper varie' else None
    else:
        return None
    if key is None:
        if len(path.parts) > 2 and path.parts[1] != 'Shaper open':
            raise ValueError(f'Cannot identify the aperture in {path}')
        return campaign, 'open', None
    dims = tuple(int(n)*10 for n in key.groups())
    if campaign.endswith('july'):
        dims = dims[::-1]
    return campaign, key.group(), dims


def read_campaigns(root):
    root = Path(root)
    scans, omitted, seen = [], [], set()
    for file in sorted(root.rglob('*.mcc')):
        if file.name.startswith('._'):
            continue
        path = file.relative_to(root)
        identity = classify(path)
        if identity is None:
            continue
        campaign, field, opening = identity
        for scan_number, (header, data) in enumerate(scan_blocks(file), 1):
            label = f'{path} scan {scan_number}'
            if (data.ndim != 2 or data.shape[0] < 6 or data.shape[1] not in (2, 3) or
                    not np.isfinite(data).all()):
                omitted.append({'source': label, 'reason': 'Incomplete or nonnumeric scan'})
                continue
            if header.get('MEAS_MEDIUM') != 'WATER':
                omitted.append({'source': label, 'reason': 'Expected a water measurement'})
                continue
            coordinate, reading = data[:, 0], data[:, 1].copy()
            if header.get('MEAS_PRESET') == 'REFERENCE_DOSEMETER' and data.shape[1] == 3:
                reference = data[:, 2]
                typical = np.median(reference)
                valid = (reference > 0) & (np.abs(reference - typical) <= .2 * typical)
                if not valid.all():
                    omitted.append({'source': label, 'reason': 'Reference channel differs by more than 20% from its scan median',
                                    'scanner_coordinates_mm': coordinate[~valid].tolist()})
                if int(valid.sum()) < 6:
                    continue
                coordinate, reading = coordinate[valid], reading[valid] / reference[valid]
            order = np.argsort(coordinate)
            coordinate, reading = coordinate[order], np.maximum(0., reading[order])
            if np.any(np.diff(coordinate) <= 0) or reading.max() <= 0:
                omitted.append({'source': label, 'reason': 'Invalid scan coordinates or signal'})
                continue
            direction = header.get('SCAN_CURVETYPE')
            depth = None
            if direction == 'PDD':
                axis = 'depth'
                coordinate = coordinate + DEPTH_OFFSET_MM
            elif direction in ('INPLANE_PROFILE', 'CROSSPLANE_PROFILE'):
                axis = 'diagonal' if header.get('SCAN_DIAGONAL') == 'FIRST_DIAGONAL' else (
                    'x' if direction == 'INPLANE_PROFILE' else 'y')
                depth = float(header['SCAN_DEPTH']) + DEPTH_OFFSET_MM
            else:
                omitted.append({'source': label, 'reason': 'Unsupported scan direction'})
                continue
            digest = (campaign, axis, depth, coordinate.tobytes(), reading.tobytes())
            if digest in seen:
                omitted.append({'source': label, 'reason': 'Duplicate curve export'})
                continue
            seen.add(digest)
            centre = (crossings(coordinate, reading) if axis != 'depth' else None)
            centre = float(np.mean(centre)) if centre is not None else 0.
            scans.append(Scan(campaign, field, opening, axis, depth, coordinate, reading / reading.max(), path, centre))
    return scans, omitted


def curve_prediction(model, scan, *, registered=True, coordinate=None):
    raw = scan.coordinate if coordinate is None else coordinate
    t = raw - scan.centre_mm if registered and scan.axis != 'depth' else raw
    if scan.axis == 'depth':
        return model.dose(0., 0., t, scan.opening)
    if scan.axis == 'diagonal':
        x = y = t / np.sqrt(2)
    else:
        x, y = (t, 0.) if scan.axis == 'x' else (0., t)
    return model.lateral(x, y, scan.depth_mm, scan.opening)


def normalized(prediction):
    return prediction / max(float(np.max(prediction)), 1e-30)


def fit_campaign(scans, distal_reference=None):
    open_depths = [scan for scan in scans if scan.field == 'open' and scan.axis == 'depth']
    if len(open_depths) != 1:
        raise ValueError('Expected one APP70 open depth scan per session')
    pdd = open_depths[0]
    r50 = distal_range(pdd.coordinate, pdd.reading, .5)
    if r50 is None:
        raise ValueError('Open-field PDD does not cover its distal R50')
    source = tuple(pdd.coordinate.tolist()), tuple(pdd.reading.tolist()), r50
    training = [scan for scan in scans if scan is not pdd and scan.field not in HOLDOUT]
    initial = np.array([36., 2.8, .02, .08, 1., 1., .04, 12.])
    lower = np.array([30., .2, 0., 0., .8, .8, 0., 3.])
    upper = np.array([43., 8., .18, 3., 1.25, 1.25, .35, 35.])
    varied = np.ones(initial.size, dtype=bool)
    if distal_reference is not None:
        # July 9 MeV has only square diagonals for the shaper and no shaped PDD.
        initial[3] = distal_reference.distal_power_rad2_per_mm
        varied[[3, 5]] = False

    def build(varied_params):
        params = initial.copy()
        params[varied] = varied_params
        if distal_reference is not None:
            params[5] = params[4]
        return FermiEygesWater(*source, *params.tolist())

    def residual(params):
        model = build(params)
        return np.concatenate([(normalized(curve_prediction(model, scan)) - scan.reading) / np.sqrt(scan.reading.size)
                               for scan in training])

    fit = least_squares(residual, initial[varied], bounds=(lower[varied], upper[varied]), x_scale='jac', max_nfev=180)
    if not fit.success:
        raise RuntimeError(f'{pdd.campaign}: {fit.message}')
    return build(fit.x)


def evaluate(model, scan):
    prediction = normalized(curve_prediction(model, scan))
    raw = normalized(curve_prediction(model, scan, registered=False))
    if scan.axis == 'depth':
        measured_feature = distal_range(scan.coordinate, scan.reading, .5)
        predicted_feature = distal_range(scan.coordinate, prediction, .5)
        feature = 'R50'
    else:
        measured_edge = crossings(scan.coordinate, scan.reading)
        predicted_edge = crossings(scan.coordinate, prediction)
        measured_feature = float(np.ptp(measured_edge)) if measured_edge is not None else None
        predicted_feature = float(np.ptp(predicted_edge)) if predicted_edge is not None else None
        feature = 'FWHM'
    return dict(campaign=scan.campaign, field=scan.field, axis=scan.axis, physical_depth_mm=scan.depth_mm,
                source=str(scan.source), group='held-out' if scan.field in HOLDOUT else
                'depth calibration' if scan.field == 'open' and scan.axis == 'depth' else 'fit',
                scan_centre_mm=scan.centre_mm, rmse_pp=float(100*np.sqrt(np.mean((prediction - scan.reading)**2))),
                raw_rmse_pp=float(100*np.sqrt(np.mean((raw - scan.reading)**2))), feature=feature,
                measured_mm=measured_feature, predicted_mm=predicted_feature,
                error_mm=predicted_feature-measured_feature if measured_feature is not None and predicted_feature is not None else None)


def output_factors(workbook, model):
    """Read the April 1.6wp replicate table without configuring an XLSX dependency."""
    with ZipFile(workbook) as archive:
        strings = [''.join(t.text or '' for t in word.findall('.//{*}t')) for word in
                   ET.fromstring(archive.read('xl/sharedStrings.xml')).findall('{*}si')]
        cells = {}
        sheet = ET.fromstring(archive.read('xl/worksheets/sheet1.xml'))
        for cell in sheet.findall('.//{*}c'):
            value = cell.find('{*}v')
            if value is not None:
                column, row = re.fullmatch(r'([A-Z])(\d+)', cell.get('r')).groups()
                cells[(ord(column), int(row))] = strings[int(value.text)] if cell.get('t') == 's' else float(value.text)
    readings = {}
    for (column, row), label in cells.items():
        if isinstance(label, str) and (field := re.fullmatch(r'campo (\d+)x(\d+)', label)):
            ratios = np.asarray([cells[(column+1, n)] / cells[(column+2, n)] for n in range(row+2, row+5)])
            readings[field.group()[6:]] = ratios
    depth = 9.1 + DEPTH_OFFSET_MM
    model_reference = float(model.lateral(0., 0., depth, (50, 50)))
    measured_reference = float(readings['5x5'].mean())
    rows = []
    for field, ratios in sorted(readings.items()):
        opening = [10*int(side) for side in field.split('x')]
        measured = float(ratios.mean()/measured_reference)
        predicted = float(model.lateral(0., 0., depth, opening))/model_reference
        rows.append(dict(field=field, measured=measured, predicted=predicted, error_pp=100*(predicted-measured),
                         measured_repeat_sd=float(ratios.std(ddof=1)/measured_reference)))
    return rows


def write_plots(output, groups, models, factors):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.figure import Figure

    with PdfPages(output/'field-comparison.pdf') as pdf:
        for campaign, scans in groups.items():
            fields = list(dict.fromkeys(['open', *sorted({scan.field for scan in scans})]))
            for field in fields:
                curves = [scan for scan in scans if scan.field == field]
                figure = Figure(figsize=(11.7, 8.3), layout='constrained')
                FigureCanvasAgg(figure)
                axes = figure.subplots((len(curves)+2)//3, 3, squeeze=False).ravel()
                for ax, scan in zip(axes, curves):
                    ax.plot(scan.coordinate - scan.centre_mm, scan.reading*100, 'o', ms=3, label='Measured')
                    grid = np.linspace(scan.coordinate[0], scan.coordinate[-1], 400)
                    values = curve_prediction(models[campaign], scan, coordinate=grid)
                    ax.plot(grid - scan.centre_mm, values/curve_prediction(models[campaign], scan).max()*100,
                            lw=1.5, label='Fermi–Eyges')
                    depth = '' if scan.depth_mm is None else f' at {scan.depth_mm:.2f} mm'
                    ax.set(xlabel='Depth (mm)' if scan.axis == 'depth' else 'Centred position (mm)',
                           ylabel='Relative dose (%)', title=scan.axis + depth)
                    ax.grid(alpha=.25)
                    ax.legend(fontsize=8)
                for ax in axes[len(curves):]:
                    ax.set_visible(False)
                tag = ' (held out)' if field in HOLDOUT else ''
                figure.suptitle(f'{campaign} · {field}{tag}')
                pdf.savefig(figure)
        if factors:
            figure = Figure(figsize=(10, 5), layout='constrained')
            FigureCanvasAgg(figure)
            ax = figure.subplots()
            fields = [row['field'] for row in factors]
            ax.errorbar(fields, [row['measured'] for row in factors],
                        [row['measured_repeat_sd'] for row in factors], fmt='o', label='FlashDiamond / Markus')
            ax.plot(fields, [row['predicted'] for row in factors], 'x', label='Fermi–Eyges')
            ax.set(xlabel='Jaw opening (cm)', ylabel='Relative output vs 5×5', title='April 9 MeV · build-up')
            ax.grid(alpha=.25)
            ax.legend()
            pdf.savefig(figure)

    figure = Figure(figsize=(12, 6), layout='constrained')
    FigureCanvasAgg(figure)
    axes = figure.subplots(2, 3)
    for column, (campaign, scans) in enumerate(groups.items()):
        for row, axis in enumerate(('depth', 'x')):
            preferred = '2x5' if any(s.field == '2x5' for s in scans) else '3x3'
            scan = next((s for s in scans if s.field == preferred and s.axis == axis), None)
            if scan is None and axis == 'x':
                scan = next((s for s in scans if s.field == preferred and s.axis == 'diagonal'), None)
            if scan is None:
                scan = next(s for s in scans if s.axis == axis and s.field == 'open')
            ax = axes[row, column]
            ax.plot(scan.coordinate - scan.centre_mm, 100*scan.reading, 'o', ms=3, label='Measured')
            grid = np.linspace(scan.coordinate[0], scan.coordinate[-1], 400)
            ax.plot(grid - scan.centre_mm, 100*normalized(curve_prediction(models[campaign], scan, coordinate=grid)),
                    label='Fermi–Eyges')
            ax.set(title=f'{campaign} · {scan.field} · {scan.axis}', ylabel='Relative dose (%)',
                   xlabel='Depth (mm)' if scan.axis == 'depth' else 'Centred position (mm)')
            ax.grid(alpha=.25)
            ax.legend(fontsize=8)
    figure.savefig(output/'field-comparison.png', dpi=160)


def add_arguments(parser):
    parser.add_argument('--measurements', type=Path, default=DEFAULT_MEASUREMENTS)
    parser.add_argument('--output', type=Path, required=True)


def main(args):
    scans, omitted = read_campaigns(args.measurements)
    groups = {name: [scan for scan in scans if scan.campaign == name] for name in CAMPAIGNS}
    if not all(groups.values()):
        raise ValueError('Expected the April 9 MeV and July 7/9 MeV acquisitions under Campi_EF')
    models = {}
    for name, group in groups.items():
        models[name] = fit_campaign(group, models['9mev-april'] if name == '9mev-july' else None)
    rows = [evaluate(models[scan.campaign], scan) for scan in scans]
    output = args.output
    output.mkdir(parents=True, exist_ok=False)
    for name, model in models.items():
        (output/f'{name}.json').write_text(json.dumps(asdict(model), indent=2) + '\n')
    workbook = args.measurements/'Shaper_9MeV'/'Shaper_dose_campo_aperto.xlsx'
    factors = output_factors(workbook, models['9mev-april']) if workbook.is_file() else []
    for name, table in [('curve-metrics.csv', rows), ('relative-output.csv', factors)]:
        if table:
            with (output/name).open('w', newline='') as stream:
                writer = csv.DictWriter(stream, fieldnames=tuple(table[0]))
                writer.writeheader()
                writer.writerows(table)
    with (output/'matched-samples.csv').open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(('source', 'campaign', 'field', 'axis', 'profile_depth_mm', 'coordinate_mm',
                         'measured_pct', 'fermi_eyges_pct'))
        for scan in scans:
            comparison = normalized(curve_prediction(models[scan.campaign], scan))
            for position, measured, predicted in zip(scan.coordinate-scan.centre_mm, scan.reading, comparison):
                writer.writerow((scan.source, scan.campaign, scan.field, scan.axis, scan.depth_mm,
                                 position, 100*measured, 100*predicted))
    summary = {}
    for name in CAMPAIGNS:
        summary[name] = {}
        for group in ('depth calibration', 'fit', 'held-out'):
            curves = [row for row in rows if row['campaign'] == name and row['group'] == group]
            summary[name][group] = {kind: dict(curves=len(items), median_rmse_pp=float(np.median([r['rmse_pp'] for r in items])),
                worst_rmse_pp=max(r['rmse_pp'] for r in items))
                for kind in ('pdd', 'profile') if (items := [r for r in curves if (r['axis'] == 'depth') == (kind == 'pdd')])}
    notes = [
        'Measurements compare independently peak-normalized shape. The open PDD provides the depth calibration.',
        'The scanner coordinates have a +3.32 mm physical water-depth correction. The 2 mm April air gap is excluded from that correction.',
        'Energy and applicator were taken from acquisition filenames, measured widths and lab notes because MCC headers reuse values.',
        'April folder dimensions map to horizontal × vertical. July dimensions map to vertical × horizontal.',
        'Lateral curves are recentered by the midpoint of the measured half-maximum crossings. Unregistered RMSE is also reported.',
        'Samples with a reference detector reading more than 20% from its scan median are listed and excluded, as are duplicate curves.',
        'The July 9 MeV set borrows April 9 MeV distal scattering power and fits a common jaw scale to square diagonals.',
        'April relative output is a separate check at 12.42 mm using the mean FlashDiamond/Markus ratio normalized to 5x5.',
        'No fitted photon transport, CT heterogeneity correction or absolute dose normalization.',
    ]
    (output/'report.json').write_text(json.dumps(dict(summary=summary, relative_output=factors,
        omitted=omitted, assumptions=notes), indent=2) + '\n')
    write_plots(output, groups, models, factors)
    print(json.dumps(summary, indent=2))
    print(f'Wrote {len(rows)} measured-curve comparisons to {output}')
