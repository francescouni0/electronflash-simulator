"""Compare coupled water runs using explicit physical ROIs and source-history normalization."""
import argparse
from copy import deepcopy
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
import SimpleITK as sitk

from minibeam.analysis.water_box import roi_weights
from minibeam.io.runs import fingerprint


def write_csv(path, rows):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    roi = config['roi']
    depths = np.asarray(roi['depths_mm'], dtype=float)
    half_depth = float(roi['depth_averaging_width_mm']) / 2
    if depths.ndim != 1 or not len(depths) or not np.isfinite(depths).all() or not half_depth > 0:
        raise ValueError('Select finite depth centres and a positive depth averaging width')
    cases = config['cases']
    energies = [int(case['energy_MeV']) for case in cases]
    reference_energy = int(config['reference_energy_MeV'])
    if len(set(energies)) != len(energies) or reference_energy not in energies:
        raise ValueError('Select distinct energies including the explicit reference')
    reference_geometry = None
    geometry_mode = config.get('geometry_comparison', 'fixed')
    if geometry_mode not in ('fixed','energy-adjusted-applicator'):
        raise ValueError('Geometry comparison must explicitly select fixed or energy-adjusted-applicator')
    inputs = []
    for case in cases:
        case['run'] = Path(case['run']).expanduser().resolve()
        run = json.loads((case['run'] / 'run.json').read_text())
        if run.get('status') != 'complete' or run.get('transport_mode') != 'coupled source, collimator and water':
            raise ValueError(f'{case["run"]}: select a completed coupled water run')
        if (run['source']['nominal_energy_MeV'] != case['energy_MeV']
                or run['actual_events'] != config['expected_histories']
                or run['run']['threads'] != config['expected_threads']):
            raise ValueError('Run energy, original histories or thread count disagrees with configuration')
        geometry, layers = deepcopy(run['geometry']), deepcopy(run['source']['layers'])
        if geometry_mode=='energy-adjusted-applicator':
            adaptation=run['source'].get('energy_geometry',{})
            if adaptation.get('profile')!='estimated-energy' or run['components'].get('field_mode')!='open':
                raise ValueError('The adjusted-applicator comparison requires the explicit estimated-energy open-field model')
            expected=float(case['expected_applicator_length_mm'])
            last_component=run['source']['components'][-1]
            actual=last_component['z_max_mm']-last_component['z_min_mm']
            if not np.isclose(actual,expected,atol=1e-6,rtol=0):
                raise ValueError('Resolved applicator length differs from the explicit case configuration')
            exit_z=run['source']['original_exit_z_mm']
            if (not np.isclose(layers[-1]['z_max_mm'],exit_z)
                    or not np.isclose(geometry['source_z_mm'],-exit_z)
                    or geometry['head_layers']!=layers):
                raise ValueError('Recorded tube extent, source position and head preview disagree')
            for key in ('source_z_mm','head_layers','head_offset_mm','head_start_z_mm'):
                geometry.pop(key)
            # Only the final straight layer's downstream face may differ.
            layers[-1].pop('z_max_mm')
        invariant = dict(geometry=geometry, layers=layers,
                         materials=run['source']['materials'], physics=run['physics'])
        if reference_geometry is None:
            reference_geometry = invariant
        elif invariant != reference_geometry:
            raise ValueError('Runs differ beyond the declared geometry comparison, materials or physics')
        inputs.append((case, run))
    args.output.mkdir(parents=True, exist_ok=False)
    # Retain exactly the user's inputs, including relative paths if supplied.
    (args.output / 'configuration.json').write_text(args.config.read_text())
    profiles, measurements, reproducibility, dose_maps, pdds = {}, [], [], {}, {}
    for case, run in inputs:
        energy, histories = case['energy_MeV'], run['actual_events']
        dose_path = case['run'] / case['dose']
        uncertainty_path = case['run'] / case['uncertainty']
        image = sitk.ReadImage(str(dose_path))
        uncertainty = sitk.ReadImage(str(uncertainty_path))
        for attribute in ('GetSize', 'GetSpacing', 'GetOrigin', 'GetDirection'):
            if not np.allclose(getattr(image, attribute)(), getattr(uncertainty, attribute)()):
                raise ValueError('Dose and uncertainty grids disagree')
        size, spacing = np.asarray(image.GetSize()), np.asarray(image.GetSpacing())
        center = image.TransformContinuousIndexToPhysicalPoint(((size-1)/2).tolist())
        if (image.GetDimension() != 3 or not np.allclose(image.GetDirection(), np.eye(3).ravel())
                or not np.allclose(size*spacing, run['geometry']['phantom_size_mm'])
                or not np.allclose(center, [0, 0, run['geometry']['phantom_z_mm']])):
            raise ValueError('Select the recorded axis-aligned, centred water grid')
        origin = np.asarray(image.GetOrigin())
        entrance = run['geometry']['water_entrance_mm'][2]
        x = origin[0] + np.arange(size[0])*spacing[0]
        y = origin[1] + np.arange(size[1])*spacing[1]
        z = origin[2] + np.arange(size[2])*spacing[2] - entrance
        wx = roi_weights(roi['x_mm'], x, spacing[0], 'Profile x')
        wy = roi_weights(roi['y_mm'], y, spacing[1], 'Profile y')
        central_x = roi_weights(roi['central_x_mm'], x, spacing[0], 'Central axis x')
        if np.any((central_x > 0) & (wx == 0)):
            raise ValueError('Central normalization ROI extends beyond the profile ROI')
        ix, iy = np.flatnonzero(wx), np.flatnonzero(wy)
        dose = sitk.GetArrayViewFromImage(image)
        relative = sitk.GetArrayViewFromImage(uncertainty)
        if not np.isfinite(dose).all() or np.any(dose < 0):
            raise ValueError('Dose must be finite and nonnegative')
        central = np.einsum('zyx,y,x->z', dose, wy, central_x, optimize=True)/histories
        pdds[energy] = (z.copy(), central)
        np.savetxt(args.output/f'pdd-{energy}MeV.csv', np.column_stack([z, central]), delimiter=',',
                   header='depth_mm,dose_Gy_per_source_history', comments='')
        planes, extraction = [], []
        for depth in depths:
            wz = roi_weights([depth-half_depth, depth+half_depth], z, spacing[2], 'Profile depth')
            iz = np.flatnonzero(wz)
            selected = dose[np.ix_(iz, iy, ix)].astype(float)
            selected_relative = relative[np.ix_(iz, iy, ix)]
            positive = selected > 0
            if np.any(~np.isfinite(selected_relative[positive])) or np.any(selected_relative[positive] < 0):
                raise ValueError('Invalid voxel standard errors in the selected profile ROI')
            sigma = np.zeros_like(selected)
            sigma[positive] = selected[positive]*selected_relative[positive]
            weights = wz[iz, None, None]*wy[None, iy, None]
            values = np.sum(weights*selected, axis=(0, 1))/histories
            sigma_independent = np.sqrt(np.sum((weights*sigma)**2, axis=(0, 1)))/histories
            sigma_upper = np.sum(weights*sigma, axis=(0, 1))/histories
            axis_weights = central_x[ix]
            axis_value = float(axis_weights@values)
            axis_upper = float(axis_weights@sigma_upper)
            if axis_value <= 0:
                raise ValueError('Cannot normalize an empty central-axis ROI')
            normalized = values/axis_value*100
            item = dict(x=x[ix].copy(), values=values, sigma_upper=sigma_upper,
                        normalized=normalized, central=axis_value, central_upper=axis_upper)
            profiles[energy, float(depth)] = item
            columns = [x[ix], values, sigma_independent, sigma_upper, normalized,
                       (sigma_upper/axis_value + values*axis_upper/axis_value**2)*100]
            np.savetxt(args.output/f'profile-{energy}MeV-depth-{depth:g}mm.csv', np.column_stack(columns), delimiter=',',
                header='x_mm,dose_Gy_per_source_history,se_independent_voxel_assumption_Gy_per_history,se_covariance_upper_bound_Gy_per_history,percent_of_same_depth_central_axis,percent_se_linearized_upper_bound', comments='')
            for low, high in roi['off_field_abs_x_bands_mm']:
                if not config['nominal_field_radius_mm'] <= low < high:
                    raise ValueError('Off-field bands must be outside the explicitly selected nominal aperture')
                left = roi_weights([-high, -low], x[ix], spacing[0], 'Left off-field band')
                right = roi_weights([low, high], x[ix], spacing[0], 'Right off-field band')
                for side, band_weights in [('left', left), ('right', right), ('both', (left+right)/2)]:
                    value = float(band_weights@values)
                    upper = float(band_weights@sigma_upper)
                    independent = float(np.linalg.norm(band_weights*sigma_independent))
                    measurements.append(dict(energy_MeV=energy, depth_mm=float(depth), side=side,
                        abs_x_low_mm=low, abs_x_high_mm=high, y_min_mm=roi['y_mm'][0], y_max_mm=roi['y_mm'][1],
                        depth_min_mm=float(depth-half_depth), depth_max_mm=float(depth+half_depth),
                        mean_Gy_per_source_history=value, se_independent_voxel_assumption_Gy_per_history=independent,
                        se_covariance_upper_bound_Gy_per_history=upper,
                        central_Gy_per_source_history=axis_value, percent_of_central_axis=value/axis_value*100,
                        percent_se_linearized_upper_bound=(upper/axis_value+value*axis_upper/axis_value**2)*100,
                        nonzero_profile_bins=int(np.count_nonzero(values[band_weights>0])),
                        profile_bins=int(np.count_nonzero(band_weights))))
            planes.append(np.einsum('zyx,z->yx', dose[iz], wz[iz], optimize=True)/histories)
            extraction.append(dict(depth_mm=float(depth), depth_roi_mm=[float(depth-half_depth), float(depth+half_depth)],
                z_indices=iz.tolist(), z_weights=wz[iz].tolist(), y_indices=iy.tolist(), y_weights=wy[iy].tolist()))
        dose_maps[energy] = np.asarray(planes)
        np.savez_compressed(args.output/f'maps-{energy}MeV.npz', x_mm=x, y_mm=y, depths_mm=depths,
                            dose_Gy_per_source_history=dose_maps[energy])
        last_component=run['source']['components'][-1]
        reproducibility.append(dict(energy_MeV=energy, events=histories, seed=run['run']['seed'],
            applicator_length_mm=last_component['z_max_mm']-last_component['z_min_mm'],
            source_to_exit_mm=run['source']['original_exit_z_mm'],
            run=fingerprint(case['run']/'run.json'), dose_header=fingerprint(dose_path),
            dose_pixels=fingerprint(dose_path.with_suffix('.raw')),
            uncertainty_header=fingerprint(uncertainty_path),
            uncertainty_pixels=fingerprint(uncertainty_path.with_suffix('.raw')),
            grid=dict(size=size.tolist(), spacing_mm=spacing.tolist(), origin_mm=origin.tolist()),
            extraction=extraction, source_spectrum=run['source']['spectrum']['source'],
            stats=json.loads((case['run']/'stats.json').read_text())))
    baseline = {(r['depth_mm'], r['side'], r['abs_x_low_mm'], r['abs_x_high_mm']): r
                for r in measurements if r['energy_MeV'] == reference_energy}
    for row in measurements:
        reference = baseline[row['depth_mm'], row['side'], row['abs_x_low_mm'], row['abs_x_high_mm']]
        denominator = reference['mean_Gy_per_source_history']
        row['ratio_to_reference_per_history'] = row['mean_Gy_per_source_history']/denominator if denominator>0 else None
        if denominator>0 and row['energy_MeV']!=reference_energy:
            row['ratio_se_linearized_upper_bound'] = float(np.hypot(
                row['se_covariance_upper_bound_Gy_per_history']/denominator,
                row['mean_Gy_per_source_history']*reference['se_covariance_upper_bound_Gy_per_history']/denominator**2))
        else:
            row['ratio_se_linearized_upper_bound'] = 0. if denominator>0 else None
        row['reference_energy_MeV'] = reference_energy
    write_csv(args.output/'off-field-measurements.csv', measurements)
    for normalized, filename, ylabel in [
            (False, 'profiles-per-history', 'Dose (Gy / upstream history)'),
            (True, 'profiles-central-normalized', 'Dose (% of central axis at the same depth)')]:
        columns = min(3, len(depths))
        rows = (len(depths)+columns-1)//columns
        fig, axes = plt.subplots(rows, columns, figsize=(5.3*columns, 4*rows), squeeze=False, layout='constrained')
        for depth, ax in zip(depths, axes.flat):
            for energy in energies:
                p = profiles[energy, float(depth)]
                curve = p['normalized'] if normalized else p['values']
                ax.plot(p['x'], np.ma.masked_less_equal(curve, 0), label=f'{energy} MeV', linewidth=1.3)
            for edge in [-config['nominal_field_radius_mm'], config['nominal_field_radius_mm']]:
                ax.axvline(edge, color='grey', linestyle='--', linewidth=.8)
            for low, high in roi['off_field_abs_x_bands_mm']:
                ax.axvspan(low, high, color='grey', alpha=.035)
                ax.axvspan(-high, -low, color='grey', alpha=.035)
            ax.set(xlabel='x from beam axis (mm)', ylabel=ylabel, title=f'Depth {depth:g} mm', xlim=roi['x_mm'])
            ax.grid(alpha=.2)
            ax.legend(fontsize=8)
        for ax in axes.flat[len(depths):]:
            ax.set_visible(False)
        fig.suptitle(f'70 mm open applicator · y={roi["y_mm"]} mm · {2*half_depth:g} mm depth average')
        fig.savefig(args.output/f'{filename}.png', dpi=160)
        for ax in axes.flat[:len(depths)]:
            ax.set_yscale('log')
        fig.savefig(args.output/f'{filename}-log.png', dpi=160)
        plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4), layout='constrained')
    for energy, (z, curve) in pdds.items():
        axes[0].plot(z, curve, label=f'{energy} MeV')
        axes[1].plot(z, curve/curve.max()*100, label=f'{energy} MeV')
    for ax, label in zip(axes, ['Gy / upstream history', '% of own sampled maximum']):
        ax.set(xlabel='Depth from water entrance (mm)', ylabel=label, xlim=(0, 200))
        ax.grid(alpha=.2)
        ax.legend()
    fig.suptitle('Central 2 × 2 mm ROI · raw scored depth bins')
    fig.savefig(args.output/'depth-dose-context.png', dpi=160)
    plt.close(fig)
    fig, axes = plt.subplots(len(depths), len(energies), figsize=(4*len(energies), 3.5*len(depths)),
                             squeeze=False, layout='constrained')
    maximum = max(float(plane.max()) for plane in dose_maps.values())
    norm = LogNorm(vmin=maximum*1e-5, vmax=maximum)
    for j, energy in enumerate(energies):
        for i, depth in enumerate(depths):
            ax = axes[i, j]
            artist = ax.imshow(np.ma.masked_less_equal(dose_maps[energy][i], 0), origin='lower',
                extent=[x[0]-spacing[0]/2, x[-1]+spacing[0]/2, y[0]-spacing[1]/2, y[-1]+spacing[1]/2],
                norm=norm, cmap='magma')
            ax.add_patch(plt.Circle((0, 0), config['nominal_field_radius_mm'], fill=False, color='cyan', linewidth=.7))
            ax.set(title=f'{energy} MeV · {depth:g} mm', xlabel='x (mm)', ylabel='y (mm)')
    fig.colorbar(artist, ax=axes, label='Gy / upstream history; shared logarithmic scale', shrink=.6)
    fig.savefig(args.output/'transverse-dose-maps.png', dpi=140)
    plt.close(fig)
    report = dict(configuration=json.loads(args.config.read_text()), input_runs=reproducibility,
        implementation=fingerprint(__file__), geometry_comparison=geometry_mode,
        matched_geometry_materials_physics=geometry_mode=='fixed', matched_materials_physics=True,
        matched_scoring_target=True, only_declared_geometry_differences=True,
        normalization='Physical water dose / original upstream electron histories; no treatment-dose or D95 scaling',
        normalized_profiles='Each profile divided by its mean dose in the explicit central-x and y ROIs at the same depth',
        uncertainty='Voxel edep relative standard errors apply to equal-mass water dose voxels. ROI covariance is unavailable. Sum(w*sigma) is a covariance upper bound; quadrature assumes independent voxels. Normalized error uses first-order propagation and does not establish a confidence interval. Cross-energy ratio errors treat the different-seed runs as independent and propagate each ROI covariance upper bound.',
        zero_bins='Zero scored dose is not evidence of zero physical dose or zero uncertainty; logarithmic plots omit zeros.',
        interpretation='Off-field is defined against the fixed nominal exit-aperture projection, not the measured field edge at depth. These water profiles include scattering in water and applicator leakage, without a separation of mechanisms. No air-film equivalence or high-energy collimator validation is claimed.',
        convergence='One independent million-history run per energy; no high-statistics convergence study')
    (args.output/'report.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    title='Fixed-geometry' if geometry_mode=='fixed' else 'Energy-adjusted applicator'
    lines = [f'# {title} electronFLASH energy comparison', '',
        'Full beamline, 70 mm open applicator; 9, 15 and 30 MeV. Each run transports 1,000,000 upstream histories on eight threads.',
        'Water: 200 × 200 × 200 mm, 1 mm voxels, 1 mm exit-to-water gap. Same materials and Standard EM option 4 at every energy.',
        ('Identical head geometry at every energy.' if geometry_mode=='fixed' else
         'Applicator tube lengths differ as explicitly configured. Water grid, aperture, head radii, materials and physics are matched; only the final straight tube extent and upstream head/source translation differ.'),
        '', 'Profiles: y = −1 to +1 mm, at depths 5/10/20/30/50 mm, each averaged over a 1 mm depth interval with physical voxel-overlap weights.',
        'Off-field bands below average the left and right rectangles. The nominal aperture edges are x = ±35 mm; no annular ROIs are used.',
        '', '| Depth (mm) | Energy (MeV) | Mean 40–50 mm / CAX (%) | Raw 40–50 mm dose / 9 MeV | Raw 50–70 mm dose / 9 MeV | Raw 70–90 mm dose / 9 MeV |',
        '|---|---|---|---|---|---|']
    for depth in depths:
        for energy in energies:
            rows = [r for r in measurements if r['depth_mm']==depth and r['energy_MeV']==energy and r['side']=='both']
            values = [f'{depth:g}', str(energy), f'{rows[0]["percent_of_central_axis"]:.3g}']
            values += ['unresolved' if r['ratio_to_reference_per_history'] is None else f'{r["ratio_to_reference_per_history"]:.3g}' for r in rows]
            lines.append('| ' + ' | '.join(values) + ' |')
    lines += ['', '## Off-field statistical precision', '',
        'Relative standard errors for the 40–50 mm bilateral band. The independent-voxel estimate is conditional; the covariance upper bound is deliberately conservative. Neither is an exact ROI confidence interval.', '',
        '| Depth (mm) | Energy (MeV) | Dose (Gy / upstream history) | Independent-voxel SE (%) | Covariance upper-bound SE (%) |',
        '|---|---|---|---|---|']
    for row in measurements:
        if row['side']=='both' and row['abs_x_low_mm']==roi['off_field_abs_x_bands_mm'][0][0]:
            value=row['mean_Gy_per_source_history']
            independent=row['se_independent_voxel_assumption_Gy_per_history']/value*100 if value>0 else None
            upper=row['se_covariance_upper_bound_Gy_per_history']/value*100 if value>0 else None
            lines.append('| '+ ' | '.join([f'{row["depth_mm"]:g}',str(row['energy_MeV']),f'{value:.4g}',
                'unresolved' if independent is None else f'{independent:.1f}',
                'unresolved' if upper is None else f'{upper:.1f}'])+' |')
    lines += ['', '## Interpretation and statistical limits', '', report['interpretation'], '', report['uncertainty'], '', report['zero_bins'], '',
        'At depths beyond the 9 MeV electron range, ratios compare different penetration regimes. The per-history profiles preserve that physical difference; same-depth CAX normalization does not.',
        'A single narrow profile can be noisy in the distant tails. Use the exported ROI means and uncertainty upper bounds before interpreting small differences.', '',
        '![Transverse profiles per history](profiles-per-history-log.png)', '',
        '![Central-axis-normalized profiles](profiles-central-normalized-log.png)', '',
        '![Depth-dose context](depth-dose-context.png)', '',
        '![Physical transverse dose maps](transverse-dose-maps.png)', '',
        'The exact configuration, commands, random seeds, input fingerprints, dose grids and ROI weights are retained beside the exports. No software test suite was run.', '']
    (args.output/'results.md').write_text('\n'.join(lines))
    print(args.output/'results.md')


if __name__ == '__main__':
    main()
