# Transverse water dose: 9, 15 and 30 MeV with the fixed 70 mm applicator

Completed 4 November 2026 using the user-approved setup. Each energy transported **1,000,000 upstream histories on eight threads**, in a separate coupled OpenGATE simulation. No phase-space recycling, treatment-dose scaling or geometry optimization was used.

These are **fixed reference-geometry results**. Current high-energy defaults
now use [provisional energy-dependent dimensions](energy-geometry.md). Add
`--geometry-profile reference` to reproduce the original transport setup;
the saved dose and analysis files remain the original comparison.
The [follow-up with extended applicators](energy-offfield-app70-adjusted.md)
compares the adjusted 9/15/30 MeV runs directly with this reference.

## Setup

- Full beamline, H/C/O TecaPeek at 1.32 g/cm³; 70 mm open applicator, no external tungsten collimator.
- Same geometry, materials and physics at every energy: PMMA applicator component length 658 mm; source-to-applicator-exit distance 987.055 mm.
- Water 200 × 200 × 200 mm; 1 mm isotropic dose voxels; 1 mm applicator-exit-to-water gap.
- Standard EM option 4. Production cuts: 0.1 mm in air/head, 0.01 mm in water; the 0.01 mm external-collimator setting is inactive for this open field.
- Nominal spectrum labels 9/15/30 MeV; incident spectrum means 8.311/13.348/24.772 MeV.
- Profiles at depths 5, 10, 20, 30 and 50 mm. Each uses y = −1 to +1 mm and a 1 mm depth interval centred on the requested depth, with fractional voxel-overlap weights.
- Off-field rectangles: |x| = 40–50, 50–70 and 70–90 mm, in that same y/depth ROI. The nominal exit-aperture edges are x = ±35 mm. Left/right/bilateral values are exported separately.

## Results at 10 mm depth

This table uses the bilateral 40–50 mm off-axis bands: 5–15 mm outside the nominal aperture edge. Physical dose is divided by original upstream histories. Central-axis normalization uses x/y = −1 to +1 mm at the same depth.

| Nominal energy | Mean off-field dose (Gy/history) | Ratio to 9 MeV | Off-field / central axis |
|---|---|---|---|
| 9 MeV | 1.005e-13 | 1.00× | 4.15% |
| 15 MeV | 1.933e-13 | 1.92× | 4.24% |
| 30 MeV | 1.748e-13 | 1.74× | 1.27% |

The 30 MeV in-field profile has a pronounced central peak. Its central-axis dose increases more strongly than its off-field dose, giving a lower off-field percentage despite the larger estimated raw off-field dose per upstream history at this depth.

The narrow tail ROIs remain statistically noisy. For this 40–50 mm band at 10 mm depth, independent-voxel standard-error estimates are 7.2%, 5.6% and 6.4%; covariance upper bounds are 57.2%, 45.7% and 52.2% for 9/15/30 MeV. The independent estimates assume zero intervoxel covariance and are not exact ROI errors. These runs provide preliminary estimates rather than a statistical convergence claim.

Water scattering and applicator leakage both contribute to these off-field profiles; this calculation does not separate their origins. At 50 mm depth, 9 MeV is beyond its main electron range, so large ratios there also reflect different penetration depths. This is not a validation of the unchanged applicator for high energies.

## Files and reproduction

- Full result tables, plots and limitations (`runs/energy-offfield-app70-1M-t8-20261104/analysis/results.md`)
- Raw transverse profiles, logarithmic view (`runs/energy-offfield-app70-1M-t8-20261104/analysis/profiles-per-history-log.png`)
- Central-axis normalized profiles (`runs/energy-offfield-app70-1M-t8-20261104/analysis/profiles-central-normalized-log.png`)
- Transverse dose maps, shared physical scale (`runs/energy-offfield-app70-1M-t8-20261104/analysis/transverse-dose-maps.png`)
- Off-field measurements and statistical bounds (`runs/energy-offfield-app70-1M-t8-20261104/analysis/off-field-measurements.csv`)
- Depth-dose context (`runs/energy-offfield-app70-1M-t8-20261104/analysis/depth-dose-context.png`)
- Input fingerprints, scoring grids and ROI weights (`runs/energy-offfield-app70-1M-t8-20261104/analysis/report.json`)

The generated files are under ignored `runs/energy-offfield-app70-1M-t8-20261104`; the analysis implementation is [scripts/compare_energy_profiles.py](https://github.com/francescouni0/electronflash-simulator/blob/main/scripts/compare_energy_profiles.py). Each energy folder retains its exact command, settings, run metadata, statistics, log, physical dose, energy deposition and voxel uncertainty. Study configuration and batch execution status are retained at the root.

Repeat analysis into a fresh output folder from the repository root:

```bash
PYTHONPATH=src .venv/efsim/bin/python scripts/compare_energy_profiles.py \
  --config runs/energy-offfield-app70-1M-t8-20261104/analysis-config.json \
  --output runs/energy-offfield-app70-1M-t8-20261104/analysis-repeat
```

Only the three authorized transport calculations were run. No software tests were run.
