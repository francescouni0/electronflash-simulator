# Energy-adjusted 70 mm applicator: repeat of the million-history study

Completed 4 November 2026. Repeated the original experiment at 9, 15 and 30 MeV, with **1,000,000 upstream histories per energy, eight threads**, and the same per-energy random seeds. The only beamline change is the energy-dependent extension of the final straight PMMA tube; the simulation world expands as needed. The aperture diameter and upstream head/taper remain unchanged.

## Geometry and scoring

| Nominal energy | Original applicator length | Adjusted applicator length |
|---|---|---|
| 9 MeV | 658 mm | 658 mm |
| 15 MeV | 658 mm | 1224.64 mm |
| 30 MeV | 658 mm | 2508.16 mm |

Full beamline with H/C/O TecaPeek at 1.32 g/cm³, Standard EM option 4, production cuts 0.1 mm in air/head and 0.01 mm in water. Same spectrum at each energy before/after. Water: 200 × 200 × 200 mm, 1 mm isotropic voxels, 1 mm exit-to-water gap.

**This is open field: there is no tungsten shaper in these calculations.** The new rectangular-jaw thickness estimates are not evaluated by this experiment.

Profiles retain the original ROIs: y = −1…+1 mm; depths 5, 10, 20, 30 and 50 mm, each averaged over a 1 mm depth interval. Off-field bands are bilateral rectangles at |x| = 40–50, 50–70 and 70–90 mm. Coordinates and fractional voxel-overlap weights are preserved in the exports.

## Before and after at 10 mm water depth

The table uses the bilateral 40–50 mm off-axis band, 5–15 mm outside the nominal aperture edge. Raw dose is divided by original upstream histories. Relative dose is divided by the central x/y = ±1 mm ROI at the same depth.

| Energy | FWHM original → adjusted (mm) | Off-field/CAX original → adjusted | Raw off-field dose after/before | Central-axis dose after/before |
|---|---|---|---|---|
| 9 MeV | 71.0 → 71.0 | 4.15% → 4.15% | 1.000× | 1.000× |
| 15 MeV | 70.0 → 70.2 | 4.24% → 4.79% | 0.465× | 0.412× |
| 30 MeV | 38.0 → 69.9 | 1.27% → 4.99% | 0.385× | 0.098× |

The 30 MeV profile becomes a broad plateau rather than the original pronounced central peak. Its inner-field band (25 ≤ |x| ≤ 30 mm) changes from 30.2% to 105.3% of CAX. At 15 MeV this changes from 85.5% to 102.0%. These are rectangular-band ratios, not a clinical flatness acceptance test. The unsmoothed profiles retain their voxel-level Monte Carlo noise.

For 30 MeV, raw off-field dose decreases about 61.5%, while CAX dose decreases about 90.2%. At 15 MeV the corresponding reductions are about 53.5% and 58.8%. Consequently, the off-field/CAX ratios increase. The extension improves the broad-field shape in these estimates; it does not demonstrate reduced relative halo or equal tungsten attenuation.

9 MeV control: source spectra, head layers, materials, physics, seeds, events, particle tracks and steps match the original. The maximum voxel-dose difference is 3.39 × 10⁻²¹ Gy (8.24 × 10⁻¹⁶ of peak); total scored dose is unchanged to the reported floating-point precision. Files differ in final floating-point summation bits.

## Statistical and interpretation limits

One million histories per energy. Distant tails remain noisy. In the adjusted 40–50 mm band at 10 mm depth, independent-voxel SE estimates are 7.2%, 8.5% and 10.0% for 9/15/30 MeV; covariance upper bounds are 57.2%, 63.7% and 72.1%. ROI covariance is unavailable, so no exact confidence interval or fine percentage agreement is claimed. Before/after runs share seeds; their cross-geometry covariance is also unavailable.

These water profiles contain applicator transmission/scattering, photons and water scatter. They do not isolate leakage mechanisms or establish equivalence to a film measurement in air. The applicator estimates remain provisional for unexamined energies, diameters, apertures and scoring depths.

## Results and reproduction

Before/after comparison (`runs/energy-offfield-app70-adjusted-1M-t8-20261104/comparison/results.md`) · All adjusted energy profiles (`runs/energy-offfield-app70-adjusted-1M-t8-20261104/analysis/results.md`)

Before and after at 10 mm (`runs/energy-offfield-app70-adjusted-1M-t8-20261104/comparison/before-after-depth-10mm.png`)

Field-shape CSV (`runs/energy-offfield-app70-adjusted-1M-t8-20261104/comparison/field-shape.csv`) · Off-field before/after CSV (`runs/energy-offfield-app70-adjusted-1M-t8-20261104/comparison/off-field-before-after.csv`) · Adjusted transverse dose maps (`runs/energy-offfield-app70-adjusted-1M-t8-20261104/analysis/transverse-dose-maps.png`)

Exact commands, settings, seeds, run metadata, event statistics, physical dose grids, uncertainty maps and logs are under `runs/energy-offfield-app70-adjusted-1M-t8-20261104`. Original results remain under `runs/energy-offfield-app70-1M-t8-20261104`. Each analysis report records input fingerprints and physical ROIs. The fixed-geometry analysis implementation was preserved beside the original report before extending the script to handle declared tube-length differences.

Repeat analysis from the repository root into a fresh folder:

```bash
MPLCONFIGDIR=/tmp/efsim-matplotlib PYTHONPATH=src \
  .venv/efsim/bin/python scripts/compare_energy_profiles.py \
  --config runs/energy-offfield-app70-adjusted-1M-t8-20261104/analysis-config.json \
  --output runs/energy-offfield-app70-adjusted-1M-t8-20261104/analysis-repeat
```

The completed before/after calculation is retained in `runs/energy-offfield-app70-adjusted-1M-t8-20261104/compare_before_after.py`; it selects the original study explicitly from `study.json` and the current `analysis/` exports. Its current `comparison/` directory is preserved and will not be overwritten.

Only the three requested Monte Carlo runs were launched. No software tests were run.
