# PDD: history count and averaging ROI

**Historical comparison using the uncorrected scan-depth origin.** The user
subsequently identified a fixed +3 mm origin correction. See the
[corrected analysis](pdd9-app100-depth-corrected.md); the previous numbers below
are preserved as the original results.

The follow-up calculation completed **5,000,000 upstream histories on eight
threads** (625,000 per worker), seed 20261103, in **8.13 minutes**. The initial
1,000,000-history run used seed 20261102. The saved geometry, components,
source, physics and model fingerprints are identical between runs. Only
history count and random seed changed. No software test suite was run.

Both runs use the H/C/O Full beamline, 9 MeV Oct24 spectrum, 100 mm applicator,
open field, 100 mm water cube, 1.25 mm scoring voxels and 1 mm applicator-to-water
gap. ROIs are central squares, with independent X/Y bounds in physical mm.
Depth ROI: 0–60 mm from the water entrance. Each curve is normalized to its own
sampled maximum in that depth interval. Raw Gy is exported separately.

There is **no smoothing, depth shift, changed voxelization or depth resampling**.
Wider ROIs average more existing transverse voxels at each original depth.

## Results at five million histories

| Square ROI | Transverse voxels | Sampled Dmax (mm) | R90 (mm) | R80 (mm) | RMSE vs reference (percentage points) |
|---|---:|---:|---:|---:|---:|
| 2.5 × 2.5 mm | 4 | 18.125 | 25.86 | 29.09 | 7.94 |
| 5 × 5 mm | 16 | 16.875 | 26.34 | 29.92 | 7.48 |
| 10 × 10 mm | 64 | 16.875 | 25.74 | 29.80 | 7.24 |
| 20 × 20 mm | 256 | 16.875 | 26.14 | 29.86 | 7.10 |
| FlashDiamond reference | — | 14.0 | 23.14 | 26.73 | — |

## Stability between the independent runs

RMS difference between the normalized 1M and 5M curves on their common depth
samples, without fitting or filtering:

| Square ROI | 1M versus 5M RMS difference (percentage points) |
|---|---:|
| 2.5 × 2.5 mm | 9.39 |
| 5 × 5 mm | 6.95 |
| 10 × 10 mm | 2.78 |
| 20 × 20 mm | 0.62 |

This is an observed difference between two calculations, not a confidence
interval. With 5M histories, the 10 and 20 mm ROI curves differ by only **0.58
percentage points RMS**. Their R80 values differ by **0.056 mm**, and their
R90 values by **0.40 mm**. Individual-voxel relative edep uncertainty around
Dmax falls from approximately 13% to 5.9%; covariance of the ROI mean remains
unavailable.

## Selection and interpretation

For this **100 mm open-field PDD**, use the **central 20 × 20 mm ROI**
(X/Y each −10 to +10 mm) for the most stable estimate, retaining the central
10 × 10 mm curve as the narrower-ROI sensitivity comparison. The recommendation
is based on repeatability and central-field consistency, not on tuning the
ROI to match the reference. It does not apply to transverse minibeam profiles.
The analysis script continues to require explicit ROIs; no global default was
silently changed.

The smoother curve still has a deeper fall-off than the saved measurement:
R90 differs by **+3.00 mm**, R80 by **+3.13 mm**, and RMSE is **7.10 percentage
points** for the 20 mm ROI. Wider averaging and additional histories therefore
do not explain away the discrepancy. The apparent R80 agreement of the initial
2.5 mm/1M result was not stable with increased statistics.

The reference is the workbook's **FlashDiamond measurement**, not an EGS dose
simulation. Its PDD sheet does not establish applicator or fully matched
measurement conditions; 100 mm was selected for this comparison by the user.
These results do not identify a specific physics-list, material or spectrum
error, and are not a complete commissioning validation. No transport settings
were tuned to force agreement.

## Outputs and reproduction

- History-count and ROI plot (`runs/pdd9-app100-hco-roi-study/history-and-roi-comparison.png`)
- Five-million-history ROI plot and residuals (`runs/pdd9-app100-hco-roi-study/five-million-rois.png`)
- All measurements with explicit ROI bounds (`runs/pdd9-app100-hco-roi-study/summary.csv`)
- Settings and analysis command arguments (`runs/pdd9-app100-hco-roi-study/study-settings.json`)
- Machine-readable report (`runs/pdd9-app100-hco-roi-study/report.json`)
- Five-million-history run metadata (`runs/pdd9-app100-hco-5M-t8/run.json`)

The standard extractor is `scripts/compare_pdd.py`. For example, from the repo
root with the lab environment active:

```bash
python scripts/compare_pdd.py --run runs/pdd9-app100-hco-5M-t8 \
  --dose runs/pdd9-app100-hco-5M-t8/phantom_dose.mhd \
  --reference data/reference/flashdiamond-PDD9MeV.csv \
  --axis-x-roi-mm -10 10 --axis-y-roi-mm -10 10 \
  --depth-roi-mm 0 60 --normalization peak \
  --output runs/pdd9-app100-20mm-new
```

Each individual ROI folder contains raw mean Gy/PDD CSV, comparison CSV,
figure and report. The local `runs/pdd9-app100-hco-roi-study/summarize.py`
reproduces the aggregate figures from the saved runs and explicit settings.
Generated runs remain ignored by Git; this summary and the reference/script
are repository files. The original narrow-ROI results were preserved.
