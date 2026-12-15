# Initial H/C/O Full beamline PDD

**Historical comparison using the uncorrected scan-depth origin.** The user
subsequently identified a fixed +3 mm origin correction. See the
[corrected analysis](pdd9-app100-depth-corrected.md); the previous numbers below
are preserved as the original results.

The user-authorized run completed: **1,000,000 upstream histories on eight
threads** (125,000 per worker), seed 20261102, about **97 seconds** of transport.
This was one requested Monte Carlo calculation. No software tests were run.

| Setting | Value |
|---|---|
| Model | `full-beamline-hco-v1`; reconstructed lab geometry |
| Material override | TecaPeek H 4.76%, C 76.19%, O 19.05%; 1.32 g/cm³ |
| Source | Parallel Gaussian 0.5 mm FWHM; supplied 9 MeV Oct24 histogram |
| Applicator / external collimation | 100 mm / open field |
| Water / scoring | 100 × 100 × 100 mm; 1.25 mm isotropic voxels |
| Water gap | 1 mm after applicator exit |
| Physics / cuts | Standard EM option 4; air 0.1, collimator 0.01, water 0.01 mm |
| PDD averaging ROI | X/Y each −1.25 to +1.25 mm; four transverse voxels |
| Depth ROI | 0–60 mm from water entrance; actual samples are voxel centres |
| Normalization | Each curve divided by its own maximum inside the selected depth range |

Reference: `data/reference/flashdiamond-PDD9MeV.csv`, extracted from the
workbook's PDD9MeV sheet. It is a **FlashDiamond measurement**, not native EGS
simulated dose. The 100 mm comparison applicator was selected by the user;
the PDD sheet does not establish its applicator or fully matched measurement
conditions.

| Raw-curve result | Gate | Saved reference |
|---|---:|---:|
| Sampled depth of maximum | 15.625 mm | 14.0 mm |
| First distal R90 after the sampled maximum | 16.71 mm | 23.14 mm |
| First distal R80 after the sampled maximum | 26.30 mm | 26.73 mm |

PDD RMSE on common reference depths: **9.41 percentage points**. These values
come from unsmoothed curves; there is no fitted scale, depth shift, smoothing,
ROI expansion or extrapolation. Raw accumulated Gy remains in the CSV export.

The curve is visibly noisy in the narrow ROI. The four contributing voxels at
the sampled maximum have **12.1–12.7% individual relative edep uncertainty**.
That is not the uncertainty of their mean: voxel covariance is unavailable.
An upward fluctuation in the sampled maximum affects the entire normalized
curve and its first R90 crossing. R80 proximity alone does not demonstrate
agreement. These are preliminary estimates, not a converged commissioning or
cross-code validation. No additional histories or different ROI were run.

Local outputs:

- Dose run metadata (`runs/pdd9-app100-hco-1M-t8/run.json`)
- Gate statistics (`runs/pdd9-app100-hco-1M-t8/stats.json`)
- PDD plot (`runs/pdd9-app100-hco-1M-t8-comparison/pdd.png`)
- PDD CSV with raw Gy (`runs/pdd9-app100-hco-1M-t8-comparison/simulation-pdd.csv`)
- Comparison report (`runs/pdd9-app100-hco-1M-t8-comparison/report.json`)

The outputs are generated, ignored files; the portable reference curve, script
and this report are repository files. Historical carbon-surrogate outputs were
preserved. CT, replay and other applicator transport paths were not run here.

Follow-up: [five-million-history and ROI study](pdd9-app100-roi-study.md).
It supersedes interpretation of the initial noisy range estimates while
preserving the original calculation and analysis.
