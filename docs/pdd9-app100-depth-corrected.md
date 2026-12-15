# PDD with the confirmed FlashDiamond depth origin

The user confirmed that **scanner zero corresponds to 3 mm physical depth**.
The correction is therefore:

```text
physical_depth_mm = stored_scan_depth_mm + 3.0
```

This is a supplied measurement-coordinate calibration. It was not fitted to
the simulated curve. The simulated geometry, water entrance, dose, voxelization,
ROI and normalization are unchanged. No new transport or software tests ran.

## Results

The completed **5,000,000-history, eight-thread** Full beamline run uses the
9 MeV Oct24 spectrum, 100 mm open applicator, H/C/O TecaPeek, 100 mm water cube,
1.25 mm voxels and Standard EM option 4. The selected central ROI is
**20 × 20 mm**, X/Y each −10 to +10 mm. The depth ROI remains 0–60 mm from
the water entrance. Each curve is normalized to its own maximum in that ROI.

| Metric | Gate | Depth-corrected FlashDiamond |
|---|---:|---:|
| Sampled depth of maximum | 16.875 mm | 17.0 mm |
| R90 | 26.14 mm | 26.14 mm |
| R80 | 29.86 mm | 29.73 mm |

RMSE: **0.59 percentage points**, compared on common measured physical depths
**4–59 mm**, without extrapolation. The R80 difference is **+0.13 mm**.
Ranges are interpolated between scored/measured samples; these rounded values
do not imply sub-voxel measurement precision.

The central 10 × 10 mm sensitivity comparison gives R90 **25.74 mm**, R80
**29.80 mm**, and RMSE **0.68 percentage points**. The original narrow-ROI
noise remains visible; it does not affect the supplied depth correction.

The known +3 mm depth origin accounts for the previously observed range offset.
The corrected PDD agrees closely in this comparison. This is normalized PDD
shape agreement, not absolute-dose calibration or validation of every GUI
workflow. The workbook PDD sheet still does not independently specify its
applicator; 100 mm remains the user-selected comparison case.

## Data and reproducibility

- `data/reference/flashdiamond-PDD9MeV-raw.csv` preserves the previous stored
  scan coordinates exactly.
- `data/reference/flashdiamond-PDD9MeV.csv` now contains calibrated physical
  depths. Its JSON sidecar records the +3 mm transform, user provenance and
  raw CSV checksum. The correction has already been applied to this CSV and
  must not be added again when using it.
- The archived workbook and previous comparisons remain unchanged.
- `scripts/compare_pdd.py` records the calibration in its report and exports
  `reference-pdd.csv` with both stored scan depth and physical depth. The CSV
  input is already physical; the script does not apply the correction twice.
- All four ROIs (2.5, 5, 10 and 20 mm squares) were reanalysed for both saved
  history counts in a fresh output folder.

Local outputs:

- Corrected 5M / 20 mm PDD and residuals (`runs/pdd9-app100-hco-depth-corrected/5M/roi-20mm/pdd.png`)
- Detailed comparison report (`runs/pdd9-app100-hco-depth-corrected/5M/roi-20mm/report.json`)
- Raw and physical reference depths (`runs/pdd9-app100-hco-depth-corrected/5M/roi-20mm/reference-pdd.csv`)
- All ROIs and history counts (`runs/pdd9-app100-hco-depth-corrected/history-and-roi-comparison.png`)
- Summary CSV (`runs/pdd9-app100-hco-depth-corrected/summary.csv`)
- Study settings (`runs/pdd9-app100-hco-depth-corrected/study-settings.json`)

Reproduce with a fresh output folder:

```bash
python scripts/compare_pdd.py --run runs/pdd9-app100-hco-5M-t8 \
  --dose runs/pdd9-app100-hco-5M-t8/phantom_dose.mhd \
  --reference data/reference/flashdiamond-PDD9MeV.csv \
  --axis-x-roi-mm -10 10 --axis-y-roi-mm -10 10 \
  --depth-roi-mm 0 60 --normalization peak \
  --output runs/pdd9-app100-calibrated-new
```
