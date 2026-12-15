# Standard article and experimental analysis

Run from the repository root in the analysis environment:

```bash
python -m pip install -e '.[article-analysis]'
python scripts/analyze_article.py --config configs/article-analysis-water.json \
  --output runs/article-analysis-water
```

The supplied water example analyzes the small run in the EGS workflow guide.
It explicitly specifies the global water entrance and physical selection.
Adapt these settings to a different run; no file or patient is selected by glob.
Output must be a new or empty folder.

## Modes and configuration

All modes require `reference_image`, `analysis_roi_mm` as physical-mm minimum
and maximum XYZ corners, and explicit named `fields` with dose paths.
Image geometry is respected; optional `source_to_reference_mm` is a rigid 4×4
transform. DOSXYZ `.3ddose` uses cm boundaries converted to mm, and needs an
explicit `coordinate_system` (`LPS`/`RAS`) or registration transform. A dose grid
is resampled physically onto the selected CT/reference grid, never resized by
shape or repaired with patient-specific flips. Selected Body coverage is checked.
True nonuniform EGS grids are rejected; small printed-boundary roundoff is
recorded. Dose/uncertainty counts and N+1 voxel boundaries are validated.

`structures` maps explicit names to masks, labelled/vector segmentation
components, or RTSTRUCT specifications. The required patient masks are `Body`
and `PTV`. For an OAR, set its `organ_type` to one of `brain_stem`, `optic_nerve`,
`chiasm`, `spinal_cord`, `brain`, `anterior_chamber`, `lens`, `eye`, or supply
explicit constraints. NIfTI masks use SimpleITK; RTDOSE needs pydicom and RTSTRUCT
conversion optionally uses PlatiPy. Archival analysis modules are never imported.
Clipping a structure to the global ROI requires `allow_partial_structures=true`.

### Article mode

Copy `configs/article-analysis-patient.json`, replace the private paths and set
the physical ROI to the intended anatomy. The SRT dose provides the target D95.
Each field is normalized to that D95, two-field weights are scanned from10–90%
in5% increments, and every mixed candidate is normalized again to the same D95.
The default prescription is27Gy, independently recorded from reference D95.

The report contains Dmean/Dmax/D2/D5/D90/D95/D98, volume-specific OAR constraints,
CI, HI, DHI and Body-minus-PTV excess-dose BI. HI is reported as fraction and
percent; the fraction enters `CI + DHI + 1 - HI`. Table2 rules are configurable.
Where one organ has multiple constraints, its worst rule is used, then weighted
organ scores are summed; this policy is explicit because the reference does not
specify an aggregation rule. Missing organs and structures too small for a
specified cc metric are reported, not invented.

A candidate's individual field contributions are divided by2Gy at Dmax to
report continuous pulse equivalents. A contribution below one pulse rejects
the candidate's feasibility. Counts are not rounded into a purported delivery
schedule. `plan_scores.csv` reports all candidates and their status.

DMF1.1–1.7 in0.05 increments applies only to explicitly mapped OAR voxels outside
PTV, with physical dose≥5Gy and mean dose rate≥40Gy/s. Mean rate is physical dose
/ explicit `irradiation_duration_s`. Missing duration disables DMF. Eligible dose
is divided by DMF in separate effective-dose maps; physical maps remain separate.
These are the requested research assumptions, not a measurement of a FLASH effect.

### Experimental mode

`configs/article-analysis-experimental.json` shows measured dose-per-pulse
calibration. Each field supplies its water reference and water ROI:

`dose scale = measured_Gy_per_pulse × integer pulses / simulated water PDD maximum`.

Field-specific calibration can override the common settings. Optional
`experimental_mixtures` use explicit named-field weights. They do not invoke
article D95 matching or DMF implicitly.

### Commissioning mode

The water example uses `mode=commissioning`: stored dose is analyzed without
assuming exposure. PDD, distalR90/R80 and lateral90%/80% coverage are extracted
from `beam_samples`. This creates water-database measurements; it is not another
patient treatment-normalization mode.

## Physical ROIs and exports

Each `beam_samples` entry declares beam origin/direction, a perpendicular
`u_direction`, depth interval/step, transverse range, band, profile depths and
`pdd_roi` (`disk`, `annulus`, or `rectangle`). All distances are mm. Sampling
interpolates the scored image; it does not create finer physical resolution.
Requested points must remain within scored support and the selected global ROI.
Every exported profile/figure has a recorded selection. The archival helper's
4-pixel ring and seven-pixel bands are not silently reused.

CSV files contain structure metrics, physical plan scores, DMF scores, profiles,
PDD and DVHs. `analysis.json` records conventions and all candidates; `inputs.json`
fingerprints inputs including MHD RAW companions. Use explicit `export_details`
and `export_dose_maps` lists to limit large image exports. Candidate doses are
processed successively, rather than storing a full dose volume for every weight.
Voxel errors are not treated as independent ROI/PVDR errors; the required
history correlations and upstream phase-space uncertainty are not inferred.
