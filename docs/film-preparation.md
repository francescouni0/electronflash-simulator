# Prepare GAF profiles before comparison

Film preparation is a separate script. Its order is:

1. Compute the arithmetic mean of the repeated **red-channel intensities**, separately before and after irradiation. With three repeats this is `(scan_001 + scan_002 + scan_003) / 3`, kept in floating point.
2. Convert net optical density to dose using the calibration JSON.
3. Estimate the beam-stripe tilt inside the film, excluding its outer edges.
4. Rotate the calibrated dose map to make the stripes parallel to a scanner axis.
5. Average dose **along the straightened stripes** and export the profile **across** them.

The slab and water-box notebooks read the same resulting two-column CSV. They
do not process TIFFs or attempt to straighten a profile after averaging. The
calibration uses `netOD = log10(mean_before / mean_after)`; it does not average
three independently calibrated dose maps. `film.json` records the averaging
method, before/after counts and scan filenames; the script also prints the counts.

## Prepare one film

From the repository root:

```bash
source .venv/efsim/bin/activate
python scripts/prepare_film.py --film gaf7 \
  --registration center-crop --output runs/film-prepared
```

The provided before/after scans have different dimensions. This command explicitly
uses exploratory centre cropping. Use registered scans with the default `strict`
mode when registration has been established. Straightening the dose pattern is
a different operation from registering before/after scans.

## Prepare several films

```bash
python scripts/prepare_film.py --film gaf2 gaf5 gaf7 \
  --registration center-crop --output runs/film-prepared-new
```

Omit `--film` to process every identifier with at least three before and three
after scans. Films lacking paired repeats are listed and skipped. Each film has
its own output subfolder. Use a fresh output folder for each preparation session
to keep the previous results.

## Scans from 19 October 2026

The added post-irradiation files are in `data/raw/191026`: GAF1–4, each with
repeats `_001`, `_002`, `_003`. The available baseline is
`data/raw/film/before` (original May acquisition). The exploratory outputs in
`runs/film-191026/gaf1` through `gaf4` use this reference and centre cropping:

```bash
python scripts/prepare_film.py --before data/raw/film/before \
  --after data/raw/191026 --film gaf1 gaf2 gaf3 gaf4 \
  --registration center-crop --output runs/film-191026
```

The repository does not establish that these May and October identifiers refer
to the same physical films. These preparations therefore keep baseline pairing
and registration unverified; they support exploratory shape comparisons. Their
reports record the exact reference and post-irradiation scan paths. Use verified
matching before scans for an established before/after calibration.

## Inspect the result

In each film's folder:

| File | Meaning |
| --- | --- |
| `dose_Gy.npy` | Original calibrated dose map, before straightening |
| `netOD.npy` | Original net optical density |
| `dose_straight_Gy.npy` | Dose map after physical rotation |
| `straightening.png` | Original/corrected maps with a common dose scale; cyan box marks the extraction band |
| `profile.csv` | **Comparison input:** position in mm, calibrated dose in Gy |
| `profile.png` | The extracted profile |
| `profile_coverage.csv` | Valid pixel fraction at each profile position |
| `film.json` | Scan averaging method, counts and filenames, calibration, fingerprints, rotation, spacing and extraction settings |
| `angle_search.csv` | Projection contrast across trial angles |

Review the corrected stripes and the cyan box. Display scaling suppresses bright
edge artifacts, but **saved dose values are not clipped or normalized**. Rotated
corners and invalid optical density remain missing values, not zero-dose valleys.

The correction is a rigid rotation in physical millimetres with bilinear
interpolation. It accounts for different x/y pixel sizes. Automatic rotation
maximizes the contrast of the transverse projection in an interior rectangle.
`--lateral auto` selects whether x or y is across the field. Check the preview,
particularly for broad fields without repeated minibeam stripes.

## Adjust straightening or extraction

```bash
python scripts/prepare_film.py --film gaf7 --registration center-crop \
  --straighten-angle-deg 2.66 --lateral y \
  --band-mm 4 --band-center-mm 0 --profile-roi-mm -25 25 \
  --output runs/film-manual
```

- `--straighten-angle-deg`: applied rotation in degrees. Positive rotates
  counterclockwise in the displayed dose map; omit it for automatic estimation.
- `--angle-limit-deg`: automatic search range, default ±8 degrees.
- `--angle-roi-mm XMIN XMAX YMIN YMAX`: region used to estimate tilt. By default,
  the outer 12.5% of the image on each side is excluded.
- `--lateral x|y|auto`: axis across the straightened stripes. GAF7 uses y.
- `--band-mm`: **total** averaging width along the stripes. For GAF7, 4 mm
  averages corrected x positions from −2 to +2 mm.
- `--band-center-mm`: move that averaging strip along the stripes.
- `--profile-roi-mm MIN MAX`: exported range across the stripes; default −25 to
  +25 mm. Zero is the centre of the registered/cropped scan after rotation.
- `--min-valid-fraction`: minimum finite pixel fraction per exported position,
  default 0.9. The actual coverage is saved. Unsupported rows are not silently
  dropped or bridged; choose a valid band and region if extraction stops.

## Use the prepared CSV

In `notebooks/slab_analysis.ipynb`, enable `COMPARE_WITH_FILM` and set:

```python
FILM_PROFILE_CSV = ROOT / "runs/film-prepared/gaf7/profile.csv"
```

The notebook depth-projects the updated 0.5 mm film-equivalent water target,
shows the saved straightening preview, and compares that profile
with its extracted slab profile. Translation and normalization are explicit
comparison settings. Calibration and exposure normalization remain separate
from geometric straightening.

In `notebooks/water_box_analysis.ipynb`, set `COMPARE_WITH_FILM=True` and
`FILM_PROFILE_CSV` in section 1. Section 9 compares that film with each profile
already shown at `DEPTHS_MM`, using the same `X_ROI_MM` and physical y-band mean
over `Y_ROI_MM`. For one known film depth, select just that depth. Raw maps are
linearly interpolated between neighbouring scored centres before extraction,
normalization and PVDR. Source indices, centres and weights are reported and
exported; exact scored centres and explicit slice indices use one slice.
The notebook does not average through the
whole water box or require a 0.5 mm target. The film measurement still needs the
corresponding depth and scattering geometry. Normalized overlays and residuals
display inline. `SAVE_RESULTS=True` also exports comparison PNG/CSV/JSON files
alongside the water-box analysis, including film inputs and comparison settings.

The film comparison also reports point and window PVDR for both profiles, plus
mean **normalized** dose, MC/film, MC−film in percentage points and relative
difference. Each profile is divided by its own maximum before its native sample
bins are averaged over the aligned common region. Peak/valley markers show
detection; unresolved fields remain available for mean-dose comparison.
`SLICE_INDEX=9`, for example, restricts the water
profiles, maps and comparisons to the tenth scored z layer. The actual depth is
reported, and no z projection is applied.
