# Configurable water-box simulation

In the simulation GUI choose **Water box · 3D dose**. Enter
**Water box size X Y Z (mm)** and **Dose voxel size X Y Z (mm)** as three numbers
separated by spaces. Z is along the beam. Each voxel dimension must divide the
corresponding box dimension exactly; mismatches are rejected before launch.
The default is a 100 × 100 × 100 mm box with 0.5 × 0.5 × 1 mm voxels.

The water-box form has no starting geometry preset. Select the applicator and
pattern directly, and use **Beam start X Y Z (mm)** to place the beam. The origin
is the water entrance centre: X/Y are transverse and negative Z is upstream in
air. For example, `10 -5 -20` places the beam 10 mm right, 5 mm below centre,
and 20 mm before the water. Direction stays +z. Leave coordinates blank to keep
the original placement. The starting reference is the effective source disc,
the full-machine applicator exit, or the saved recording-plane centre for replay;
the field label identifies it. The beam assembly moves together, preserving
source-to-collimator spacing and saved particle directions, energies and weights.
The incident scoring plane must remain upstream of the water, so a minibeam
assembly needs more clearance than an open exit disc.

The entrance remains at z = 51.6 mm, just after the collimator. Increasing depth
extends the box downstream. The world expands to contain it. Applicator,
minibeam pattern, spectrum and physics use the existing transport model.
The separate **GAF film · thin-slab dose** workflow retains the thin water surrogate
for film comparisons; its default GAF thickness is 0.5 mm. Internal case names
and existing run folders remain compatible. The GAF and water-box notebooks
now identify their respective targets explicitly.

Choose the exit-disc source, the full electronFLASH beamline, or saved
phase-space replay. For replay, select the ROOT file and its recorded stage:
post-collimator input goes directly into water; applicator-exit input passes
through the selected tungsten pattern. The applicator and post-collimator
pattern inherit from the input. Blank physics/cut overrides inherit from the
saved run, or use the usual source-model defaults for a newly generated beam.
Replay records cannot exceed the available forward records.

From the repository root, with its Python/Gate environment active:

```bash
python simulations/water_box.py --water-size-mm 100 100 100 \
  --dose-spacing-mm 0.5 0.5 1 --applicator disc70 --pattern slits17 \
  --beam-start-mm 10 -5 -20 \
  --events 100000 --threads 4 --output runs/water-box
```

For an existing phase space:

```bash
python simulations/water_box.py --source-model phase-space \
  --phase-space runs/full/phase_space.root --phase-space-stage post-collimator \
  --water-size-mm 100 100 100 --dose-spacing-mm 0.5 0.5 1 \
  --events 10000 --threads 1 --output runs/water-box-replay
```

For a full beamline replace the replay flags with `--source-model full-machine`.
The full 70 mm applicator retains the documented, unverified geometry assumptions.
The same `--water-size-mm` and `--dose-spacing-mm` flags are also accepted by
the existing slab/full/replay entry points.

## Preview geometry

Click **View target and beam geometry…** in the water-box or GAF task.
The window shows a rotatable 3D water target, a side view with the scoring plane,
and an entrance view. Dimensions and voxel counts come from the current form.
Change settings in the form and press **Refresh from simulation settings**.
For the water box, edit X/Y/Z in the preview, or click the entrance view to pick
X/Y, then choose **Apply to settings and preview**. This updates the form for
the next launch. **Use original placement** clears the coordinate override.
Replay inherits the saved applicator/pattern; tungsten is shown only when it is
included in that transport stage. The full upstream accelerator head is not
rendered, and the nominal footprint is not a dose prediction.

## Analyze with ROIs

Open [water_box_analysis.ipynb](https://github.com/francescouni0/electronflash-simulator/blob/main/notebooks/water_box_analysis.ipynb) and edit
its parameter cell:

- `RUN_DIR`: completed simulation folder.
- `DEPTHS_MM`: physical transverse-profile depths measured from the water
  entrance; a single number or several values. Neighbouring raw dose maps are
  linearly interpolated before profile extraction, normalization and PVDR.
  Exact scored centres use their original slices.
- `SLICE_INDEX`: `None` uses those depths. An integer selects only that scored
  z slice: `0` is the first layer, `9` the tenth. It overrides `DEPTHS_MM` and
  must lie inside the selected depth ROI. Profiles, transverse maps and film
  comparisons then use exactly one slice, without averaging along z.
- `X_ROI_MM`, `Y_ROI_MM`: field shown in dose maps; profiles keep that x range
  and average dose over the y interval.
- `DEPTH_ROI_MM`: depth range to analyze, or `None` for the full thickness.
- `AXIS_X_ROI_MM`, `AXIS_Y_ROI_MM`: fixed rectangle used for dose versus depth,
  contained in the selected analysis field. Centre it on the chosen beam X/Y
  coordinates for axis dose (zero for the original placement).

The notebook shows geometry, full transverse and longitudinal dose maps,
central-ROI and profile-field depth dose, linear/log transverse profiles, and
minibeam measurements where resolved. Full maps keep equal physical axis
scales and display the measurement regions as outlines.

Run all cells. Each requested depth is either a scored slice or an interpolated
estimate, labelled explicitly with its source indices, centres and weights.
The request must lie between scored centres inside the depth ROI; extrapolation
and borrowing slices from outside that ROI are disabled. Partial x/y voxels are weighted
by physical ROI overlap when computing means. ROIs outside the image are rejected.
By default, figures display inline without writing files. Set `SAVE_RESULTS=True`
to export figures, CSVs and settings into a fresh folder under
`runs/notebooks/water-box/`. Existing simulation data are read only.

For film comparison, enable `COMPARE_WITH_FILM` and set `FILM_PROFILE_CSV` to a
calibrated, straightened `profile.csv` from `scripts/prepare_film.py`. Section 9
compares it with the profiles at `DEPTHS_MM`, retaining their x ROI and y averaging
band (or only the slice chosen by `SLICE_INDEX`). Each comparison reports the
analyzed depth and its scored/interpolated provenance, with normalized profiles and
peak/valley markers, average-dose bars and residuals;
`SAVE_RESULTS=True` also exports comparison PNG/CSV/JSON files. This accepts a
bulk-water measurement geometry without imposing the slab's 0.5 mm target check.
See [film preparation](film-preparation.md) for the three-scan averaging and the
new `data/raw/191026` set.

For example, with 0.5 mm z voxels, `DEPTHS_MM=(2.0,)` and `SLICE_INDEX=None`
combine the raw maps at 1.75 and 2.25 mm (indices 3 and 4) with weights 0.5/0.5.
All transverse maps, profiles and comparisons use that same combined dose map.
Exports preserve the source indices, depths and weights. This is an interpolated
estimate from finite voxels, not an additional Monte Carlo scoring layer.

PVDR is **mean peak dose / mean inter-peak valley dose**, measured separately on
the native Monte Carlo and film grids inside the same aligned region. Both point
and window ratios are reported, with mean peak/valley doses, sample spacing and
peak counts. `PEAK_HALF_WIDTH_MM` and `VALLEY_HALF_WIDTH_MM` set the averaging
half-widths; zero uses a single detected sample. Unresolved/open fields and zero
valley doses retain dose means with unavailable PVDRs reported explicitly.

Average dose is computed **after normalizing each profile to its own maximum**,
using the same normalizers as the shape overlay. It uses physical overlap
lengths of native sample bins, including fractional edge bins; film is not first
downsampled to the MC grid. The report includes dimensionless means, MC−film in
percentage points, MC/film and percentage difference relative to the film mean.
There are no absolute-dose scale settings in this comparison. Exports include
`film_dose_pvdr_summary.csv`, normalized comparison CSVs and full JSON details.

For windowed PVDR, average samples inside each peak/valley window, then divide
the mean peak-window dose by the mean valley-window dose. This is a ratio of
means, not an average of individual peak/valley ratios. The default peak half-width
is zero; the default valley half-width is 0.2 mm, i.e. a 0.4 mm total window.
On a 0.5 mm sample grid it includes only the centre sample, so it reduces to
the point value. Windows do not interpolate or manufacture finer resolution.

Finite voxel dimensions already average dose spatially. A smaller analysis ROI
does not recover detail below the scoring grid. ROI dose is accumulated Gy;
the optional relative depth plot normalizes to its maximum within the chosen
depth interval. No source-history/replay exposure conversion is inferred.
