# electronFLASH Simulator — usage guide

The GUI has two particle-generation models: **Full beamline** and **Disc**.
Both run in OpenGATE. Full beamline now uses the accelerator and applicator
geometry reconstructed from the lab archive. The previous Gate advanced-example
model is retained only as historical vendor/reference data.

## Start

```bash
efsim
# Without installing the short launcher, from the repository root:
./scripts/efsim
# Alternative in an already activated environment with this repo installed:
python -m minibeam.gui
```

`bash scripts/install.sh` adds the `efsim` command ([installation](installation.md)).
The launcher prefers `.venv/efsim` in this checkout, then `.venv/native-jobs`,
`~/TPS/opengate_env` and `~/gate/opengate_env`. See [native jobs](native-jobs.md)
for runtime selection.
Transport scripts need the complete source checkout, including the EGS reference inputs.

The initial selection is **Box dose → Direct simulation → Full beamline** with
water, 9 MeV, 70 mm, open field and 10,000 upstream histories. The default
**Jobs** value of **auto** runs this example in one job with two threads.
Larger runs split according to [target and event count](native-jobs.md#new-runs).
Nothing starts until you choose **Run simulation**.

### Reading the views

Scroll over a panel to move just that slice. Hold Ctrl while scrolling to zoom
at the pointer. The toolbar's pan and zoom modes take priority. Displayed slice
numbers start at one. Saved image indices still start at zero. The axes show
image coordinates in millimetres. Read the dose status line for the physical
point at the intersection. Raw NumPy arrays have pixel coordinates.

**Results** gives priority to the selected run's top-level files. It omits
private campaign and recovery directories and lists up to 1,000 files. Open
a specific run folder to narrow a large list. Use the dose viewer for the
saved scale, reference, CT, isodoses and DVH. The quick preview scales each
slice independently.

## Find saved inputs

Open **Input library…** in the header, or **Search library…** below the CT or
phase-space path. The library searches this checkout in the background. Type
part of a run name, file path, model or DICOM series UID, and filter to phase
spaces or CT. Select a row to see its full path and metadata, then choose
**Use selected input**. No simulation starts when an input is selected.

CT volume candidates and DICOM acquisitions are listed separately; slices are
grouped by series UID. Selecting a bundled P01 acquisition also fills its
explicit structure, Body and target mappings. Selecting a different CT clears
previous masks and manual isocentre to avoid applying them to another image.
Ordinary imported volumes still require inspection and aligned masks.

Phase-space status checks completed provenance, recording stage and target-free
eligibility using the same rules as replay. Rejected entries stay visible with
their reason and cannot be selected. Particle records are checked when replay
is prepared; the library does not scan large ROOT payloads or CT pixels.

Use **Search another folder…** to include external inputs and **Refresh** to
discover new results. Additional folders stay in the library for this GUI
session. Hidden directories, environments, mask folders and the EGS reference
archive are omitted from recursive search; an explicitly chosen root can still
be searched directly.

## Choose a workspace

The navigation is divided into **Physics** and **Planning**:

- **Physics:** Box dose and Save phase space.
- **Planning → Clinical:** Patient CT, with target-guided positioning and structures.
- **Planning → Preclinical:** Mouse, with manual slice positioning, and Egg, with its bundled CT and embryo target.

Mouse and Egg show their example CT immediately when selected. Physics has
its own geometry editor; planning opens **Angles & structures…**. Direction,
isocentre and gap are edited there. **Fields & weights…** opens the visual
multi-field editor with direct weight editing and per-field beam settings.
The simulation form contains source, target/scoring and execution inputs.

Each task retains its own inputs while you switch workspaces. Selecting a
workspace never starts a simulation. Field weighting and dose transport are
unchanged by the navigation and editing controls.

| Task | Input | Transport/output |
|---|---|---|
| **Save phase space** | Full beamline or Disc | Target-free generation; records after the last collimator in `phase_space.root` |
| **Box dose → Direct simulation** | Full beamline or Disc | One coupled simulation into the selected homogeneous target material |
| **Box dose → Saved phase space** | Existing target-free ROOT file | Replay into the selected material with saved species, energies, directions, positions, and weights |
| **Planning → Clinical → Patient CT** | Existing target-free ROOT file, CT and aligned Body mask | Replay into the positioned CT |
| **Planning → Preclinical → Mouse** | Existing target-free ROOT file, mouse CT and aligned Body mask | Replay into the positioned mouse |
| **Planning → Preclinical → Egg** | Existing target-free ROOT file; bundled egg CT, Body and embryo target | Replay into the positioned egg |

Every dose task offers **Fields & weights…** in the geometry workspace: independent beams, directions,
isocentres and weights; shared target and scoring; individual dose maps and
a weighted total. The [egg and multiple-field guide](multiple-fields.md)
explains plan files, physical coordinates and the explicit normalization choices.

Replay defaults to all forward records once, one thread, without recycling.
Counts are transported particle records, distinct from the original upstream
histories. Complete source metadata must accompany the file. A beam saved with
a water/CT target present is rejected: forward selection cannot remove its
backscatter influence. The replay does not rebuild the archived head/collimator.
Existing `run.json` output directories cannot be overwritten; choose a new folder.

In **Save phase space**, tick **Record additional phase spaces**. Enter signed
world coordinates in mm in any combination of the X, Y and Z fields. A Z
plane is perpendicular to the beam, and Z=0 is the applicator exit. An X
plane lies in YZ and a Y plane lies in XZ. The side planes span the air
region downstream of the final collimator and record entries from either
side. Use them for diagnostics. Replay uses a downstream Z recording.

The geometry preview marks the plane orientations. The run report maps Z
planes first, then X and Y, to `phase_space_01.root`, `phase_space_02.root`,
and so on. The standard final recording is always `phase_space.root`. For Z
planes inside the beamline, choose a coordinate within one air-filled bore
segment, clear of material boundaries. A replay target must start downstream
of the selected Z recording.

The equivalent CLI options are `--phase-space-planes-mm` (or
`--phase-space-z-planes-mm`), `--phase-space-x-planes-mm` and
`--phase-space-y-planes-mm`. For example:

```bash
python simulations/electronflash.py --target beam \
  --phase-space-planes-mm 10 50 --phase-space-x-planes-mm -80 80 \
  --phase-space-y-planes-mm -80 80 --output runs/beam-with-side-planes
```

In **Box dose**, select **Target material** to score absorbed dose in water,
air, RW3 from the lab PEGS archive, PMMA, polystyrene, A-150 tissue-equivalent
plastic, compact bone, or aluminum. The material fills the homogeneous box;
the report identifies it and labels non-water outputs as dose to that material.
The water PDD comparison still uses water results.
[Geant4 material definitions](https://geant4.web.cern.ch/documentation/pipelines/master/bfad_html/ForApplicationDevelopers/Appendix/materialNames.html)

## Models and collimators

**Full beamline:** initially parallel electrons, Gaussian 0.5 mm FWHM spot,
reconstructed conical/annular head layers and physical applicator. TecaPeek uses
H 4.76%, C 76.19%, O 19.05% by mass, density 1.32 g/cm³. This replaces the
archive's carbon surrogate; the original PEGS files remain untouched. New runs
carry revision `full-beamline-hco-v1` with reference head dimensions, or
`full-beamline-hco-energy-v2` with an extended head. Earlier carbon-only results
are historical.

Applicators: 10, 30, 40, 70 and 100 mm. Spectra: 7/9 MeV and supplied virtual
12/15/20/25/30 MeV. These are continuous histograms with bin-width weighting.
9 MeV explicitly uses Oct24, including its recorded replacement of the missing
FINALE spectrum for 30/40 mm. Nominal spectrum energy is not its mean energy;
virtual spectra are not commissioned accelerator settings.

For **Full beamline above 9 MeV**, **Geometry dimensions → Energy-adjusted
estimate** extends the final straight PMMA tube and thickens the rectangular
shaper. These are provisional estimates, with resolved dimensions shown below
the geometry preview. They do not establish equal field shape or attenuation.
**Applicator length override** specifies the complete applicator component's
axial length; **Tungsten thickness per pair** sets each rectangular pair's
thickness. **Exit bore diameter** adjusts the downstream opening and the
connected taper. The archive's entrance, wall thickness, and nominal
collimator template selection are retained. **Applicator wall** offers the
reference PMMA, polycarbonate, polyethylene, lab H/C/O PEEK, and aluminum.
These are material choices for geometry studies. The run report records the
resolved bore and wall material.
Minibeam templates retain their original 5 mm thickness, as requested.
See [energy-dependent geometry](energy-geometry.md) for the calculation and
values. **Reference dimensions at every energy** reproduces the earlier fixed
geometry. Saved phase-space replay always inherits the recorded dimensions.

**Disc:** uniform, parallel source at the effective applicator exit with the
fixed supplied 9 MeV CSV spectrum. No upstream head or applicator walls are
transported. Radius and CSV overrides remain advanced controls.

Collimator choices are alternatives:

| Choice | Applicators | Controls |
|---|---|---|
| Open field | All | No external tungsten |
| Adjustable rectangular collimator | All | Xmin/Xmax/Ymin/Ymax, tungsten thickness per pair, rotation around beam, gap after applicator |
| 17 slits | 70 mm | 1 mm width, 3.1 mm pitch, 50 mm length |
| 23 slits | 70 mm | 1 mm width, 2 mm pitch, 50 mm length |
| Five slits | 10 mm | 1 mm width, 2 mm pitch, 10 mm length |

Templates are 5 mm tungsten; their rotation and gap are editable. Rectangular
collimation consists of two orthogonal pairs occupying approximately 7 mm.
Templates and rectangular pairs are never automatically stacked. Inherited
collimation in a saved beam cannot be removed or replaced during replay.

Both models default to Standard EM option 4, cuts 0.1 mm in air, 0.01 mm in the
external collimator and 0.01 mm in the target. Advanced overrides are recorded.
Replay inherits upstream physics and air material unless an available physics
control is explicitly overridden.

## Water and geometry

Default water: 100 × 100 × 100 mm, 1.25 mm dose voxels, 1 mm gap after the
final collimator (or applicator for open fields). Edit all three box dimensions
and voxel spacings; each water dimension must divide exactly by its spacing.
For a thin slab, reduce Z and its scoring step; for example 0.5 mm and 0.1 mm.
Depth zero in analysis is the water entrance, not the source or image centre.
A saved scoring plane must remain upstream of the new target; older recordings
farther from the collimator may require a larger target gap.

**View target and beam geometry…** opens rotatable 3D, side and front views.
Toggle the full head to inspect downstream details. It shows exact head layer
boundaries and nominal apertures; particle scattering and dose require transport.
For replay, upstream geometry is displayed as provenance only. CT is shown as a
rotated image bounding box; use the positioning viewer to inspect anatomy.

## Mouse and patient CT

CT input accepts a volume or DICOM slice-series folder; the selected series
and physical slice ordering are preserved. Use **Load bundled patient P01**
for the included volume, DICOM series and 13 structures.

Select an existing saved beam, CT and aligned Body mask. Image masks must share
the CT size, spacing, origin and direction. There is no silent resampling. Anatomy and colour-coded structures can be
viewed before choosing a saved beam; the viewer offers explicit Body/target
assignment, HU windows and a target-detail view. CT Y is reversed for display
without altering physical coordinates. See the [patient guide](patient-ct.md).

The axial, coronal, and sagittal panels use equal-sized viewports. Dashed
cyan shows the nominal applicator projected through the CT in each plane.
Shaded beam regions show the intersection with the current slice. Saved
phase-space files use their recorded bore and aperture geometry. Scroll to
browse slices and use **Ctrl+scroll** to zoom about the pointer. The
**Angles & structures…** window has a draggable divider, custom HU limits,
and **Reset zoom**.

- **Mouse:** retains slice browsing, click-to-aim and manual physical isocentre.
  Clearance uses the CT bounding box.
- **Patient:** additionally select an aligned target/lesion mask. The initial
  isocentre is its centroid. Select the beam direction, inspect the projected
  applicator and target contour, and use **Isocentre at target centre** or manual aiming.
  Clearance is measured from the saved beam plane to the upstream Body surface
  on the central beam ray. It is not a whole-aperture collision guarantee.

Axis directions or an arbitrary vector are in native CT physical coordinates.
Polar angle is measured from +Z; azimuth from +X towards +Y. These are explicit
physical angles, not an implicit IEC gantry/couch conversion. Applying viewer
changes updates the run form. Dose voxels are editable; the scoring box covers
the Body bounding region while the full CT remains in transport. Actual CT dose
spacing is fitted to that region and recorded in `run.json`.

GE scanner density interpolation with standard Schneider tissue compositions
remains **provisional**; standard Schneider mapping is an alternative. Reports
record the mapping, HU clamping, scoring region and placement.

## Terminal commands

These commands are examples, not automatically executed:

```bash
# Coupled water dose, same defaults as the GUI.
python simulations/electronflash.py --source-model full-machine --target water \
  --energy-mev 9 --applicator-mm 70 --field-mode open \
  --events 10000 --threads 2 --output runs/full-water-new

# Reusable target-free beam, 70 mm / 17 slits.
python simulations/electronflash.py --target beam --source-model full-machine \
  --applicator-mm 70 --field-mode template --pattern slits17 \
  --events 10000 --threads 2 --output runs/full-17slits-beam-new

# Replay every forward record once into water.
python simulations/electronflash.py --target water --source-model phase-space \
  --phase-space runs/full-17slits-beam-new/phase_space.root \
  --replay-threads 1 --output runs/replay-water-new

# Patient CT: use your explicit aligned images and existing saved beam.
python simulations/electronflash.py --target ct --source-model phase-space \
  --phase-space runs/full-17slits-beam-new/phase_space.root \
  --ct data/local/patient/ct.mha --body-mask data/local/patient/body.mha \
  --ct-positioning patient --target-mask data/local/patient/target.mha \
  --beam-direction=+y --clearance-mm 1 --dose-spacing-mm 1.25 1.25 1.25 \
  --output runs/patient-new
```

Legacy `slab.py`, `water_box.py`, `full_electronflash.py`, `slab_replay.py` and
`egs_article.py` commands delegate to the shared workflow. The old `egs-machine`
CLI name aliases Full beamline; it does not execute EGS. Historical commands
must not be used to claim reproduction of the removed Gate-example model.

## View existing dose, isodoses and DVHs

Choose **Open dose…** in the app header, or select a saved image in **Results**
and click **Dose / isodoses / DVH…**. Supported images are MHD, MHA, NIfTI and
NRRD. The viewer's **Open run folder…** finds `combined_dose.mhd`, `ct_dose.mhd`,
`phantom_dose.mhd` or `native_dose.mhd`. This does not launch transport, change
the current simulation settings or write to the run folder. Runs still marked
running are not opened, to avoid reading output while it is being written.

The **Dose & isodoses** tab shows three image-axis views at one slice
intersection. Use the X/Y/Z sliders to browse. The default contours are
10, 20, 50, 80 and 95 percent of one shared reference dose; edit these values
and press **Apply**. The reference initially equals the global dose maximum.
Toggle **Show dose as % of reference** to show saved values and units instead.
Absolute Gy for a number of pulses is available only for calibrated beams; see
[Absolute dose and pulses](absolute-dose.md).

CT and structures are read from run metadata when their paths are available.
Use **Load CT…**, **Load structures…** (an existing `structures.json`) or
**Load mask folder…** to select matching files manually. RTSTRUCT can be
converted to aligned masks with the existing CT structure-import tools first.
Overlays are resampled in physical coordinates onto the dose grid: linear CT,
nearest-neighbour masks. Slice coordinates follow the dose image axes, including
oblique grids; the displayed CT Y convention matches the geometry viewer.

The **DVH & structure statistics** tab selects the scored volume or individual
structures and shows cumulative volume receiving at least each dose. Histograms,
volumes and D95 use the scored dose-grid voxels; coarse scoring can affect small
structures. D95 is the dose exceeded by 95% of the selected region's voxel
volume. The table follows the selected saved-dose or percentage display units.
The original mask is also checked for physical coverage: a region extending
outside the scored grid is labelled with its coverage and has no complete DVH.
Missing coverage is not filled with zero dose. Structures with no dose-grid
voxels are also reported explicitly.

No viewer action starts, stops or restarts a simulation. If the application is
already running while its source code is updated, wait for its simulation to
finish before restarting the app to load the new viewer.

## Analysis and PDD reference

Analysis stays outside the GUI. Use `slab_analysis.ipynb` for the complete
minibeam slab analysis, `water_box_analysis.ipynb` for arbitrary water depths,
and the CT notebooks for anatomical analysis. Keep physical-mm ROIs explicit.
Prepare GAF scans separately: calibrate, straighten and export dose-profile CSVs.

`scripts/compare_pdd.py` compares an explicitly selected water dose with a CSV
reference. It requires X/Y averaging ROIs, a depth ROI and a normalization policy.
It exports raw mean Gy, normalized PDD, residuals, R90/R80, a figure and a report.
Peak normalization is a shape comparison, not an absolute-dose validation.

The selected legacy curve is tracked portably as
`data/reference/flashdiamond-PDD9MeV.csv`, with workbook provenance in its JSON
sidecar. It is a **FlashDiamond measurement**, not EGS simulated dose. The first
requested comparison is **9 MeV, 100 mm, open field**; the workbook PDD sheet
does not itself specify the applicator. The initial analysis used X/Y −1.25
through +1.25 mm, depths 0–60 mm and independent peak normalization; see
[the initial report](pdd9-app100-initial.md). The subsequent **5-million-history
ROI study** supports a central **20 × 20 mm ROI** for this 100 mm open field,
with a 10 × 10 mm sensitivity comparison. The user then identified that scanner zero is 3 mm physical depth. The
reference CSV now includes this **+3 mm depth calibration**, with original
coordinates preserved in `flashdiamond-PDD9MeV-raw.csv`. It must not be shifted
again. The corrected 5M / 20 mm comparison has RMSE **0.59 percentage points**,
R90 **26.14 / 26.14 mm**, and R80 **29.86 / 29.73 mm** (Gate/reference).
See [the corrected PDD report](pdd9-app100-depth-corrected.md); earlier reports
remain historical uncorrected comparisons.

Transport/analysis commands for the higher-statistics open-field PDD (choose
fresh output folders when repeating):

```bash
python simulations/electronflash.py --target water --source-model full-machine \
  --energy-mev 9 --applicator-mm 100 --field-mode open \
  --water-size-mm 100 100 100 --dose-spacing-mm 1.25 1.25 1.25 \
  --clearance-mm 1 --events 5000000 --threads 8 --seed 20261103 --physics standard \
  --world-cut-mm 0.1 --collimator-cut-mm 0.01 --phantom-cut-mm 0.01 \
  --output runs/pdd9-app100-hco-new

python scripts/compare_pdd.py --run runs/pdd9-app100-hco-new \
  --dose runs/pdd9-app100-hco-new/phantom_dose.mhd \
  --reference data/reference/flashdiamond-PDD9MeV.csv \
  --axis-x-roi-mm -10 10 --axis-y-roi-mm -10 10 \
  --depth-roi-mm 0 60 --normalization peak \
  --output runs/pdd9-app100-comparison-new
```

### Prescription in clinical and preclinical planning

CT, mouse and egg planning offer **Prescription dose (Gy)**, **Prescribe to** and
**Working point Wp**. Leave the dose blank to retain unscaled Monte Carlo results.
The prescription applies at a reference, never at the maximum: the target mean
(default when a target mask is given), D50 or D95, or the isocentre. It sets one
scale, prescribed Gy / dose at the reference; the dose map keeps its shape, so
hotspots show their true value above 100 %.

With an output calibration the scale becomes whole pulses at the chosen Wp, and
the report gives the dose delivered at the reference after rounding and the
maximum. Without one it stays a relative scaling. Transport events, raw images
and uncertainty values keep their original meaning. For multiple fields the
prescription applies once to the weighted combined dose. See
[Absolute dose and pulses](absolute-dose.md).

Open the saved dose viewer to see Gy in slices, isodoses, DVHs and statistics.
Matching run prescriptions and pulses load automatically. The viewer's **Delivery**
panel recomputes pulses for another dose or reference without writing files.
Notebooks continue to use their own normalization settings.

CLI equivalents: `--prescription-gy 2 --prescription-isodose-percent 90`.

### Compact monitoring and live logs

**Compact monitor during run** is enabled by default for newly launched jobs.
It hides the planning window, closes geometry/dose visualization windows and releases
cached anatomy, dose arrays and preview plots. A small monitor retains live output,
elapsed time, last-output age, worker resident-memory estimates and Stop.
**Restore planning GUI**, or closing the monitor window, restores planning without
stopping the simulation. The GUI process and its imported libraries remain resident;
this reduces visualization memory, not Geant4's scoring-grid or worker memory.
Worker memory is the sum of process RSS values and can count shared pages more than once.

The GUI enables OpenGATE's native progress display and accepts carriage-return
updates without waiting for newlines. Multi-field transport output is streamed to
both the GUI and each field's `transport.log`. During preparation or silent native
work, elapsed time and last-output age remain visible; no estimated event percentage
is invented. These changes apply to new GUI processes and newly launched jobs.

### Choosing phase-space replay size

Selecting a phase space shows the stored particle count from its ROOT header, without
scanning particle arrays. This is an upper bound on replayable forward records,
not the number of original source histories in `stats.json`.
**Check exact forward count** explicitly scans only direction Z in bounded chunks,
off the UI thread, and displays the number with `PreDirection_Z > 0`.
After that check, **Use 1%**, **Use 10%**, or **Use all** sets the replay count;
percentages round down to a multiple of replay threads. You can also type a count.
Blank means all forward records. No particles are recycled.

A smaller replay transports the first requested forward records, not a random sample.
The existing multiple-field **Per original primary** normalization requires a full
forward replay. For a smaller exploratory replay, choose **Accumulated simulation
dose** and, if desired, prescription scaling; that does not establish per-primary
calibration. Reducing events mainly reduces run time; voxel spacing/grid dimensions
and thread count have a much larger influence on transport RAM.

### Reduce CT transport geometry

**CT transport voxel X Y Z (mm; blank = native)** controls the anatomy grid used by
Geant4, independently of **Dose voxel X Y Z**. Previously, increasing dose spacing
left the full native-resolution CT in transport. A blank transport setting retains
that behavior. A specified spacing only coarsens axes; it never silently upsamples.

The geometry preview and run log show native and prepared CT voxel counts. The
prepared grid retains the full CT's outer physical bounds, centre and direction.
Actual voxel spacing is adjusted slightly to tile those bounds exactly. Native
Body/target masks still determine beam placement and the scoring crop; source CT
and structure files are not changed. HU is interpolated linearly into a float32
prepared CT in the new run folder. Coarsening changes the transport anatomy and
needs a resolution-convergence comparison before using it for final dose results.

For examples of the available reduction, rather than validated final resolutions:

| CT | Example transport spacing | Native voxels | Prepared voxels |
| --- | --- | ---: | ---: |
| Bundled mouse head | `0.2 0.2 0.2` mm | 24,664,500 | 602,680 |
| Bundled egg | `1 1 1.25` mm | 33,816,576 | 5,581,056 |

In the GUI, enter these values in the transport field and inspect the reported grid.
The CLI equivalent is `--ct-voxel-mm 1 1 1.25`. The dose grid remains independently
configured; a very fine dose grid or many replay workers can still consume substantial
RAM. Replay event count controls transport work, not the size of either image grid.

Material-domain validation now processes one CT plane at a time with sorted interval
lookups, including gap and upper-bound checks, instead of allocating full-volume masks
for every material interval. Run reports record the prepared transport geometry, and
multi-field summation checks that fields used the same transport grid.

### Phase-space preparation cache

New replay runs reuse completed validation summaries, SHA-256 checksums and normalized
forward ROOT files under `data/local/phase-space-cache/`. Select another cache location
with `EFSIM_PHASE_SPACE_CACHE=/path/on/local/ssd`. The same cache serves water and CT
replays and individual fields. The GUI can show exact forward counts immediately
when a valid validation summary is already available.

An uncached source still needs one full validation pass and one full checksum pass,
plus forward export. These stages report progress periodically. Subsequent uses skip
those scans for an unchanged source and reuse a prepared ROOT for the same replay
record limit. Small replays export only the first requested forward records; full
replays retain every forward record. Particle values and ordering are preserved.
The cache does not change transport event counts or per-primary normalization rules.

Reuse checks the source's resolved path, size, device/inode, nanosecond modification
and change times. Cached SHA-256 values are reused after these identity checks, rather
than recomputed for every field. Validator/export implementation changes also invalidate
the relevant preparation. Cache publication is atomic; concurrent workers share a lock,
and a source changed during preparation is rejected. Prepared-file identity is checked
before reuse. Source ROOT files and existing run folders are never rewritten by caching.

Each new run's `incident.root` is a read-only hard link to shared prepared particle
bytes, with its own provenance JSON. On a different filesystem a symbolic link is
used instead; its target must remain available. Keep the cache while linked runs are
in use, and copy dereferenced particle files when making a portable archive. The
cache can contain large prepared ROOT files and is not automatically evicted. Deleting
unused cache entries simply requires preparation again on the next use.

### Diagnose CT crashes and memory peaks

The shared simulation CLI runs native transport in its existing workflow process.
A multi-field plan still launches and waits for a fresh isolated CLI per field;
fields are sequential. Removing the extra Gate subprocess avoids duplicating the
workflow's prepared Python state. Library callers of `run_simulation` retain the
separate-process default unless they explicitly request otherwise.

Future runs write `resources.jsonl` during preparation and transport. Multi-field
runs also write `process-resources.jsonl` per field from a sampler in the parent
process, independent of the native engine's Python GIL. Samples are flushed to disk
every five seconds and include process-tree RSS, anonymous RSS, largest process
high-water RSS, Linux available memory and swap. RSS sums can count shared pages
multiple times. These values do not measure Windows host committed memory.

Native Python fault traces go to the transport log, and a field terminated by a
signal records that signal and its exit status in the failure report. After a host
restart a report may remain marked running; that is not evidence the process survived.
A Windows freeze/reboot needs host event records as well as Linux memory observations;
coarsening images or adding RAM alone does not establish or fix its cause.

### Continue remaining fields after an interruption

Use **Fields & weights → Load run…**, select the interrupted run folder, then choose
**Resume unfinished fields**. The run reuses completed field doses, preserves
interrupted attempts and runs only the remaining fields before summation. You can
change the unfinished field's worker count in **Beam settings…** before resuming.
An unchanged native campaign reuses completed jobs within an unfinished
field. An edited field or interrupted single simulation restarts that field.
See [resume details and CLI usage](multiple-fields.md#resume-an-interrupted-field-plan).

## Native jobs and recovery

For job sizing and recovery in the pinned OpenGATE
environment, see [Native OpenGATE multi-job runs](native-jobs.md).
