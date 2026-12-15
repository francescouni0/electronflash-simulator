# Mouse open-field workflow

The current mouse prototype is a **10 mm diameter effective exit disc**, traveling
along world +z, with **no tungsten collimator**. Select `mouse10`, `disc10` and
`open`. The source radius is 5 mm. `mouse5` remains available for the original
five-slit experiment. The full beamline also has a reference 10 mm applicator
with 203 mm axial length from the archived BEAMnrc input; independent physical
verification of those reference dimensions is not documented here.

## Direct disc on preclinical CT

In **Planning → Preclinical → Mouse** (or **Egg**), set **Beam input** to
**Direct disc · effective source**. The default is a **10 mm diameter open
disc**. Set the source-particle count and threads, then use the CT viewer to
set direction, isocentre and clearance. No saved ROOT beam is needed. Native
jobs, field weights, prescription and dose/DVH viewing use the existing controls.

This is a uniform, parallel effective source using the supplied 9 MeV exit
spectrum or an explicit spectrum CSV. It omits the upstream beamline. Direct
runs are recorded as `ct_direct`, with counts in disc-source histories;
saved-beam CT remains `ct_replay`, counted in replayed particle records.
Per-primary field normalization divides direct-disc dose by its launched source
particles. This is a different basis from original accelerator histories.

The source is at world z=0. The CT placement maps the selected native beam
direction to world +z and places the CT/Body downstream by the chosen clearance,
as shown in the preview. With jaws or a minibeam template selected, clearance
is measured from the final collimator exit. The same collimator controls as
water-disc runs are available: rectangular limits/thickness, supported slit
templates, gap and rotation, alongside radius, spectrum and particle controls.

## GUI

`minibeam-gui` offers four tasks:

1. **Generate phase space**: effective disc or full beamline, with no target.
2. **GAF film · thin-slab dose**: effective disc, full beamline or saved phase space.
3. **Water box · 3D dose**: configurable water volume and scoring grid.
4. **Simulate dose in CT**: generate a beam or reuse saved phase space.

Controls appear only when applicable. An open field has no tungsten production
cut. Beam generation has no target cut. Full-machine sources have no effective
source overrides. Saved-beam settings inherit upstream physics; explicit
advanced overrides remain possible. For a water replay, the recorded plane is
detected from known filenames or export metadata. External files need an
explicit plane selection when it cannot be detected.

The CT task starts with the 10 mm open-disc prototype. Select the CT, then click
**View CT and position beam…**. Browse the three orthogonal image slices using
the sliders. Click a slice to set the anatomical aim point; the other coordinate
comes from the current slice. Select one of six native physical beam directions.
**Apply placement** updates the simulation form. It does not start transport.
The preview can also save a placement JSON for the validation notebook.

Simulation output folders may already contain placement JSON files or other
files. Those files are retained; simulation outputs with the same filenames
are replaced when running again in that folder, including forward exports.

The cyan outline is a nominal parallel field, not a predicted dose boundary.
For saved beams it uses the recorded applicator diameter where available;
external beams without diameter metadata show an explicitly assumed 10 mm
outline. Particle positions and angles in the saved beam determine transport.

Coordinates are native CT physical xyz in millimetres. Slice axes follow the
image-index axes, including for signed or oblique CT directions. The source
stays fixed and the CT is placed so the beam axis passes through the aim point.
The same placement function drives the GUI, simulation and validation notebook.

**Air gap after scoring plane** is measured to the upstream CT bounding-box
face, not to skin. For the open prototype, the scoring plane is centered at
z=42.6 mm and is 0.01 mm thick, just after the source exit at z=42.5 mm.
The preview uses the nominal downstream plane bound. Replay uses actual saved
particle-position bounds, which can differ within that thin scoring plane.
The legacy `--ct-center-mm` world-coordinate placement remains available on
the command line; it is mutually exclusive with an anatomical aim point.

## Validation notebook

Open `notebooks/mouse_validation.ipynb` in the simulation environment.

- Leave `RUN_DIR=None` for CT and nominal-field geometry inspection.
- Optionally set `PLACEMENT_JSON` to a GUI preview export.
- Set `RUN_DIR` to the main workflow folder (for example `runs/provatopo`),
  its `ct/` subfolder, or a standalone CT replay folder for dose overlays, physical depth and
  transverse line profiles, event-count checks, material-label summary and
  energy-deposition uncertainty.
- Set `COMPARE_RUNS` to additional workflow folders or direct CT folders to compare centerline
  dose per replay record, normalized profile shapes and run settings.
- Set `SAVE_RESULTS=True` to write a fresh report under
  `runs/notebooks/mouse-validation/`. The default saves nothing.

Completed run metadata takes precedence over prototype parameters. Comparisons
require the same CT data and, where recorded, the same aim point and direction.
The notebook never launches transport. Material-label plots/counts do not
establish the physical validity of the HU-to-material conversion. Review HU
mapping and material definitions separately. Voxel uncertainty excludes saved
upstream beam uncertainty. Per-replay-record normalization does not automatically
match original source exposure. The CT input is a cropped mouse head.

## Command line

A small workflow for checking execution (not statistical convergence):

```bash
python scripts/run_ct.py --case mouse10 --applicator disc10 --pattern open \
  --events 10000 --threads 2 --replay-events 1000 --replay-threads 1 \
  --output runs/mouse-open-check
```

Add `--dry-run` to inspect commands without transport. An anatomical aim point
can be passed with `--beam-target-mm X Y Z`, alongside `--beam-direction`,
`--clearance-mm` and `--dose-spacing-mm`. The generated CT run is in `ct/`.

To reuse an existing beam:

```bash
python simulations/ct.py --ct data/raw/ct/mouse_head.mha \
  --phase-space runs/mouse-open-check/beam/incident.root \
  --events 1000 --threads 1 --output runs/mouse-open-replay
```

Omitting `--events` uses all forward records. The count must divide evenly across
threads. Raw phase-space inputs containing backward crossings are selected to
forward-only records in the new output folder. Already-forward input is reused.
No records are recycled, and workers receive disjoint ranges.

## Code organization

Keep the implementation direct: geometry and units in
`simulation/ct_geometry.py`, source replay in `simulation/phase_space_source.py`,
plots/profiles in `analysis/ct_validation.py`, GUI fields and command composition
in `gui/commands.py`. Reuse these functions in notebooks and runners instead of
copying geometry or validation. Catch errors at user-facing boundaries; preserve
checks that prevent invalid geometry, mixed units, invalid inputs or repeated
particle records. Keep vendor geometry and validated numerical methods intact
unless a scientific change is intended and tested.
