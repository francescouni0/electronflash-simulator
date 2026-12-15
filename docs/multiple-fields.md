# Egg CT and multiple-field simulations

Start the GUI with `efsim`. **Planning → Preclinical → Egg** loads the prepared egg CT, its four
structures, BODY and the Embryo EDD6 target. **Planning → Clinical → Patient CT** handles patients;
**Planning → Preclinical → Mouse** handles mice. **Physics → Water dose** uses an editable water box. Each dose workflow
has **Fields & weights…** in the geometry workspace.

## Set up the egg

1. Select **Planning → Preclinical → Egg**.
2. Use **Search library…** to choose an existing target-free phase space.
3. The example anatomy appears immediately. Open **Angles & structures…**. BODY determines the surface gap and
   scoring crop; Embryo EDD6 provides the default isocentre. Air chamber,
   membrane and embryo contours can be shown or hidden.
4. Choose an axis, polar/azimuth angles, arbitrary vector or manual isocentre,
   then apply the placement. Displayed CT Y is reversed; physical coordinates
   and simulation data are unchanged.

The bundle is under `data/phantoms/egg/`: HU volume, 129 individual DICOM
slices, linked RTSTRUCT, four aligned masks and checksums. The uploaded `egg/`
folder remains locally as the original source. The ordinary CT density/tissue
mapping is provisional for egg tissue and shell; contours do not assign
special shell/yolk materials. See [dataset notes](https://github.com/francescouni0/electronflash-simulator/blob/main/data/phantoms/egg/README.md).

In the Egg workspace, **Target & scoring → Acrylic enclosure → Seat egg in acrylic
enclosure** mounts the bundled egg with its narrow pole in the STL shelf opening.
This setting applies to every field. The default is **Egg only**. For JSON plans,
set `"ct-egg-enclosure": "on"` under shared `settings`; the equivalent simulation
flag is `--ct-egg-enclosure on`.

Choose **Seat egg in water-filled acrylic enclosure** to fill the interior up to
the open top rim, including below the shelf. Water replaces the exterior CT
material inside the cavity. The egg Body, acrylic and any explicit support keep
mask take priority. The slice preview shows water in blue, and runs export
`egg_water_mask.mhd` with the simulated fill volume in `run.json`.
Use `--ct-egg-enclosure water` or `"ct-egg-enclosure": "water"` in shared plan settings.

The CAD is sampled on the CT transport grid as PMMA. The calculation zone
must contain the whole egg, and transport voxels must be no larger than the
5 mm acrylic walls and shelf. Finer spacing resolves the rim more closely.
Dose scoring uses the selected native CT region. Beam clearance
is measured to the upstream face of the entire transport box when the enclosure
is enabled, so the beam starts before the assembly. This can increase the
air gap to the egg. Check the fitted depth, CAD fingerprint, and material in
`run.json`, or open `material_qc.json` to inspect the exported acrylic mask.

## Add and position fields

Open **Fields & weights…** in the selected target's geometry workspace. The
first field starts with the workspace beam settings.

- **Add field** copies the workspace beam; **Duplicate** copies the selected
  field. Each field has its own name, source, transport settings and weight.
- Select a field in the table or click its coloured line in **Select field**
  mode. The selected field is highlighted across the three target views.
- Edit **Weight** directly in the selected-field panel, or double-click its
  table cell. Valid edits update immediately; they are included in saved plans
  and the weighted total. Weights must be positive and are not rescaled.
- Choose **Axis**, **Angles**, or **Vector** for direction. Angles are native
  physical polar/azimuth angles, not clinical IEC gantry/couch angles: polar
  starts at +Z, azimuth runs from +X toward +Y. CT uses physical LPS coordinates.
- In **Rotate beam** mode, drag on the incoming side of a slice to rotate the
  selected beam about its fixed isocentre. In **Move isocentre** mode, drag to
  move the selected field's isocentre. Slice views show projected field axes;
  the out-of-plane direction component is preserved when rotating.
- **Choose phase space…** searches the library for that field's saved beam.
- **Beam settings…** reuses the single-field controls: Full beamline/Disc,
  energy, applicator, collimator, rectangular limits, templates, rotation,
  gaps, histories, threads and advanced physics where applicable. Planning
  fields replay saved phase spaces; their recorded head/collimator geometry
  stays fixed. Generate a different phase space in Physics to change it.
- **Structures & positioning…** opens the same CT structure, slice, angle,
  isocentre and manual placement controls used for a single field.
  Water fields use **Complete geometry & positioning…**. Applying geometry
  updates only that field; Body/target assignments remain shared by the plan.

The drawing stays visible while editing. It shows geometry, not calculated
field dose. Cyan marks the selected saved beam's nominal aperture when known.

The target image, masks, material calibration, water dimensions and dose voxel
spacing come from the main workspace and are shared across fields. CT isocentres use native physical LPS millimetres. Water uses X/Y from the box centre
and Z from its native entrance face; blank isocentre uses the box centre.
Water directions and arbitrary vectors are supported for single and multiple
fields. The legacy water **Beam start** translation is a separate +z placement
choice and cannot be combined with a native direction/isocentre placement.

Use **Save plan…** to retain all fields, weights, shared target settings and
normalization in JSON. **Load plan…** restores a saved plan for the same target
type. Input paths within the repository are saved relatively; external paths
remain explicit. Select a fresh output folder and click **Run fields**.
No simulation starts when adding fields, positioning them, previewing or saving.

## Particle counts, weights and dose units

Each field runs separately and sequentially, using its own events/records and
threads. Threads are not divided between fields. For example, two fields with
one million source histories and eight threads each run one after the other,
with 125,000 histories per worker in each field.

| Normalization | Individual native dose | Weighted total |
|---|---|---|
| **Per original primary** (default) | `D_i / N_i` | `sum(weight_i * D_i / N_i)` |
| **Accumulated simulation dose** | `D_i` | `sum(weight_i * D_i)` |

`D_i` is the accumulated physical dose from a field. `N_i` is the original
upstream primary count, **not the number of phase-space records**. Default
per-primary replay requires the complete forward phase space: leave replay
records blank. Inputs without a known original history count cannot use this
normalization. Particle weights and species are retained by the existing replay.

Weights are used exactly as entered; they are not automatically normalized.
For example, 0.5 and 0.5 describe an equal mixture, while 1 and 1 sum one unit
from each field. Changing a weight changes its dose contribution, not its
Monte Carlo event count. A weighted per-primary result is not automatically
a measured treatment dose in Gy or Gy/pulse.

## Coordinates, summation and outputs

CT fields score in the native CT frame, independently of beam incidence.
Water fields rotate/translate the target against the world beam, then map the
scored image back using the exact rigid placement. This changes the image
header, without interpolation or flipping its voxel data. Fields must share
size, spacing, origin and direction before addition. CT pixel/calibration and
Body-mask changes between fields are rejected. Shape-only resizing is never used.

The runner stops at the first failed field. The existing **Stop run** control
stops the plan and its transport subprocesses. A weighted total is written only
after every field completes.

```text
plan-output/
  plan.json                           Exact executed field plan
  run.json                            Status, units, weights and input provenance
  combined_dose.mhd + .raw             Weighted total on the native target grid
  combined_uncertainty_upper_bound.*   Relative covariance upper bound
  field-01/
    run.json, command.txt, transport.log
    ct_dose.* or phantom_dose.*        Original accumulated field dose
    native_dose.*                     Unweighted native dose in selected normalization
    native_dose.json                   Units and normalization denominator
  field-02/ ...
```

The combined uncertainty image sums weighted marginal standard errors as a
covariance upper bound. It is not an exact plan standard error and excludes
uncertainty from generating the incident phase spaces. Shared phase-space
inputs and correlated fields are not silently treated as independent.

The existing [CT notebook](https://github.com/francescouni0/electronflash-simulator/blob/main/notebooks/ct_analysis.ipynb) accepts a single
CT/egg field or a combined CT plan. It handles Body-cropped dose, displays the
recorded units and retains physical-mm ROI selection for quantitative summaries.
Combined water dose uses the native box coordinates described above; the GUI
can inspect its dose slices directly.

## Command line

[configs/egg-fields.example.json](https://github.com/francescouni0/electronflash-simulator/blob/main/configs/egg-fields.example.json) illustrates
opposing fields and explicit weights. Replace its phase-space paths with your
own files; no beam is selected automatically.

```bash
source .venv/native-jobs/bin/activate
PYTHONPATH=src python simulations/multifield.py \
  --plan configs/egg-fields.example.json --output runs/egg-two-fields --dry-run

# Execute after reviewing the printed commands and selecting a fresh output:
PYTHONPATH=src python simulations/multifield.py \
  --plan configs/egg-fields.example.json --output runs/egg-two-fields
```

To position a single water field explicitly:

```bash
PYTHONPATH=src python simulations/electronflash.py --target water \
  --source-model phase-space --phase-space runs/MY-BEAM/phase_space.root \
  --beam-direction=-x --beam-target-mm 0 0 50 \
  --water-size-mm 100 100 100 --dose-spacing-mm 1 1 1 \
  --output runs/water-from-minus-x
```

The shared backend is `minibeam.simulation.multifield`; GUI plans and CLI plans
use the same field preparation, simulation entry point, coordinate conversion
and normalization. No new Monte Carlo transport or software tests were run
while adding this workflow. DICOM/structure import, command/geometry previews,
desktop views and combination of saved water doses were inspected.

## Replay counts and failure stages

With blank replay records, every forward record is transported exactly once.
If that count does not divide evenly across the requested replay threads, the
backend uses the largest compatible thread count below the requested value.
The log explains the adjustment and the field's `source.replay_execution`
records both requested and effective threads. Counts, weights and original
primary normalization stay unchanged; records are neither dropped nor recycled.
Explicit record counts must still divide evenly across the requested threads.

The plan report records `stage` and, on failure, `failed_stage`: `transport`
means a field failed before summation; `summation` means the fields completed
but their doses could not be combined. Inspect the failed field's
`transport.log` for a transport failure. Existing failed result folders remain
preserved; retry in a fresh output folder.

The **Fields & weights** window shows **Shared image grids · apply to every field**
above the field list. For CT plans, edit **CT transport voxel X Y Z** there to
coarsen anatomy, and **Dose scoring voxel X Y Z** to set the common dose grid.
Both settings are saved under the plan's shared `settings` and passed to every
field command. They are not individual beam overrides and do not depend on field
weights. Blank CT transport spacing uses the native CT. The separate **Beam
settings** dialog contains the selected field's beam controls.

## Resume an interrupted field plan

In **Fields & weights**, choose **Load run…** and select the existing multi-field
run folder (for example `runs/911egg`). The editor loads its saved plan and output
folder. You can adjust an unfinished field's beam/execution settings, including its
worker count. Then select **Resume unfinished fields**.

Completed fields are reused when their settings, required dose/uncertainty files
and scientific input provenance still match. Shared target settings, completed-field
settings, field order, names, weights and normalization must remain consistent.
The backend verifies input hashes, current CT pixels and inherited physics before
running any missing field. Validation summaries/checksums use the phase-space cache.

For an unchanged native campaign, resume keeps completed jobs and retries
unfinished jobs. You may adjust **Simultaneous jobs** for any field. With
**Jobs** set to **auto**, resume preserves the saved split even if automatic
sizing has changed since the campaign began. See [native job
recovery](native-jobs.md#retry). An edited field or interrupted single simulation
restarts from the first requested event. Its previous folder is moved under
`resume-history/<attempt>/field-NN`, preserving logs and partial data without copying
large ROOT files. Previous parent reports and plans are preserved there too.
Completed fields keep their original dose, uncertainty and run files. Their derived
`native_dose` files and the combined dose are produced again during summation.
The original `requested-plan.json` is retained; GUI resume requests use separate files.
The root `plan.json` records the effective resumed plan for subsequent attempts.

The CLI equivalent, from the repository root, is:

```bash
PYTHONPATH=src ~/gate/opengate_env/bin/python simulations/multifield.py \
  --resume --plan runs/911egg/plan.json --output runs/911egg
```

Add `--dry-run` to inspect which fields can be reused without moving files or
launching transport. This checks settings and output headers; full input provenance
checks occur when an actual resume starts. If every field finished but summation
failed, resume retries summation without transport. An already completed plan is a
no-op. A lock and active-process check reject resuming a plan that is still running;
a stale `running` status after a reboot does not prevent resuming it.

Resume does not fix the cause of a native or host crash. For an interrupted run,
review the unfinished field's worker count before starting another attempt.
