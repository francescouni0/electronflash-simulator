# Historical Gate advanced-example model

**Historical reference only.** The GUI Full beamline and
`simulations/full_electronflash.py` now use the reconstructed lab geometry with
the approved H/C/O material. The old commands and geometry descriptions below
document previous results and do not describe the current runnable model.
See the [current guide](electronflash-guide.md).

## Archived definition

The full source option transports the beam through the official OpenGATE
electronFLASH geometry, from its titanium window through the head and PMMA
applicator, before reaching the lab's tungsten minibeam template. The effective
exit-disc model remains available for comparison.

The pinned upstream code is copied without changes into
`src/minibeam/simulation/vendor/electron_flash/`. `UPSTREAM.json` records the
OpenGATE revision, original paths and checksums; `LICENSE.md` contains its licence.
The upstream source is a **3 mm radius parallel electron disc at the titanium
window**, with the example's discrete 9 MeV spectrum. This is the Gate example's
definition. It is distinct from the Gaussian source in the C++ Geant4 example.

## Run from a terminal

From the repository root:

```bash
source .venv/efsim/bin/activate
python simulations/full_electronflash.py --case film17 --applicator disc40 \
  --pattern slits17 --events 1000000 --threads 8 --output runs/full-gate40
```

This entry point defaults to the full machine, the upstream **40 mm applicator**,
and `G4EmStandardPhysics_option4`. It uses the existing lab target and slit
definitions, rather than the upstream example's water-box dimensions and
minibeam accessory. The default lab production cuts are **0.1 mm in the world,
0.01 mm in tungsten, 0.01 mm in the target**. Override them with
`--world-cut-mm`, `--collimator-cut-mm` and `--phantom-cut-mm`. The upstream test helper uses a
2 mm world cut; this runner deliberately retains the lab cuts for resolved
minibeam transport. These differences are recorded in `run.json`.

For a comparison that keeps the existing slab's Livermore physics fixed, use:

```bash
python simulations/slab.py --source-model full-machine --case film17 \
  --applicator disc40 --pattern slits17 --physics livermore \
  --events 1000000 --threads 8 --output runs/full-gate40-livermore
```

`--source-model` is also accepted by `scripts/run_slab.py` and `scripts/run_ct.py`.
`--phase-space-only` omits the target, as in the existing beam workflow.

## Applicators and geometry

The upstream code implements **app40** (40 mm internal diameter, 357 mm PMMA
tube) and **app100** (100 mm internal diameter, 742 mm tube), including their
different entrance adapters. Select `disc40` or `disc100` respectively. These
are the dimensions of the Gate example, not a claim that they match every
electronFLASH installed at a lab.

The repo also implements **app70**, selected with `--applicator disc70`.
Although Gate lists that name, its upstream geometry branch is missing. The
local extension uses Gate's app100 construction with a **70 mm internal
diameter**, **5 mm wall**, and **742 mm tube**. Its PMMA adapter retains the
42.8 mm length and 31.5 mm inlet radius, with the conical outlet reduced to
35 mm radius. The tube outer radius and collar bore become 40 mm.

These inherited dimensions are **model assumptions, not measurements of the
lab's 70 mm applicator**. The GUI displays that status, and
`source.applicator_geometry` in `run.json` records every assumed dimension and
the app100 origin. Edit `APP70_GEOMETRY` in
`src/minibeam/simulation/electronflash_full.py` when measured dimensions are
available. The copied upstream Gate code remains unmodified. Arbitrary
source-radius overrides remain disabled for full applicator transport.

The complete upstream geometry is translated along z so the applicator exit
remains at the lab preset's 42.5 mm. The minibeam template, downstream scoring
plane, target positions and target voxel spacing remain those of the chosen
lab setup. The world is enlarged to contain the upstream head.

The full source uses the Gate example's **upstream** spectrum; it does not apply
the effective applicator-exit spectrum before transporting the head. For that
reason `--spectrum` overrides are rejected for full-machine runs.

## GUI and notebook

In the GUI choose **Generate phase space** or **GAF film · thin-slab dose**, then
select **Gate full beamline** as the beam input. Choose a supported applicator
and tungsten pattern (or **Open field · no tungsten**). Full-machine source
radius, particle and upstream spectrum are fixed to the example. Physics,
production cuts, threads and seed remain under **Advanced options**.

The CT task also supports this beam input and replays the generated particles
through the selected anatomy. Saved phase space can be selected directly in
the water and CT tasks. See [mouse validation](mouse-validation.md) for the
10 mm effective-disc prototype and CT placement viewer.

The run saves the usual dose, energy-deposition, uncertainty and statistics
files, plus:

- `phase_space.root`: crossings after the tungsten template, read by section 4
  of `notebooks/slab_analysis.ipynb`.
- `applicator_exit.root`: crossings at a 200 × 200 × 0.01 mm air plane centred
  0.1 mm after the applicator exit, before the tungsten template.
- `run.json`: full source settings, upstream provenance and actual run physics.

Set `RUN_DIR` to the completed full-machine run in the slab notebook to inspect
its dose and particle-separated downstream maps and profiles.

For beam diagnostics before a target replay, open
`notebooks/full_phase_space.ipynb`. It analyzes both ROOT files, separates
particle types, plots spatial profiles, energy spectra, angular spread and
position–direction correlations. It can export forward-only files and prints
slab replay commands without executing them. The slab's complete dose analysis
still belongs in `slab_analysis.ipynb`.

## Run a slab from the saved full beam

For a reusable incident beam, choose **Generate phase space** with the full
beamline input, or add `--phase-space-only` to the full-run command. This omits
water while retaining the head, applicator, tungsten pattern and both scoring
planes. A beam recorded with water present can still be inspected and replayed,
but it retains that target's influence; replay reports this in the log and metadata.

In the GUI select **GAF film · thin-slab dose** with **Saved phase space**, choose
the ROOT file, then select the water target and output folder. The recorded
stage is detected from metadata; select it manually for external inputs.
Leave **Replay records** blank to use all forward crossings. Default replay
thread count is one. **Advanced options** provides batch size, threads, seed,
and optional physics/cut overrides; blank overrides inherit the original run.

Post-tungsten input goes directly into water: the replay does not build another
tungsten block. Its pattern comes from the saved run.

```bash
python simulations/slab_replay.py \
  --phase-space runs/full-gate70/phase_space.root \
  --phase-space-stage post-collimator --case film17 \
  --output runs/slab-from-full70
```

Applicator-exit input goes through a selected tungsten pattern and then water;
this allows changing the minibeam pattern without transporting the head again.

```bash
python simulations/slab_replay.py \
  --phase-space runs/full-gate70/applicator_exit.root \
  --phase-space-stage applicator-exit --pattern slits17 --case film17 \
  --output runs/slab-from-applicator70
```

Replay selects `PreDirection_Z > 0`, saves those records as `incident.root`, and
preserves their world positions, directions, energies, weights and particle
species. Plot ranges in the notebook do not crop replay inputs. Recycling is
disabled; an explicit event request must not exceed the available forward
records and must be divisible by the thread count. If no event count is given,
all forward records are replayed. A subset uses the first requested records.

Replay events are **particle records**, rather than original upstream source
histories. Both counts, coverage and input provenance are saved in `run.json`.
The accumulated dose is not automatically exposure-normalized. Replay voxel
uncertainty is conditional on the input beam; it excludes upstream phase-space
uncertainty and original within-history particle correlations. Replaying also
omits new downstream feedback into the removed head/applicator geometry.

Crossing files include return particles. Forward selection does not remove all
influence from downstream hardware or a target. These are particle crossings,
not dose attributed to each particle type.

The `film17` target remains a **0.5 mm water surrogate surrounded by air**.
Adding the full head does not turn it into an explicit GAF active-layer model.
Small transport checks with 1,000 source histories have completed for all three
applicators in the TPS Gate 10.0.2 environment. Both replay stages and the full
phase-space/slab notebooks have also been exercised. These are software smoke
checks; the geometry and dose still need experimental and convergence validation.
