# electronFLASH Simulator

OpenGATE simulations and dose-analysis tools for the lab. The GUI generates
particles with **Full beamline** (reconstructed lab geometry, H/C/O TecaPeek)
or **Disc** (effective applicator-exit approximation). It saves target-free
phase space, scores water dose directly or from a saved beam, and replays a
saved beam into CT. Mouse and egg workflows also accept direct Disc input. Analysis runs in Jupyter notebooks and explicit scripts.

The installed project is named `electronflash-simulator`. The short launcher is
`efsim` (see below). Existing commands
`minibeam-gui` and `minibeam`, and the Python package `minibeam`, retain their names.

**[Open the manual](docs/index.md)** · [Jobs and recovery](docs/native-jobs.md) · [Build HTML for online and offline viewing](docs/documentation.md)

The [desktop guide](docs/electronflash-guide.md) documents controls,
source spectra, collimators, dose voxels, patient target-guided positioning,
mouse positioning and PDD comparison. The [reference archive](docs/egs-article.md)
records reconstruction provenance. Historical Gate-example and carbon-only
results remain identifiable; the patient database stays local and ignored.
CT tissue assignments from the lab scanner calibration remain provisional.

A GAF surrogate is a 0.5 mm water slab, rather than an explicit film material.
Its thickness-averaged dose retains Gy. Real film scans are calibrated and
straightened separately before comparing their exported dose-profile CSVs.

```text
simulations/        Native OpenGATE slab/beam simulation and CT replay
scripts/            Short runners for simulation, analysis and comparison
notebooks/          Separate Jupyter workflows for each analysis
src/minibeam/       Shared simulation presets, exit source, analysis and I/O
configs/            Film calibration coefficients
data/raw/           Original film scans and losslessly compressed mouse CT
data/manifest.json  Input checksums and provenance
docs/               Scientific conventions and instructions for extending the repo
tests/              Numerical checks
runs/               Generated results, ignored by Git
```

## Setup

One command installs everything on Linux or macOS, tunes the defaults to the
machine and runs a short test simulation ([installation guide](docs/installation.md)):

```bash
bash scripts/install.sh --with-ct      # desktop; add --headless on a cluster or shared machine
efsim                                  # start the app
```

To run on a Slurm cluster or a shared machine, choose **Prepare for cluster…**
in the app and follow [clusters and shared machines](docs/cluster.md).

Developers can still create the environment by hand:

```bash
git lfs install --local
git lfs pull
bash scripts/setup_native_jobs.sh
source .venv/native-jobs/bin/activate
python -m unittest discover -s tests -v
minibeam verify-data data/manifest.json
```

CT volumes and DICOM CT slices are stored with **Git LFS**. Install Git LFS before the
commands above (Ubuntu: `sudo apt-get install git-lfs`). A checkout without
LFS downloads contains a small pointer instead of the CT image.

Use Python 3.11+ and the [pinned native OpenGATE environment](docs/native-jobs.md).
The setup helper creates a new environment. If it already exists, skip creation.
For analysis only, install `-e .` or `-e '.[notebooks]'` in a separate environment.
Legacy OpenGATE 10.0.2 requires explicit `--jobs 1`. Transport needs local process
communication and the matching Geant4 datasets, which may download on first use.
Film scans, mouse CT, P01 and the egg CT/structures are included in the repository.
Results are excluded from Git. The installable Python package contains analysis
and small helper resources; simulations and experimental data live in the repo.

## Run the main workflows

Moving to another workstation? The GAF scans are already tracked in this repo.
Follow the [workstation setup guide](docs/workstation.md) to download the code,
notebooks and film inputs without the optional CT, then verify them using
`data/workstation_manifest.json`.

### Simulation GUI

The GUI separates **Physics** (phase-space generation and water dose) from
**Planning**: **Clinical → Patient CT** and **Preclinical → Mouse / Egg**.
Generate particles with **Full beamline** (reconstructed lab geometry, H/C/O
material) or **Disc** (effective-exit approximation). Water supports direct
transport or saved phase-space replay. Patient CT uses a target-free saved beam.
Mouse and egg also support a direct Disc source. The previous Gate-example model is historical reference only.

```bash
# scripts/install.sh adds this command; start from any folder:
efsim
```

The launcher activates the first available environment in order from `.venv/efsim`,
`.venv/native-jobs`, `~/TPS/opengate_env` and `~/gate/opengate_env`, and opens this checkout's GUI.
Keep `~/.local/bin` on your shell's PATH. `./scripts/efsim` also works directly
from the repository root. The previous `minibeam-gui` command remains available
inside an activated environment.

Use **Input library…** in the header, or **Search library…** beside a saved
phase-space/CT field. Filter by name, path or model, select a row and click
**Use selected input**. DICOM slices appear as one acquisition per series;
selecting P01 also loads its linked structures and masks. **Search another
folder…** includes inputs stored outside the checkout. Refresh after a run.

Defaults: Box dose in water, Full beamline, 9 MeV, 70 mm, Open field, 10,000 upstream
histories and two threads per job. Automatic sizing keeps this short run in one
job and splits larger runs by target. Replay defaults to all forward records once, one thread
per job. See [job sizing](docs/native-jobs.md#new-runs).
All applicators (10/30/40/70/100 mm) support open or rectangular fields. Templates
are restricted to 70 mm (17/23 slits) and 10 mm (five slits), for both models.

Box dimensions, material, and dose voxels are editable independently. Full
beamline runs can change the applicator exit bore and wall material. Save
phase space can record additional Z planes and downstream X/Y side planes.
The complete geometry viewer shows head, applicator, collimator, and target. CT positioning
retains mouse slice aiming and adds target-guided patient positioning with
Body-surface entry and an applicator projection on the three principal CT views.
CT input accepts volumes or DICOM
slice series; structures can be imported from RTSTRUCT or aligned masks.
The bundled P01 patient includes both representations and 13 structures; see
[patient CT and structures](docs/patient-ct.md). Patient masks must be aligned CT images. GE scanner material assignments remain provisional.

**Planning → Preclinical → Egg** loads the egg's 129-slice CT, BODY, Embryo EDD6 target and four
structures. **Fields & weights…** is available for egg, mouse/patient CT and
water: each field has its own beam, direction, isocentre and weight, with
individual doses and a weighted total on the same native grid. Plans can be
saved as JSON and run through the GUI or command line. See the
[egg and multiple-field guide](docs/multiple-fields.md).

See the [current usage guide](docs/electronflash-guide.md) for exact model
inputs, collimator controls, positioning conventions and terminal commands.
The [9/15/30 MeV transverse-dose study](docs/energy-offfield-app70.md) compares
the fixed 70 mm open applicator using one million histories per energy.
The [extended-applicator repeat](docs/energy-offfield-app70-adjusted.md) shows
the resulting changes in field shape and off-field dose.
The GUI runs simulations and opens saved-dose isodoses/DVHs; further analysis stays in notebooks/scripts. **Run log**
shows commands and errors; **Stop run** stops workers; **Results** previews saved
outputs. Choose a fresh output folder for each run. **Settings** selects the
repository and interpreter (automatically detects either Gate environment above).

### View saved dose

To view existing results directly in the app, choose **Open dose…** in the header,
or select a dose in **Results** and click **Dose / isodoses / DVH…**. The viewer
opens individual and combined dose images without starting transport. It shows
three linked image-axis slices with isodose contours, CT/structure overlays,
cumulative DVHs and region volume, mean dose, D95 and maximum. Dose units are
read from the saved report; percentage mode uses a single editable reference
(initially the global dose maximum). Structures outside the scored dose grid
are flagged and excluded from complete DVHs. See the
[saved-dose viewer guide](docs/electronflash-guide.md#view-existing-dose-isodoses-and-dvhs).

### Analytical dose and comparison

Switch between **Monte Carlo** and **Analytical dose** in the left pane. In
**Analytical dose**, choose a water or CT target, select the APP100 open-field
or 23-slit 11MC calibration, set the beam orientation and scoring grid, and
click **Calculate dose**. In **Open dose…**, use **Compare dose…** to add a
second saved volume and inspect linked dose slices and signed differences
over the reference CT when it is available.
See [calibration inputs, CT assumptions, and comparison controls](docs/analytical-dose.md).

### Analysis in Jupyter

```bash
source .venv/efsim/bin/activate
jupyter lab notebooks/
```

Select **electronFLASH (TPS)** as the kernel. Open the notebook for the task,
edit **Parameters**, and use **Run → Run All Cells**. Analysis outputs go to fresh
folders under `runs/notebooks/`; mouse and water-box notebooks save only when `SAVE_RESULTS=True`.

Use **[slab_analysis.ipynb](notebooks/slab_analysis.ipynb)** for a complete minibeam
GAF / thin-slab analysis: run summary, depth-projected dose map/profile, PVDR/FWHM, voxel
uncertainty and optional comparison with prepared GAF CSV profiles, all in one notebook. Set
its `RUN_DIR` to the simulation you want to analyze.

Use **[mouse_validation.ipynb](notebooks/mouse_validation.ipynb)** to position and validate
the 10 mm open-field mouse prototype before and after CT transport. It includes
dose overlays, depth/transverse profiles and optional convergence comparisons.

Use **[ct_analysis.ipynb](notebooks/ct_analysis.ipynb)** for CT runs: physical
CT/dose alignment, orthogonal overlays, dose-volume summary and voxel uncertainty.
The current GUI writes CT results directly in the selected output folder.

Use **[full_phase_space.ipynb](notebooks/full_phase_space.ipynb)** for beam
diagnostics at the applicator exit and after tungsten: species-separated maps,
profiles, energy/angular spectra and position–angle correlations. Its optional
forward export and printed commands prepare a slab replay; they do not launch
transport. The replay dose is analyzed in the existing slab notebook. See the
[current guide](docs/electronflash-guide.md)
for both replay stages and their counting conventions.

Both notebooks explain each setting and show readable tables beside their plots.
See the [notebook guide](notebooks/README.md) for setup and output details.

Prepare films separately using `scripts/prepare_film.py`: convert scans to dose,
straighten the beam stripes, then export `profile.csv`. The slab notebook only
compares these prepared profiles. See [film preparation](docs/film-preparation.md)
for the before/after preview, automatic/manual rotation and averaging-band settings.

### Command line

```bash
# Slab simulation, profile extraction and PVDR/FWHM metrics
python scripts/run_slab.py --case film17 --output runs/film17

# Generate a 10 mm open-disc beam, select forward particles and replay mouse CT
python scripts/run_ct.py --output runs/mouse-open

# Prepare GAF dose, straighten the stripes and export a comparison-ready CSV
python scripts/prepare_film.py --film gaf7 --registration center-crop \
  --output runs/film-prepared
```

Use `--help` for options and `--dry-run` to preview a runner. Slab metrics obtain
the actual slit pitch from `run.json`; its dry-run preview shows a placeholder.
Simulation runners accept `--events`, `--threads` and `--seed`. For electronFLASH
transport, `--jobs auto` sizes jobs by target and event count. Changing
`--job-workers` limits concurrency while keeping the split and seeds fixed.
Explicit event counts must divide evenly over the
threads per job. The shared workflow uses `--events` for source histories or replay records,
and `--replay-threads` for saved-beam transport. Replay defaults to all forward
records once. Existing completed run folders cannot be overwritten.
Low particle counts can produce unreliable peak detection.

The example film crop is exploratory; the default registration mode is strict.
Review the saved straightening preview, registration, slit correspondence and
calibration before using the film CSV for quantitative comparison.

## Edit and run OpenGATE directly

To prototype an applicator or an internal collimator in your own script,
use [the geometry library](docs/geometry-prototypes.md). Copy the
[working example](simulations/geometry_example.py) outside an editable checkout
or [export a small ZIP](docs/geometry-prototypes.md#work-from-a-zip) for a
collaborator. Both use the reference head and leave desktop presets unchanged.

To write your own native OpenGATE simulation, import an electronFLASH source
from `minibeam.sources`. The [source workflow](docs/source-workflow.md) explains
the source options and includes a runnable water-box example.

The same shared workflow is available directly:

```bash
python simulations/electronflash.py --target water --source-model full-machine \
  --applicator-mm 70 --field-mode open --events 10000 --threads 2 \
  --output runs/full-water-new
```

Use `--target beam` to save a reusable target-free beam; use
`--source-model phase-space --phase-space PATH` for water or CT replay. Legacy
entry points delegate to this workflow. The model and collimator builders live
in `src/minibeam/simulation/`; see the [guide](docs/electronflash-guide.md).

The `slits23_1_1` pattern uses 1 mm apertures separated by 1 mm of tungsten:
**2 mm center-to-center pitch**, with 23 slits centered from −22 to +22 mm.
It retains the original film pattern's 50 mm slit length,
80 × 80 × 5 mm tungsten block and placement. With `film17`,
the source remains the 70 mm exit disc and the water slab remains
100 × 100 × 0.5 mm, scored in 0.1 mm voxels.

Use the same template with either generated model. To replay, first save a
**target-free final beam** with that template selected, then choose Box dose
with Saved phase space. Replay inherits collimation and does not add another
block. To change the template, generate a new final beam. Review target
coverage and physical analysis ROIs whenever the pattern changes.

Both setups use native `gate.Simulation`, volumes, sources and actors. Edit
`simulations/ct.py` for CT placement, material mapping and dose scoring.

The default mouse now includes the uploaded CT and Mango **Aree corticali** ROI,
with an automatic Body draft. CT workflows offer a shared calculation zone that
crops both transport and scoring; see [mouse CT and calculation zones](docs/mouse-ct.md).

```bash
python simulations/slab.py --case film17 --events 10000 --threads 2 \
  --output runs/slab-check
python simulations/slab.py --case mouse5 --phase-space-only --output runs/beam
minibeam phase-space runs/beam/phase_space.root \
  --forward-output runs/beam/incident.root --output runs/beam/summary.json
python simulations/ct.py --ct data/raw/ct/mouse_head.mha \
  --phase-space runs/beam/incident.root --events 1000 --output runs/ct
```

Beam generation omits the target to avoid downstream backscatter in the incident
source. Replay preserves particle types and weights, rejects backward records
and recycling, and inherits upstream physics. Each simulation saves input and
script fingerprints; beam runs also save component definitions and model-file
fingerprints. Each run saves its settings, geometry information and completion status
in `run.json`. CT dose uses native CT physical coordinates.

`minibeam --help` lists the independent analysis commands: film dose, profiles,
metrics, comparisons, phase space, uncertainty, CT preparation and overlays.
See [scientific conventions](docs/workflows.md), [data provenance](data/README.md)
and [extending the repository](docs/extending.md). The current simulations cover
electromagnetic parallel slit fields; calibration and convergence studies are
required before reporting dosimetric conclusions.
