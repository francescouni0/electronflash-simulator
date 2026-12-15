# Run film and slab workflows on a workstation

The GAF scans are already included in this repository: **24 before scans and
21 after scans**, about **93 MiB** in total. The film calibration, fixed exit
spectrum, full Gate upstream spectrum, and material definitions are included
with the code. The full simulation generates its own phase spaces on the
workstation; there is no separate phase-space download for a new full run.

CT is optional and is not required for full electronFLASH, water-slab replay,
phase-space analysis, or GAF comparison. The checkout below excludes mouse and patient CT data. A full checkout includes
`data/patients/P01/` with its 175-slice series and structures, and
`data/phantoms/egg/` with its 129-slice series and structures; see the
[patient guide](patient-ct.md).

## Download the code and GAF inputs

```bash
git clone --branch main --filter=blob:none --sparse \
  https://github.com/francescouni0/electronflash-simulator.git
cd electronflash-simulator
git sparse-checkout set --no-cone '/*' '!/data/raw/ct/' '!/data/patients/' '!/data/phantoms/'
```

Partial cloning plus the sparse checkout keeps the optional CT blob out of the
download. All source, scripts, notebooks, calibration and GAF TIFFs are checked
out. Generated results and local Python environments are excluded from Git.

For later updates, run `git pull --ff-only` in this checkout. To also use CT,
install Git LFS and retrieve the remaining tracked files:

```bash
sudo apt-get install git-lfs
git lfs install --local
git sparse-checkout disable
git lfs pull
```

The mouse, patient and egg CT volumes and DICOM CT slices use Git LFS; their
contents are not included in the small pointers stored in ordinary Git.
The film-only sparse checkout does not need these CT files.

## Install

Run the [installer](installation.md) from the checkout root. It installs
Python 3.12, the pinned OpenGATE environment in `.venv/efsim` and the Geant4
physics datasets. `--notebooks` adds JupyterLab; skip it and the kernel
command if you only use the app.

```bash
bash scripts/install.sh --notebooks
.venv/efsim/bin/python -m ipykernel install --sys-prefix --name electronflash \
  --display-name 'electronFLASH'
.venv/efsim/bin/python -m minibeam verify-data data/workstation_manifest.json
```

This manifest verifies **49 files**: the 45 GAF scans and four calibration,
spectrum and material resources. It does not require the CT. The original
`data/manifest.json` also checks the CT and is intended for a complete checkout.
An existing `.venv/native-jobs` from `scripts/setup_native_jobs.sh` keeps working.

## Start simulations and analysis

Start the app with `efsim`. The installer links it into `~/.local/bin`; keep
that folder on your shell's PATH, or run `./scripts/efsim` from the checkout.
The launcher checks `.venv/efsim`, `.venv/native-jobs`, `~/TPS/opengate_env`
and `~/gate/opengate_env` in order. With OpenGATE 10.0.2 choose **Jobs** = **1**.
To select a different interpreter, activate it and run

```bash
python -m minibeam.gui --python "$VIRTUAL_ENV/bin/python"
```

Start the notebooks with `.venv/efsim/bin/jupyter lab notebooks/`.

In GUI **Settings**, choose this repository and this workstation environment's
Python interpreter. Select **Phase space** with Full beamline for a reusable beam. Choose
**Water dose → Saved phase space** for replay. **CT dose** includes mouse or
patient positioning and structure overlays; see the [patient guide](patient-ct.md).

Use `full_phase_space.ipynb` for the full beam's two scoring planes and
`slab_analysis.ipynb` for the entire slab-dose analysis and film comparison.
Set `RUN_DIR` to your own workstation run, and select the installed
**electronFLASH** kernel. GUI and command-line transport are both available.

Prepare the GAF comparison profile from the original before/after scans:

```bash
python scripts/prepare_film.py --film gaf7 --registration center-crop \
  --output runs/film-prepared
```

The saved CSV contains calibrated dose after stripe straightening. Inspect
`runs/film-prepared/gaf7/straightening.png` before comparing it with the slab.
The input scan sizes differ; centre cropping is an explicit exploratory
registration choice. GAF8 has no after scans, so automatic paired processing
uses GAF1–GAF7. See [film preparation](film-preparation.md) for other settings.

The current Full beamline uses the reconstructed lab geometry and H/C/O
material; the earlier Gate-example 70 mm adaptation is historical reference only.

## Small-run checks performed

On 7 October 2026, using the TPS Gate 10.0.2 environment:

- 21 focused source, geometry, analysis and GUI-command tests passed.
- Full transport through 40, 70 and 100 mm applicators completed with 1,000
  source histories each, producing both phase-space files.
- Post-tungsten replay used all 197 forward records from the 70 mm check.
- Applicator-exit replay used 200 records with two threads and a changed
  five-slit pattern. Both slab doses were finite, nonnegative and nonempty.
- Forward exports preserved every selected record's species, energy, weight,
  position and direction exactly, including provenance from the full run.
- The full phase-space notebook, including export, and the slab-analysis
  notebook completed on these outputs.
- GAF7 preparation completed with the original scans and calibration, producing
  a straightened dose profile with a +2.663° rotation.
- The workstation manifest verified all 49 inputs, and the sparse checkout
  retained those inputs while excluding CT data.

The smoke outputs are local under `runs/workstation-checks/` and are excluded
from Git. These checks establish that the workflows run; they do not establish
dosimetric convergence or validate the assumed applicator dimensions.
