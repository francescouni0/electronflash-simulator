# Clusters and shared machines

Plan a run on your own machine, then run it from a terminal on a Slurm
cluster or a shared machine, and open the result back in the desktop app.

**Desktop:** Prepare for cluster → `efsim-run send` → **Cluster:** `efsim-run submit`
(one Slurm array task per native job, then merge and validate) → `efsim-run fetch` →
**Desktop:** open in Results.

## 1. Prepare on your machine

Set up the simulation as usual, then choose **Prepare for cluster…** next to
**Run simulation** (or in the fields editor for a multiple-field plan). The
app splits the run into native jobs without running transport and shows the
next steps. From a terminal, add `--prepare-only` to a simulation or to
`simulations/multifield.py`.

The result folder is self-contained:

- the job configurations, with their inputs inside the folder (the prepared transport CT, a replayed phase space, the Body mask used for prescription);
- `cluster/README.txt` with the commands below;
- `cluster/bundle.json` with the job list and the pinned environment.

Raw DICOM and NIfTI patient images are not included, only the prepared transport CT.

Choose the number of jobs before preparing: **Jobs** sets how many array
tasks the cluster runs, and **Threads per job** sets each task's CPUs.

## 2. Copy and install

```bash
efsim-run send runs/my-plan user@cluster:runs/my-plan
```

`send` copies the folder with `rsync -a` over your usual `ssh` setup (keys,
two-factor login and `~/.ssh/config` work as they do for `ssh`). Add
`--submit` to also run `efsim-run submit` there once the copy is done, followed by
submit options: `--submit --partition short --time 02:00:00`. Plain
`rsync -a runs/my-plan/ user@cluster:runs/my-plan/` works too.

On the cluster, install once from a checkout of the same electronFLASH
version (no administrator rights needed):

```bash
GIT_LFS_SKIP_SMUDGE=1 git clone https://github.com/francescouni0/electronflash-simulator.git
cd electronflash-simulator
git checkout <the commit or tag you planned with>
bash scripts/install.sh --headless
```

Compute nodes often have no internet, so run the installer on a login node:
it downloads the Geant4 data there. Add `--geant4-data /project/shared/geant4`
to share one copy between users.

## 3a. Run on Slurm

```bash
efsim-run submit runs/my-plan --partition short --time 02:00:00 --mem 8G
efsim-run status runs/my-plan
```

`submit` checks everything that could fail hours later before queueing
anything:

- the installed OpenGATE must match the one that prepared the run;
- the job configurations must be unchanged;
- the inputs must be present and identical.

It then submits one array task per job, each with `--cpus-per-task` equal to the threads per job, and a
`finalize` task that starts only when every task succeeds. Pass other sbatch
options with `--sbatch-arg=--qos=normal` (repeatable) or `--account`.
`--dry-run` writes `cluster/array.slurm` and `cluster/finalize.slurm`
without submitting them.

If tasks fail or time out, run `efsim-run submit runs/my-plan` again: it
resubmits only the unfinished jobs. Completed jobs are never rerun.
`efsim-run finalize runs/my-plan` refuses to merge while any job is
unfinished and lists the missing ones.

## 3b. Run on a shared machine without Slurm

```bash
efsim-run run runs/my-plan --job-workers 1
```

This runs the unfinished jobs on this machine, then merges them. Raise
`--job-workers` only if the machine has the memory for several jobs at once.

## 4. Copy back and open

```bash
efsim-run fetch user@cluster:runs/my-plan runs/my-plan
```

`fetch` copies the dose, reports and logs, and leaves particle files
(`*.root`), job folders, generated beams and staged inputs on the cluster.
Open the folder in **Results** as any other run. A multiple-field plan
contains `combined_dose.mhd` and the plan prescription, as after a local run.

## Generate the beam on the cluster too

Usually a cluster run needs both steps: generate the phase space with the full
beamline, then replay it into water or CT. Phase spaces are large, so they are
made, used and kept on the cluster; only the dose comes back.

In **Box dose**, **Patient CT**, **Mouse** or **Egg**, set **Beam input** to
**New beam · generated, then replayed**. The form then shows the beam settings
(energy, applicator, collimator), **Beam histories**, **Beam jobs**
and **Replay jobs**. In the fields editor, each field can use a new beam;
fields with identical beam settings share one beam. **Run simulation** does
both steps on this computer; **Prepare for cluster…** writes a folder for the
cluster. From a terminal:

```bash
python simulations/beam_chain.py --settings settings.json --output runs/my-plan --prepare-only
python simulations/beam_chain.py --plan plan.json --output runs/my-plan --prepare-only
```

where `settings.json` holds the form values with `"beam-input": "new-beam"`.

The prepared folder holds the beam jobs, the replay settings and the inputs
the replay needs. The CT goes in as a de-identified HU volume: its voxels and
geometry, written without any DICOM header, plus only the Frame of Reference
UID that aligns structures. Raw DICOM never leaves your computer. Masks and
structures are copied as images (an RTSTRUCT is converted to masks first).

On the cluster, one `efsim-run submit` queues four steps, each starting only
when the previous one succeeds:

1. the beam jobs (skipped when the beam library already has a matching beam, see below);
2. one step that adds the beam to the library, then places the CT on the generated beam and prepares the replay jobs;
3. the replay jobs;
4. the final merge, field summation and prescription.

`efsim-run status` shows the beam and replay progress, and submitting again
resends only unfinished work. `efsim-run run` does the same without Slurm.
The replay always transports every forward record once.

### The beam library

Every generated beam is kept in the beam library and reused by later runs
that need the same beam. Two beams are the same when they would simulate the
same physics: the same machine, energy, applicator, field shaping (shaper,
template or jaws, gap and rotation), materials, physics list and cuts, and
the same OpenGATE build. The random seed, the job split, the threads and the
folder do not matter: a beam generated with another seed is another sample of
the same beam.

**Beam histories** is a minimum. A run reuses a library beam with the same
physics and at least that many histories; when several qualify, it takes the
smallest, so the replay, which transports every record once, takes no longer
than needed. Only when none qualifies are the beam jobs run, and the new beam
joins the library. The replay normalizes the dose by the histories of the beam
it actually used, so absolute dose stays correct. Changing the energy,
applicator, field shaping, physics or OpenGATE version generates a new beam;
changes to electronFLASH that leave the simulated beam unchanged do not.

List the library on the machine that holds it:

```bash
efsim-run library
```

```text
Beam library: /scratch/$USER/efsim-beams
Beam 1: 9 MeV, applicator 70 mm
     100,000,000 histories  seed 1        2026-12-15  3f9c…
Beam 2: 9 MeV, applicator 40 mm, template x
      50,000,000 histories  seed 1        2026-12-15  a71e…
```

On a cluster, point the library at a large folder, or a group folder so
everyone shares the beams, in `~/.config/efsim/config.json`:

```json
{"beam_library": "/project/mygroup/efsim-beams"}
```

The default is `~/efsim-beams`; `EFSIM_BEAM_LIBRARY` overrides both. A beam
entry holds the merged phase space and its run report; the run folder keeps
only the job configurations, so particles are stored once. If an entry is
damaged, `efsim-run` says so; delete that folder and the next run generates
the beam again.

A chained run, moved and finished through Slurm, gives a dose bit-for-bit
identical to generating the beam and replaying it on one machine with the
same seeds (and the same library beam), for water and for a two-field CT plan with prescription
(`tests/test_beam_chain.py`).

## A library of simulations

A library definition in `configs/library/` lists simulations to keep: each
entry generates its beam, which joins the beam library, and replays it into a
water dose. `configs/library/electronflash-open.json` holds the open
applicators (10, 30, 40, 70, 100 mm) at the measured energies, 7 and 9 MeV:
10^8 histories each in 100 beam jobs of about 10 minutes, replayed into a
200 x 200 x 160 mm water box on a 1 mm grid (the default 100 mm box would cut
the edges of the larger fields).
Many short jobs keep every free CPU busy until the end; a few long ones leave
CPUs idle while the last of them finish. The job split never changes the
physics, so entries prepared with another split are kept. Shared settings sit under `defaults`;
each entry changes only what differs.

On your computer, check the definition, then prepare every entry (no
transport):

```bash
python -m minibeam.simulation.library_batch configs/library/electronflash-open.json --output runs/library --check
python -m minibeam.simulation.library_batch configs/library/electronflash-open.json --output runs/library
efsim-run send runs/library user@cluster:/scratch/me/runs/library
```

`send` copies the whole library folder in one go; add `--submit` and the
submit options to also submit every run in it on the cluster.
`--only 9mev-app70-open` prepares single entries. Running the command again
after adding entries prepares only the new ones; an entry whose settings
changed is refused rather than replaced.

On the cluster, submit each entry, giving every task a memory limit so
several share a node; list every partition that may run them:

```bash
for run in /scratch/me/runs/library/*/; do
    efsim-run submit "$run" --partition cl1,cl2 --time 01:00:00 --mem 8G
done
efsim-run library
```

Fetch the doses with `efsim-run fetch user@cluster:/scratch/me/runs/library runs/library`;
the phase spaces stay in the beam library on the cluster. The
`9mev-app70-open` entry is the open-field reference for the
[output calibration](absolute-dose.md).

## Moving a run between machines

A prepared run records where it was made. When `efsim-run` finds it in a
different folder, it first checks the job configurations with the folder
location ignored, then rewrites the paths inside the run to the new
location, and records the move in `run.json`. Inputs are identified by their
path inside the run and their content (SHA-256; for files above 256 MB, of
the first and last 16 MB with the size). Copy the whole folder with
`rsync -a`; a partial copy is refused with a message saying so.

Water, CT with prescription, phase-space replay and two-field CT plans,
prepared, copied and finished this way, produce doses bit-for-bit identical
to the same runs on one machine (same seed, one thread per job). The tests
are in `tests/test_cluster_bundle.py`.

## Clusters with an older Linux

OpenGATE 10.1.2 needs glibc 2.34 or newer. On older clusters (for example
RHEL/Rocky 8), use the Apptainer image, which contains the same pinned
versions and the small EGS reference inputs the builders read (but not the
GUI, an EGS installation or patient data):

```bash
# On a machine with Apptainer, from the repository root:
apptainer build electronflash.sif containers/electronflash.def
```

Copy `electronflash.sif` to the cluster. electronFLASH cannot be installed
on such a host, so submit with the helper, which needs only `bash`,
`apptainer` and `sbatch`:

```bash
containers/efsim-run-apptainer.sh electronflash.sif runs/my-plan --partition=short --time=02:00:00
apptainer exec --bind runs/my-plan electronflash.sif python3 -m minibeam.cluster status runs/my-plan
```

The image checks the run and writes the batch scripts; the host's `sbatch`
submits them in order, and every task runs inside the image. For a run that
generates its beam, the helper also binds the beam library, and the CT and
phase-space caches go inside the run folder because the image is read-only. Run the helper again to
resubmit unfinished jobs. On a cluster with glibc 2.34 or newer you can also
use the image from an installed `efsim-run`:
`efsim-run submit runs/my-plan --container electronflash.sif`.
