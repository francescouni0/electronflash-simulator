# Native OpenGATE multi-job runs

The desktop and the electronFLASH transport command default to **auto**.
OpenGATE splits a run, schedules local workers and merges the resulting ROOT
files, dose images, statistics and uncertainty data.

## Runtime

The [installer](installation.md) (`bash scripts/install.sh`) creates
`.venv/efsim` with OpenGATE revision
`2f114462f34d48df2d3847fb6f9334cff3f2668a`, core 10.1.2 and the Geant4
datasets. The older `bash scripts/setup_native_jobs.sh` creates
`.venv/native-jobs` with the same revision, refuses to modify an existing
environment and downloads the Geant4 datasets on first use. Both keep working.

The launcher and GUI prefer `.venv/efsim`, then `.venv/native-jobs`. Override the
transport interpreter through **Settings** or `./scripts/efsim --python /path/to/bin/python`.
With the previous OpenGATE 10.0.2 environment, set **Jobs** to **1** or pass
`--jobs 1`. Use a fresh plan when changing environment. Keep existing campaigns
on the runtime that created them.

## New runs

**Events** is the total across all jobs and threads. The default 10,000 histories
run in one job with two threads. Set **Jobs** to **2** or more to save completed
jobs for recovery even on short runs. Blank replay counts
use every eligible forward record exactly once. Automatic sizing uses the
validated record count after input preparation. Explicit event counts must
divide evenly by the selected threads per job. Use one replay thread to
accommodate arbitrary record counts.

| Execution control | Command line | Effect |
| --- | --- | --- |
| Jobs | `--jobs auto` | Split according to event count and target |
| Jobs | `--jobs 1` | One simulation without child job checkpoints |
| Jobs | `--jobs N` | Request N jobs explicitly |
| Simultaneous jobs | `--job-workers N` | Limit concurrent jobs, default 1 |
| Threads per job | `--threads N` | Generated source, default 2 |
| Replay threads per job | `--replay-threads N` | Saved phase space, default 1 |

**Auto** keeps a run in one job through the target size below. Above that size,
divide the total by the target size and round up. The maximum is 128 jobs,
with at least one event per thread in each job.

| Target | Events per job for sizing |
| --- | ---: |
| Beam phase space | 10,000,000 |
| Water box | 1,000,000 |
| CT | 250,000 |

**Simultaneous jobs** sets a ceiling on concurrency. Changing it leaves the
automatic split, per-job event counts and random seeds unchanged. For example,
1,000,002 water histories with two threads produce two jobs. A limit of one
runs them in sequence. A limit of two or more lets both run together.
Multithreaded scoring can still differ by floating-point rounding.

Automatic sizing reports when it lowers the worker limit to the number of
jobs. For an explicit job count, choose a worker limit between one and that
count. The final `settings.json` records the effective values, including for
replay of all forward records.

Increasing simultaneous jobs increases memory use. Each worker uses its own
transport threads. Storage checks cover a minimum for scored arrays. Allow
extra space for caches, child outputs and the final merged files. Disk and RAM
warnings are estimates.

![Run, resume and merge workflow](assets/run.svg)

[Open the Mermaid source](assets/run.mmd)

For example, retain one billion upstream histories in 100 native jobs:

```bash
.venv/native-jobs/bin/python simulations/electronflash.py \
  --source-model full-machine --target beam --applicator-mm 10 \
  --energy-mev 9 --geometry-profile reference --field-mode open \
  --events 1000000000 --jobs 100 --job-workers 1 --threads 1 \
  --output runs/mouse10-native-jobs
```

Each job saves its own output under `campaign/jobNNNN/`, along with `job.log`,
execution status and progress. The app prints campaign progress every five
seconds. OpenGATE merges completed outputs into the usual run folder. Child
outputs are retained even after merging. This costs additional disk space but
allows merge retries and inspection. Jobs introduce startup overhead and do
not establish that the underlying native crash has been fixed.

## Retry

Click **Resume native jobs…** and select the run folder (or a field's folder).
The GUI uses the saved simultaneous-worker count. Resume keeps the original
job split and caps concurrency at the number of jobs in that campaign.
The command line can also resume the same run.

```bash
.venv/native-jobs/bin/python -m minibeam.simulation.native_jobs resume \
  --output runs/mouse10-native-jobs --job-workers 1
```

OpenGATE skips completed jobs, reruns incomplete jobs, then merges. Missing or
damaged merged outputs can be reconstructed from intact completed children,
even if the parent report still says complete. Damaged completed children are
preserved and rejected for explicit repair rather than silently dropped.
Header/raw-length validation does not scan every ROOT basket.

GUI Stop unwinds native execution and leaves queued jobs retryable. A watchdog
detects a confirmed dead local worker so a C++ crash cannot leave the native
pool waiting forever. It saves the failed worker's log, status and last progress
under `campaign/recovery-history/`. Partial outputs from unfinished jobs are
moved there before the jobs restart with their saved settings. Each crashed job
gets up to two automatic retries per launch. If both retries fail, the run stops
with the crash files preserved.
GUI Stop and terminal Control-C leave the run stopped.
Resume verifies local process identities before clearing
stale submitted/running states through native cancellation. It refuses to take
over live workers, unknown process identities or foreign-host controllers.
The Gate/core/source/actor implementation and saved configurations must match;
older campaigns retain their original recorded implementation contract.

The pinned native pool has a batching defect: default `Pool.map` batching can
initialize Gate repeatedly in one process despite `maxtasksperchild=1`. A narrow
compatibility adapter verifies the upstream function and sets only
`chunksize=1` for that call. The installed package stays unchanged, and splitting,
scheduling, retry and merging remain OpenGATE's own implementation. Unknown
upstream pool implementations require revalidation.

In **Fields & weights**, native job settings belong to each field. Resuming a
field plan retains an interrupted native campaign if its settings are unchanged
(simultaneous workers may change). Edited fields restart under the existing
field-resume policy. Fields themselves still run sequentially.

## Exact phase-space replay

The current native automatic phase-space lane layout includes padded offsets.
Our adapter uses the counts assigned by OpenGATE and sets each child's source
`entry_start` to contiguous ranges, including its thread remainder allocation.
It does not change counts, particle values or input files. A small audit of the
ranges is stored in `run.json`; no records are deliberately recycled. Input
ROOT files are linked, rather than copied into every child directory.

The source-count bridge preserves old Gate's `n` per-thread semantics while
setting the new `number_of_primaries` API to the total across threads.

## Verification

The regular unit suite checks the sizing thresholds and verifies that worker
limits of one, two, four and eight leave the split unchanged. The opt-in suite
compares single-thread water dose arrays at two worker limits. It also checks
the reference 10 mm full beamline, parallel jobs, failed-job retry, ROOT merging,
weighted replay in vacuum, summed dose and uncertainty moments, and recovery
of a synthetic two-field CT plan after a change in worker limit.

```bash
EFSIM_NATIVE_INTEGRATION=1 GLIBC_TUNABLES=glibc.rtld.optional_static_tls=2000000 \
  .venv/native-jobs/bin/python -m unittest discover -s tests \
  -p 'test_native_jobs*.py' -v
```

See the [concurrency measurements](stabilization-validation.md#concurrency-and-reproducibility)
for the larger two-job water comparison. These bounded tests cannot establish
stability over a billion events.

Additional edge-case tests are in `test_native_jobs_matrix.py`: prime-count
replay-all, cropped/oblique/anisotropic patient CT with a custom spectrum,
actual GUI cancellation, missing merged-output recovery, and more queued jobs
than the native pool batching threshold. Oriented CT input keeps the exact
voxel order in Gate's identity image frame; final scored headers are transformed
back to native CT coordinates after native merging. Physical direct collimators
are checked against the calculation box before transport; Body padding may
require more clearance or an explicitly smaller calculation zone.

For reproducible bounded performance samples, use
`scripts/benchmark_native_jobs.py`. See [workstation measurements](workstation-tuning.md).

Upstream documentation:
[OpenGATE multi-job execution](https://opengate-python.readthedocs.io/en/master/user_guide/user_guide_multijobs.html).
