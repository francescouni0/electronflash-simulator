# Workstation measurements — 14 November 2026

These are short, single-trial observations, not a proven global optimum or
certification of day-long stability. Production runs and system settings were
not modified. Native transport used the isolated Gate/core 10.1.2 candidate.

## Hardware and stability

The workstation has an i9-14900KF, 96 GiB installed RAM and a Samsung 990 PRO
1 TB SSD. WSL exposes 32 logical CPUs and about 78.5 GiB RAM under an 80 GB
memory limit, with 32 GB swap. The guest's synthetic CPU topology must not be
used to infer Intel P/E-core affinity.

Windows reports ASUS ROG MAXIMUS Z790 HERO BIOS 1501 (2023-10-06), and CPU
microcode revision 0x11D. Intel recommends BIOS microcode 0x12F or later and
Intel Default Settings for this processor family:
[Intel advisory](https://www.intel.com/content/www/us/en/support/articles/000102331/processors.html).
Use the [exact motherboard's ASUS support page](https://www.asus.com/us/supportonly/rog%20maximus%20z790%20hero/helpdesk_bios/)
for a manual firmware update after simulations finish. No firmware was changed.
This finding is relevant to past freezes, but does not establish their cause.

## Bounded timings

Each row used four native jobs. Workers × threads means concurrent jobs ×
Geant4 threads per job. Wall time includes preparation, startup and merging.
RSS is an observed process-tree sum: shared pages may be counted more than
once, and sampling can miss peaks. Some short background validation activity
also limits precision; small differences should not be treated as significant.

| Workload | Total events | Workers × threads | Wall time | Observed peak RSS | Result |
|---|---:|---:|---:|---:|---|
| Reference 10 mm full-beamline phase space | 800,000 | 1 × 4 | 63.85 s | 0.60 GiB | Completed |
| Same beam | 800,000 | 2 × 2 | 60.88 s | 0.90 GiB | Completed |
| Same beam | 800,000 | 2 × 4 | 21.15 s to failure | 0.90 GiB | Native worker SIGSEGV |
| Direct 10 mm disc, synthetic CT | 80,000 | 1 × 2 | 106.79 s | 1.11 GiB | Completed |
| Same CT | 80,000 | 1 × 4 | 92.97 s | 1.12 GiB | Completed |
| Same CT | 80,000 | 2 × 2 | 56.57 s | 1.91 GiB | Completed |
| Same CT | 80,000 | 4 × 1 | 43.25 s | 3.51 GiB | Completed |

The source benchmark's failed worker had generated 183,514 of its 200,000
assigned histories. The watchdog stopped the pool and kept the completed child.
There is no evidence of RAM exhaustion in that sample. The failure does not
prove whether the fault is in hardware, Gate/Geant4, or their interaction.

The CT was a synthetic 64³ water-equivalent image with 0.5 mm transport voxels
and 1 mm dose voxels. The real mouse bundle is 800 × 450 × 682 at approximately
0.05771 mm spacing: its memory/startup costs are much larger. Benchmark it
separately after resolving the workstation stability concern.

## Provisional choices

For source generation, start with one simultaneous job and four threads/job.
Two jobs × two threads had similar elapsed time but higher memory use. For
direct CT, four single-threaded jobs were fastest in the synthetic sample,
at the cost of four CT copies. Start the much larger real mouse CT at two
jobs × two threads and measure memory before trying four jobs × one thread.
None of these short samples guarantees stability on this firmware.
Do not use the failed 2 × 4 sample as a validated recommendation.

Keep the requested event total. For one billion source histories, 100 jobs
means ten million histories/job. CT transport can be much slower per particle;
use smaller chunks if the measured job duration becomes hours. Chunk sizes
should bound lost work to minutes while making startup overhead small.

Linux reported 576 GiB free, but the backing Windows C: drive had only 172 GiB
free. Host free space is the practical expansion limit. Retained child phase
spaces, merged output, prepared replay caches and crash dumps all consume it.
Do not budget against the guest's apparent free space alone.

## Reproduce after firmware/default-settings verification

```bash
.venv/native-jobs/bin/python scripts/benchmark_native_jobs.py \
  --workload beam --events 800000 --jobs 4 --profiles 1x4 2x2 \
  --output data/local/benchmark-beam-new

.venv/native-jobs/bin/python scripts/benchmark_native_jobs.py \
  --workload ct --events 80000 --jobs 4 --profiles 1x4 2x2 4x1 \
  --output data/local/benchmark-ct-new
```

The benchmark saves logs, process-tree memory samples and incremental JSON/CSV
results. Each profile has a 180-second bound and uses a fresh output folder.
Increase sample histories only when necessary to separate startup from transport.
