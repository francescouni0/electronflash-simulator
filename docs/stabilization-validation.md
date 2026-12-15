# Desktop and native transport checks

The initial Linux measurements on 11 December 2026 used `eeeea4d` as the baseline. The follow-up on 12 December covered automatic job sizing and reproducibility. The updated source used the pinned native OpenGATE 10.1.2 environment. These results cover desktop interaction, event accounting, recovery and a bounded comparison of water runs. They do not establish clinical accuracy or day-long stability.

## Desktop responsiveness

The desktop probe ran both versions back to back with transport idle. It used the same private X display, Tk and Matplotlib, a 1280 × 760 main window and 1280 × 730 viewers. A synthetic image contained 192 × 160 × 64 voxels at 0.7 × 0.7 × 1.5 mm. Each measurement includes the Tk drawing work for a step along Z. The first two steps warmed up the viewer. The table summarizes the next eleven steps.

| View | Previous median | Updated median | Previous 90th percentile | Updated 90th percentile |
| --- | ---: | ---: | ---: | ---: |
| CT placement | 115.5 ms | 41.9 ms | 125.5 ms | 43.9 ms |
| Dose with CT and contours | 184.1 ms | 88.8 ms | 274.2 ms | 93.9 ms |
| Results volume | 59.6 ms | 24.9 ms | 65.0 ms | 25.3 ms |

Initial resident memory was about 287 MiB in both runs. Peak resident memory rose from 352 to 360 MiB. This short test supports a faster interactive redraw. It gives no evidence of a smaller overall memory footprint.

The bundled egg CT loaded in 1.01 s and the mouse CT in 4.58 s. Both loads let the Tk event loop continue. Warm median slice times were 55.7 ms and 73.8 ms respectively. The fast CT redraw matched the full renderer pixel for pixel on each axis in both cases. These timings depend on screen size, overlays, data and CPU load.

The check also exercised 1024 × 680 main-window controls, CT window and calculation-zone changes, two overlapping fields, the water editor, DVH, dose comparison and the compact run monitor. The three repeated dose-viewer cycles ended within 0.2 MiB of each other. A self-comparison had zero difference across all 30,720 shared samples on the tested slice.

## Transport performance

The benchmark used two jobs, 24,000 beam histories or 4,000 synthetic CT histories and the same pinned runtime for both source versions. Each row is one sample including setup and merging. Peak RSS sums all processes and can double-count shared pages.

| Workload | Simultaneous jobs × threads | Previous time | Updated time | Updated peak RSS |
| --- | --- | ---: | ---: | ---: |
| Beam | 1 × 2 | 9.80 s | 9.85 s | 596 MiB |
| Beam | 2 × 1 | 8.19 s | 8.10 s | 883 MiB |
| CT | 1 × 2 | 26.65 s | 26.60 s | 1,123 MiB |
| CT | 2 × 1 | 17.17 s | 17.16 s | 1,924 MiB |

All eight runs returned their requested event count. At fixed concurrency the timings were similar. Two concurrent workers shortened these runs at the cost of higher memory use. Keep one simultaneous worker for an unfamiliar workload, then measure before increasing concurrency. Automatic splitting gives restart points and adds startup and disk overhead.

An earlier sandboxed baseline ROOT merge timed out. The same read completed with normal local process communication. The comparison above uses that environment for both versions and excludes the timeout. A separate resume check recovered all 24,000 events without changing the completed children.

## Small-run sizing follow-up

On 12 December the automatic sizing rule changed to avoid splitting runs that fit in a single job. Each measurement used 10,000 histories, two threads, one simultaneous worker and the same pinned runtime. The water run used the default full beamline. The synthetic CT used the benchmark's 64³ fixture and a 10 mm disc.

| Workload | Original auto, two jobs | Updated auto, one job |
| --- | ---: | ---: |
| Water | 12.15 s | 5.73 s |
| Synthetic CT | 33.20 s | 21.12 s |

These are individual wall-clock observations including startup and merging. Each of the four runs returned exactly 10,000 events. The change in job count changes the seeds used for transport. Specify the original job count explicitly when reproducing an older campaign.

## Concurrency and reproducibility

On 12 December, each water case ran with **Jobs** set to **auto**, seed 20261102 and worker limits of one and two. The 10,000-history case used the full beamline. The 1,000,002-history case used a 10 mm exit disc and a 20 × 20 × 5 mm water box with 1 mm voxels. Both used two threads per job. We checked the recorded event totals, the child simulation files and the merged dose arrays.

| Histories | Histories per job | Seeds at both limits | Largest voxel difference as a fraction of peak dose |
| ---: | --- | --- | ---: |
| 10,000 | 10,000 | 20261102 | 2.70 × 10⁻¹⁶ |
| 1,000,002 | 500,001 each | 20261103 and 20261104 | 1.22 × 10⁻¹⁵ |

Both limits used one job for the small case. The larger case ran the same two jobs sequentially and concurrently. The two-thread arrays differed at floating-point precision. In a separate single-thread test with 300 histories, the two arrays matched exactly. These checks cover fixed thread counts. Changing the number of threads or explicitly selecting another job count can change the sample.

## Water profiles

The comparison used an open 100 mm applicator, the 9 MeV full beamline with reference geometry, a 140 × 140 × 80 mm water box, 2 mm isotropic scoring, two threads, seed 20261102 and 360,000 histories per run. It covered OpenGATE 10.0.2 in single-job mode, OpenGATE 10.1.2 in single-job mode and OpenGATE 10.1.2 with automatic splitting into two sequential jobs under the original policy at `0b2e80d`. To reproduce that split with the current defaults, use `--jobs 2 --job-workers 1`.

All three runs recorded exactly 360,000 histories. Image size, spacing, origin and direction agreed. Dose and uncertainty arrays were finite. The merged dose matched the voxel-wise sum of its two child images exactly.

The depth-dose curve averages the central 20 mm radius. The lateral profile averages over the central 20 mm in Y and depths of 10–20 mm. Each curve is normalized to its own maximum. Differences below are in percentage points across the sampled positions.

| Pair | Depth RMS | Depth maximum | Lateral RMS | Lateral maximum |
| --- | ---: | ---: | ---: | ---: |
| 10.0.2 single and 10.1.2 single | 0.65 | 1.93 | 4.07 | 11.63 |
| 10.0.2 single and 10.1.2 auto | 0.76 | 2.30 | 3.18 | 7.99 |
| 10.1.2 single and 10.1.2 auto | 0.74 | 2.46 | 3.81 | 9.73 |

These profiles still show sampling variation. A single seed and normalized curves cannot establish equivalence between physics environments or absolute dose accuracy. Use independent high-statistics runs and the lab reference measurements before adopting a new quantitative baseline.

## Regression coverage

All 281 tests passed across the relevant environments. The regular suite passed 265 checks and skipped 16 environment-specific cases. Separate runs passed the 12 native transport integrations, three notebook tests and one Tk desktop test. The 14 native orchestration unit tests also passed in the pinned environment. Coverage includes automatic sizing, worker limits, weighted and prime-count replay, mixed-axis phase spaces, dose and uncertainty moments, oblique cropped CT, two worker exits, Stop and resume, completed-child reuse and merge repair.

Both data manifests verified, covering 57 and 49 entries with overlap. The Python wheel and strict HTML documentation build succeeded. See [native test commands](native-jobs.md#verification) and [documentation and desktop checks](documentation.md).
