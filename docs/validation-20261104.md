# Tkinter workflow validation — 4 November 2026

Validated `feature/egs-article-gate`, based on checkpoint `eacb5ee`, with the
working-tree fixes described below. The previous `runs/` directory (about
7.2 GB) was deleted first as requested. Fresh verification artifacts are in
`runs/validation-20261104/`; earlier simulation results were not reused.

| Check | Result |
|---|---|
| Automated tests | 82 passed, zero failures |
| Actual Gate transport jobs | 47 completed; every job recorded exactly 1 event and 1 thread |
| Tkinter control and geometry checks | 10 passed |
| Actual Tkinter Run / Run fields integration | Both passed; three of the 47 transport jobs |
| Notebook executions | 11 passed, covering all seven notebooks and extra CT/phase-space cases |
| CLI/data/preparation checks | 11 passed |
| Article analysis modes | Commissioning, experimental calibration and article planning passed with explicit synthetic fixtures |
| PDD export/normalization | Peak and at-depth modes passed with explicit self-reference fixtures |
| Weighted dose totals | Five two-field plans matched their weighted individual native dose arrays exactly |

## Simulation coverage

The real one-event jobs covered:

- Full beamline: all supplied energies (7/9/12/15/20/25/30 MeV), all applicators
  (10/30/40/70/100 mm), open fields, asymmetric rotated rectangular collimation,
  all three slit templates, provisional energy-adjusted dimensions, reference
  dimensions, and explicit applicator-length/tungsten-thickness overrides.
- Disc: open water, rectangular collimation, each slit template, target-free
  phase space, thin-slab scoring and the optional Livermore physics list.
- Saved phase space: both newly generated Disc and Full beamline inputs;
  replay into water, oblique water placement, mouse CT, egg CT, patient DICOM
  series and an oblique synthetic CT using Schneider materials.
- Two-field plans on water, mouse, egg and patient targets; individual dose
  outputs, explicit weights and common physical-grid summation.
- The retained slab and staged CT command-line wrappers.
- Direct execution through the actual GUI Run controls, streamed messages,
  completion status and automatic single/combined dose viewing.

The ordinary GUI checks also covered Physics/Clinical/Preclinical navigation,
loaded example anatomy, field selection/weights, angle edits, drawing actions
for rotation/isocentre movement, manual water placement, shared per-field
settings, JSON save/load, source search/eligibility and the result browser.

All input scans and datasets passed checksum verification. GAF7 was converted
to dose and straightened with the supplied calibration; the fitted rotation
was approximately +2.663 degrees. The GAF CSV then passed through the metrics,
comparison and slab-notebook paths. Egg DICOM/RTSTRUCT preparation was repeated
successfully using the supplied research bundle.

## Fixes made during validation

1. **Replay geometry metadata:** inherited tungsten was incorrectly marked as
   physically present in the replay stage. The active collimator flag now
   stays false; original beam geometry remains in inherited metadata.
2. **GUI result state:** initialized the phase-only flag used by result
   selection, avoiding an attribute error before a first job had established
   that state.
3. **Dose-comparison notebook:** accepted only the retired `slab` output kind.
   It now also accepts current `water_box` outputs, including thin slabs.
4. **In-progress CT plans:** record their target kind immediately. CT analysis
   checks completion first and gives an incomplete-result message while a
   plan is still running.
5. **Installation consistency:** the simulation extra now pins OpenGATE
   10.0.2, matching this environment and the workstation guide.

The initial test suite still asserted retired Slab/Article GUI entries, direct
CT source generation and old geometry defaults. Those checks were updated to
exercise the current contracts, rather than restoring removed workflows.
Five additional tests cover multiple-field configuration boundaries, primary
normalization, unchanged weights, accumulated-dose scaling and rejection of
mismatched physical grids.

## Evidence and reproduction

The machine-readable report (`runs/validation-20261104/report.json`) includes
package versions, source fingerprints, detailed result files and every actual
transport case. Each run retains `run.json`, `settings.json` or its exact field
commands and transport logs. The verification drivers used in this session are
preserved under `runs/validation-20261104/verification-scripts/`. Their paths
identify this validation run; use a fresh output directory when repeating
transport so existing results are not overwritten.

Executed notebook copies and outputs are under
`runs/validation-20261104/notebooks/`. Tracked source notebooks were not filled
with validation output.

To rerun the automated suite:

```bash
MPLCONFIGDIR=/tmp/efsim-matplotlib PYTHONPATH=src \
  .venv/efsim/bin/python -m unittest discover -s tests -v
```

The short launcher, `minibeam-gui`, `minibeam` and their help paths also worked.
The interface remains Tkinter. No Qt/wx prototype code is part of these changes.

## Limits

This validates execution, configuration, transformations, exports and failure
guards. **One event cannot validate dose accuracy, PDD shape, PVDR, valley dose,
statistical convergence or agreement with EGS.** Some one-event runs scored
zero dose in the small water target. Gate assigns uncertainty 1 for one-event
scoring; this is not a converged uncertainty estimate.

The mouse transport checks used an explicitly labeled full-image support-mask
fixture, not a new anatomical Body segmentation. CT mapping remains provisional
where already marked provisional. Article-mode checks used synthetic dose and
structure fixtures with known normalization behavior; PDD script checks used
self-reference fixtures. Neither is a clinical or commissioning benchmark.
Native EGS transport, large campaigns and every possible parameter combination
were not executed. Missing matched EGS references remain unvalidated.
