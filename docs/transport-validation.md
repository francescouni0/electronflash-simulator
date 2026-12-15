# EGS–Gate comparison across GUI workflows

The independent review found that current Gate-example and EGS models differ
in source size/PDF, spectrum sampling, applicator geometry, materials and jaw
geometry. Their raw outputs cannot be called equivalent by matching D95.
The new EGS-compatible model is separate and its physical inputs are recorded.

## Native phase-space import

```bash
python scripts/validate_transport.py import-phase-space beam.egsphsp1 \
  runs/imported.root --z-mm 0 --stage applicator-exit
```

Native MODE0/MODE2 has charged-particle **total** energy. Import subtracts the
rest energy, reads charge from LATCH, history starts from the energy sign,
direction-z sign from weight, and converts cm to mm. Original primary counts and
history groups are retained. MODE2's last-interaction z is not the scoring plane,
so `--z-mm` is mandatory. IAEA is explicitly rejected as a distinct format.
One-record Gate replay still does not reproduce within-original-history
covariance; preserving the IDs is not a claim of matching uncertainty estimates.

## Reproducible small shared-input check

```bash
python scripts/run_transport_matrix.py --smoke --execute \
  --egs-root ~/EGSnrc --histories 1000 --output runs/validation-smoke-new
```

Use a fresh folder. This writes a deterministic1000-history9MeV electron phase
space, runs installed DOSXYZnrc and Gate independently on the same particles and
100mm water cube with1.25mm voxels, then writes a comparison. The EGSnrc executable
and stock700ICRU data must be installed. All job data stays below the output
folder; the installed EGS source tree is not edited. Without `--execute`, it
prepares the inputs and prints commands.

**This smoke check is not transport validation:** its low statistics and the
DOSXYZ DOSEZERO high-uncertainty suppression are recorded, so its status remains
`unvalidated`. EGS transport energy cutoffs and Gate production ranges are not
equivalent settings and need separate convergence evaluation.

## Matrix and explicit references

```bash
# Print the configured jobs; prepare synthetic CT fixtures.
python scripts/run_transport_matrix.py --output runs/transport-matrix --prepare-fixtures

# Explicitly generate one Gate result; this does not certify agreement.
python scripts/run_transport_matrix.py --case water-slits17 --engine gate \
  --execute --output runs/transport-matrix
```

`configs/transport-validation-matrix.json` covers all supplied energies/applicators, distinct jaw openings, open and
5/17/23-slit slab/water cases, synthetic water/air/bone CTs in all six axis
orientations, and an arbitrary-angle CT case. EGS references not present in the
upload remain explicit empty slots, with the status `unvalidated`. Supply their
matched jobs/results before running both-engine comparison; the program never
marks a missing result as a pass. Full-head EGS applications require compilation
from the archived build inputs and custom PEGS dataset; they were not compiled
or commissioned by the small downstream check.

## Comparison contract

```bash
python scripts/validate_transport.py compare --config comparison.json \
  --output runs/transport-comparison
```

Each case declares `gate` and `egs` dose inputs, normalization and a common
experiment contract: geometry, materials, source distribution, scoring and
coordinates. Differing contracts or actual physical grids yield `not_comparable`.
A dose input is a path or a `path`/`coordinate_system`/registration object. Declare
`normalization=accumulated` for Gate with `run` metadata, and
`normalization=per_original_primary` for appropriately normalized DOSXYZ dose.
For complete replay, Gate accumulated dose is divided by original source
histories; subsets/first-N records cannot silently receive that normalization.

`analysis_roi_mm` and optional `beam_sampling` have the analysis script's physical
ROI definitions. The report gives absolute per-primary errors, profiles, PDD,
R90/R80 and lateral coverage. Minibeam cases additionally report ROI extrema,
PVDR, FWHM and pitch. Voxel uncertainty is described without falsely propagating
it as independent profile errors. Independent source comparisons support weighted
species/energy/position/angle histograms per original primary (`quantity=phase_space`).

`criterion=article_broad_3percent_3mm` requires `family=broad`, using≥90% passing
for all PDD/profile comparisons, global reference-dose normalization and10% dose
cutoff. It cannot validate minibeams or patient CTs. Without an applicable
acceptance criterion, comparisons remain quantitative `unvalidated` reports.
Per-primary transport comparisons are always separate from patient D95 matching.
