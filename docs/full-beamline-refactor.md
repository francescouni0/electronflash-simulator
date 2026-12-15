# Full beamline / Disc refactor — option review

This document records the requested behavior and the decisions being checked
with the user before implementation. It is not a statement that the refactor
or a PDD validation has already been completed.

## Confirmed requirements

- The GUI exposes **Full beamline** and **Disc** as its two physical models.
- **Full beamline** replaces the previous Gate-example model with the geometry
  currently called lab reference, reconstructed from the archived EGS inputs.
- Its TecaPeek material becomes an **H/C/O mixture at 1.32 g/cm³**. The archived
  PEGS files and historical run metadata must remain unchanged.
- Confirmed mass fractions: **H 4.76%, C 76.19%, O 19.05%**.
- **Disc** remains the approximation at the applicator exit.
- Collimation options are alternatives: **open**, **adjustable rectangular
  collimator**, or **minibeam template**. Rectangular collimators and templates
  are not automatically placed in succession.
- The **five-slit template belongs to the 10 mm (1 cm) applicator**.
- The other existing minibeam templates belong only to the **70 mm applicator**.
- Support phase-space generation after the selected final collimator, water
  dose, and CT dose using saved phase space.
- Water dose offers **both direct simulation into water and saved phase-space
  replay into water**.
- CT requires an **existing saved phase space**.
- Retain initially parallel electrons with a Gaussian **0.5 mm FWHM** spot in
  the full model, the supplied 7/9 and virtual 12/15/20/25/30 MeV spectra, and
  applicators **10/30/40/70/100 mm**.
- Both models use the verified template restrictions and existing dimensions:
  70 mm has 17 slits (1 mm width, 3.1 mm pitch, 50 mm length) or 23 slits
  (1 mm width, 2 mm pitch, 50 mm length); 10 mm has five slits (1 mm width,
  2 mm pitch, 10 mm length). Tungsten thickness is 5 mm.
- Water defaults: **100 × 100 × 100 mm**, **1.25 mm** isotropic dose voxels,
  **1 mm** downstream gap; all dimensions and voxel spacings remain editable.
- Both models default to **Standard EM option 4**. Advanced physics overrides
  remain available. Production cuts: air **0.1 mm**, collimator **0.01 mm**,
  target **0.01 mm**.
- The geometry viewer includes the complete head/applicator, chosen collimator
  and target, with rotatable 3D and side/front views; retain CT positioning.
- Provide a geometry viewer using the existing water/CT viewers as the base.
- Preserve the command-line interface, explicit dose voxels and physical-mm
  analysis ROIs.
- Prepare PDD scoring/comparison against the selected saved legacy reference.
- The confirmed reference is the workbook's **PDD9MeV** curve already exported
  to `runs/saved-model-comparison/flashdiamond-PDD9MeV.csv`. Its provenance is a
  FlashDiamond measurement; it will not be relabelled as native EGS dose.
- Verify options with the user as the work progresses. Do not launch new
  simulations or software tests without agreement.

## Additional confirmed options

- Three tasks: Save phase space / Water dose / CT dose. Water selects direct
  simulation or saved phase space. CT always requires an existing saved beam.
- Independent rectangular limits, gap and rotation; templates have gap and
  rotation. Open field is the default.
- Patient positioning uses an aligned target mask for centroid aiming,
  beam's-eye preview, Body-surface centre-ray entry and manual isocentre override.
  Mouse slice positioning remains available.
- Initial defaults: Water dose, Full beamline, 9 MeV, 70 mm, Open field,
  10,000 source histories, two threads. Replay: all forward records, one thread.
  No jobs start automatically.
- First PDD case: **9 MeV / 100 mm / open field**.

## Confirmed PDD analysis

The user confirmed the central **2.5 × 2.5 mm** averaging ROI (X and Y each
−1.25 to +1.25 mm), **0–60 mm** depths, and normalization of each curve to its
own maximum within that depth range. Raw simulated Gy remains exported
separately. The user subsequently authorized execution on **eight threads**. The stated
run uses **1,000,000 total histories** (125,000 per worker), with all other
confirmed geometry/physics settings unchanged. Software tests remain excluded.

## Implementation boundaries

Reuse the existing geometry parser/builders, slit definitions, DoseActor,
phase-space reader, CT placement, job runner and viewer widgets. Consolidate
their configuration and orchestration instead of adding another simulation
workflow beside them.

The old Gate-example model remains identifiable in historical results; saved
files must not be relabelled as the new H/C/O full beamline. A phase space saved
in a water-dose run must not silently become a target-free CT source.

Material overrides, original source histories, replay counts, coordinates,
collimator choice and scoring geometry must be written into each new run.
Changing the material invalidates reuse of earlier carbon-only dose results
as results from the new H/C/O model.

## Implementation status

The shared configuration/transport module now drives the three GUI tasks and
legacy simulation entry points. The approved H/C/O full model, collimator
restrictions, direct/replay water options, target-guided CT placement and
complete geometry viewer are implemented. The phase-space notebook uses the
new final-plane recording and prints current replay commands; its previous
stored outputs were preserved locally under `runs/refactor-backups/` before
clearing them. A portable reference CSV and explicit-ROI PDD comparison script
are provided. Static Python/JSON/notebook syntax and whitespace were inspected. No software
tests were run. One explicitly approved 9 MeV / 100 mm PDD run completed with exactly
1,000,000 histories on eight threads (97 seconds of transport). Its explicit-ROI
comparison and limitations are recorded in [the initial PDD report](pdd9-app100-initial.md).
Other generated/replay/CT transport paths were not exercised in this refactor.

The user requested more histories or a better ROI. A subsequent 5M-history,
eight-thread calculation and four-ROI analysis are documented in the
[PDD follow-up report](pdd9-app100-roi-study.md). The 20 mm central square is
more stable, but the reference-range discrepancy remains; no simulation
settings were retuned and no software tests were run.

The user subsequently confirmed the FlashDiamond scanner's zero is at 3 mm
physical depth. With that recorded +3 mm reference calibration, the existing
5M / 20 mm PDD has RMSE 0.59 percentage points and R80 difference +0.13 mm.
See the [corrected analysis](pdd9-app100-depth-corrected.md). This supersedes
interpretation of the earlier uncorrected depth offset; transport was not rerun.
