# electronFLASH reconstruction — reference geometry and materials

For step-by-step instructions, see the [OpenGATE usage guide](electronflash-guide.md).

The current GUI **Full beamline** uses the reconstructed lab geometry with
H/C/O TecaPeek at 1.32 g/cm³. **Disc** is the alternative approximation. The
previous Gate-example model is historical reference only. All transport runs
in OpenGATE; EGS remains an input archive and comparison reference.

The reference archive is committed on `main`; implementation is on
`feature/egs-article-gate`. `EGS/databasepz/`, simulation outputs and compiled
artifacts remain ignored. Original uncleaned reference notebook/source copies
are under ignored `runs/egs-reference-originals/`. The tracked notebook contains
no stored outputs and uses a private-data placeholder for execution paths.

## What is reproduced

- Parallel upstream electrons with Gaussian x/y FWHM **0.5 mm**. This differs
  from the Gate example's uniform 3 mm-radius disc.
- Exact FLATFILT conical/annular layers from the archived BEAMnrc input, in cm
  converted to mm. The source is placed at the titanium front, and the complete
  head/applicator is translated so its exit is z=0.
- Applicator diameters 10, 30, 40, 70 and 100 mm. The EGS 70 mm geometry is used,
  not the earlier Gate-example 70 mm adaptation.
- The supplied 7/9/12/15/20/25/30 MeV spectra. MODE 1 weights are density per MeV:
  bin probabilities include bin width and energy is sampled uniformly inside
  each bin. Virtual spectra are read directly, not recreated by shifting bins.
- **Oct24 is the explicit 9 MeV selection**, including the 30/40 mm input cases
  that reference an unavailable `EF9MeVFINALE.spectrum`. Run metadata records
  this replacement; it is not evidence that Oct24 equals the missing file.
- Materials use PEGS density and normalized elemental mass contributions
  (`RHOZ`), except the explicitly approved TecaPeek override: H 4.76%, C 76.19%,
  O 19.05% by mass at 1.32 g/cm³. Original PEGS carbon-surrogate definitions
  remain archived; previous carbon-only dose runs are not new-model results.
- Four independent tungsten jaws: X pair at local z=.01–3 mm and Y pair at
  4–7 mm in the reference geometry. Above 9 MeV, current Full beamline defaults
  to provisional energy-dependent applicator extension and rectangular-jaw
  thickening; see [energy-dependent geometry](energy-geometry.md). Select the
  reference geometry profile to reproduce the archived dimensions at all energies.
  Limits are Xmin/Xmax/Ymin/Ymax; all four can move independently.
  The square RMAX escape boundaries are killed rather than leaving an air
  bypass around the jaws. Preset aperture values are parsed from contents;
  some archived filenames do not match their actual dimensions.

EGS transport energy cutoffs (including electron rest energy) are recorded as
reference settings. They are **not equated** to Gate's production cuts in mm.
Cut-convergence studies remain necessary for cross-code transport agreement.

## Current transport stages

Direct water dose is one coupled simulation through the head, applicator,
selected external collimator and water. Save phase space is a separate,
target-free job after the final collimator. Water replay and CT replay use
an existing target-free beam, all forward records by default, without recycling.
CT never generates a new head beam inside its job. Open field, rectangular
collimation and minibeam templates are alternative selections. See the current
[usage guide](electronflash-guide.md) for controls and commands.

## Patient CT and beam pose

```bash
python simulations/egs_article.py --source-model phase-space \
  --phase-space runs/article-beam/phase_space.root --target ct \
  --ct PRIVATE_DATA_ROOT/ct.nii.gz --body-mask PRIVATE_DATA_ROOT/body.nii.gz \
  --beam-vector 0.2 0.3 1 --beam-target-mm 12 -4 50 \
  --dose-spacing-mm 1.25 1.25 1.25 --output runs/article-patient
```

The Body mask must share the CT grid. It limits the dose matrix; transport still
includes the full CT. Axis directions remain available. An arbitrary vector is
in native CT physical coordinates and is normalized before placement.
Alternatively, `--gantry-angle-deg` is explicitly a **polar angle from CT +Z**,
and `--couch-angle-deg` an azimuth from +X towards +Y. These are not an implicit
IEC/3DSlicer conversion. Jaw rotation is around the physical beam axis.

The default CT map combines the supplied **mass-density** calibration with
standard Schneider elemental compositions and is labelled **provisional**.
The calibration PDF does not establish the original ctcreate material ramp.
Density is interpolated between anchors; above HU1343 the last slope extends to
HU3000. HU outside [-1000,3000] is explicitly clamped and counted. Material bin
spans are limited by the requested absolute density tolerance and 5% relative
span to avoid an excessively coarse air-density bin. Every run fingerprints
both density and composition tables and records the actual scoring grid.

## Analysis and comparison

The GUI launches simulations only. See [article analysis](article-analysis.md)
for the standard script and [transport validation](transport-validation.md) for
matched EGS/Gate comparisons. D95 treatment normalization and transport
normalization are separate operations.
