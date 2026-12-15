# Analytical dose and saved-dose comparison

Select **Analytical dose** in the left pane and choose **Water box**, **Patient
CT**, **Mouse CT**, or **Egg CT**. The workstation remembers each target's
settings when you switch targets or return to **Monte Carlo**.

Selecting a target opens **Geometry**. The first **Patient CT** selection
loads the bundled P01 example and its aligned structures when available.
**Mouse CT** and **Egg CT** use their own bundled scans. Check the source
shown below the slices. To use your own scan, choose **File…**, **Series…**
or **Search library…** under **CT input**. Changing scans clears the previous
scan's masks and isocentre. Returning to a target restores your selection.

The three CT views remain visible while you edit beam or dose settings.
If the beam inputs are incomplete, the projection disappears until you
correct them. The message below the slices explains which input to check.

1. Choose an open circular applicator, rectangular shaper, or minibeam collimator.
   Open and rectangular fields offer 10, 30, 40, 70 and 100 mm applicators.
   Set the rectangular X and Y limits or choose the matching slit template.
   The 10 mm mount has 5 slits. The 70 mm mount has 17- and 23-slit templates.
   Set the beam by native axis, polar and azimuth angles, or direction vector.
   Collimator rotation sets the orientation of the rectangle or slits.
2. Enter an isocentre, or leave it blank to use the target mask centroid when
   provided and the volume centre otherwise. For CT, **Angles & structures…**
   also lets you position the beam on the linked slices and assign masks.
3. Set water dimensions or select the CT and optional structures, then set the
   scoring spacing. The **Geometry** tab shows the nominal field and dose grid.
4. Choose a new output folder and click **Calculate dose**. A successful
   analytical run opens the dose viewer with its CT and structures. Use
   **Show isodose contours** to hide or restore the lines while keeping the
   dose colours and structure outlines. The same toggle is available when you
   open a saved Monte Carlo dose.

The calculation writes `analytical_dose.mha` and `run.json` with fit parameters,
input checksums, coordinate geometry and dose units. The image uses native water
coordinates (X/Y from the box centre, Z from the face at Z = 0) or the original
CT physical frame.

## Reuse geometry across workflows

Use **Save plan…** in the Geometry tab to save a single field before running
it. Switch to the destination workflow and use **Load plan…** to load that file,
a CT placement JSON, or a run's `run.json`. From Results, **Reuse geometry…**
opens the selected run in the other workflow. For a multi-field run, select
the report in one of its field folders.

The import restores the target, native beam direction and isocentre, aperture,
and scoring spacing. It uses the saved CT, Body, target and structure paths
when available. Keep those input files accessible when moving a plan. The
workstation proposes a fresh output folder.

Clinical Monte Carlo requires a saved, target-free phase space with matching
aperture metadata. The analytical solver uses its water reference calibration,
so an imported homogeneous box is calculated as water. Beam transport settings
such as applicator materials and CT transport sampling belong to Monte Carlo.

## Water calibration

Alternative apertures reuse the APP100 depth curve for open and rectangular
fields or the 11MC depth curve for slit fields. They adapt the lateral field
to the selected geometry. Apparatus-specific output factors and scatter have
yet to be verified for these alternatives, and the run report records this.

| Preset | Depth response | Lateral response |
| --- | --- | --- |
| Open field · 9 MeV · APP100 | Corrected FlashDiamond 9 MeV PDD. The +3 mm correction is already applied. The PDD sheet leaves the applicator unspecified, and the existing calibration assumes APP100. | FlashDiamond transverse profile at R100 from the workbook sheet `Profilo APP100 9MeV`, columns A and B. The fit estimates the radial field edge, penumbra and broad tail width separately. The fitted profile is used throughout the volume. |
| Minibeam · 23 slits · 11MC | Saved `export/11MC` water dose averaged within the central 1 × 1 mm ROI. | The model uses 23 slits, each 1 mm wide, with depth-dependent Gaussian spread, a field envelope and a broad component. The fit estimates an effective projected pitch near the 2 mm mechanical pitch. It uses the archived ±2 mm averaging band and holds out 4 mm. |

The fitted 11MC setup is based on the saved Monte Carlo export. Its nominal
energy and acquisition geometry beyond the recorded profile and ROI data are
unverified. The 4 mm profile is an independent check of the lateral fit within
that export. The run report includes its normalized profile RMSE, PVDR and
mean FWHM using the same central ±15 mm profile ROI for the width and PVDR.
It also compares the held-out transverse profile mean relative to the central
ROI depth dose. For APP100, the report checks how well a fit to one half of
the scan predicts the opposite half.

The depth curves interpolate the supplied samples. The value at the first
sample is held to the entrance. After the last sample the model tapers to zero
over one sample interval. Minibeam spread is fitted over 1–8 mm and held at
the endpoints outside that range. A value of 1 corresponds to the peak of
the reference water depth response. In a minibeam field, individual peaks can
exceed the central-ROI average. The calibration supplies a relative scale.
Scoring at 0.25–0.5 mm across the slits helps resolve the 1 mm apertures.

## CT calculation

The built-in presets convert native HU to relative mass density using the
provisional GE16 anchors, normalized to water at 0 HU. It integrates density
along parallel rays to estimate water-equivalent depth. It then applies the
water-calibrated dose response. This approximation is for research comparisons.
It uses water-derived scattering, including across interfaces. Beam inputs
represent the selected calibration, and local density comes from the supplied
CT. When a Body mask is supplied, the saved dose is limited to its interior.
The default grid follows native CT axes and targets 0.5 mm on finer axes.
Specify an alternate spacing for large volumes or fine minibeam evaluation.
When a beam grid samples a small fraction of an integer-HU CT, the solver
converts and interpolates only the native voxels needed along those rays.
This retains the same density interpolation while reducing memory use.
Beam-aligned water uses its known depth at each scoring plane.

```bash
minibeam analytical-dose --preset open-app100 --output runs/analytical-open
minibeam analytical-dose --preset minibeam-11mc \
  --ct data/phantoms/mouse/ct.nii.gz \
  --body-mask data/phantoms/mouse/structures/001_BODY.nii.gz \
  --target-mask data/phantoms/mouse/structures/003_Tumore.nii.gz \
  --structures data/phantoms/mouse/structures/structures.json \
  --beam-direction=+y --output runs/analytical-mouse
```

## Fermi–Eyges fit to the measured APP70 fields

`minibeam fit-ef-fields` matches the water scans in `data/Campi_EF`. The
April 9 MeV and July 7 and 9 MeV acquisitions each have their own open PDD
and lateral fit. The recorded scanner headers reuse nominal values. Campaign
names and jaw dimensions come from acquisition filenames, lab notes and the
relative measured widths of the horizontal and vertical scans. The converter
adds 3.32 mm to the scanner water-depth coordinates. It tracks duplicate curves,
unstable reference detector samples and the midpoint shift applied to profiles.

For a field calculation, the kernel spreads fluence from every point in the
open circle or rectangular opening. Its core variance is the fitted entrance
variance plus the Eyges integral of the scattering power. The fit uses
\(T(z)=T_0+T_1(z/R_{50})^3\) and an empirical second Gaussian for broad tails.
The measured open PDD sets the common relative dose scale. Finite-field
depth-dose follows from the fraction of the lateral kernel that the aperture
delivers as it broadens. See [Eyges, 1948](https://doi.org/10.1103/PhysRev.74.1534)
and [Hogstrom et al., 1981](https://doi.org/10.1088/0031-9155/26/3/008).

The fit holds out the 2×5 and 3×3 cm fields where available. The output includes
per-sample measured and calculated values, RMSE, FWHM or distal R50, and an
overlay PDF. The April workbook also supplies a separate output-factor check
against the 5×5 cm field at build-up. July 9 MeV has only shaped profiles and
borrows the April 9 MeV distal scattering term.

```bash
minibeam fit-ef-fields --output runs/fermi-eyges-ef-measured
minibeam analytical-dose \
  --fermi-eyges-calibration runs/fermi-eyges-ef-measured/9mev-april.json \
  --field-mode jaws --jaw-positions-mm -5 5 -5 5 \
  --output runs/fermi-eyges-1x1
```

In **Analytical dose**, browse for the **APP70 Fermi–Eyges model JSON** under
**Calibration & collimation**. The same calibration can run on water, Patient
CT, Mouse CT, and Egg CT. Slit predictions extrapolate from the measured APP70
open and rectangular fields.

For CT, each pencil beam accumulates water-equivalent depth using relative
collision stopping power. Its angular and lateral moments evolve over physical
distance using material-dependent scattering power. This carries upstream
angular spread through air gaps and deposits fluence into neighboring voxels.
The scoring material's mass collision stopping power converts that fluence to
relative dose to medium on the same APP70 open-water scale. The model estimates
composition from GE16 density using air, water and cortical bone anchors. It
uses fixed collision stopping-power ratios from the
[NBS electron tables](https://www.govinfo.gov/content/pkg/GOVPUB-C13-88c635ec7a3260f944dccec52fdc945c/pdf/GOVPUB-C13-88c635ec7a3260f944dccec52fdc945c.pdf)
at 7 MeV and [PDG material radiation lengths](https://pdg.lbl.gov/2019/AtomicNuclearProperties/).

The calculation follows straight material paths from each source beamlet. Large
lateral interfaces, very small targets, high-density implants and absolute
output require separate validation. The fit to measured data was performed in
water. The CT solver has been checked on synthetic water, air and bone phantoms.

## Compare two dose volumes

1. Open the reference dose or run folder with **Open dose…**.
2. Choose **Compare dose…**, then open a candidate image or run folder.
3. Move the X/Y/Z sliders and choose the comparison plane. The three panels
   show reference dose, candidate dose, and candidate minus reference. When
   available, the reference CT appears behind the dose. Scroll over any panel
   to browse the selected plane. The status line gives slice overlap and
   difference RMSE.
4. The default normalization sets each dose to 100% at its own Dmax within
   the same Body mask. It uses the Body voxels scored by both doses and reports
   how much of the Body that covers. The reference run supplies the Body mask
   when available. Load a Body mask for CT dose if neither run supplies one.
   Box doses without a mask use each volume's scored Dmax.
5. **Relative · shared point** sets both doses to 100% at the same physical
   point. Move the cursor and choose **Set anchor at cursor** to change it.
   Both doses must be positive there. Relative differences are in percentage
   points. Select **Saved values · same scale** when both volumes share dose
   units and exposure normalization.

Comparison samples both doses on the reference display grid. It uses the saved
native-frame transform for water transport results when present. Input images
must describe the same physical frame, and known distinct DICOM frame IDs
are rejected. The difference uses shared coverage.
