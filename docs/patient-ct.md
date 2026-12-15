# Patient CT, DICOM series and structures

For the shared **Body + margin / custom calculation box** controls, see
[calculation zones](mouse-ct.md#calculation-zone). These apply to patient, egg
and mouse CT and to all fields in a plan.

After updating the checkout, run `python -m pip install -e .` in your chosen
environment to include the DICOM reader dependency.

The simulation GUI accepts a 3D volume (NIfTI, MHA/MHD, NRRD) or a folder of
classic DICOM CT slices. Select **CT dose**. **Browse** selects a volume;
**Series…** selects a DICOM folder, including nested slice directories. A
multi-series folder opens an explicit acquisition picker. The selected UID
is retained in the form and saved run configuration.

The shared loader sorts slices using ImagePositionPatient projected onto the
slice normal. It rejects duplicate positions, irregular/missing slice spacing,
inconsistent orientation/pixel spacing, and tilted stacks requiring physical
resampling. CT HU rescale slope/intercept are applied by GDCM. Enhanced
multi-frame collections require conversion to a regular volume before use.
The viewer, CT notebooks and transport use the same loader; transport writes an assembled
volume in the output folder and records the source series and slice hashes.

The same CT workflow supports the bundled egg through **Egg dose** and named
multiple fields on egg, mouse or patient data. See the
[multiple-field guide](multiple-fields.md). The CT notebook accepts individual
fields and weighted CT totals, retaining physical-mm ROI selection and explicit units.

## Bundled example

The public electronFLASH repository contains no patient data: load your own
CT with **Browse** or **Series…** as described above. The bundled example
below exists only in the lab's private repository, and its button appears only
when `data/patients/P01/` is present.

**Load bundled patient P01** sets the CT volume, complete Body/PTV masks and
structure manifest explicitly. Both the 175-slice DICOM series and the derived
volume are tracked under `data/patients/P01/`, approximately 135 MB together.
The DICOM headers use a research identifier and regenerated linked UIDs; only
geometry, imaging fields and pixels were retained. The full source patient
database stays ignored. See the dataset notes in `data/patients/P01/README.md`.

## Structure workspace

Open **View CT and position beam…** or **CT & structures…**. A phase-space
file is optional for anatomy inspection and still required for dose transport.

- Load `structures.json`, a folder of aligned masks, or import RTSTRUCT.
- Click a structure's circle to show/hide its colour-coded contour.
- Select a row, then **Use as target** or **Use as Body**. Target assignment
  centres the view and anatomical aim at that structure's physical centroid.
- Soft tissue / Bone / Lung / Full range adjust the HU display window.
- Target region displays a 120 mm neighbourhood around the aim point; Full CT
  retains the acquisition extent. These are viewing bounds, not scoring ROIs.
- Three slices remain linked to physical coordinates. The displayed CT Y
  direction is reversed: axial vertical Y and sagittal horizontal Y. No
  image/mask arrays, clinical coordinates or transport vectors are flipped.
- **Apply to simulation** updates the explicit Body/target paths, direction,
  isocentre and structure source in the configuration.

RTSTRUCT contours are transformed from physical LPS points to continuous CT
indices, then filled at voxel centres. CLOSED_PLANAR union and CLOSEDPLANAR_XOR
parity are supported; unsupported/open or off-slice contours are rejected.
Known FrameOfReferenceUID mismatches are rejected. With an external volume
lacking frame identity, the conversion report explicitly records that only
physical-coordinate alignment could be checked. Imported masks must share the
CT physical grid; there is no shape-only resize or automatic axis flip.
Clipped contours are reported. A clipped structure cannot be assigned as
Body or target. The bundled P01 couch contours are clipped; its patient and
target structures are not.

## Command line

Select a series UID with `--ct-series-id UID` when a directory contains more
than one CT acquisition. A single-series folder needs no UID override.

```bash
python simulations/electronflash.py --target ct --source-model phase-space \
  --phase-space runs/my-target-free-beam/phase_space.root \
  --ct data/patients/P01/dicom/ct \
  --body-mask data/patients/P01/structures/001_BODY.nii.gz \
  --target-mask data/patients/P01/structures/008_PTV.nii.gz \
  --structures data/patients/P01/structures/structures.json \
  --ct-positioning patient --beam-direction=+y \
  --dose-spacing-mm 1.25 1.25 1.25 --output runs/patient-dose-new
```

The structure numbers/paths above come from the bundled manifest, not guessed
from sorted filenames. Custom imports should use their explicit manifest paths.
RTSTRUCT may also be converted independently:

```bash
python -m minibeam prepare-ct rtstruct data/patients/P01/dicom/structures.dcm \
  runs/p01-structures-new --ct data/patients/P01/dicom/ct
```

The CT notebooks and `view-ct` command also accept series input; set the
notebook CT_SERIES_ID parameter for a multi-series folder. Existing analysis
ROIs are unchanged.

No CT dose simulation or software tests were run for this change. The actual
P01 import and desktop previews were inspected; these do not establish CT
material commissioning or arbitrary-series clinical validation.
