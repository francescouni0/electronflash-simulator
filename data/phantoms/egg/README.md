# Egg CT and structures

Prepared from the uploaded `egg/` DICOM series. The original upload is retained locally. This canonical research bundle includes:

- `ct.nii.gz`: 512 × 512 × 129 HU volume; spacing 0.404297 × 0.404297 × 1.25 mm.
- `dicom/ct/`: 129 individual CT slice files, ordered by physical position.
- `dicom/structures.dcm`: the linked RTSTRUCT.
- `structures/`: aligned masks for BODY, camera d'aria, membrana and Embryo EDD6.
- `patient.json`: explicit CT, structures, Body and target mapping used by the GUI.
- `manifest.json`: portable SHA-256 checksums.
- `acrylic_enclosure.stl`: optional enclosure transport geometry, with STEP and OpenSCAD source files for inspection.

Choose **Egg dose** in electronFLASH Simulator. The default positioning target is the centroid of **Embryo EDD6**; BODY sets the surface clearance and dose scoring crop. All four structures can be shown in CT & structures. The native CT/contour coordinates are preserved; the CT Y reversal affects display only.

In **Target & scoring → Acrylic enclosure**, choose **Seat egg in acrylic enclosure**. The opening is 20 mm across. The fit uses the end opposite the air cell and the full Body voxel footprints at the rim. The enclosure appears in violet in the slice preview. Its walls, base and shelf are sampled at the CT transport spacing and assigned PMMA (`G4_PLEXIGLASS`). The uploaded CAD dimensions are provisional.

Choose **Seat egg in water-filled acrylic enclosure** to fill up to the open rim. The preview shows water in blue. Transport uses `G4_WATER` throughout the cavity around the egg, on both sides of the shelf.

DICOM identity headers are rebuilt with research identifier `egg` and consistently regenerated UIDs, using the same preparation script as the patient bundle. HU pixels and physical geometry are retained. The four required masks are nonempty and unclipped.

The generic CT mass-density/tissue calibration is **provisional for egg tissue and shell**. Structure masks do not assign albumen/yolk/shell materials. Source HU spans −1130 to 5427; the existing GE provisional transport mapping explicitly clamps outside −1000…3000 and reports the affected voxels. The stored source CT is not clamped.

Preparation command from the repository root:

```bash
PYTHONPATH=src .venv/efsim/bin/python scripts/prepare_patient.py \
  --dicom egg --rtstruct 'egg/RS.QA_UOVONOSUP.TC_1.dcm' \
  --output data/phantoms/egg --case-name egg \
  --body-name BODY --target-name 'Embryo EDD6'
```

The preparation command requires a fresh output folder. See [multiple-field workflow](../../../docs/multiple-fields.md) for independent beam placement and dose normalization.
