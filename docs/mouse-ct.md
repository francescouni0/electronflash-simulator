# Mouse CT and calculation zones

The **Planning → Preclinical → Mouse** example now uses the uploaded CT interval
**InstanceNumber 1262–1943**, including both ends (682 slices). The original
1944-slice upload is retained locally under `data/topo/` and ignored by Git.
The previous mouse image remains at `data/raw/ct/mouse_head.mha` for old studies.

The new example is under `data/phantoms/mouse/`:

Its native CT is stored with Git LFS. After cloning or updating a full checkout,
run `git lfs install --local` and `git lfs pull` before opening the mouse setup.

- `ct.nii.gz`: native HU and native 0.05771 mm spacing, 800 × 450 × 682 voxels.
- `structures/001_BODY.nii.gz`: automatic Body draft, excluding the cradle.
- `structures/002_Aree_corticali.nii.gz`: the supplied binary Mango cortical ROI.
- `structures/003_Tumore.nii.gz`: the user-requested left-right reflection of the supplied tumor ROI, the default planning target.
- `structures/source/003_Tumore_original.nii.gz`: original aligned tumor, preserved before reflection and excluded from the active structure list.
- `structures/004_Whole_brain.nii.gz`: the supplied Mango whole-brain ROI, available independently for display and analysis.
- `structures/structures.json`: names, colours, alignment and segmentation provenance.
- `patient.json`: explicit CT/Body/target associations for the input library.
- `manifest.json`: checksums of the prepared files.

Mango had recentered the cropped mask. Following the user's confirmation of
the CT slice interval, the importer verified matching voxel counts, spacing
and orientation and restored the CT origin. The recorded translation is
approximately (0, −10.09925, +36.41501) mm. No voxel flip, shape-only resizing,
contour redraw or anatomical registration was applied during alignment. The cortical ROI has 364,707
voxels; 1 lies outside the automatic Body draft. Inspect the overlays before
using the Body for calculations. The Body uses coarse-grid HU segmentation,
separation of thin cradle connections, largest tissue core recovery and axial
hole filling. It is not a reviewed anatomical contour. The selected CT interval
ends at a user-selected cut through the animal, rather than enclosing the whole mouse.

The supplied Whole brain mask contains 2,048,873 voxels (393.79 mm³), all
inside Body. Following explicit user confirmation, **only Tumore** was mirrored
left-right about the CT volume centre, X = −0.02885488 mm. Its centroid moved
from X = −1.58134310 to +1.52363333 mm (mouse's left); Y and Z and all 8,537
tumor voxels are preserved. The CT, Body, cortical and Whole brain masks were
verified unchanged by checksum. The active tumor has 1,184 voxels (13.87%)
outside Whole brain; the original had 1,083 (12.69%). No union, clipping or
tumor subtraction is applied. Review this overlap before using the structures
for whole-brain or normal-brain dose metrics.

Open **Angles & structures** to inspect the masks and position the beam. The
initial mouse isocentre uses the tumor ROI centroid; manual angles and
isocentre overrides remain available. Selecting another structure as target
switches to target-guided positioning, as in the existing viewer.

## Calculation zone

All CT GUI workflows (mouse, egg and patient) start with **body**: the Body
bounding box plus a **5 mm editable margin**, clipped to the input CT.

- **full** retains full CT transport and the existing Body-based scoring crop.
- **body** crops transport and scoring to Body plus the selected margin.
- **box** uses explicit **Xmin Xmax Ymin Ymax Zmin Zmax** limits in physical
  CT millimetres. Enter the limits in the form or the CT viewer. The viewer
  shows the enclosing calculation boundary in orange and its voxel count.

The box is rounded outward to native voxel faces. For an oblique image, the
transport box follows the image axes and encloses the requested physical box;
the resolved bounds are recorded. The isocentre and selected target structure
must remain inside the calculation zone. **Tissue outside the zone is replaced
by world air, so its scatter and attenuation are omitted.** Include sufficient
upstream tissue, lateral surroundings and downstream backscatter material for
the intended calculation; a smaller box requires a dosimetric convergence study.

Cropping preserves the anatomical beam placement and original physical image
coordinates. A rotated field does not rotate or recalculate the crop. Multiple
fields share the same zone, transport resolution and dose scoring grid; changes
in **Structures & positioning** apply the zone to the shared target. Field
combination rejects differing zone provenance rather than resizing the doses.
The selected/resolved bounds and transport voxel counts are saved in `run.json`
(`ct_calculation_zone` and `ct_transport`) and in placement/configuration exports.

The bundled mouse GUI explicitly starts with **0.2 × 0.2 × 0.2 mm transport
voxels** to avoid transporting approximately 246 million native CT voxels.
The source CT and masks remain at native resolution. Transport coarsening uses
linear HU sampling, while dose spacing is independently editable. Both the
transport resolution and calculation boundary need convergence checks for
minibeam peak/valley dose. No scanner-specific calibration was supplied for
this mouse; the current density/tissue assignment remains provisional.

Existing CLI jobs and saved configurations without region settings retain
full transport. To select the new behavior explicitly:

```bash
python simulations/electronflash.py --source-model phase-space --target ct \
  --phase-space YOUR_BEAM/phase_space.root \
  --ct data/phantoms/mouse/ct.nii.gz \
  --body-mask data/phantoms/mouse/structures/001_BODY.nii.gz \
  --target-mask data/phantoms/mouse/structures/003_Tumore.nii.gz \
  --structures data/phantoms/mouse/structures/structures.json \
  --ct-region body --ct-region-margin-mm 5 \
  --ct-voxel-mm .2 .2 .2 --dose-spacing-mm .5 .5 .5 \
  --events 1 --threads 1 --replay-threads 1 --output runs/mouse-check
```

To reproduce the prepared dataset from the original upload, choose a fresh
output directory:

```bash
python scripts/prepare_mouse.py --dicom data/topo/mod_normal_mouse \
  --roi data/topo/IM-0001-1262_roi2_CT_aree_corticali.nii.gz \
  --tumor-roi data/topo/IM-0001-1262_Tumore_roi.nii \
  --mirror-tumor-left-right \
  --whole-brain-roi data/topo/IM-0001-1262_totalBrain_roi.nii \
  --first-instance 1262 --last-instance 1943 --confirm-recentered-roi \
  --output data/phantoms/mouse-new
```
