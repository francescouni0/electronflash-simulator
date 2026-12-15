# Import a mouse CT for preclinical planning

In **Preclinical → Mouse**, use **Import mouse CT · slices & automatic Body…**.

1. Choose a CT volume (`nii`, `nii.gz`, `mha`, `mhd`, `nrrd`, `nhdr`) or a
   DICOM CT folder. For multiple acquisitions, select the CT series explicitly.
2. Set the first and last slice, both included. These are one-based native
   image-Z slice numbers in physical loading order, not DICOM InstanceNumbers.
   For an oblique CT, image Z follows that acquisition's slice direction.
3. Select **Preview automatic Body**. Scroll over the image to inspect the
   green contour throughout the selected interval. The threshold and cradle
   separation distance can be adjusted, followed by a new preview.
4. Select **Use CT & Body** to create a new bundle and load it into planning.
   Use **Angles & structures** to place the beam. A lesion mask is optional
   for manual mouse positioning and can be loaded separately.

The initial beam target is the new Body centroid. Old target masks and placement
coordinates are cleared. Beam settings, event counts, transport CT spacing,
dose spacing and the selected Body-box margin are preserved. Calculation mode
is **Body bounding box + margin**, as before.

The source CT is never overwritten. The new bundle is under
`data/local/mouse-imports/<id>/`, with its selected native CT, aligned Body mask,
structure manifest and `mouse.json`. The report records source provenance,
slice interval, physical geometry through the image header, segmentation
settings and Body properties. Cropping changes the image origin to the correct
physical location of the first selected slice; voxels are not recentered,
rotated or resampled in the saved CT. Tissue outside the selected interval is
not part of this new calculation anatomy.

The automatic Body method is shared with `scripts/prepare_mouse.py`: HU
thresholding, distance erosion, largest connected core, distance recovery and
axial hole filling. The working segmentation grid is capped at four million
voxels, with automatic coarsening if needed. The mask is returned to the selected
native CT grid using nearest-neighbour interpolation. This scratch grid does
not change the CT transport or dose scoring settings. Loading and preparation
run in a background thread to keep the window responsive.

This is a draft contour, not a validated segmentation for every scanner or
cradle. Check missing thin anatomy, cradle contacts and the interval endpoints.
The method expects CT values in HU, with air around -1000 HU. Importing a scan
does not establish a scanner-specific HU-to-material calibration.

## Body shape versus calculation box

The Body segmentation is voxelized and follows the selected anatomy. Dose
display, DVH sampling and normalization use this mask. The transport CT remains
an OpenGATE ImageVolume inside a rectangular envelope, and the DoseActor keeps
its own regular scoring matrix. Keeping only Body results does not make either
allocation sparse.

An optional material-mask workflow could replace voxels outside Body with air
while preserving tissue HU inside Body. That would change transport physics,
including scatter from omitted support materials, and still retain rectangular
arrays. It is not enabled by this import workflow: the existing Body-box
calculation, including CT tissue inside that box, is preserved.

See the official [ImageVolume documentation](https://opengate-python.readthedocs.io/en/10.1.0/user_guide/user_guide_reference_volumes.html)
and [DoseActor documentation](https://opengate-python.readthedocs.io/en/10.1.0/user_guide/user_guide_reference_actors.html).
