# Native anatomy with a coarser scored dose

CT anatomy, structure masks, transport CT and dose scoring are separate grids.
Keep the original CT and segmentation files. A scored dose can have a coarser
grid and still be evaluated against native structures in physical coordinates.

The saved-dose viewer now uses this workflow by default:

1. Display the native CT and native structure contours.
2. Keep the original scored dose image unchanged.
3. Sample that dose at each structure's native voxel centres, weighting samples
   by their native voxel volume for the DVH.
4. Refuse a complete DVH when part of the structure is outside scored coverage.

No Monte Carlo run is launched. For large CTs, only the displayed dose slices
are resampled; no full fine-resolution dose volume is created. DVH sampling
visits only the positive mask voxels, plane by plane, and keeps each mask's
native bounding box. This avoids allocating a dose array the size of the full CT.

## GUI

Scroll the mouse wheel over any CT panel to change that panel's slice. This is
available in setup previews, the placement and fields editors, the saved-dose
viewer and the single-volume results preview. Scrolling changes viewing slices
only and stops at the image boundaries. Turn off toolbar pan/zoom to resume
slice scrolling.

Dosewash uses blue/cyan for low dose, green for mid dose, yellow/orange near
the reference, red at 100% and magenta at 110% and above. In the saved-dose
viewer these colors stay fixed to the chosen reference across slices and
between percent and Gy displays. Isodoses use the same colors with dark outlines
and white labels; the lighter wash keeps CT anatomy visible. The colorbar marks
overflow above 110%, without clipping the underlying dose values.

Restart the GUI to load the updated viewer, then **Open dose…** and select the
completed run folder. CT slice controls follow the native anatomy grid. In
**DVH & structure statistics → DVH evaluation**, choose:

- **Native structures · linear dose**: default trilinear sampling of saved dose.
- **Native structures · nearest dose**: use the nearest scored voxel value;
  useful for seeing sensitivity to interpolation.
- **Dose grid · legacy mask sampling**: previous mask-on-dose-grid method for
  comparison. A small structure may have no samples with this method.

Slice dose overlays use the selected interpolation method too. Structure
volumes come from native mask voxels in the native modes. Coverage is assessed
at those voxel centres against the physical support of the scored dose cells;
outside samples are not filled with zero dose. The scored-volume DVH continues
to use the original dose voxels.

### Body display and normalization

When an explicitly named Body mask is available, the viewer hides dose outside
that native segmentation by default. **Show dose outside Body (air included)**
restores the full overlay. This clips both color and isodose contours, without
changing saved dose, structure samples, DVHs or Monte Carlo transport. Without
a Body mask the full overlay remains visible; no HU threshold is inferred.

With a Body mask, normalization is locked to **Body Dmax (native linear)**.
It uses the maximum dose sampled at native Body voxel centres inside scored
coverage, independently of the selected DVH method. Air and other structures
cannot replace this reference. The same reference sets the dosewash, isodoses,
DVH percentages and prescription scale; enabling the air display does not change
it. For partial Body coverage, the reference uses only its scored portion.
Without a Body mask, generic image viewing retains the global/custom references;
automatic CT prescription metadata is withheld until a Body mask is provided.
New single-field and combined CT prescriptions record the Body basis and
coverage. Existing saved runs are never rewritten. These are relative
display/prescription settings; absolute Gy and pulses come from the
[output calibration](absolute-dose.md).

Air dose need not be zero: radiation can deposit energy in air. However, coarse
cells spanning tissue and air and a coarsened transport CT limit interpretation
near the surface. Body clipping cannot correct those calculated values. For
`1411topo`, the global maximum is outside the native Body at its voxel centre
(transport CT approximately -925 HU); this does not establish that the entire
scored voxel contains only air, or validate that maximum as tissue dose.

## Resolution limits

Dense sampling preserves the segmentation; it does not add Monte Carlo spatial
information. D95, mean and maximum are estimates from the chosen interpolation
of the existing voxel averages. Features or minibeams narrower than the scored
grid remain unresolved. The viewer marks structures smaller than one scored
dose voxel. Compare linear and nearest sampling, and use a finer scoring grid
when the difference or the target size matters to the analysis.

The transport CT is another independent approximation. Showing the native CT
does not reverse HU averaging or material changes in a coarsened transport CT.
The viewer reports the recorded transport spacing when available. Keeping
native transport CT in a future run is supported by leaving CT transport
spacing blank; its memory cost remains separate from dose-grid memory.

Dose-grid geometry, voxel counting and interpolation can affect DVHs, especially
for small structures; these choices must be recorded with the result.
[AAPM study of DVH interpolation and sampling](https://www.aapm.org/meetings/2014am/PRAbs.asp?aid=24980&mid=90).

## Read-only export

```bash
.venv/native-jobs/bin/python scripts/analyze_dvh.py runs/1411topo \
  --structures Tumore --slices --output data/local/topo-native-dvh-new
```

The output directory must be new. It contains a JSON report, a CSV for each
available DVH, a plot, and optional native-CT slices. Exports retain saved dose
units and do not apply prescription scaling; plots default to percent of the
native linear Body maximum when covered, otherwise the global scored maximum.
With a Body mask loaded, `--reference auto` uses it and other regions are rejected. Slice
overlays hide dose outside an available Body mask; `--show-air` restores it.
The report identifies the normalization reference and display clipping,
sampling, interpolation, coverage,
structure volume and source dose spacing. The original run and CT files are
not rewritten.

## `1411topo` verification

The native `Tumore` mask contains 8,537 voxels and has volume 1.6408107 mm³.
Its overlap with the previous dose-grid-centre mask is zero. The saved dose
spacing is approximately 1.204 × 1.177 × 1.205 mm, with a 21 × 15 × 26 grid.
Native-mask sampling recovers 100% coverage and an evaluable DVH while
preserving that volume. The scored voxel volume exceeds the tumor volume,
so the result is labelled spatially under-resolved.

This run also used an approximately 0.972 × 0.981 × 0.979 mm transport CT.
The original native CT has approximately 0.05771 mm isotropic spacing. The
viewer's finer anatomy display does not change the transport calculation.
