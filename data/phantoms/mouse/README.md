# Mouse cortical CT example

CT slices 1262–1943 and the user-supplied Mango **Aree corticali** and **Tumore** ROIs.
The **Whole brain** ROI is also provided as a separate structure.
**Tumore** is the default planning target; the cortical ROI remains separate.
Only Tumore was mirrored left-right about the CT volume centre following explicit
user confirmation. Its original aligned mask is retained under `structures/source/`.
Native image geometry is preserved. The Mango origin was restored using the
explicitly confirmed CT interval; see `structures/structures.json` for the
exact translation, source hashes and automatic Body segmentation settings.

**BODY is an automatic draft:** inspect it before transport. One cortical ROI
voxel lies outside the Body draft. CT materials remain provisional because
no calibration for this scanner was supplied.

See [mouse CT and calculation-zone guide](../../../docs/mouse-ct.md).
