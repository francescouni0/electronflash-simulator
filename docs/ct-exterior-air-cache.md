# Exterior air and shared CT preparation

New GUI CT plans use **Exterior air material → Body exterior → G4_AIR**. The
original CT is retained for anatomy and analysis. Events, scoring spacing,
transport spacing, field weights, physics lists and production cuts are not
changed by this feature. Existing saved runs are never recalculated or rewritten.

## Material assignment

The previous provisional HU mapping could turn noisy exterior air into dense
lung-composition material. Exterior-air assignment now runs after CT resampling,
using an explicit material tag mapped directly to Geant4's `G4_AIR`. It does not
depend on the HU calibration returning an air-like density or composition.

The native calculation crop supplies the protection mask:

1. Protect every native Body voxel, regardless of its HU.
2. Protect connected dense structures with HU ≥ −500 and volume ≥ 0.05 mm³.
   This retains ordinary dense cradle/support components while rejecting
   isolated high-HU noise. Components use native 3D face connectivity.
3. Protect every voxel in an optional **Keep outside Body: support / foam mask**.
   This mask must align with the original native CT, before calculation cropping.
4. Protect a transport cell if it overlaps **any** protected native voxel.
   Coarsening therefore does not discard thin Body voxels or partial boundary
   cells just because their centre lies outside the native mask.
5. Assign the remaining transport cells directly to `G4_AIR`.

This is a draft classification, not a universal support detector. Low-density
foam and anatomy missed by Body can require an explicit keep mask. Dense-support
threshold and minimum component volume are available in **Advanced options**.
Body/material boundary cells retain the original CT mapping, so material
calibration and transport-resolution limitations inside those cells remain.
Noisy internal cavities inside Body are not automatically corrected.

Each new corrected run exports:

- `exterior_air_mask.mhd`: cells assigned to `G4_AIR`.
- `protected_material_mask.mhd`: cells that retain CT material mapping.
- `material_qc.json`: a structure manifest for those masks and the native Body,
  with the thresholds and classification policy.
- `run.json`: air counts, material policy and cache provenance.

Inspect the QC masks against the native CT, particularly supports and small
appendages. A completed run's `material_qc.json` can be loaded with the saved-dose
viewer's **Load structures…** action. The reserved value −32768 in
`calibrated_ct.mhd` is a material tag, not a physical CT number; use the original
CT for anatomical HU display. The original native HU are preserved in the cache
and original source file.

Standalone commands retain their legacy default of `off`. Enable explicitly:

```bash
--ct-exterior-air body
--ct-air-keep-mask /path/to/aligned-support-mask.nii.gz  # optional
```

Use `--ct-exterior-air off` to retain the previous HU-based material mapping.
Air policy and keep masks are shared target settings across all fields; they
cannot differ between fields in one summed plan. Corrected physics requires a
new campaign: do not mix old HU-air fields with corrected-air fields.

Air dose itself remains physical and need not vanish. This change corrects
material assignment; it does not force scored exterior dose to zero.

## How the cache works

The cache defaults to `data/local/ct-cache/`. `EFSIM_CT_CACHE` can point to another
directory; keep it outside an input DICOM folder.

There are two layers:

- **Native CT:** read/decompress the source, record provenance, and calculate
  the native voxel SHA256 once. Store a lossless uncompressed MetaImage copy.
  Later fields read this prepared volume instead of decompressing the original
  and hashing its pixels again. Physical geometry and pixel values are retained;
  format-specific dictionary entries are omitted, with DICOM frame UID restored
  from provenance when needed.
- **Transport preparation:** reuse the native crop, cropped Body, clamped and
  resampled HU image, explicit air-tagged Gate image, and material QC masks.
  Image direction handling is prepared once; field placement and scoring actors
  are still created for each field.

Keys include the CT identity and selected DICOM series, Body and keep-mask
identities, calculation region and margin, transport spacing, air settings,
calibration/tolerance/table contents, preparation-code hashes and relevant image
library versions. Source identity includes path, inode/device, size and
nanosecond modification/change times. Detached raw pixels and DICOM directory
additions/removals are included. Cached SHA256 values record the original
contents; unchanged inputs use metadata checks rather than full source scans.

Beam direction, isocentre, source spectrum, events, seed, threads and dose
spacing are excluded: they do not change these prepared CT materials. Thus
moving a field or changing its event count reuses the preparation. Changing the
Body, keep mask, transport grid, crop, calibration or implementation creates a
different entry.

An OS file lock allows only one builder per key. Work is written into a staging
directory, pixels are made read-only and flushed, and a complete manifest is
published atomically. Interrupted or metadata-invalid artifacts are rebuilt;
invalid entries are retained separately for diagnosis. Cache hits check artifact
identities/sizes/timestamps. Silent corruption that preserves all file metadata
is not detected by these fast checks; source checksums are not recomputed on
every hit.

Each run receives private `.mhd` headers and read-only hard links to shared raw
pixels. On another filesystem the raw data is copied instead. Header edits and
native-coordinate restoration cannot modify the cache. Hard links also keep
run inputs intact if cached entries are later removed. Do not clean a cache
while preparation is active. The cache trades disk space for preparation time;
large native volumes and different settings/code versions retain separate entries.

The cache avoids preparation work, not OpenGATE's per-process initialization or
particle tracking. Each field still loads its required prepared images and each
native child still initializes its own simulation.

## Verification on 17 November 2026

- Unit tests cover exact protected HU, thin and partial cells, dense supports,
  explicit keep masks, detached pixels, source/mask/table invalidation,
  simultaneous builders, interrupted/corrupted cache entries, and portable run
  inputs after cache removal.
- Production OpenGATE checks used 20,000 histories each for a cold run, cached
  run and two-job native campaign, on an oblique synthetic CT. Cold/cached dose
  arrays were bit-identical. All runs completed, retained native coordinates,
  and the actual G4_AIR material labels exactly matched the exported air mask.
- Preparation-only measurements on the existing mouse CT, with its former
  approximately 1 mm transport grid, took **5.80 s cold / 0.52 s cached** in a
  single local measurement. This is preparation speed, not end-to-end simulation
  speed. Peak process RSS was approximately **2.47 GiB**. No mouse histories were
  transported and no existing dose files were modified.
- The former exterior-dose maximum's transport voxel is assigned directly to
  `G4_AIR`. Of 14,976 transport voxels, 8,093 receive the explicit air tag and
  6,883 remain protected. These counts depend on the Body and support settings.

Local validation artifacts are in
`data/local/ct-air-cache-validation-20261117/`.
