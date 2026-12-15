# Input data

| Location | Content | Provenance |
|---|---|---|
| `raw/film/before/` | 24 original 16-bit RGB TIFFs, GAF1–GAF8, three scans each | Original `Simon_GAF/260526` acquisition folder. |
| `raw/film/after/` | 21 original 16-bit RGB TIFFs, GAF1–GAF7, three scans each | Original `Simon_GAF/280526` acquisition folder. |
| `raw/ct/mouse_head.mha` | Cropped mouse-head HU CT in a single compressed file | Lossless conversion of original `outputct/mouse_head_CT.mhd` and its RAW payload; voxel values, size, spacing, origin and direction retained. |
| `../src/minibeam/resources/electron_9MeV.csv` | 80 energy/weight pairs used by the example source | Original `EFRoma9MeV_100.spectrum`, converted to a single-header CSV without changing numeric values. |

`manifest.json` records file sizes, SHA-256 checksums and original paths. The approximately 129 MB raw dataset is included under `data/raw/`: 45 TIFF scans and one losslessly compressed CT. Verify the inputs with `minibeam verify-data data/manifest.json`. Generated results remain excluded from Git. No repeated scan means, duplicate normalized CSVs or ambiguous historical MC exports are included.

For film/slab work on another workstation, only the GAF scans are needed as
external measurement data. Calibration, source spectra and Gate material
definitions are already part of the repository. Use
`minibeam verify-data data/workstation_manifest.json` to verify those 49 files
without requiring CT. The [workstation guide](../docs/workstation.md) shows a
partial/sparse clone that downloads the code and GAFs while excluding CT data.

TIFF pixel spacing is 0.1 mm (254 dpi). Before and after images differ in shape; scanner/film alignment must be established before quantitative use. GAF8 has no post-irradiation counterpart. The original notebook identified GAF5 as the 17-slit comparison film; setup metadata for the other films is incomplete, so their experimental roles are not guessed.

The CT was already cropped and HU-clamped upstream; it is not the full original DICOM acquisition. Dimensions are 261 × 225 × 420 with 0.05771 mm spacing and direction diag(−1,−1,+1). Its original crop and HU conversion remain experimental assumptions.

Calibration coefficients are in `configs/film_calibration.json` and come from the supplied GAF notebook. Their applicability to this scanner, film batch, dose range and readout timing remains unverified. Data/code reuse rights from the thesis author or institution have not been established; no license is imposed on inherited material.

## Patient CT example

`patients/P01/` contains a user-selected research copy: CT volume, 175-file
DICOM series, RTSTRUCT and 13 aligned structure masks (about 135 MB total).
The original patient database remains ignored. See the
[patient CT guide](../docs/patient-ct.md) and [dataset notes](patients/P01/README.md).
Its separate `patients/P01/manifest.json` uses the same portable checksum
schema as the existing data verifier.

## Egg CT example

`phantoms/egg/` contains the user-uploaded egg as a portable HU volume, 129-file
DICOM series, linked RTSTRUCT and four aligned structure masks. The GUI's
**Egg dose** workflow selects BODY and Embryo EDD6 explicitly. Its separate
`manifest.json` records checksums; the source `egg/` upload stays local and ignored.
See [dataset notes](phantoms/egg/README.md) and the
[multiple-field guide](../docs/multiple-fields.md). CT tissue mapping is provisional
for egg anatomy; structure masks do not assign shell/yolk compositions.
