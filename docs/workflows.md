# Simulation and analysis conventions

## Coordinates and scoring

All geometry is in millimetres and input energy is in MeV. Geant4 unit conversion happens at simulation construction. SimpleITK image metadata is xyz; NumPy image arrays are zyx. Slab dose uses local phantom coordinates. CT dose uses the original CT physical coordinates, including origin and direction.

Profile positions are distances along an image index axis, centred at `(N−1)/2` voxel spacings. They are not automatically world/DICOM coordinate components. CT default beam direction is native physical +y mapped to world +z; for the supplied CT's negative y direction, a beam profile along image y enters from `end`. Dose-view overlays check physical bounds and directions before resampling.

`profile --depth-reduction slice` extracts one scored depth voxel and reports
requested and sampled depths separately. `--depth-reduction mean` projects dose
along the chosen beam axis using the physical lengths overlapping each depth
voxel, then divides by the selected thickness (Gy). `--depth-reduction integral`
saves the same depth integral without dividing (Gy·mm). `--depth-range-mm START
END` selects the interval from the image entrance face; omission projects the
full scored depth. Transverse band reduction is always a mean.

The slab notebook and slab runner default to thickness-averaged projection. In
a homogeneous water slab this equals deposited energy divided by total column
mass. A simple sum of voxel doses depends on the number of depth bins; a physical
depth integral requires voxel-length weights. For a fixed interval, normalized
profiles from the integral and thickness average have identical shape.

The perpendicular-film setup uses a **0.5 mm water-equivalent target** with five
0.1 mm depth voxels. Its upstream face remains at world z=51.6 mm; the new centre
is z=51.85 mm. The mouse slab preset retains its 2 mm diagnostic target. A five-slit
film field can use the film setup with `--pattern slits5` and the chosen applicator.
The model does not explicitly include film substrates or sensitive-layer composition.
Nominal film thickness and active-layer thickness should not be conflated.

Old film runs transported 2 mm of water with 1 mm depth voxels. Re-run them for
comparison with the new nominal 0.5 mm target. Cropping their depth projection
cannot undo the original target's scattering. Fractional-voxel depth intervals
are weighted assuming constant dose within each scored voxel; they do not create
finer physical depth resolution. Voxel uncertainty remains distinct from the
uncertainty of a projected profile or PVDR.

## Phase space and absolute dose

A slab run records a diagnostic phase space, including return particles. Generate the independent incident source with `python simulations/slab.py --case mouse5 --phase-space-only`, then select `PreDirection_Z > 0` using `phase-space --forward-output`. This omits downstream target backscatter from beam generation and makes the incident-selection policy explicit. Exported weights, energies, directions and identifiers are unchanged.

Replay events count transported particle records, not original source-electron histories. The replay refuses recycling and assigns nonoverlapping ranges to workers. The phase-space summary scans every record in bounded memory. Photonic energy fluence is not photon dose. Original event correlations are not restored by independent record replay; exposure/transmission normalization and covariance require a separate study.

When the phase-space directory contains an upstream `run.json`, replay records its physics and rejects a source generated with a downstream slab. Replay inherits that upstream physics automatically. An explicit `--physics` override is recorded so a deliberate physics comparison remains possible. External files without upstream metadata require independent provenance review.

Dose images contain accumulated simulated Gy. A film dose and an unscaled MC dose have different exposure normalization. Shape comparisons normalize each profile independently; `compare --absolute` is appropriate only when physical units and exposure scale agree.

## Film and comparison

Film processing averages at least three repeated RGB red-channel TIFF scans in floating point, reads pixel size from TIFF metadata and calculates `netOD = log10(before/after)`. Invalid intensities and negative netOD become missing values rather than zero valleys. The report records invalid and out-of-calibration fractions. Different pre/post scan dimensions fail by default. `center-crop` and `top-left-crop` are explicitly unverified exploratory modes; equal shape alone also does not prove registration.

Use `scripts/prepare_film.py` before comparison. It converts scan intensity to
dose, estimates the stripe tilt in an interior region, rotates the dose map in
physical millimetres, and then extracts a transverse profile by averaging along
the straightened stripes. Rotation uses bilinear interpolation with complete
finite support; it does not fill invalid dose or rotated corners with zeros.
Original and corrected arrays, the applied angle, extraction coverage and a
before/after preview are saved. The slab notebook consumes the prepared CSV and
never performs TIFF conversion. See [film preparation](film-preparation.md).

Comparison uses a fixed physical ROI supported by both profiles throughout the requested translation range, without extrapolation, scale fitting or smoothing. Positive shift moves the candidate toward larger reference coordinates. Residual is reference minus candidate. MAE/RMSE/bias are percentage points of normalized dose, not relative percent dose errors. The JSON reports the initial shift, fitted shift, range-boundary flag and pre-refinement error. A periodic field requires checking slit correspondence before fine alignment.

Metrics use a uniform spatial grid, explicit nominal pitch and ROI. FWHM is measured above a local valley baseline. PVDR is mean peak / mean valley, with point samples and optional physical averaging windows reported separately. Zero valley dose produces an undefined ratio. Review detected peaks and match physical regions before comparing metrics.

`uncertainty` requires matching image size, spacing, origin and direction and summarizes relative voxel errors. It does not invent uncertainty of averaged profiles or PVDR without covariance information.

## CT preparation and output organization

`prepare-ct dicom INPUT OUTPUT` converts a selected series. Multiple series require `--series-id`. `prepare-ct crop INPUT OUTPUT --index X Y Z --size NX NY NZ` requires an explicit ROI and preserves physical metadata. HU clamping is controlled by `--hu-min` and `--hu-max`; review it against the material table. Replay rejects unmapped HU values instead of silently replacing them with air.

Each simulation directory contains `run.json`, `stats.json`, dose/energy-deposition/uncertainty MHD images and their RAW payloads, plus `phase_space.root` for beam simulations. CT additionally writes its material map. Analysis outputs are CSV/JSON/PNG or NumPy maps. Keep a complete MHD/RAW pair together. Generated directories live under ignored `runs/`; curated raw inputs under `data/raw/`, calibration coefficients and the input checksum manifest are versioned. Geometry is constructed with native OpenGATE objects using the shared Python
component presets in `src/minibeam/simulation/setups.py`.

## Verification and contribution

Run `python -m unittest discover -s tests -v` and appropriate short transport checks after changing simulation behavior. Also run `minibeam verify-data data/manifest.json`. Tests include analytical FWHM/PVDR, registration sign, anisotropic depth extraction, all signed CT beam axes, source-spectrum validation and forward-particle export. CI runs numerical tests and dataset checksums; it does not claim production Geant4 convergence.

Define shared applicator-exit sources and component presets in `src/minibeam/simulation/`, and construct geometry with native OpenGATE objects in `simulations/`; document the inputs and changes. New numerical methods belong in `analysis/` with clear units and meaningful analytical checks. The current framework covers electromagnetic parallel slit fields; hadron physics, accelerator-head commissioning, divergent sources and two-dimensional collimator arrays need explicit implementation and validation.

The native OpenGATE layout was checked on 6 October 2026 with 14 passing tests, all 47 input checksums, a 10,000-particle slab run, independent 10,000-particle beam generation, forward selection and 100-record CT replay. CT/dose directions and bounds match and all CT voxels receive a material label. Film processing, metrics, profile comparison, overlays and analysis-wheel installation were exercised. These are execution and geometry checks, not a dosimetric convergence study.

## Shared electronFLASH exit model

In the default `exit-disc` model, all applicators share the supplied 9 MeV spectrum. Applicators are represented
by effective exit-source discs; the accelerator head and applicator walls are
omitted. The source travels along world +z. This approximation specifies an
energy distribution and source shape rather than replaying a measured or
simulated upstream phase-space file. Minibeam collimation is transported explicitly.
The generated downstream phase space retains the existing CT replay workflow.
Applicator and pattern selectors, resolved definitions and model-file fingerprints
are recorded in beam `run.json`, alongside the original geometry fields.

`--source-model full-machine` now selects the reconstructed lab Full beamline
with H/C/O TecaPeek, a Gaussian 0.5 mm FWHM source and the supplied spectra.
Applicators are 10/30/40/70/100 mm. The previous Gate advanced-example model is
historical reference only. The GUI offers Save phase space / Water dose / CT
dose; water supports coupled direct transport or saved-beam replay, while CT
requires a saved target-free beam. See the [current guide](electronflash-guide.md).

The `mouse10` preset uses a 5 mm radius effective exit source and `open` pattern
(no tungsten). CT placement and validation are described in [mouse validation](mouse-validation.md).
