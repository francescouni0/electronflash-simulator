# Provisional energy-dependent applicator and rectangular shaper

The earlier [fixed-geometry study](energy-offfield-app70.md) found a pronounced central peak at 30 MeV, and nonzero off-field dose at all three energies. It does not determine a unique longer tube length, and its open fields contain no tungsten with which to calibrate attenuation. The following are **first-pass engineering estimates**, not dimensions recovered from EGS or a fitted/validated solution.

Full beamline now defaults to `--geometry-profile estimated-energy`. At 7 and 9 MeV it retains the original dimensions. Above 9 MeV it extends only the final straight PMMA tube and increases the rectangular jaw thickness. Aperture diameter, upstream taper and the original 1 mm gap between the rectangular pairs remain fixed. Minibeam templates retain their original 5 mm thickness.

## Applicator estimate

For the supplied continuous histograms, use their actual mean kinetic energy, rather than the nominal spectrum label. Define

```
beta*p*c(T) = T*(T + 2*m_e*c²)/(T + m_e*c²)
s_length = beta*p*c(mean T) / beta*p*c(mean T_9)
D_estimated = D_reference * s_length
L_applicator = D_estimated - L_head
```

`D` is the complete source-to-applicator-exit distance. `L_head` remains 329.055 mm. The additional distance is added to the final straight tube; no radial boundary is scaled. The small-angle scattering dependence on momentum motivates this estimate, assuming fixed upstream scattering. Additional air/wall scattering, spectral filtering and aperture clipping are not modeled by the formula. This is not an inverse fit to the measured water profiles. See the [PDG review, section 34.3](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-passage-particles-matter.pdf) for the scattering dependence.

The applicator exit remains z=0. The fixed upstream head therefore moves farther upstream when the tube is extended. Target gap is measured after the selected final collimator, independently of tube length. The simulation world grows to contain the longer beamline.

## Rectangular tungsten estimate

Use the 99th percentile of each incident histogram as a conservative spectral summary. An approximate collision-plus-radiative stopping model gives

```
R_approx(T) = X0 * ln(1 + T/Ec)
s_jaw = ln(1 + Q99/Ec) / ln(1 + Q99_9/Ec)
t_x = 2.99 mm * s_jaw
t_y = 3.00 mm * s_jaw
```

Tungsten `Ec = 7.97 MeV` is from the [PDG tungsten table](https://pdg.lbl.gov/2024/AtomicNuclearProperties/HTML/tungsten_W.html). `X0` cancels in the ratio. Constant collision loss and radiative loss proportional to energy are approximations; this is not a retrieved ESTAR CSDA table or an attenuation law. The estimate preserves thickness divided by approximate stopping range. It **does not establish equal electron transmission or equal total photon/electron dose**: escaping bremsstrahlung and secondary transport need simulation. The existing open-field comparison provides no tungsten transmission measurement.

Only the rectangular shaper is thickened. Each jaw pair retains its transverse limits and material; its downstream face moves, preserving the 1 mm gap before the second pair. Water entrance and phase-space scoring planes move after the new final face. Both geometry viewers use those same dimensions.

## Default dimensions for the 70 mm applicator

| Nominal spectrum | Mean incident energy (MeV) | Applicator axial length (mm) | X-pair tungsten (mm) | Y-pair tungsten (mm) |
|---|---|---|---|---|
| 9 MeV | 8.311 | 658.0 | 2.990 | 3.000 |
| 12 MeV | 10.853 | 944.1 | 3.520 | 3.532 |
| 15 MeV | 13.348 | 1224.6 | 3.981 | 3.994 |
| 20 MeV | 17.328 | 1672.0 | 4.636 | 4.652 |
| 25 MeV | 21.169 | 2103.4 | 5.189 | 5.206 |
| 30 MeV | 24.772 | 2508.2 | 5.667 | 5.686 |

For other diameters, the same distance scale is applied to that applicator's reference source-to-exit distance, not to the 70 mm dimensions in this table.

## GUI and terminal controls

In Full beamline, choose **Geometry dimensions → Energy-adjusted estimate above 9 MeV** or **Reference dimensions at every energy**. Leave dimension overrides blank to use the selected profile. The resolved length and rectangular tungsten thicknesses appear below the **Geometry** preview and in the geometry viewer.

- `--geometry-profile estimated-energy` selects the provisional policy (default).
- `--geometry-profile reference` retains archived dimensions at every energy, allowing reproduction of the fixed-geometry comparison.
- `--applicator-length-mm VALUE` overrides the full applicator component length, with a minimum of its reference length. It extends the final straight section only.
- `--jaw-thickness-mm VALUE` sets the thickness of **each** rectangular pair. It applies only with `--field-mode jaws` and does not affect minibeam templates.

The Disc approximation has no upstream tube and rejects a tube-length override. Its rectangular jaws accept an explicit thickness; source energy cannot be inferred from an arbitrary spectrum CSV. Saved phase space preserves its original beamline dimensions and cannot be resized during replay.

Run metadata records the reference dimensions, selected profile, spectra, quantiles, scale factors, overrides, resolved geometry and provisional status. Extended heads use model revision `full-beamline-hco-energy-v2`. Initial implementation was inspected through configuration/geometry previews without transport or software tests.

A subsequent [9/15/30 MeV open-field repeat](energy-offfield-app70-adjusted.md), using one million histories per energy, found a substantially broader, flatter 30 MeV field. At 10 mm water depth its FWHM changed from 38.0 to 69.9 mm. Raw off-field dose per history decreased, while off-field/CAX increased because the central-axis dose decreased more strongly. The open-field repeat contains no tungsten and does not evaluate the jaw-thickness estimate. No software tests were run.

Equal attenuation and general field conformity remain unverified. Further comparisons must use the same physical field and scoring ROIs, assess field flatness/width and out-of-field dose separately, and retain per-primary normalization alongside central-axis normalization.
