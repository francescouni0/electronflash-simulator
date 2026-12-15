# Absolute dose and pulses

Monte Carlo runs save dose per simulated particle. To turn that into Gy, the
simulator uses one **output calibration**: the dose per pulse measured on the
ElectronFlash, compared with the simulated dose per primary electron at the
same point. A run made with the same beam is then shown in Gy for a number of
pulses at a working point (Wp). Any other run stays relative, and the app says why.

## The measurement

`data/reference/electronflash-output-9mev.json` is extracted from
`data/Campi_EF/Shaper_9MeV/Shaper+Template_110425.xlsx`, sheet **Appl 70**, with
the workbook's checksum:

| | |
|---|---|
| Date | 11 April 2025 |
| Beam | 9 MeV, open 70 mm applicator, 100 Hz |
| Point | central axis, 12.42 mm water depth (9.1 mm build-up in tank coordinates + 1 mm water gap + 1.32 mm carbon window + 1 mm effective point) |
| Detector | diamond (fD), 3.99 Gy/nC; uncertainty of this factor not recorded |
| Gy per pulse | reading (nC) × 3.99 ÷ pulses, three repeats per Wp |

Wp 1.6 gives 2.19 Gy/pulse; the table covers Wp 0.2–1.6 and the conventional
mode (`conv`, 0.035 Gy/pulse). Gy per pulse is not proportional to Wp, so a Wp
between two measured values is interpolated linearly and flagged with a warning.
Wp outside 0.2–1.6 is refused. No absolute 7 MeV measurement exists, so 7 MeV
runs stay relative.

Regenerate the record after editing the workbook with
`minibeam output-calibration extract`. A test checks that the record still
matches the workbook.

## Making the calibration

1. Run a **water box** with the **full beamline** at 9 MeV, open 70 mm
   applicator, no jaws or template, in an unrotated water box. Phase-space
   replays are accepted if they replay every record.
2. In **Results**, press **Output calibration…**, then **Calibrate from run folder…**
   and pick that run. Or use the command line:

```bash
minibeam output-calibration create runs/<reference-run>
```

The simulated dose is averaged over a 5 × 5 mm square on the axis at 12.42 mm
(`--lateral-mm` changes the square) and divided by the number of source
histories. The result, `configs/output-calibration/electronflash-9mev.json`,
stores the primaries per pulse for each Wp, the run it came from and its
statistical uncertainty. An existing calibration is replaced only on request.

## Which runs become absolute

The reference is always the **open field**. The calibration fixes how many
electrons the machine sends per pulse; that number does not depend on what is
mounted downstream. A run uses the calibration when its **beam** matches the
calibration's: energy, spectrum, beamline revision, source size, materials,
physics list and air/collimator cuts. Phase-space replays inherit the beam they
came from, but only if they replay all records.

The shaper, another applicator or a template changes the dose per pulse. For
those runs the change comes from the simulation: absolute dose = electrons per
pulse (open-field calibration) × simulated dose per electron with that
collimation. It is only as good as the simulated collimation, which has not yet
been validated against measurements, so these runs carry a note in the run
summary and in the viewer. The measured build-up dose of the 13 shaper fields
(`Shaper_dose_campo_aperto.xlsx`, Wp 1.6) and the applicator 40 films are the
data for that validation.

These stay relative: the effective exit disc, analytical (Fermi–Eyges) dose,
other energies, any run whose beam model changed after calibration, partial
replays, and multi-field plans combined as accumulated dose. `minibeam
output-calibration status RUN` prints the reason.

## Using it

The dose comes from the fluence, as in an MU-based planning system:

    dose(x) [Gy] = simulated dose per electron(x) × electrons per pulse(Wp) × pulses

The pulses are the delivery. A prescription only **chooses** the pulses:
prescribed dose ÷ dose per pulse at the prescription reference, rounded to
whole pulses. The map is never renormalized to its maximum, so a hotspot keeps
its true value (for example 23.1 Gy = 116 % of a 20 Gy prescription).

Prescription references:

| Reference | Meaning |
|---|---|
| Target mean / D50 / D95 | statistic of the target mask, sampled at native mask voxels |
| Isocentre | the beam target point recorded by the plan (one shared point for multiple fields) |
| Beam axis at depth | water box only: the central axis at the depth you enter |
| Cursor point | viewer only: the slice intersection |
| auto | target mean when a target mask is recorded, otherwise the isocentre |

The old maximum/isodose normalization remains only as the explicit `dmax`
reference on the command line, for old plans.

- **Dose viewer, Delivery panel:** **Wp** and **Pulses** set the dose shown in
  slices, isodoses, DVHs and the statistics table, all in Gy. **Prescribe … Gy to
  …** with **Compute pulses** fills in the pulses and shows, together, the Gy per
  pulse, the dose actually delivered at the reference after rounding, and the
  maximum in Gy and in % of the prescription. Isodose percentages then refer to
  the prescription (100 %), not to the maximum.
- **CT, mouse and egg forms:** **Prescribe to** (auto, target mean, D50, D95,
  isocentre) and **Working point Wp** sit next to the prescription dose. When a
  run finishes, `run.json` records the prescription reference and, if the beam is
  calibrated, an `absolute_dose` block with the pulses, the delivered dose at the
  reference and the maximum. The run summary shows the same line.
- **Multiple fields:** field weights set the pulse ratio between fields; the
  prescription sets the total. Pulses are reported per field.
- **Runs without a calibration** can still be scaled to a prescription at the same
  references, labelled *relative, not a delivery*.

Files on disk are never rescaled. Old runs become absolute as soon as a matching
calibration exists, because the viewer checks when it opens a dose.

## Uncertainty

Reports give the simulation's statistical uncertainty at the reference point and
the spread of the three repeated readings. The diamond calibration factor has no
recorded uncertainty, so the total is not stated.
