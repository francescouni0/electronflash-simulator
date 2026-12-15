# Use electronFLASH sources in your own OpenGATE script

Install this checkout in the Python environment that runs OpenGATE.

```bash
python -m pip install -e .
python simulations/source_example.py --output runs/my-water-box
```

[The water-box example](https://github.com/francescouni0/electronflash-simulator/blob/main/simulations/source_example.py) is a complete native
OpenGATE script. Copy it and edit the target, physics, and actors as you would
in any OpenGATE simulation. Your script can run from any directory after the
editable install. The example writes `water_dose.mhd` with its pixel file and
`stats.json` in the output folder.

## Choose a source

Each helper takes an existing `gate.Simulation()` and returns the native OpenGATE
source object. Set `sim.number_of_threads` before adding sources. In these
helpers, `events` is a total and must divide evenly over the threads.
Choose the physics list, cuts, scoring grid, and output directory in your script.

### Effective applicator-exit disc

```python
from minibeam.sources import add_exit_disc

source = add_exit_disc(sim, diameter_mm=10, exit_z_mm=0, events=10_000)
```

This uses the bundled 9 MeV spectrum. Electrons start uniformly across the
disc and travel along world +Z. The diameter is in mm. To use your own
spectrum, pass `spectrum="my-spectrum.csv"` with a header and two columns
`energy_MeV,weight`. Put the target downstream of `exit_z_mm`.

### Full electronFLASH beamline

To supply your own applicator or insert, use
[`add_head` and the geometry library](geometry-prototypes.md) in place of
`add_full_beamline`. The latter already positions an applicator.

```python
from minibeam.sources import add_full_beamline

source = add_full_beamline(sim, applicator_mm=10, energy_mev=9, exit_z_mm=0,
                           events=10_000)
```

This adds the reconstructed accelerator head and applicator as well as the
upstream electron source. The helper extends the world to fit the beamline and
uses its archived air composition. Pass `use_beamline_air=False` if your
simulation supplies its own world medium. The inputs live in the checkout's
`EGS/` directory. The available applicator diameters are 10, 30, 40, 70, and
100 mm. Available nominal spectra are 7, 9, 12, 15, 20, 25, and 30 MeV. The
`geometry_profile` option accepts `"reference"` or `"estimated-energy"`.
The energy-dependent extensions are provisional. See
[the geometry guide](energy-geometry.md) for the assumptions.

The default `material_profile="hco"` uses the current H/C/O TecaPeek model.
Use `material_profile="archive"` to reproduce the archived PEGS composition.
The default `spectrum_variant="oct24"` selects the supplied spectrum for
each nominal energy. Other usable variants are `"roma40"` at 7 and 9 MeV,
and `"old"` and `"roma100"` at 9 MeV. The archived 7 MeV `"roma100"` file
declares 80 bins and contains 83 rows. The reader rejects that file pending
verification of the original spectrum.

### Replay a saved phase space

Generate a small target-free beam from the checkout if you need an input for
the water-box example.

```bash
python simulations/electronflash.py --target beam --source-model exit-disc \
  --applicator-mm 10 --events 10000 --threads 1 --output runs/example-beam
```

In your script, set a fresh `sim.output_dir` and add the saved beam.

```python
from minibeam.sources import add_phase_space

source = add_phase_space(sim, "runs/example-beam/phase_space.root")
```

Replay uses the saved world positions, momenta, particle types, energies, and
weights. Put your target downstream of the recording plane. The source
normalizes the ROOT layout and links `beam_incident.root` into your output
folder. It replays each forward record once by default. An explicit `events`
value selects the first requested forward records. Set one thread to accept
any record count. For external ROOT inputs, use the OpenGATE phase-space
branches `PrePosition_*`, `PreDirection_*`, `KineticEnergy`, `PDGCode`, and
`Weight`. The crossing plane and upstream geometry come from the producer of
that file. For a field already recorded after tungsten, put your target
downstream and let the recorded beam supply the collimation.

### Archived Gate example source

```python
from minibeam.sources import add_archived_gate_source

source = add_archived_gate_source(sim, z_mm=0, events=10_000)
```

This attaches the upstream 3 mm radius disc and original 9 MeV spectrum from
the historical Gate example. Use it to reproduce that source in a comparison.
The historical head and applicator geometry are separate from this source call.
