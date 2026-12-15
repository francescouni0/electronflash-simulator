# Prototype an applicator or collimator in OpenGATE

Use `minibeam.geometry` from your own Python project. You own the OpenGATE
simulation, geometry, physics, scoring and outputs. The library adds only the
components you request. The desktop and the standard runners do not discover
or load prototype scripts. The maintainer decides which designs to integrate.

## Work from a ZIP

The maintainer can build a small archive from the repository root.

```bash
python scripts/export_geometry_kit.py build/electronflash-geometry.zip
```

The archive includes the geometry modules, the example, the EGS inputs used
by the builders and a SHA256 checksum list. It excludes patient data, saved
runs and the simulator interface. Choose a new filename to export another
revision. Extract the ZIP and open the `electronflash-geometry` directory in
an environment with OpenGATE, its Geant4 datasets, NumPy and SciPy.

```bash
python src/geometry_example.py --design angled --output angled-run
```

Keep your copy of the script under `src/` so Python can find the bundled
modules. The ZIP requires no installation of the simulator.

## Work from a checkout

Start in a checkout with the [native OpenGATE environment](native-jobs.md).
An editable install lets a script elsewhere use the spectra, materials and
head geometry in this checkout's `EGS/` directory. Keep that checkout available.
The example requires no CT data.

```bash
source .venv/native-jobs/bin/activate
python -m pip install -e .
mkdir -p ../my-experiment
cp simulations/geometry_example.py ../my-experiment/
cd ../my-experiment
python geometry_example.py --design angled --output angled-run
python geometry_example.py --design reference --output reference-run
python geometry_example.py --design custom --output custom-run
```

Choose a new output directory for each run. Each design uses the same custom
insert. The angled design has a tilted axis and a bevelled exit. The reference
design uses the existing 40 mm applicator. The custom design joins a native
conical entrance to a straight tube. Edit `my_applicator` and `my_insert` in
your copy of the example.

The script enables overlap checks, saves the native OpenGATE configuration
in `simulation.json` and runs 100 histories. Check the event count in
`stats.json`. These checks exercise geometry and transport. A dose comparison
requires separate scoring and validation.

## Start with the head

```python
import opengate as gate
from minibeam.geometry import add_head, add_applicator, add_collimator

sim = gate.Simulation()
sim.number_of_threads = 1
sim.check_volumes_overlap = True
head = add_head(sim, energy_mev=9, events=100, exit_z_mm=0)
```

The head ends at the **applicator entrance**, at world Z = 0 mm here. Its
source points along world +Z. This differs from
[`add_full_beamline`](source-workflow.md), where `exit_z_mm` locates the
applicator exit. Use one of these builders per beamline.

- `head.volumes` contains native volumes, including the reference outer boundaries.
- `head.source` is the native source. Pass `events=None` to omit it and supply your own.
  Otherwise the event count must divide evenly across the configured threads.
- The head grows the world if needed and selects the reference air material.
  Pass `use_beamline_air=False` to keep your world material.
- `head.exit` is a mounting frame. Use `head.exit.point([x, y, z])` to convert a
  local offset in mm to world coordinates.

## Choose one applicator

```python
app = add_applicator(
    sim, attach_to=head.exit, inner_diameter_mm=40, length_mm=210,
    wall_thickness_mm=3, material="G4_PLEXIGLASS",
    tilt_deg=5, azimuth_deg=20, bevel_deg=15,
)
```

The tube starts flush with the mounting plane. Its axis tilts from local +Z
toward +X. Azimuth rotates the tilt plane about mounting Z. Length measures
the distance between the face centres along the tube axis. Bevel rotates
the exit normal about tube Y. Tilt and bevel are independent and each must
lie strictly between −90° and 90°. The electron source keeps its original
direction when you tilt the tube.

`app.entrance.rotation[:, 2]` gives the tube axis. `app.exit.origin_mm` gives
the exit centre and `app.exit.rotation[:, 2]` gives the exit face normal.
The native bore volume uses the world material unless you set `bore_material`.
The custom tube has no reference component escape boundary.

To reproduce the archived taper, replace the call above with the following.

```python
from minibeam.geometry import add_reference_applicator

app = add_reference_applicator(sim, head=head, applicator_mm=40)
```

Available diameters are 10, 30, 40, 70 and 100 mm. The helper shares the
[geometry profile](energy-geometry.md) and material options with the full
beamline. The exposed bore spans the **final straight section** of this
applicator. The taper has its own regions.

For a completely custom component, use native Gate volumes. A frame's
`place(volume, offset_mm)` sets the world position and rotation of a volume
whose mother is the world. `mount.shifted([0, 0, distance_mm])` returns the
next parallel frame. Use `Frame(origin_mm, rotation)` for a new orientation.
The columns of the rotation matrix are the local axes in world coordinates.
The example's `my_applicator` shows how these operations fit together.

## Place a custom insert

Supply an unplaced native volume. For example, a ring can be defined directly.

```python
mm = gate.g4_units.mm
ring = gate.geometry.volumes.TubsVolume(name="my_ring")
ring.rmin, ring.rmax, ring.dz = 6 * mm, 19 * mm, 2 * mm
ring.material = "G4_W"
add_collimator(sim, parent=app.bore, geometry=ring, position_from_exit_mm=-30)
```

The helper registers the volume once as a daughter of `app.bore.volume`.
The supplied offset locates the insert origin relative to the exit centre
along the **tube axis**. Negative values move upstream. Use `rotation_deg`
to turn a noncircular opening around that axis. Use unique volume names.

The helper checks the insert's bounding cylinder against the bore and both
cut faces. It rejects intersecting axial intervals of inserts added to the
same bore. These conservative checks can reject shapes that interlock.
For off-axis placements or more complex assemblies, use the native
`app.bore.volume.name` as the mother and set the transform directly. Its
origin is at the midpoint of the straight bore. Check the complete assembly
with OpenGATE's overlap checks enabled.

## Share a prototype for review

Keep the Python script, any additional material or shape files, the checkout
commit, OpenGATE version, command and run outputs together. The pinned
OpenGATE 10.1.2 environment can reload the example's `simulation.json`.
Set a new output directory before running a restored simulation. OpenGATE
10.1.0 warns that JSON export is partial, so keep the script as the source
of the design. Changes to reference geometry, materials or collimation need
their own validation before integration.
