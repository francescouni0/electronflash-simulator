"""Copy this file anywhere to prototype with an editable electronFLASH checkout."""

import argparse
import math
from pathlib import Path

import opengate as gate

from minibeam.geometry import add_applicator, add_collimator, add_head, add_reference_applicator


def my_applicator(sim, mount):
    """Custom entrance taper followed by a straight tube. All dimensions in mm."""
    mm = gate.g4_units.mm
    taper = sim.add_volume('Cons', 'my_taper')
    taper.rmin1, taper.rmax1 = 25 * mm, 28 * mm
    taper.rmin2, taper.rmax2 = 20 * mm, 23 * mm
    taper.dz = 30 * mm
    taper.sphi, taper.dphi = 0., 2 * math.pi
    taper.material = 'G4_PLEXIGLASS'
    mount.place(taper, [0, 0, 30])
    return add_applicator(sim, attach_to=mount.shifted([0, 0, 60]), inner_diameter_mm=40,
                          length_mm=150, wall_thickness_mm=3)


def my_insert():
    """A detached native Boolean volume with a rectangular opening."""
    mm = gate.g4_units.mm
    solids = gate.geometry.volumes
    blank = solids.TubsVolume(name='blank')
    blank.rmin, blank.rmax, blank.dz = 0., 19 * mm, 2 * mm
    opening = solids.BoxVolume(name='opening')
    opening.size = [8 * mm, 12 * mm, 6 * mm]
    insert = solids.subtract_volumes(blank, opening, new_name='my_insert')
    insert.material = 'G4_W'
    return insert


def build(sim, design, events):
    head = add_head(sim, events=events)
    if design == 'reference':
        app = add_reference_applicator(sim, head=head, applicator_mm=40)
    elif design == 'custom':
        app = my_applicator(sim, head.exit)
    else:
        app = add_applicator(sim, attach_to=head.exit, inner_diameter_mm=40, length_mm=210,
                             wall_thickness_mm=3, tilt_deg=5, azimuth_deg=20, bevel_deg=15)
    add_collimator(sim, parent=app.bore, geometry=my_insert(), position_from_exit_mm=-30,
                   rotation_deg=25)
    return app


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--design', choices=('angled', 'custom', 'reference'), default='angled')
    parser.add_argument('--events', type=int, default=100)
    parser.add_argument('--output', type=Path, required=True, help='New directory for this prototype')
    args = parser.parse_args()
    sim = gate.Simulation()
    sim.number_of_threads = 1
    sim.random_seed = 12345
    sim.check_volumes_overlap = True
    sim.physics_manager.physics_list_name = 'G4EmStandardPhysics_option4'
    app = build(sim, args.design, args.events)
    print('Exit centre (world mm)', app.exit.origin_mm)
    print('Exit normal', app.exit.rotation[:, 2])
    stats = sim.add_actor('SimulationStatisticsActor', 'stats')
    stats.output_filename = 'stats.json'
    sim.output_dir = args.output.resolve()
    sim.output_dir.mkdir(parents=True, exist_ok=False)
    sim.to_json_file(directory=sim.output_dir, filename='simulation.json')
    sim.run()


if __name__ == '__main__':
    main()
