"""Put an electronFLASH exit disc upstream of a water box using native OpenGATE."""
import argparse
from pathlib import Path

import opengate as gate

from minibeam.sources import add_exit_disc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('runs/source-example'))
    args = parser.parse_args()

    mm = gate.g4_units.mm
    sim = gate.Simulation()
    sim.output_dir = args.output
    sim.number_of_threads = 1
    sim.random_seed = 12345
    sim.check_volumes_overlap = True
    sim.world.size = [1000 * mm] * 3
    sim.world.material = 'G4_AIR'
    sim.physics_manager.physics_list_name = 'G4EmStandardPhysics_option4'

    add_exit_disc(sim, diameter_mm=10, events=10_000)

    water = sim.add_volume('Box', 'water')
    water.material = 'G4_WATER'
    water.size = [50 * mm, 50 * mm, 60 * mm]
    water.translation = [0, 0, 31 * mm]  # Entrance at world z = 1 mm.

    dose = sim.add_actor('DoseActor', 'dose')
    dose.attached_to = water.name
    dose.size = [25, 25, 30]
    dose.spacing = [2 * mm] * 3
    dose.output_filename = 'water.mhd'
    dose.dose.active = True

    stats = sim.add_actor('SimulationStatisticsActor', 'stats')
    stats.output_filename = 'stats.json'
    sim.run()


if __name__ == '__main__':
    main()
