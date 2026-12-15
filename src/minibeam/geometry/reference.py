"""Build the archived accelerator and applicator independently at their common joint."""

from dataclasses import dataclass
from typing import Any

from minibeam.io.source import events_per_worker
from minibeam.simulation.egs_machine import _place_components, _place_source, load_machine

from .applicators import Applicator, Bore
from .frames import Frame


@dataclass(frozen=True)
class Head:
    """Native upstream volumes, optional electron source and the mounting plane."""

    exit: Frame
    volumes: tuple
    source: Any
    energy_mev: int
    spectrum_variant: str
    material_profile: str


def _place_section(sim, model, components, exit_z_mm, name, profile):
    names = {component['name'] for component in components}
    layers = [layer for layer in model['layers'] if layer['component'] in names]
    offset = exit_z_mm - model['head_end_z_mm']
    volumes, guards, materials, _ = _place_components(sim, layers, components, offset, name, profile)
    regions = tuple(sim.volume_manager.get_volume(key) for key in volumes)
    boundaries = tuple(sim.volume_manager.get_volume(key) for key in guards)
    return regions, boundaries, materials


def add_head(sim, *, energy_mev=9, events=10_000, exit_z_mm=0., name='head',
             spectrum_variant='oct24', material_profile='hco', use_beamline_air=True):
    """Place only the reference head. Use events=None to supply your own source.

    The head ends at exit_z_mm along +Z. This is the applicator entrance.
    """
    mount = Frame([0., 0., exit_z_mm])
    count = None if events is None else events_per_worker(events, sim.number_of_threads)
    # All archive diameters share these upstream components. Only the last
    # component depends on the chosen applicator.
    model = load_machine(30, energy_mev, spectrum_variant, geometry_profile='reference')
    regions, boundaries, materials = _place_section(
        sim, model, model['components'][:-1], mount.origin_mm[2], name, material_profile)
    if use_beamline_air:
        sim.world.material = materials['AIR521ICRU']['gate_name']
    source = None
    if count is not None:
        source = _place_source(sim, model['spectrum'], mount.origin_mm[2] - model['head_end_z_mm'],
                               name, count)
    return Head(mount, regions + boundaries, source, energy_mev, spectrum_variant, material_profile)


def add_reference_applicator(sim, *, head: Head, applicator_mm=10, name='applicator',
                             geometry_profile='estimated-energy', applicator_length_mm=None,
                             applicator_bore_mm=None, applicator_material='reference'):
    """Build the existing tapered reference geometry and expose its final straight bore."""
    if head.volumes[0].simulation is not sim:
        raise ValueError('The head must belong to this simulation')
    model = load_machine(applicator_mm, head.energy_mev, head.spectrum_variant, geometry_profile,
                         applicator_length_mm, applicator_bore_mm, applicator_material)
    last = model['layers'][-1]
    if last['lower_radii_mm'] != last['upper_radii_mm'] or last['regions'][0]['material'] != 'AIR521ICRU':
        raise ValueError('Expected a straight air channel in the final reference layer')
    regions, boundaries, _ = _place_section(
        sim, model, model['components'][-1:], head.exit.origin_mm[2], name, head.material_profile)
    # Each layer is ordered from the central air channel outwards.
    channel = regions[-len(last['regions'])]
    length = last['z_max_mm'] - last['z_min_mm']
    exit_frame = Frame(head.exit.point([0., 0., model['exit_z_mm'] - model['head_end_z_mm']]))
    bore = Bore(channel, last['regions'][0]['rmax1_mm'], length)
    return Applicator(head.exit, exit_frame, bore, regions + boundaries)
