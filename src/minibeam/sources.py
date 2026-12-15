"""Add electronFLASH sources to a caller's native OpenGATE simulation."""
import math
from pathlib import Path

from .io.source import DEFAULT_SPECTRUM, events_per_worker

__all__ = ['add_exit_disc', 'add_full_beamline', 'add_phase_space', 'add_archived_gate_source']


def add_exit_disc(sim, *, diameter_mm=10., events=10_000, exit_z_mm=0.,
                  spectrum=None, particle='e-', name='beam'):
    """Add an effective exit disc aimed along world +Z and return its GenericSource.

    Events is the total across threads. A custom spectrum is a CSV of energy in
    MeV and relative weight. The default is the bundled 9 MeV exit spectrum.
    """
    from .simulation.electronflash import add_exit_source
    from .simulation.setups import Applicator

    if not math.isfinite(diameter_mm) or diameter_mm <= 0 or not math.isfinite(exit_z_mm):
        raise ValueError('The disc diameter must be positive and both lengths must be finite')
    count = events_per_worker(events, sim.number_of_threads)
    spectrum_path = DEFAULT_SPECTRUM if spectrum is None else Path(spectrum).expanduser()
    return add_exit_source(sim, Applicator(diameter_mm / 2, exit_z_mm),
                           spectrum_path, count, particle, name=name)


def add_full_beamline(sim, *, applicator_mm=10, events=10_000, energy_mev=9, exit_z_mm=0.,
                      geometry_profile='estimated-energy', applicator_length_mm=None,
                      applicator_bore_mm=None, applicator_material='reference',
                      spectrum_variant='oct24', material_profile='hco', use_beamline_air=True,
                      name='electronflash'):
    """Add the reconstructed head and applicator with the exit at world z.

    Return the upstream GenericSource. Events is the total across threads.
    The builder grows the world to fit the head and uses the archived air
    composition by default. Material profile 'archive' selects the original
    PEGS composition for historical comparisons.
    """
    from .simulation.egs_machine import REFERENCE, build_machine

    count = events_per_worker(events, sim.number_of_threads)
    if material_profile not in ('hco', 'archive'):
        raise ValueError("Material profile must be 'hco' or 'archive'")
    if not REFERENCE.is_dir():
        raise FileNotFoundError('The full beamline requires the EGS data in an editable repository checkout')
    report = build_machine(sim, energy_mev=energy_mev, applicator_mm=applicator_mm,
                           exit_z_mm=exit_z_mm, events_per_thread=count, name=name,
                           spectrum_variant=spectrum_variant, teca_profile=material_profile,
                           geometry_profile=geometry_profile, applicator_length_mm=applicator_length_mm,
                           applicator_bore_mm=applicator_bore_mm, applicator_material=applicator_material)
    if use_beamline_air:
        sim.world.material = report['air_material']
    return sim.source_manager.get_source(f'{name}_source')


def add_phase_space(sim, path, *, events=None, batch_size=10_000, name='beam'):
    """Add a native PhaseSpaceSource at the saved world coordinates.

    By default replay every forward record once. Set events to use the first
    requested forward records. The count must divide over the existing threads.
    The prepared ROOT file is linked into the simulation output directory.
    """
    from .analysis.phase_space import geometry
    from .io.phase_space_cache import prepare_forward
    from .simulation.phase_space_source import add_particle_source, input_metadata, require_target_free

    path = Path(path).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f'Phase-space input not found: {path}')
    if type(batch_size) is not int or batch_size <= 0:
        raise ValueError('Replay batch size must be a positive integer')
    if not name or name in ('.', '..') or Path(name).name != name:
        raise ValueError('Use a source name without path components')
    upstream, stage = input_metadata(path)
    if stage == 'diagnostic':
        raise ValueError('Replay requires a downstream beam recording')
    require_target_free(upstream)
    if upstream and upstream.get('status', 'complete') != 'complete':
        raise ValueError('Replay requires a completed source run')
    available = geometry(path)['forward_entries']
    count = available if events is None else events
    threads = sim.number_of_threads
    if not available:
        raise ValueError('The file contains no forward (+Z) particle records')
    events_per_worker(count, threads)
    if count > available:
        raise ValueError(f'Requested {count:,} replay records, but only {available:,} are available')
    incident = Path(sim.output_dir).expanduser() / f'{name}_incident.root'
    prepare_forward(path, incident, max_records=None if count == available else count)
    return add_particle_source(sim, incident, count, threads, batch_size, name)


def add_archived_gate_source(sim, *, events=10_000, z_mm=0., name='archived_gate'):
    """Add the original Gate example's 9 MeV upstream disc for comparisons."""
    import numpy as np
    from .simulation.electronflash import add_discrete_disc
    from .simulation.setups import Applicator

    if not math.isfinite(z_mm):
        raise ValueError('The source position must be finite')
    count = events_per_worker(events, sim.number_of_threads)
    spectrum = (Path(__file__).with_name('simulation') / 'vendor' / 'electron_flash' /
                'utils' / 'spectra' / '9Mev.txt')
    energies, weights = np.loadtxt(spectrum, unpack=True)
    return add_discrete_disc(sim, Applicator(3., z_mm), energies, weights, count, 'e-', name=name)
