"""Effective electronFLASH source at the applicator exit, directed along +z."""
from minibeam.io.source import load_spectrum


def add_exit_source(sim, applicator, spectrum, events, particle="e-", *, name="beam"):
    energies, weights = load_spectrum(spectrum)
    return add_discrete_disc(sim, applicator, energies, weights, events, particle, name=name)


def add_discrete_disc(sim, applicator, energies, weights, events_per_thread, particle, *, name):
    import opengate as gate

    source = sim.add_source("GenericSource", name)
    source.particle = particle
    from .source_counts import set_source_counts
    set_source_counts(source, events_per_thread, sim.number_of_threads)
    source.energy.type = "spectrum_discrete"
    source.energy.spectrum_energies = energies * gate.g4_units.MeV
    source.energy.spectrum_weights = weights
    source.position.type = "disc"
    source.position.radius = applicator.radius_mm * gate.g4_units.mm
    source.position.translation = [0, 0, applicator.exit_z_mm * gate.g4_units.mm]
    source.direction.type = "momentum"
    source.direction.momentum = [0, 0, 1]
    return source
