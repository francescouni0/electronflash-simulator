"""Provisional geometry estimates, not a claim of equal field shape or attenuation."""
import math
import numpy as np

PROFILES = ('estimated-energy', 'reference')
ELECTRON_MASS_MEV = .5109989461
TUNGSTEN_CRITICAL_ENERGY_MEV = 7.97
TUNGSTEN_PROPERTIES = 'https://pdg.lbl.gov/2024/AtomicNuclearProperties/HTML/tungsten_W.html'
PHYSICS_REFERENCE = 'https://pdg.lbl.gov/2024/reviews/rpp2024-rev-passage-particles-matter.pdf'


def spectral_quantile(spectrum, fraction):
    edges = np.asarray(spectrum['edges_MeV'])
    probabilities = np.asarray(spectrum['probabilities'])
    index = min(int(np.searchsorted(np.cumsum(probabilities), fraction)), len(probabilities)-1)
    before = float(probabilities[:index].sum())
    return float(edges[index] + (edges[index+1]-edges[index])*(fraction-before)/probabilities[index])


def estimate(energy_mev, spectrum, reference, profile='estimated-energy'):
    if profile not in PROFILES:
        raise ValueError(f'Geometry profile must be one of {PROFILES}')
    def beta_pc(kinetic):
        return kinetic*(kinetic+2*ELECTRON_MASS_MEV)/(kinetic+ELECTRON_MASS_MEV)
    active = energy_mev > 9 and profile == 'estimated-energy'
    mean, baseline = spectrum['mean_MeV'], reference['mean_MeV']
    high, reference_high = spectral_quantile(spectrum, .99), spectral_quantile(reference, .99)
    ec = TUNGSTEN_CRITICAL_ENERGY_MEV
    return dict(profile=profile, provisional=active,
        source_exit_distance_scale=beta_pc(mean)/beta_pc(baseline) if active else 1.,
        rectangular_jaw_thickness_scale=math.log1p(high/ec)/math.log1p(reference_high/ec) if active else 1.,
        incident_mean_MeV=mean, reference_incident_mean_MeV=baseline,
        incident_q99_MeV=high, reference_incident_q99_MeV=reference_high,
        length_method='D(E)=D9*[beta*p*c](mean E)/[beta*p*c](mean E9); fixed-scatterer small-angle initial estimate',
        jaw_method='t(E)=t9*ln(1+Q99(E)/Ec)/ln(1+Q99(E9)/Ec); approximate collision+radiative stopping-range ratio',
        tungsten_critical_energy_MeV=ec,
        references=[PHYSICS_REFERENCE, TUNGSTEN_PROPERTIES],
        limitations='Initial engineering estimate only. Extra air/wall scattering, bremsstrahlung escape and secondary transport require matched Monte Carlo validation. The earlier open-field study contains no tungsten attenuation measurement.')
