"""Spectrum loading and particle-count checks shared by the OpenGATE examples."""
from pathlib import Path
import numpy as np


def events_per_worker(events, threads):
    if type(events) is not int or type(threads) is not int or events <= 0 or threads <= 0 or events % threads:
        raise ValueError("Events must be positive and divisible by the positive thread count")
    return events // threads


def load_spectrum(path):
    data = np.loadtxt(path, delimiter=",", skiprows=1)
    if data.ndim != 2 or data.shape[1] != 2 or not np.isfinite(data).all():
        raise ValueError("Spectrum must contain finite energy, weight pairs")
    energy, weight = data.T
    if np.any(energy <= 0) or np.any(np.diff(energy) <= 0) or np.any(weight < 0) or weight.sum() <= 0:
        raise ValueError("Spectrum requires increasing positive energies and nonnegative weights")
    return energy, weight / weight.sum()


PHYSICS = {"livermore": "G4EmLivermorePhysics", "standard": "G4EmStandardPhysics_option4"}
DEFAULT_SPECTRUM = Path(__file__).resolve().parents[1] / "resources" / "electron_9MeV.csv"
