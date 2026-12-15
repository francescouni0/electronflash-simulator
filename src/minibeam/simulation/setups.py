"""Lab presets in mm. Applicators describe the effective exit source only.

Names describe the inherited source discs, not commissioned hardware models.
Add presets here without duplicating the transport simulation.
"""
from dataclasses import dataclass, replace
import math


@dataclass(frozen=True)
class Applicator:
    radius_mm: float
    exit_z_mm: float = 42.5


@dataclass(frozen=True)
class SlitPattern:
    count: int
    width_mm: float
    length_mm: float
    pitch_mm: float
    block_size_mm: tuple[float, float, float]
    center_z_mm: float = 48.9
    material: str = "G4_W"


@dataclass(frozen=True)
class Experiment:
    applicator: str
    pattern: str
    phantom_size_mm: tuple[float, float, float]
    phantom_z_mm: float = 52.6
    phase_z_mm: float = 51.5
    phase_thickness_mm: float = .1
    dose_spacing_mm: tuple[float, float, float] = (.1, .1, 1.)


APPLICATORS = {
    "disc10": Applicator(radius_mm=5.),
    "disc30": Applicator(radius_mm=15.),
    "disc70": Applicator(radius_mm=35.),
    "disc40": Applicator(radius_mm=20.),
    "disc100": Applicator(radius_mm=50.),
}
PATTERNS = {
    "open": None,  # No tungsten volume; the applicator/source defines the field.
    "slits17": SlitPattern(17, 1., 50., 3.1, (80., 80., 5.)),
    "slits23_1_1": SlitPattern(23, 1., 50., 2., (80., 80., 5.)),  # 1 mm aperture + 1 mm gap
    "slits5": SlitPattern(5, 1., 10., 2., (50., 50., 5.)),
}
EXPERIMENTS = {
    "mouse10": Experiment("disc10", "open", (50., 50., 2.)),
    # 0.5 mm water-equivalent film target. Keep its upstream face at z=51.6 mm.
    # Five 0.1 mm depth bins allow projection through the full nominal thickness.
    "film17": Experiment("disc70", "slits17", (100., 100., .5),
                         phantom_z_mm=51.85, dose_spacing_mm=(.1, .1, .1)),
    "mouse5": Experiment("disc10", "slits5", (50., 50., 2.)),
}


def water_target(experiment, size_mm=None, spacing_mm=None):
    """Override water dimensions while preserving its upstream face and exact grid coverage."""
    size = tuple(experiment.phantom_size_mm if size_mm is None else size_mm)
    spacing = tuple(experiment.dose_spacing_mm if spacing_mm is None else spacing_mm)
    if len(size) != 3 or len(spacing) != 3 or any(not math.isfinite(v) or v <= 0 for v in (*size, *spacing)):
        raise ValueError("Water size and dose voxel spacing need three finite positive dimensions (x y z)")
    for length, step in zip(size, spacing):
        count = length / step
        if not math.isfinite(count) or count < 1 or not math.isclose(count, round(count), rel_tol=1e-9, abs_tol=1e-7):
            raise ValueError("Each water dimension must be an integer multiple of its dose voxel spacing")
    entrance = experiment.phantom_z_mm - experiment.phantom_size_mm[2] / 2
    return replace(experiment, phantom_size_mm=size, dose_spacing_mm=spacing,
                   phantom_z_mm=entrance + size[2] / 2)


def resolve_setup(case, applicator=None, pattern=None, source_radius_mm=None,
                  water_size_mm=None, dose_spacing_mm=None):
    """Select components independently, retaining the experiment's target/scoring."""
    experiment = EXPERIMENTS[case]
    if water_size_mm is not None or dose_spacing_mm is not None:
        experiment = water_target(experiment, water_size_mm, dose_spacing_mm)
    applicator_name = applicator or experiment.applicator
    pattern_name = pattern or experiment.pattern
    source = APPLICATORS[applicator_name]
    if source_radius_mm is not None:
        source = replace(source, radius_mm=source_radius_mm)
    slits = PATTERNS[pattern_name]
    if not math.isfinite(source.radius_mm) or source.radius_mm <= 0:
        raise ValueError("Source disc radius must be finite and positive")
    if slits is not None and (type(slits.count) is not int or slits.count <= 0):
        raise ValueError("Slit count must be a positive integer")
    dimensions = (*experiment.phantom_size_mm, *experiment.dose_spacing_mm,
                  experiment.phase_thickness_mm)
    if slits is not None:
        dimensions += (*slits.block_size_mm, slits.width_mm, slits.length_mm, slits.pitch_mm)
    if any(not math.isfinite(v) or v <= 0 for v in dimensions):
        raise ValueError("Geometry dimensions must be finite and positive")
    if slits is not None and (slits.width_mm >= slits.pitch_mm or (
        (slits.count - 1) * slits.pitch_mm + slits.width_mm >= slits.block_size_mm[0]
        or slits.length_mm >= slits.block_size_mm[1]
    )):
        raise ValueError("Slits must be separated and contained within the block")
    positions = (source.exit_z_mm, experiment.phase_z_mm,
                 experiment.phantom_z_mm)
    if slits is not None:
        positions += (slits.center_z_mm,)
    if not all(math.isfinite(v) for v in positions):
        raise ValueError("Geometry positions must be finite")
    plane_start = experiment.phase_z_mm - experiment.phase_thickness_mm / 2
    plane_end = experiment.phase_z_mm + experiment.phase_thickness_mm / 2
    target_start = experiment.phantom_z_mm - experiment.phantom_size_mm[2] / 2
    ordered = source.exit_z_mm < plane_start and plane_end < target_start
    if slits is not None:
        block_start = slits.center_z_mm - slits.block_size_mm[2] / 2
        block_end = slits.center_z_mm + slits.block_size_mm[2] / 2
        ordered = ordered and source.exit_z_mm < block_start and block_end < plane_start
    if not ordered:
        raise ValueError("Source, collimator, phase plane and target must be ordered without overlap")
    return experiment, applicator_name, source, pattern_name, slits
