"""Straight and obliquely cut tubes with an accessible air volume for inserts."""

from dataclasses import dataclass, field
import math
from typing import Any

import numpy as np
from scipy.spatial.transform import Rotation

from .frames import Frame


@dataclass(frozen=True)
class Bore:
    """The native channel and its usable dimensions, measured along the tube axis."""

    volume: Any
    radius_mm: float
    length_mm: float
    entrance_slope: float = 0.
    exit_slope: float = 0.
    _occupied: dict = field(default_factory=dict, init=False, repr=False)

    def __post_init__(self):
        bounds = self.radius_mm, self.length_mm, self.entrance_slope, self.exit_slope
        if not np.isfinite(bounds).all() or self.radius_mm <= 0 or self.length_mm <= 0:
            raise ValueError('Bore requires positive dimensions and finite face slopes')

    def check_insert(self, radius_mm, low_mm, high_mm):
        """Conservative cylindrical containment with Z relative to the exit centre."""
        if radius_mm > self.radius_mm:
            raise ValueError(f'Insert radius {radius_mm:g} mm exceeds bore radius {self.radius_mm:g} mm')
        start = -self.length_mm + radius_mm * abs(self.entrance_slope)
        end = -radius_mm * abs(self.exit_slope)
        if low_mm < start or high_mm > end:
            raise ValueError(f'Insert must fit between {start:g} and {end:g} mm from the exit')
        for name, (low, high) in self._occupied.items():
            if low_mm < high and high_mm > low:
                raise ValueError(f'Insert overlaps the axial range of {name}')


@dataclass(frozen=True)
class Applicator:
    """The entrance frame follows the tube axis. The exit frame follows the face normal."""

    entrance: Frame
    exit: Frame
    bore: Bore
    volumes: tuple


def _tube(name, inner, outer, length, tilt, bevel):
    """Clip the local tube at the mount and exit planes using half-space boxes."""
    import opengate as gate

    mm = gate.g4_units.mm
    solids = gate.geometry.volumes
    tube = solids.TubsVolume(name=f'{name}_blank' if tilt or bevel else name)
    tube.rmin, tube.rmax = inner * mm, outer * mm
    tube.dz = length / 2 * mm
    if not tilt and not bevel:
        return tube

    # Extend beyond both cut faces to avoid coincident Boolean surfaces.
    extra = outer * max(abs(math.tan(tilt)), abs(math.tan(bevel))) + 1.
    tube.dz += extra * mm
    reach = (length + 2 * extra + 2 * outer) * mm
    for side, angle, label in ((-1, -tilt, 'entrance'), (1, bevel, 'exit')):
        axes = Rotation.from_euler('y', angle).as_matrix()
        cut = solids.BoxVolume(name=f'{name}_{label}_cut')
        cut.size = [2 * reach] * 3
        centre = side * (np.array([0., 0., length / 2 * mm]) + axes[:, 2] * reach)
        # Boolean operations take the passive rotation of the cutting frame.
        tube = solids.subtract_volumes(tube, cut, translation=centre.tolist(), rotation=axes.T,
                                       new_name=f'{name}_trimmed' if side == -1 else name)
    return tube


def add_applicator(sim, *, attach_to: Frame, inner_diameter_mm, length_mm, wall_thickness_mm,
                   material='G4_PLEXIGLASS', tilt_deg=0., azimuth_deg=0., bevel_deg=0.,
                   bore_material=None, name='applicator'):
    """Build a tube flush with attach_to. Positive tilt is toward local +X.

    Azimuth rotates the tilt plane around the mounting normal. The exit normal
    rotates a further bevel_deg around tube Y. Length joins the two face centres.
    """
    dimensions = (inner_diameter_mm, length_mm, wall_thickness_mm)
    if not np.isfinite([*dimensions, tilt_deg, azimuth_deg, bevel_deg]).all() or min(dimensions) <= 0:
        raise ValueError('Tube dimensions must be positive and all dimensions and angles finite')
    if abs(tilt_deg) >= 90 or abs(bevel_deg) >= 90:
        raise ValueError('Tilt and bevel must each be strictly between -90 and 90 degrees')
    radius = inner_diameter_mm / 2
    outer = radius + wall_thickness_mm
    tilt, bevel = math.radians(tilt_deg), math.radians(bevel_deg)
    entrance_slope, exit_slope = math.tan(tilt), -math.tan(bevel)
    if length_mm <= outer * abs(entrance_slope - exit_slope):
        raise ValueError('Entrance and exit cuts intersect within the tube wall')

    import opengate as gate

    rotation = Rotation.from_euler('ZY', [azimuth_deg, tilt_deg], degrees=True).as_matrix()
    axis = Frame(attach_to.origin_mm, attach_to.rotation @ rotation)
    end = Frame(axis.point([0., 0., length_mm]), axis.rotation @ Rotation.from_euler('y', bevel).as_matrix())
    if any(f'{name}_{part}' in sim.volume_manager.volumes for part in ('wall', 'bore')):
        raise ValueError(f'Applicator name already in use: {name}')
    wall = _tube(f'{name}_wall', radius, outer, length_mm, tilt, bevel)
    air = _tube(f'{name}_bore', 0., radius, length_mm, tilt, bevel)
    wall.material, air.material = material, bore_material or sim.world.material
    for volume in (wall, air):
        axis.place(volume, [0., 0., length_mm / 2])
    # Include the longest edge of each cut when sizing the caller's world.
    reach = np.maximum(abs(axis.origin_mm), abs(end.origin_mm))
    reach += outer * (1 + max(abs(entrance_slope), abs(exit_slope)))
    sim.world.size = np.maximum(sim.world.size, 2 * (reach + 10) * gate.g4_units.mm).tolist()
    sim.add_volume(wall)
    sim.add_volume(air)
    return Applicator(axis, end, Bore(air, radius, length_mm, entrance_slope, exit_slope), (wall, air))


def _envelope(volume):
    """Return conservative radius, minimum Z and maximum Z in local mm."""
    import opengate as gate

    solids = gate.geometry.volumes
    mm = gate.g4_units.mm
    # Subtracting openings cannot enlarge a block. Use its original outline
    # also for annuli, where box corners would give a false rejection.
    while isinstance(volume, solids.BooleanVolume) and volume.operation == 'subtract':
        volume = volume.creator_volumes[0]
    if isinstance(volume, solids.TubsVolume):
        radius, half = volume.rmax / mm, volume.dz / mm
        if not 0 <= volume.rmin < volume.rmax:
            raise ValueError('Insert needs ordered nonnegative inner and outer radii')
        bounds = radius, -half, half
    else:
        if isinstance(volume, solids.BoxVolume):
            high = np.asarray(volume.size) / (2 * mm)
            low = -high
        else:
            low, high = (np.array([v[i] for i in range(3)]) / mm for v in volume.bounding_limits)
        if np.any(high <= low):
            raise ValueError('Insert needs positive dimensions')
        bounds = np.linalg.norm(np.maximum(abs(low), abs(high))[:2]), low[2], high[2]
    if not np.isfinite(bounds).all() or bounds[0] <= 0 or bounds[1] >= bounds[2]:
        raise ValueError('Insert needs finite positive dimensions')
    return bounds


def add_collimator(sim, *, parent: Bore, position_from_exit_mm, geometry, rotation_deg=0.):
    """Register a detached Gate volume in a bore. Negative positions are upstream.

    The position locates the solid origin along the tube axis. Rotation is
    about that axis. Arbitrary shapes use a conservative bounding cylinder.
    """
    if parent.volume.simulation is not sim:
        raise ValueError('The bore must belong to this simulation')
    if geometry.simulation is not None:
        raise ValueError('Supply a detached volume before adding it to the simulation')
    if geometry.name in sim.volume_manager.volumes:
        raise ValueError(f'Volume name already in use: {geometry.name}')
    if np.any(geometry.translation) or not np.array_equal(geometry.rotation, np.eye(3)):
        raise ValueError('Supply an unplaced insert. Set its position and rotation in add_collimator.')
    if not np.isfinite([position_from_exit_mm, rotation_deg]).all():
        raise ValueError('Insert offset and rotation must be finite')
    radius, low, high = _envelope(geometry)
    interval = position_from_exit_mm + low, position_from_exit_mm + high
    parent.check_insert(radius, *interval)

    import opengate as gate

    geometry.mother = parent.volume.name
    geometry.translation = [0., 0., (parent.length_mm / 2 + position_from_exit_mm) * gate.g4_units.mm]
    geometry.rotation = Rotation.from_euler('z', rotation_deg, degrees=True).as_matrix()
    sim.add_volume(geometry)
    parent._occupied[geometry.name] = interval
    return geometry
