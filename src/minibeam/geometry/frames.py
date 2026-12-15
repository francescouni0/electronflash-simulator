"""Attachment points use mm and active local-to-world rotations."""

from dataclasses import dataclass, field

import numpy as np


@dataclass(frozen=True, eq=False)
class Frame:
    """World position and axes of a mounting point. Local +Z points downstream."""

    origin_mm: np.ndarray = field(default_factory=lambda: np.zeros(3))
    rotation: np.ndarray = field(default_factory=lambda: np.eye(3))

    def __post_init__(self):
        origin = np.array(self.origin_mm, dtype=float)
        axes = np.array(self.rotation, dtype=float)
        if origin.shape != (3,) or not np.isfinite(origin).all():
            raise ValueError('Frame origin requires three finite coordinates in mm')
        if (axes.shape != (3, 3) or not np.isfinite(axes).all()
                or not np.allclose(axes.T @ axes, np.eye(3), rtol=0, atol=1e-9)
                or np.linalg.det(axes) < 0):
            raise ValueError('Frame rotation must be a proper 3 by 3 rotation matrix')
        origin.flags.writeable = axes.flags.writeable = False
        object.__setattr__(self, 'origin_mm', origin)
        object.__setattr__(self, 'rotation', axes)

    def point(self, offset_mm):
        """Map one local position to world coordinates in mm."""
        offset = np.asarray(offset_mm, dtype=float)
        if offset.shape != (3,) or not np.isfinite(offset).all():
            raise ValueError('Local offset requires three finite coordinates in mm')
        return self.origin_mm + self.rotation @ offset

    def shifted(self, offset_mm):
        """Create a parallel mounting plane at a local offset."""
        return Frame(self.point(offset_mm), self.rotation)

    def place(self, volume, offset_mm=(0., 0., 0.)):
        """Set a native world daughter's pose, leaving registration to the caller."""
        import opengate as gate

        volume.mother = 'world'
        volume.translation = self.point(offset_mm) * gate.g4_units.mm
        volume.rotation = self.rotation.copy()
        return volume
