"""Water pencil-beam superposition for measured ElectronFLASH fields."""

from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np
from scipy.special import ndtr
from scipy.stats import ncx2

from .analytical_dose import depth_response


@dataclass(frozen=True)
class FermiEygesWater:
    """A Gaussian core with a broad component for empirical field tails.

    The entrance variance includes the source, air gap and detector blur.
    Transport uses T(z) = entrance_power + distal_power * (z / r50)**3.
    """

    depth_mm: tuple
    open_pdd: tuple
    r50_mm: float
    radius_mm: float
    sigma_at_surface_mm: float
    entrance_power_rad2_per_mm: float
    distal_power_rad2_per_mm: float
    opening_scale_x: float
    opening_scale_y: float
    tail_weight: float
    tail_sigma_mm: float

    @classmethod
    def load(cls, path):
        try:
            model = cls(**json.loads(Path(path).expanduser().read_text()))
            depth, pdd = np.asarray(model.depth_mm), np.asarray(model.open_pdd)
            if (depth.ndim != 1 or pdd.shape != depth.shape or depth.size < 3 or
                    not np.isfinite([depth, pdd]).all() or np.any(pdd < 0) or pdd.max() <= 0):
                raise ValueError('Invalid open PDD')
            model.depth_curve()
            scalars = [model.r50_mm, model.radius_mm, model.sigma_at_surface_mm, model.entrance_power_rad2_per_mm,
                       model.distal_power_rad2_per_mm, model.opening_scale_x, model.opening_scale_y,
                       model.tail_weight, model.tail_sigma_mm]
            if (not np.isfinite(scalars).all() or min(scalars) < 0 or model.tail_weight > 1 or
                    min(model.r50_mm, model.radius_mm, model.sigma_at_surface_mm,
                        model.opening_scale_x, model.opening_scale_y) <= 0):
                raise ValueError('Invalid Fermi–Eyges parameters')
        except (ValueError, TypeError, IndexError) as error:
            raise ValueError(f'Invalid Fermi–Eyges calibration: {path}') from error
        return model

    def depth_curve(self):
        return depth_response(np.asarray(self.depth_mm), np.asarray(self.open_pdd))

    def variance(self, depth_mm):
        z = np.maximum(0, np.asarray(depth_mm, dtype=float))
        return (self.sigma_at_surface_mm**2 + self.entrance_power_rad2_per_mm * z**3 / 3
                + self.distal_power_rad2_per_mm * z**6 / (60 * self.r50_mm**3))

    @staticmethod
    def interval(x, sigma, low, high):
        # Reflect right-tail arguments to avoid cancellation between CDFs near one.
        a = (low - x) / sigma
        b = (high - x) / sigma
        return np.where(a > 0, ndtr(-a) - ndtr(-b), ndtr(b) - ndtr(a))

    def aperture(self, x, y, variance, field_mm=None, slits=None):
        if field_mm is None and slits is None:
            return ncx2.cdf(self.radius_mm**2 / variance, 2, (x*x + y*y) / variance)
        sigma = np.sqrt(variance)
        if slits is not None:
            count, width, length, pitch = slits
            offsets = (np.arange(count) - (count-1)/2) * pitch
            return sum(self.interval(x, sigma, centre-width/2, centre+width/2) for centre in offsets) * (
                self.interval(y, sigma, -length/2, length/2))
        a = field_mm[0] * self.opening_scale_x / 2
        b = field_mm[1] * self.opening_scale_y / 2
        return self.interval(x, sigma, -a, a) * self.interval(y, sigma, -b, b)

    def lateral(self, x_mm, y_mm, depth_mm, field_mm=None, slits=None):
        x, y = np.asarray(x_mm), np.asarray(y_mm)
        variance = self.variance(depth_mm)
        broad_variance = variance + self.tail_sigma_mm**2
        core = self.aperture(x, y, variance, field_mm, slits)
        tail = self.aperture(x, y, broad_variance, field_mm, slits)
        return ((1-self.tail_weight)*core + self.tail_weight*tail) / self.open_axis_fluence(variance)

    def open_axis_fluence(self, variance):
        """On-axis circular aperture integral for the shared water reference."""
        radius_sq = self.radius_mm**2
        return (-(1-self.tail_weight)*np.expm1(-radius_sq/(2*variance))
                - self.tail_weight*np.expm1(-radius_sq/(2*(variance + self.tail_sigma_mm**2))))

    def dose(self, x_mm, y_mm, depth_mm, field_mm=None, slits=None):
        return self.depth_curve()(depth_mm) * self.lateral(x_mm, y_mm, depth_mm, field_mm, slits)


def aperture_dimensions(aperture):
    field = slits = None
    dx = dy = 0.
    if aperture['mode'] == 'jaws':
        lo_x, hi_x, lo_y, hi_y = aperture['jaws']['positions_mm']
        field = hi_x - lo_x, hi_y - lo_y
        dx, dy = (lo_x + hi_x) / 2, (lo_y + hi_y) / 2
    elif aperture['mode'] == 'template':
        shape = aperture['template']
        slits = tuple(shape[key] for key in ('count', 'width_mm', 'length_mm', 'pitch_mm'))

    return field, slits, dx, dy


def water_lateral_factory(model, aperture):
    field, slits, dx, dy = aperture_dimensions(aperture)

    def lateral(x, y):
        return lambda depth: model.lateral(x[None, :] - dx, y[:, None] - dy, depth, field, slits)

    return lateral
