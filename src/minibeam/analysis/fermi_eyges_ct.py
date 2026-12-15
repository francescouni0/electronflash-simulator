"""Forward Fermi–Eyges beamlets through a GE16-calibrated CT volume."""

import numpy as np
import SimpleITK as sitk
from scipy.signal import fftconvolve

from minibeam.simulation.ct_calibration import ge_density
from .fermi_eyges import FermiEygesWater, aperture_dimensions


HU = np.arange(-1000., 3001.)
# NBS IR 82-2550-A electron mass collision stopping powers at 7 MeV
# (MeV cm²/g), and PDG radiation lengths (g/cm²) for air, water and cortical bone.
MASS_STOPPING = np.array([1.902, 1.928, 1.758]) / 1.928
MASS_SCATTERING = 36.08 / np.array([36.62, 36.08, 27.42])


def material_powers(hu, density_table):
    """Mix water with air or cortical bone by volume, then weight by mass."""
    inside = np.isfinite(hu)
    rho = np.interp(np.where(inside, hu, 0.), HU, density_table)
    air, bone = density_table[0], density_table[1343 + 1000]
    air_mass = np.clip((1. - rho) / (1. - air), 0., 1.) * air / rho
    bone_mass = np.clip((rho - 1.) / (bone - 1.) * bone / rho, 0., 1.)
    mass_stop = 1. + air_mass * (MASS_STOPPING[0] - 1.) + bone_mass * (MASS_STOPPING[2] - 1.)
    mass_scatter = 1. + air_mass * (MASS_SCATTERING[0] - 1.) + bone_mass * (MASS_SCATTERING[2] - 1.)
    return np.where(inside, rho * mass_stop, 0.), np.where(inside, rho * mass_scatter, 0.), mass_stop * inside


def aperture_coverage(model, aperture, x, y, step):
    field, slits, dx, dy = aperture_dimensions(aperture)
    hx, hy = step[:2]

    def overlap(centres, spacing, low, high):
        return np.maximum(0., np.minimum(centres + spacing/2, high)
                          - np.maximum(centres - spacing/2, low)) / spacing

    if slits is not None:
        count, width, length, pitch = slits
        offsets = (np.arange(count) - (count-1)/2) * pitch
        across = sum(overlap(x, hx, c-width/2, c+width/2) for c in offsets)
        return overlap(y, hy, -length/2, length/2)[:, None] * across
    if field is not None:
        a, b = np.array(field) * [model.opening_scale_x, model.opening_scale_y] / 2
        return overlap(y-dy, hy, -b, b)[:, None] * overlap(x-dx, hx, -a, a)
    # Subsample the circular aperture to keep its area stable as the grid moves.
    offsets = (np.arange(4) + .5) / 4 - .5
    return sum(((x[None, :] + hx*i)**2 + (y[:, None] + hy*j)**2 < model.radius_mm**2)
               for i in offsets for j in offsets) / 16


def spread_beamlets(weights, variance, step, model):
    """Spread source fluence with Gaussian kernels grouped by physical width."""
    rows, cols = np.nonzero(weights > 0.)
    fluence = weights[rows, cols]
    sigma = np.sqrt(variance[rows, cols])
    sigma_min = sigma.min()
    spread = np.zeros_like(weights)
    plane_shape = np.asarray(spread.shape)
    spacing = step[1::-1]
    # Linear interpolation between width bins avoids steps at class boundaries.
    log_step = np.log(1.12)
    width_bin = np.log(sigma / sigma_min) / log_step

    def kernel(width, radius):
        axes = []
        for step_mm, extent in zip(spacing, radius):
            offsets = np.arange(-extent, extent+1)
            values = FermiEygesWater.interval(offsets * step_mm, width, -step_mm/2, step_mm/2)
            values[np.abs(offsets) > np.ceil(5 * width / step_mm)] = 0.
            axes.append(values)
        return np.outer(*axes)

    for index in range(int(np.ceil(width_bin.max())) + 1):
        share = np.maximum(0., 1. - np.abs(width_bin - index))
        members = share > 0.
        if not members.any():
            continue
        iy, ix = rows[members], cols[members]
        start = np.array([iy.min(), ix.min()])
        end = np.array([iy.max(), ix.max()]) + 1
        source = np.zeros(end-start, dtype=np.float32)
        source[iy-start[0], ix-start[1]] = fluence[members] * share[members]

        width = sigma_min * np.exp(index * log_step)
        tail_width = np.hypot(width, model.tail_sigma_mm) if model.tail_weight else width
        # Only retain kernel offsets that can reach a scored voxel from this source.
        extent = np.maximum(end-1, plane_shape-1-start)
        radius = np.minimum(extent, np.ceil(5 * tail_width / spacing)).astype(int)
        mixture = np.zeros(2*radius+1)
        if model.tail_weight < 1.:
            mixture += (1. - model.tail_weight) * kernel(width, radius)
        if model.tail_weight > 0.:
            mixture += model.tail_weight * kernel(tail_width, radius)

        # A compact source and one mixed kernel need only one FFT per bin.
        blurred = fftconvolve(source, mixture.astype(np.float32))
        origin = start - radius
        low = np.maximum(origin, 0)
        high = np.minimum(end + radius, plane_shape)
        target = tuple(slice(a, b) for a, b in zip(low, high))
        overlap = tuple(slice(a, b) for a, b in zip(low-origin, high-origin))
        spread[target] += blurred[overlap]
    return np.maximum(spread, 0.)


def transport(output, ct, origin, step, basis, x, y, model, aperture, response, *, aligned):
    """Update each beamlet's range and moments, then score its lateral fluence."""
    density_table = ge_density(HU) / ge_density(0.)
    opening = aperture_coverage(model, aperture, x, y, step)
    exposed = opening > 0.
    output.fill(0.)
    if not exposed.any():
        return

    if aligned:
        read_plane = sitk.GetArrayViewFromImage(ct).__getitem__
    else:
        sampler = sitk.ResampleImageFilter()
        sampler.SetSize([len(x), len(y), 1])
        sampler.SetOutputSpacing(step.tolist())
        sampler.SetOutputDirection(basis.T.ravel().tolist())
        sampler.SetOutputPixelType(sitk.sitkFloat32)
        sampler.SetDefaultPixelValue(float('nan'))
        sampler.SetNumberOfWorkUnits(1)

        def read_plane(index):
            sampler.SetOutputOrigin((origin + index * step[2] * basis[2]).tolist())
            return sitk.GetArrayFromImage(sampler.Execute(ct))[0]

    h = step[2]
    half = h/2
    cutoff = 2*model.depth_mm[-1] - model.depth_mm[-2]
    water_depth, angle, covariance = np.zeros((3, int(exposed.sum())))
    position = np.full_like(angle, model.sigma_at_surface_mm**2)
    source, variance = np.zeros((2, *opening.shape))
    for index, plane in enumerate(output):
        if water_depth.min() >= cutoff:
            break
        stopping, scattering, receiver = material_powers(read_plane(index), density_table)
        path = h * stopping[exposed]
        depth = water_depth + path / 2
        power = scattering[exposed] * (model.entrance_power_rad2_per_mm + model.distal_power_rad2_per_mm
                                       * (np.minimum(depth, cutoff) / model.r50_mm)**3)
        source[exposed] = opening[exposed] * response(depth) / model.open_axis_fluence(model.variance(depth))
        if source.any() and receiver.any():
            variance[exposed] = position + 2*half*covariance + half**2*angle + half**3/3*power
            plane[:] = receiver * spread_beamlets(source, variance, step, model)
        # Eyges moments A2, A1 and A0 after a slab with constant scattering power.
        position += 2*h*covariance + h**2*angle + h**3/3*power
        covariance += h*angle + h**2/2*power
        angle += h*power
        water_depth += path
