"""Bounded-memory CT checks and explicit transport-grid resampling."""
from pathlib import Path
import numpy as np


EGG_ENCLOSURE_MODES = ('off', 'on', 'water')


def add_calculation_arguments(parser):
    parser.add_argument('--ct-region', choices=('full','body','box'), default='full',
                        help='Calculation zone for CT transport and dose scoring; outside is air')
    parser.add_argument('--ct-region-mm', type=float, nargs=6,
                        help='Box limits Xmin Xmax Ymin Ymax Zmin Zmax in native physical mm')
    parser.add_argument('--ct-region-margin-mm', type=float, default=5., help='Body-box margin in mm')
    parser.add_argument('--ct-exterior-air', choices=('off','body'), default='off',
                        help='Assign Body exterior to G4_AIR, preserving dense supports and keep-mask voxels')
    parser.add_argument('--ct-air-keep-mask', type=Path,
                        help='Aligned native mask for foam, supports or anatomy to retain outside Body')
    parser.add_argument('--ct-air-support-hu', type=float, default=-500., help='Dense-support protection threshold (HU)')
    parser.add_argument('--ct-air-support-min-mm3', type=float, default=.05,
                        help='Minimum connected dense-support volume; smaller components are treated as noise')
    parser.add_argument('--ct-egg-enclosure', choices=EGG_ENCLOSURE_MODES, default='off',
                        help='Seat the bundled egg in a dry or water-filled acrylic enclosure')


def validate_calculation(args):
    mode = getattr(args, 'ct_region', 'full')
    bounds = getattr(args, 'ct_region_mm', None)
    margin = getattr(args, 'ct_region_margin_mm', 5.)
    if not np.isfinite(margin) or margin < 0:
        raise ValueError('Calculation-zone margin must be finite and nonnegative')
    support = [getattr(args,'ct_air_support_hu',-500.), getattr(args,'ct_air_support_min_mm3',.05)]
    if not np.isfinite(support).all() or support[1] < 0:
        raise ValueError('Exterior-air support settings must be finite with nonnegative component volume')
    if getattr(args,'ct_exterior_air','off') == 'body' and not getattr(args,'body_mask',None):
        raise ValueError('Body exterior-air assignment requires a Body mask')
    if getattr(args,'ct_air_keep_mask',None) and getattr(args,'ct_exterior_air','off') != 'body':
        raise ValueError('Exterior-air keep mask requires body exterior-air mode')
    if getattr(args, 'ct_egg_enclosure', 'off') != 'off' and not getattr(args, 'body_mask', None):
        raise ValueError('The acrylic egg enclosure requires an aligned egg Body mask')
    if mode == 'box':
        values = np.asarray(bounds, dtype=float)
        if values.shape != (6,) or not np.isfinite(values).all() or np.any(values[1::2] <= values[::2]):
            raise ValueError('Calculation box requires ordered finite physical-mm bounds')
    elif bounds is not None:
        raise ValueError('Calculation box bounds require box mode')


def calculation_zone(image, mode='full', bounds_mm=None, body=None, margin_mm=5., extract=True, *, body_info=None):
    """Crop transport and scoring together; retain native physical coordinates."""
    from itertools import product
    import SimpleITK as sitk
    from .ct_geometry import mask_properties
    if mode not in ('full', 'body', 'box'):
        raise ValueError('Calculation zone must be full, body or box')
    if not np.isfinite(margin_mm) or margin_mm < 0:
        raise ValueError('Calculation-zone margin must be finite and nonnegative')
    size = np.asarray(image.GetSize(), dtype=int)
    lo, hi = np.zeros(3, dtype=int), size.copy()
    if mode == 'body':
        if body is None:
            raise ValueError('Body calculation zone requires an aligned Body mask')
        bounds = (body_info or mask_properties(image, body, 'Body'))['bounding_box_xyz']
        pad = np.ceil(margin_mm/np.asarray(image.GetSpacing())).astype(int)
        lo = np.maximum(0, np.asarray(bounds[:3])-pad)
        hi = np.minimum(size, np.asarray(bounds[:3])+bounds[3:]+pad)
    elif mode == 'box':
        bounds = np.asarray(bounds_mm, dtype=float)
        if bounds.shape != (6,) or not np.isfinite(bounds).all() or np.any(bounds[1::2] <= bounds[::2]):
            raise ValueError('Calculation box needs Xmin Xmax Ymin Ymax Zmin Zmax in physical mm')
        corners = np.array([image.TransformPhysicalPointToContinuousIndex(list(p))
                           for p in product(*bounds.reshape(3,2))])
        if np.any(corners < -.5-1e-5) or np.any(corners > size-.5+1e-5):
            raise ValueError('Calculation box must lie inside the CT')
        lo = np.maximum(0, np.floor(corners.min(axis=0)+.5+1e-7).astype(int))
        hi = np.minimum(size, np.ceil(corners.max(axis=0)+.5-1e-7).astype(int))
    if mode != 'box' and bounds_mm is not None:
        raise ValueError('Calculation box bounds require box mode')
    cropped = bool(np.any(lo) or np.any(hi != size))
    result = sitk.RegionOfInterest(image, (hi-lo).tolist(), lo.tolist()) if cropped and extract else image
    corners = np.array([image.TransformContinuousIndexToPhysicalPoint(list(p))
                       for p in product(*[(float(a)-.5,float(b)-.5) for a,b in zip(lo,hi)])])
    return result, dict(mode=mode, cropped=cropped, index_xyz=lo.tolist(), size_xyz=(hi-lo).tolist(),
        requested_bounds_mm=None if bounds_mm is None else list(bounds_mm), margin_mm=float(margin_mm),
        physical_bounds_mm=[corners.min(axis=0).tolist(), corners.max(axis=0).tolist()],
        native_voxels=int(np.prod(size)), voxels=int(np.prod(hi-lo)),
        outside_zone='World air; omitted tissue and scatter are not simulated',
        box_policy='Outward rounding to native voxel faces; oblique images use an enclosing index box')


def grid_geometry(image, requested=None, bounds=None):
    index = np.zeros(3) if bounds is None else np.asarray(bounds[:3])
    size = np.asarray(image.GetSize() if bounds is None else bounds[3:], dtype=int)
    spacing = np.asarray(image.GetSpacing(), dtype=float)
    extent = size*spacing
    if requested is not None:
        requested = np.asarray(requested, dtype=float)
        if requested.shape != (3,) or not np.isfinite(requested).all() or np.any(requested <= 0):
            raise ValueError('CT transport voxel spacing needs three finite positive values')
        # A transport optimization never silently upsamples a native axis.
        requested = np.maximum(requested, spacing)
        size = np.maximum(1, np.ceil(extent/requested-1e-10).astype(int))
        spacing = extent/size
    direction = np.asarray(image.GetDirection()).reshape(3,3)
    origin = np.asarray(image.GetOrigin()) + direction@(index*image.GetSpacing()+(spacing-image.GetSpacing())/2)
    return dict(size_xyz=size.tolist(), spacing_mm=spacing.tolist(), origin_mm=origin.tolist(),
                voxels=int(np.prod(size)), extent_mm=extent.tolist())


def transport_image(image, requested=None):
    """Keep voxel-face bounds, image centre and direction; sample HU linearly."""
    import SimpleITK as sitk
    grid = grid_geometry(image, requested)
    if grid['size_xyz'] == list(image.GetSize()):
        return image, dict(grid, resampled=False)
    operation = sitk.ResampleImageFilter()
    operation.SetSize(grid['size_xyz'])
    operation.SetOutputSpacing(grid['spacing_mm'])
    operation.SetOutputOrigin(grid['origin_mm'])
    operation.SetOutputDirection(image.GetDirection())
    operation.SetInterpolator(sitk.sitkLinear)
    operation.SetDefaultPixelValue(-1000.)
    operation.SetOutputPixelType(sitk.sitkFloat32)
    operation.SetNumberOfThreads(1)
    operation.SetNumberOfWorkUnits(1)
    result = operation.Execute(image)
    return result, dict(grid, resampled=True, interpolation='linear HU',
                        native_voxels=int(np.prod(image.GetSize())),
                        voxel_reduction=float(np.prod(image.GetSize())/grid['voxels']))


def unmapped_voxels(image, intervals):
    """Check sorted half-open HU intervals one plane at a time, including gaps."""
    import SimpleITK as sitk
    rows = sorted(intervals, key=lambda row: row[0])
    if not rows:
        raise ValueError('CT material mapping is empty')
    lower = np.asarray([row[0] for row in rows])
    upper = np.asarray([row[1] for row in rows])
    if np.any(lower >= upper) or np.any(lower[1:] < upper[:-1]):
        raise ValueError('CT material intervals overlap or have invalid bounds')
    values = sitk.GetArrayViewFromImage(image)
    missing = 0
    for plane in values:
        index = np.searchsorted(lower, plane, side='right')-1
        valid = (index >= 0) & np.isfinite(plane)
        valid &= plane < upper[np.maximum(index,0)]
        missing += int(np.count_nonzero(~valid))
    return missing


def score_grid(image, spacing, bounds=None):
    """Return one deterministic scoring grid in the native image's local axes."""
    native_size = np.asarray(image.GetSize())
    lo, size = (np.zeros(3,dtype=int), native_size) if bounds is None else (np.asarray(bounds[:3]), np.asarray(bounds[3:]))
    extent = size*np.asarray(image.GetSpacing())
    spacing = np.broadcast_to(np.asarray(spacing,dtype=float), (3,))
    count = np.maximum(1,np.ceil(extent/spacing-1e-10).astype(int))
    offset = (lo+(size-1)/2-(native_size-1)/2)*image.GetSpacing()
    return dict(size_xyz=count.tolist(), spacing_mm=(extent/count).tolist(),
                translation_mm=offset.tolist(), extent_mm=extent.tolist(), voxels=int(np.prod(count)))
