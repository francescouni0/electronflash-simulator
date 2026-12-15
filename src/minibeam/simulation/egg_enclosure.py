"""Register the bundled acrylic enclosure to the native egg CT."""
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull

from minibeam.io.runs import fingerprint
from .ct_geometry import aligned_mask, transformed_bounds


EGG_DATA = Path(__file__).resolve().parents[3] / 'data/phantoms/egg'
ENCLOSURE_STL = EGG_DATA / 'acrylic_enclosure.stl'
AIR_CELL = EGG_DATA / 'structures/002_camera_d_aria.nii.gz'
ACRYLIC_TAG = -32767.
ACRYLIC_MATERIAL_ROW = [ACRYLIC_TAG - .5, ACRYLIC_TAG + .5, 'G4_PLEXIGLASS']
WATER_TAG = -32766.
WATER_MATERIAL_ROW = [WATER_TAG - .5, WATER_TAG + .5, 'G4_WATER']


def read_enclosure(path):
    """Read the horizontal profiles of this extruded, binary STL in millimetres."""
    triangle = np.dtype([('normal', '<f4', (3,)), ('vertices', '<f4', (3, 3)), ('attribute', '<u2')])
    with Path(path).open('rb') as stream:
        header = stream.read(84)
        count = int.from_bytes(header[80:], 'little')
        payload = stream.read()
    if len(header) != 84 or count == 0 or len(payload) != count * triangle.itemsize:
        raise ValueError('Expected the binary acrylic enclosure STL')
    points = np.frombuffer(payload, dtype=triangle)['vertices'].reshape(-1, 3).astype(float)
    heights = np.unique(points[:, 2])
    if len(heights) != 5 or not np.isfinite(points).all():
        raise ValueError('Expected a base, upright walls and a single shelf in the egg enclosure STL')
    shelf = np.unique(points[points[:, 2] == heights[3], :2], axis=0)
    inner_min, inner_max = shelf.min(axis=0), shelf.max(axis=0)
    opening = shelf[np.all((shelf > inner_min) & (shelf < inner_max), axis=1)]
    if len(opening) < 8:
        raise ValueError('The egg enclosure shelf has no supported opening profile')
    hole = ConvexHull(opening)
    centre = (opening.min(axis=0) + opening.max(axis=0)) / 2
    return dict(lower=points.min(axis=0), upper=points.max(axis=0), inner_min=inner_min,
                inner_max=inner_max, base_top=heights[1], shelf_bottom=heights[2],
                shelf_top=heights[3], hole_centre=centre, hole_edges=hole.equations,
                hole_diameter=2 * np.linalg.norm(opening - centre, axis=1).max())


def fit_enclosure(image, body, cad):
    """Seat the narrow pole as deeply as the voxelized Body fits through the rim."""
    import SimpleITK as sitk

    aligned_mask(image, body, 'Egg Body')
    air_cell = sitk.ReadImage(str(AIR_CELL))
    aligned_mask(image, air_cell, 'Bundled egg air cell')
    z, y, x = np.nonzero(sitk.GetArrayViewFromImage(body))
    air_y = np.nonzero(sitk.GetArrayViewFromImage(air_cell))[1]
    if not y.size or not air_y.size or air_y.mean() >= y.mean():
        raise ValueError('The egg enclosure requires the bundled egg CT orientation and Body contour')
    spacing = np.asarray(image.GetSpacing())
    # The bundled scan has its blunt end toward image -Y. CAD +Z points
    # toward that end, with CAD +X and +Y following image +X and +Z.
    transverse = np.column_stack((x, z)) * spacing[[0, 2]]
    normals = cad['hole_edges'][:, :2]
    rim = -(cad['hole_edges'][:, 2] + normals @ cad['hole_centre'])
    voxel_margin = np.abs(normals) @ (spacing[[0, 2]] / 2)
    constraints = np.column_stack((-normals, np.ones(len(normals))))
    support = np.full(len(normals), -np.inf)
    low = np.full(2, np.inf)
    high = np.full(2, -np.inf)
    fit = None
    for index in range(int(y.max()), int(y.min()) - 1, -1):
        layer = transverse[y == index]
        if layer.size:
            low = np.minimum(low, layer.min(axis=0))
            high = np.maximum(high, layer.max(axis=0))
            support = np.maximum(support, (layer @ normals.T).max(axis=0))
        centre = (low + high) / 2
        depth = (y.max() - index + 1) * spacing[1]
        if depth >= cad['shelf_top'] - cad['base_top']:
            break
        # Maximize the minimum distance to the opening's polygonal edges.
        # Include the voxel corners, since centre-only tests can cut the shell.
        room = rim - support + normals @ centre - voxel_margin
        solution = linprog([0., 0., -1.], A_ub=constraints, b_ub=room,
                           bounds=[(None, None)] * 3, method='highs')
        if not solution.success:
            raise ValueError('Could not determine a stable fit for the egg enclosure')
        dx, dz, clearance = solution.x
        if clearance < 0:
            break
        fit = centre + [dx, dz], (index - .5) * spacing[1], float(clearance), depth
    if fit is None:
        raise ValueError('The egg tip cannot enter the acrylic shelf opening without intersecting acrylic')
    centre, shelf_y, clearance, depth = fit
    offset = np.array([centre[0] - cad['hole_centre'][0], shelf_y + cad['shelf_top'],
                       centre[1] - cad['hole_centre'][1]])
    lower = offset + [cad['lower'][0], -cad['upper'][2], cad['lower'][1]]
    upper = offset + [cad['upper'][0], -cad['lower'][2], cad['upper'][1]]
    local_body = np.array([x.min(), y.min(), z.min()]) * spacing - spacing / 2
    high_body = np.array([x.max(), y.max(), z.max()]) * spacing + spacing / 2
    if (np.any(local_body[[0, 2]] < offset[[0, 2]] + cad['inner_min'])
            or np.any(high_body[[0, 2]] > offset[[0, 2]] + cad['inner_max'])):
        raise ValueError('The seated egg is too wide for the enclosure interior')
    return dict(offset=offset, lower=lower, upper=upper,
                shelf_y=shelf_y, clearance=clearance, insertion=depth)


def inside_walls(cad, x, y):
    return ((x >= cad['inner_min'][0]) & (x < cad['inner_max'][0])
            & (y >= cad['inner_min'][1]) & (y < cad['inner_max'][1]))


def cavity_at(cad, fit, x, y, z):
    """Test the interior envelope from the top of the base to the open rim."""
    dx, height, dy = x - fit['offset'][0], fit['offset'][1] - y, z - fit['offset'][2]
    return inside_walls(cad, dx, dy) & (height >= cad['base_top']) & (height < cad['upper'][2])


def acrylic_at(cad, fit, x, y, z):
    """Test points expressed in the image's local axes, measured from its origin."""
    dx, height, dy = x - fit['offset'][0], fit['offset'][1] - y, z - fit['offset'][2]
    inside = ((dx >= cad['lower'][0]) & (dx < cad['upper'][0])
              & (dy >= cad['lower'][1]) & (dy < cad['upper'][1]))
    interior = inside_walls(cad, dx, dy)
    # Evaluate the polygon only in its small bounding rectangle.
    dx, dy = np.broadcast_arrays(dx, dy)
    half = cad['hole_diameter'] / 2
    near = (np.abs(dx - cad['hole_centre'][0]) <= half) & (np.abs(dy - cad['hole_centre'][1]) <= half)
    hole = np.zeros(near.shape, dtype=bool)
    if near.any():
        points = np.column_stack((dx[near], dy[near]))
        edges = cad['hole_edges']
        hole[near] = np.all(points @ edges[:, :2].T + edges[:, 2] <= 1e-8, axis=1)
    base = (height >= cad['lower'][2]) & (height < cad['base_top'])
    walls = (height >= cad['base_top']) & (height < cad['upper'][2]) & ~interior
    shelf = (height >= cad['shelf_bottom']) & (height < cad['shelf_top']) & ~hole
    return inside & (base | walls | shelf)


def transport_padding(image, grid, cad, fit):
    """Get the enclosure bounds on the existing, unshifted CT transport lattice."""
    direction = np.asarray(image.GetDirection()).reshape(3, 3)
    grid_origin = direction.T @ (np.asarray(grid['origin_mm']) - image.GetOrigin())
    spacing = np.asarray(grid['spacing_mm'])
    size = np.asarray(grid['size_xyz'])
    thickness = min(cad['shelf_top'] - cad['shelf_bottom'],
                    np.min(cad['inner_min'] - cad['lower'][:2]),
                    np.min(cad['upper'][:2] - cad['inner_max']))
    if np.any(spacing > thickness + 1e-8):
        raise ValueError(f'Use CT transport voxels no larger than {thickness:g} mm for the acrylic enclosure')
    lo = np.minimum(0, np.floor((fit['lower'] - grid_origin) / spacing + .5).astype(int))
    hi = np.maximum(size, np.ceil((fit['upper'] - grid_origin) / spacing + .5).astype(int))
    return grid_origin, lo, hi


def add_enclosure(image, body, transport, crop_body, air_tag, *, water_fill=False, keep=None):
    """Pad the transport lattice and assign enclosure materials around the egg."""
    import SimpleITK as sitk
    from .ct_preparation import conservative_protection

    cad = read_enclosure(ENCLOSURE_STL)
    fit = fit_enclosure(image, body, cad)
    direction = np.asarray(image.GetDirection()).reshape(3, 3)
    origin = np.asarray(image.GetOrigin())
    spacing = np.asarray(transport.GetSpacing())
    size = np.asarray(transport.GetSize())
    grid = dict(origin_mm=transport.GetOrigin(), size_xyz=size, spacing_mm=spacing)
    grid_origin, lo, hi = transport_padding(image, grid, cad, fit)
    x, y, z = [start + np.arange(a, b) * step for start, a, b, step in zip(grid_origin, lo, hi, spacing)]
    axes = (x[None, None, :], y[None, :, None], z[:, None, None])
    acrylic = acrylic_at(cad, fit, *axes)
    region = tuple(slice(int(a), int(b)) for a, b in zip((-lo)[::-1], (size - lo)[::-1]))
    body_cells = conservative_protection(sitk.GetArrayViewFromImage(crop_body), size)
    contact = acrylic[region] & body_cells
    acrylic[region] &= ~body_cells
    pixels = np.full(acrylic.shape, air_tag, dtype=np.float32)
    pixels[region] = sitk.GetArrayViewFromImage(transport)
    pixels[acrylic] = ACRYLIC_TAG
    masks = {'egg_enclosure_mask.mhd': acrylic}
    report = dict(cad=fingerprint(ENCLOSURE_STL), air_cell=fingerprint(AIR_CELL),
                  material=ACRYLIC_MATERIAL_ROW[-1], material_tag=ACRYLIC_TAG,
                  shelf_opening_diameter_mm=float(cad['hole_diameter']),
                  shelf_rim_centre_native_mm=(origin + direction @ np.array([
                      fit['offset'][0] + cad['hole_centre'][0], fit['shelf_y'],
                      fit['offset'][2] + cad['hole_centre'][1]])).tolist(),
                  cad_origin_native_mm=(origin + direction @ fit['offset']).tolist(),
                  cad_up_native=(-direction[:, 1]).tolist(),
                  insertion_depth_mm=float(fit['insertion']), rim_clearance_mm=fit['clearance'],
                  acrylic_voxels=int(acrylic.sum()), body_priority_voxels=int(contact.sum()))
    if water_fill:
        water = cavity_at(cad, fit, *axes) & ~acrylic
        water[region] &= ~body_cells
        if keep is not None:
            water[region] &= ~conservative_protection(sitk.GetArrayViewFromImage(keep), size)
        pixels[water] = WATER_TAG
        masks['egg_water_mask.mhd'] = water
        water_voxels = int(water.sum())
        report['water_fill'] = dict(material=WATER_MATERIAL_ROW[-1], material_tag=WATER_TAG,
                                    surface='Open top rim', surface_cad_z_mm=float(cad['upper'][2]),
                                    voxels=water_voxels, volume_ml=float(water_voxels * np.prod(spacing) / 1000))
    result = sitk.GetImageFromArray(pixels)
    result.SetSpacing(transport.GetSpacing())
    result.SetDirection(transport.GetDirection())
    result.SetOrigin((np.asarray(transport.GetOrigin()) + direction @ (lo * spacing)).tolist())
    return result, masks, region, report


def position_assembly(plan, image, transport, phase_z, gap):
    """Keep the beam axis on target and put the assembly downstream of the source."""
    rotation = np.asarray(plan['ct_rotation'])
    direction = np.asarray(image.GetDirection()).reshape(3, 3)
    def centre(volume):
        return np.asarray(volume.TransformContinuousIndexToPhysicalPoint(
            ((np.asarray(volume.GetSize()) - 1) / 2).tolist()))
    # Gate's input header can use identity direction. The cached transport
    # origin remains native, so construct its centre in the native direction.
    extent = np.asarray(transport.GetSize()) * transport.GetSpacing()
    half_grid = (extent - transport.GetSpacing()) / 2
    native_centre = np.asarray(transport.GetOrigin()) + direction @ half_grid
    offset = direction.T @ (native_centre - centre(image))
    assembly = np.asarray(plan['ct_center_mm']) + rotation @ offset
    lower, upper = transformed_bounds(assembly, rotation, extent)
    shift = np.array([0., 0., phase_z + gap - lower[2]])
    plan.update(ct_center_mm=(assembly + shift).tolist(),
                ct_world_bounds_mm=[(lower + shift).tolist(), (upper + shift).tolist()],
                clearance_mm=float(gap), clearance_reference='Upstream face of the egg and enclosure transport box')
    if 'calculation_zone_box_clearance_mm' in plan:
        plan['calculation_zone_box_clearance_mm'] += float(shift[2])
    if 'body_entry_world_mm' in plan:
        body_entry = np.asarray(plan['body_entry_world_mm']) + shift
        plan['body_entry_world_mm'] = body_entry.tolist()
        plan['body_entry_gap_mm'] = float(body_entry[2] - phase_z)
    return offset
