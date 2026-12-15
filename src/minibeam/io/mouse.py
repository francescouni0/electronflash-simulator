"""Prepare user-supplied mouse CTs without changing their physical frame."""
import json
from pathlib import Path

import numpy as np
import SimpleITK as sitk
from scipy import ndimage

from minibeam.simulation.ct_resources import grid_geometry, transport_image
from minibeam.simulation.ct_geometry import mask_properties


def select_slices(image, first, last):
    """Inclusive, one-based native image-Z slices, in loaded physical order."""
    if image.GetDimension() != 3 or image.GetNumberOfComponentsPerPixel() != 1:
        raise ValueError('Mouse CT must be a scalar 3D image')
    if (not isinstance(first, (int, np.integer)) or not isinstance(last, (int, np.integer))
            or not 1 <= first <= last <= image.GetSize()[2]):
        raise ValueError(f'Select slices within 1–{image.GetSize()[2]}, first ≤ last')
    first, last = int(first), int(last)
    size = list(image.GetSize()); size[2] = last-first+1
    cropped = sitk.RegionOfInterest(image, size, [0, 0, first-1])
    return cropped, dict(first_slice=first, last_slice=last, index_base=1, inclusive=True,
                         axis='native image Z; loaded physical order, not DICOM InstanceNumber',
                         source_size_xyz=list(image.GetSize()), index_xyz=[0, 0, first-1], size_xyz=size)


def segment_body(image, spacing_mm=.23, threshold_hu=-350., opening_mm=1., max_voxels=4_000_000):
    """Draft Body: the existing mouse threshold/core/recovery method, memory bounded."""
    if (not np.isfinite([spacing_mm, threshold_hu, opening_mm]).all() or spacing_mm <= 0
            or opening_mm < 0 or max_voxels < 1):
        raise ValueError('Body segmentation requires finite settings, positive spacing and a voxel budget')
    requested = float(spacing_mm)
    grid = grid_geometry(image, [requested]*3)
    while grid['voxels'] > max_voxels:
        requested *= max(1.05, (grid['voxels']/max_voxels)**(1/3))
        grid = grid_geometry(image, [requested]*3)
    coarse, grid = transport_image(image, [requested]*3)
    values = sitk.GetArrayViewFromImage(coarse)
    spacing = np.asarray(coarse.GetSpacing())[::-1]
    core = ndimage.distance_transform_edt(values > threshold_hu, sampling=spacing) > opening_mm
    labels, _ = ndimage.label(core)
    counts = np.bincount(labels.ravel()); counts[0] = 0
    if not counts.any():
        raise ValueError('Body segmentation found no tissue core; adjust the threshold or cradle separation')
    body = ndimage.distance_transform_edt(labels != counts.argmax(), sampling=spacing) <= opening_mm
    body &= values > -600
    for plane in body:
        plane[:] = ndimage.binary_fill_holes(plane)
    mask = sitk.GetImageFromArray(body.astype(np.uint8)); mask.CopyInformation(coarse)
    operation = sitk.ResampleImageFilter()
    operation.SetReferenceImage(image); operation.SetInterpolator(sitk.sitkNearestNeighbor)
    operation.SetOutputPixelType(sitk.sitkUInt8); operation.SetNumberOfWorkUnits(1)
    mask = operation.Execute(mask)
    return mask, dict(status='automatic draft; inspect Body overlay before transport',
        method='HU threshold; distance erosion; largest connected core; distance recovery; axial hole filling; nearest-neighbour return to native CT',
        threshold_hu=float(threshold_hu), recovery_threshold_hu=-600, opening_mm=float(opening_mm),
        segmentation_spacing_mm=grid['spacing_mm'], segmentation_voxels=grid['voxels'],
        max_segmentation_voxels=int(max_voxels))


def prepare_interval(image, first, last, threshold_hu=-350., opening_mm=1.):
    cropped, interval = select_slices(image, first, last)
    body, segmentation = segment_body(cropped, threshold_hu=threshold_hu, opening_mm=opening_mm)
    properties = mask_properties(cropped, body, 'Body')
    count = int(np.count_nonzero(sitk.GetArrayViewFromImage(body)))
    properties.update(voxel_count=count, volume_mm3=float(count*np.prod(body.GetSpacing())))
    return cropped, body, dict(slice_interval=interval, body_segmentation=segmentation,
                               body_properties=properties)


def save_mouse_bundle(image, body, preparation, source, output):
    """Write a new CT/Body bundle; never overwrite source scans or an existing bundle."""
    output = Path(output).expanduser().resolve()
    output.mkdir(parents=True, exist_ok=False)
    structures = output/'structures'; structures.mkdir()
    sitk.WriteImage(image, str(output/'ct.nii.gz'), useCompression=True)
    sitk.WriteImage(body, str(structures/'001_BODY.nii.gz'), useCompression=True)
    manifest = dict(schema_version=1, structures=[dict(name='BODY', number=1,
        path='001_BODY.nii.gz', color='#22c55e', **preparation['body_properties'])],
        body_segmentation=preparation['body_segmentation'])
    (structures/'structures.json').write_text(json.dumps(manifest, indent=2)+'\n')
    report = dict(schema_version=1, ct='ct.nii.gz', body_mask='structures/001_BODY.nii.gz',
                  structures='structures/structures.json', source=source, **preparation,
                  calculation_policy='Existing Body bounding box plus chosen margin; CT tissue retained inside box')
    (output/'mouse.json').write_text(json.dumps(report, indent=2)+'\n')
    return output


def planning_values(values, output, body_centroid=None):
    """Replace anatomy and stale target coordinates, preserving beam and grid settings."""
    output = Path(output).resolve()
    return dict(values, **{'ct':str(output/'ct.nii.gz'), 'ct-series-id':'',
        'body-mask':str(output/'structures/001_BODY.nii.gz'),
        'structures':str(output/'structures/structures.json'), 'target-mask':'',
        'beam-target-mm':'' if body_centroid is None else ' '.join(f'{v:.10g}' for v in body_centroid),
        'ct-center-mm':'', 'ct-positioning':'mouse',
        'ct-region':'body', 'ct-region-mm':'', 'ct-exterior-air':'body', 'ct-air-keep-mask':''})
