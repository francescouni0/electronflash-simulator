"""Prepare an explicitly selected mouse CT interval and its recentered Mango ROI."""
import argparse
import json
from pathlib import Path

import numpy as np
import pydicom
import SimpleITK as sitk

from minibeam.io.ct import dicom_series
from minibeam.io.runs import fingerprint
from minibeam.io.mouse import segment_body
from minibeam.simulation.ct_geometry import mask_properties


def align_mango_roi(path, image, confirm_recentered=False):
    roi = sitk.ReadImage(str(path))
    if (roi.GetSize() != image.GetSize() or not np.allclose(roi.GetSpacing(), image.GetSpacing(), atol=1e-6, rtol=0)
            or not np.allclose(roi.GetDirection(), image.GetDirection(), atol=1e-6, rtol=0)):
        raise ValueError('Mango ROI indices, spacing and direction must match the selected CT interval')
    old_origin = roi.GetOrigin()
    if not np.allclose(old_origin, image.GetOrigin(), atol=1e-5, rtol=0) and not confirm_recentered:
        raise ValueError('ROI origin differs: confirm the exact cropped/recentered CT interval explicitly')
    if not np.array_equal(np.unique(sitk.GetArrayViewFromImage(roi)), [0,1]):
        raise ValueError('Expected one nonempty binary Mango structure')
    roi.CopyInformation(image)
    return roi, dict(original_roi_origin_mm=list(old_origin), ct_origin_mm=list(image.GetOrigin()),
        translation_mm=(np.asarray(image.GetOrigin())-old_origin).tolist())


def mirror_tumor_left_right(mask):
    """Reflect voxel labels about the CT centre without changing the image frame."""
    direction=np.asarray(mask.GetDirection()).reshape(3,3)
    if not np.allclose(np.abs(direction[:,0]),[1,0,0],rtol=0,atol=1e-6):
        raise ValueError('Left-right index reflection requires the CT X axis to follow physical left-right')
    center=mask.TransformContinuousIndexToPhysicalPoint(((np.asarray(mask.GetSize())-1)/2).tolist())
    mirrored=sitk.GetImageFromArray(sitk.GetArrayViewFromImage(mask)[:,:,::-1])
    mirrored.CopyInformation(mask)
    return mirrored,dict(operation='left-right reflection of tumor only',physical_axis='LPS X',
        plane_x_mm=float(center[0]),interpolation='none; exact voxel-index reversal')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dicom', type=Path, required=True)
    parser.add_argument('--roi', type=Path, required=True)
    parser.add_argument('--tumor-roi', type=Path, help='Optional tumor mask on the same confirmed cropped CT grid')
    parser.add_argument('--mirror-tumor-left-right',action='store_true',help='Explicitly mirror only the tumor about the CT centre; preserve its original aligned mask')
    parser.add_argument('--whole-brain-roi', type=Path, help='Optional whole-brain mask on the same confirmed cropped CT grid')
    parser.add_argument('--series-id')
    parser.add_argument('--first-instance', type=int, required=True)
    parser.add_argument('--last-instance', type=int, required=True)
    parser.add_argument('--name', default='Aree corticali')
    parser.add_argument('--confirm-recentered-roi', action='store_true',
        help='Explicitly confirm that ROI indices refer to this exact CT interval; replace its recentered origin')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.mirror_tumor_left_right and not args.tumor_roi:
        parser.error('--mirror-tumor-left-right requires --tumor-roi')
    if args.output.exists():
        raise FileExistsError('Choose a new mouse bundle folder')
    series = dicom_series(args.dicom)
    selected = [s for s in series if not args.series_id or s['uid'] == args.series_id]
    if len(selected) != 1:
        raise ValueError('Select one explicit CT series')
    by_instance = {}
    for path in selected[0]['files']:
        header = pydicom.dcmread(path, stop_before_pixels=True, specific_tags=['InstanceNumber'])
        number = int(header.InstanceNumber)
        if args.first_instance <= number <= args.last_instance:
            if number in by_instance:
                raise ValueError('Duplicate CT InstanceNumber')
            by_instance[number] = path
    numbers = list(range(args.first_instance, args.last_instance+1))
    if not numbers or set(numbers) != set(by_instance):
        raise ValueError('Selected CT instance interval has missing slices')
    files = [by_instance[i] for i in numbers]
    physical_order = [p for p in selected[0]['files'] if p in set(files)]
    if files != physical_order:
        raise ValueError('Instance interval is not in ascending physical slice order')
    sitk.ProcessObject.SetGlobalDefaultNumberOfThreads(1)
    reader = sitk.ImageSeriesReader(); reader.SetFileNames(files)
    print(f'Loading {len(files)} selected slices', flush=True)
    image = reader.Execute()
    roi, alignment = align_mango_roi(args.roi,image,args.confirm_recentered_roi)
    tumor = tumor_alignment = None
    if args.tumor_roi:
        tumor, tumor_alignment = align_mango_roi(args.tumor_roi,image,args.confirm_recentered_roi)
    brain = brain_alignment = None
    if args.whole_brain_roi:
        brain, brain_alignment = align_mango_roi(args.whole_brain_roi,image,args.confirm_recentered_roi)
    # Keep only image geometry and pixels in the portable volume, not DICOM identifiers.
    clean = sitk.GetImageFromArray(sitk.GetArrayViewFromImage(image)); clean.CopyInformation(image)
    image = clean
    args.output.mkdir(parents=True)
    structures = args.output/'structures'; structures.mkdir()
    sitk.WriteImage(image, str(args.output/'ct.nii.gz'), useCompression=True)
    print('Building automatic Body draft', flush=True)
    body, segmentation = segment_body(image)
    body_path = structures/'001_BODY.nii.gz'; roi_path = structures/'002_Aree_corticali.nii.gz'
    sitk.WriteImage(body,str(body_path),useCompression=True)
    sitk.WriteImage(roi,str(roi_path),useCompression=True)
    outside = sum(int(np.count_nonzero((r>0)&(b==0))) for r,b in zip(sitk.GetArrayViewFromImage(roi),sitk.GetArrayViewFromImage(body)))
    entries = [dict(name='BODY',number=1,path=body_path.name,color='#22c55e',**mask_properties(image,body,'Body')),
               dict(name=args.name,number=2,path=roi_path.name,color='#e879f9',**mask_properties(image,roi,'Cortical ROI'))]
    if tumor is not None:
        transform = None
        if args.mirror_tumor_left_right:
            original=structures/'source/003_Tumore_original.nii.gz';original.parent.mkdir()
            sitk.WriteImage(tumor,str(original),useCompression=True)
            tumor,transform=mirror_tumor_left_right(tumor)
            transform['original_mask']=dict(fingerprint(original),path='source/'+original.name)
        tumor_path=structures/'003_Tumore.nii.gz'
        sitk.WriteImage(tumor,str(tumor_path),useCompression=True)
        entries.append(dict(name='Tumore',number=3,path=tumor_path.name,color='#f97316',
            source=fingerprint(args.tumor_roi),alignment=tumor_alignment,
            voxel_count=int(np.count_nonzero(sitk.GetArrayViewFromImage(tumor))),
            voxels_outside_body=sum(int(np.count_nonzero((t>0)&(b==0))) for t,b in zip(sitk.GetArrayViewFromImage(tumor),sitk.GetArrayViewFromImage(body))),
            **mask_properties(image,tumor,'Tumore')))
        if transform is not None:entries[-1]['transform']=transform
    if brain is not None:
        brain_path=structures/'004_Whole_brain.nii.gz'
        sitk.WriteImage(brain,str(brain_path),useCompression=True)
        entries.append(dict(name='Whole brain',number=4,path=brain_path.name,color='#38bdf8',
            source=fingerprint(args.whole_brain_roi),alignment=brain_alignment,
            voxel_count=int(np.count_nonzero(sitk.GetArrayViewFromImage(brain))),
            voxels_outside_body=sum(int(np.count_nonzero((r>0)&(b==0))) for r,b in zip(sitk.GetArrayViewFromImage(brain),sitk.GetArrayViewFromImage(body))),
            **mask_properties(image,brain,'Whole brain')))
        if tumor is not None:
            entries[-1]['tumor_voxels_outside_brain']=sum(int(np.count_nonzero((t>0)&(b==0)))
                for t,b in zip(sitk.GetArrayViewFromImage(tumor),sitk.GetArrayViewFromImage(brain)))
    report = dict(schema_version=1,structures=entries,body_segmentation=segmentation,
        roi_source=fingerprint(args.roi),roi_alignment=dict(method='Explicit user-confirmed CT instance interval; same indices, spacing and direction; recentered origin replaced',
        first_instance=args.first_instance,last_instance=args.last_instance,**alignment,roi_voxels_outside_body=outside),
        source_slices=[dict(instance=i,**fingerprint(by_instance[i])) for i in numbers])
    (structures/'structures.json').write_text(json.dumps(report,indent=2)+'\n')
    case = dict(schema_version=1,case='Mouse cortical ROI',ct='ct.nii.gz',structures='structures/structures.json',
        body_mask='structures/'+body_path.name,target_mask='structures/'+roi_path.name,
        default_body='BODY',default_target=args.name,ct_instance_interval=[args.first_instance,args.last_instance],
        body_status=segmentation['status'],ct_material_calibration='No mouse scanner calibration supplied; existing mapping remains provisional')
    if tumor is not None:
        case.update(case='Mouse cortical and tumor ROIs',target_mask='structures/003_Tumore.nii.gz',default_target='Tumore')
    (args.output/'patient.json').write_text(json.dumps(case,indent=2)+'\n')
    records = [fingerprint(p) for p in sorted(args.output.rglob('*')) if p.is_file()]
    for r in records:r['path']=str(Path(r['path']).relative_to(args.output.resolve()))
    (args.output/'manifest.json').write_text(json.dumps(dict(schema_version=1,records=records),indent=2)+'\n')
    print(json.dumps(dict(output=str(args.output),size=image.GetSize(),spacing_mm=image.GetSpacing(),roi_voxels_outside_body=outside),indent=2))


if __name__ == '__main__':
    main()
