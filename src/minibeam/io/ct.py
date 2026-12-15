#!/usr/bin/env python3
"""Convert a DICOM CT or crop an existing CT while preserving image geometry."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import SimpleITK as sitk


# The Schneider tables shipped with OpenGATE span this useful HU range. Values
# outside it would otherwise silently fall back to the ImageVolume base material.
DEFAULT_HU_RANGE = (-1000, 3000)


def dicom_series(folder):
    """Discover CT series recursively; filenames and directory order have no meaning."""
    import pydicom
    groups={}
    tags=['Modality','SeriesInstanceUID','SeriesDescription','ImagePositionPatient',
          'ImageOrientationPatient','PixelSpacing','Rows','Columns','NumberOfFrames','FrameOfReferenceUID','SOPInstanceUID']
    for path in sorted(Path(folder).rglob('*')):
        if not path.is_file():continue
        try:header=pydicom.dcmread(path,stop_before_pixels=True,specific_tags=tags)
        except (pydicom.errors.InvalidDicomError, OSError):continue
        if header.get('Modality')!='CT':continue
        uid=str(header.SeriesInstanceUID)
        groups.setdefault(uid,[]).append((path,header))
    result=[]
    for uid,items in groups.items():
        first=items[0][1]
        required=('ImageOrientationPatient','ImagePositionPatient','PixelSpacing','Rows','Columns')
        if any(any(keyword not in h for keyword in required) for _,h in items):raise ValueError('CT slices are missing physical geometry tags')
        if len(items)>1 and any(int(h.get('NumberOfFrames',1))!=1 for _,h in items):
            raise ValueError('Multiple enhanced multi-frame CT files need an explicit volume conversion')
        orientation=np.asarray(first.ImageOrientationPatient,dtype=float)
        normal=np.cross(orientation[:3],orientation[3:])
        if not np.isclose(np.linalg.norm(normal),1,atol=1e-5):raise ValueError('Invalid CT slice orientation')
        for _,header in items:
            if (str(header.get('FrameOfReferenceUID',''))!=str(first.get('FrameOfReferenceUID',''))
                    or not np.allclose(header.ImageOrientationPatient,orientation,rtol=0,atol=1e-5)
                    or (header.Rows,header.Columns)!=(first.Rows,first.Columns)
                    or not np.allclose(header.PixelSpacing,first.PixelSpacing,rtol=0,atol=1e-5)):
                raise ValueError('A CT series contains inconsistent orientation, dimensions or pixel spacing')
        items.sort(key=lambda item:float(np.dot(item[1].ImagePositionPatient,normal)))
        positions=np.array([np.asarray(h.ImagePositionPatient,dtype=float) for _,h in items])
        distances=positions@normal
        if len(items)>1:
            gaps=np.diff(distances)
            if np.any(gaps<=1e-4) or not np.allclose(gaps,np.median(gaps),rtol=1e-3,atol=.01):
                raise ValueError('CT slices have duplicate positions or irregular/missing slice spacing')
            displacement=np.diff(positions,axis=0)
            if not np.allclose(displacement,gaps[:,None]*normal,rtol=1e-3,atol=.01):
                raise ValueError('Tilted CT stacks require physical resampling before voxel transport')
        result.append(dict(uid=uid,description=str(first.get('SeriesDescription','CT')),
            files=[str(p.resolve()) for p,_ in items],slices=len(items),frame_uid=str(first.get('FrameOfReferenceUID','')),
            sop_instance_uids=[str(h.SOPInstanceUID) for _,h in items]))
    return sorted(result,key=lambda item:item['uid'])


def load_ct(path, series_id=None):
    """Return an image and input provenance for a volume or one selected DICOM series."""
    from .runs import fingerprint
    path=Path(path).expanduser().resolve()
    if path.is_dir():
        series=dicom_series(path)
        if not series:raise ValueError('No CT DICOM series found in this folder')
        if series_id is None and len(series)!=1:
            raise ValueError('Multiple CT series found; select a series explicitly: '+', '.join(s['uid'] for s in series))
        selected=next((s for s in series if series_id is None or s['uid']==series_id),None)
        if selected is None:raise ValueError('Selected CT series is not present in this folder')
        reader=sitk.ImageSeriesReader();reader.SetFileNames(selected['files']);image=reader.Execute()
        if selected['frame_uid']:image.SetMetaData('DICOMFrameOfReferenceUID',selected['frame_uid'])
        report=dict(format='DICOM series',path=str(path),series_id=selected['uid'],slices=selected['slices'],frame_uid=selected['frame_uid'],
            ordering='ImagePositionPatient projected onto slice normal',files=[fingerprint(p) for p in selected['files']])
    else:
        if series_id:raise ValueError('A DICOM series ID applies to a directory, not a volume file')
        image=sitk.ReadImage(str(path));report=dict(format='volume image',**fingerprint(path))
        case_path=path.parent/'patient.json'
        if case_path.is_file():
            case=json.loads(case_path.read_text())
            if (case_path.parent/case.get('ct','')).resolve()==path and case.get('frame_of_reference_uid'):
                image.SetMetaData('DICOMFrameOfReferenceUID',case['frame_of_reference_uid'])
                report['frame_uid']=case['frame_of_reference_uid']
    if image.GetDimension()!=3 or min(image.GetSize())<1:raise ValueError('CT must be a nonempty 3D volume')
    return image,report


def read_ct(path, series_id=None):
    return load_ct(path,series_id)[0]


def print_image_info(image: sitk.Image, output: Path) -> None:
    array = sitk.GetArrayViewFromImage(image)
    print(f"Output: {output}")
    print(f"Size (x, y, z): {image.GetSize()}")
    print(f"Spacing (mm): {image.GetSpacing()}")
    print(f"Origin (mm): {image.GetOrigin()}")
    print(f"Direction: {image.GetDirection()}")
    print(f"HU range: {int(array.min())} to {int(array.max())}")


def clamp_hu(
    image: sitk.Image, hu_min: int = DEFAULT_HU_RANGE[0], hu_max: int = DEFAULT_HU_RANGE[1]
) -> sitk.Image:
    """Clamp to the material-table domain and store signed 16-bit HU."""
    return sitk.Clamp(
        image,
        lowerBound=hu_min,
        upperBound=hu_max,
        outputPixelType=sitk.sitkInt16,
    )


def convert_dicom_to_mhd(
    dicom_folder: Path,
    output: Path,
    hu_min: int = DEFAULT_HU_RANGE[0],
    hu_max: int = DEFAULT_HU_RANGE[1],
    series_id: str | None = None,
) -> None:
    # GDCM applies each slice's RescaleSlope/Intercept before optional clamping.
    image = clamp_hu(read_ct(dicom_folder,series_id), hu_min, hu_max)
    output.parent.mkdir(parents=True, exist_ok=True)
    sitk.WriteImage(image, str(output), useCompression=False)
    print_image_info(image, output)


def crop_mhd(
    input_image: Path,
    output: Path,
    index: tuple[int, int, int],
    size: tuple[int, int, int],
    hu_min: int = DEFAULT_HU_RANGE[0],
    hu_max: int = DEFAULT_HU_RANGE[1],
) -> None:
    image = sitk.ReadImage(str(input_image))
    image_size = np.asarray(image.GetSize(), dtype=int)
    index_array = np.asarray(index, dtype=int)
    size_array = np.asarray(size, dtype=int)

    if np.any(index_array < 0) or np.any(size_array <= 0):
        raise ValueError(f"Invalid crop index={index}, size={size}")
    if np.any(index_array + size_array > image_size):
        raise ValueError(
            f"Crop index={index}, size={size} exceeds image size "
            f"{tuple(image_size)}"
        )

    cropped = sitk.RegionOfInterest(
        image, size=[int(v) for v in size], index=[int(v) for v in index]
    )
    cropped = clamp_hu(cropped, hu_min, hu_max)
    output.parent.mkdir(parents=True, exist_ok=True)
    sitk.WriteImage(cropped, str(output), useCompression=False)
    print_image_info(cropped, output)


def parse_triplet(values: list[int], name: str) -> tuple[int, int, int]:
    if len(values) != 3:
        raise argparse.ArgumentTypeError(f"{name} requires exactly three integers")
    return tuple(values)


def add_arguments(parser):
    subparsers = parser.add_subparsers(dest="command", required=True)

    dicom = subparsers.add_parser("dicom", help="convert a DICOM folder to MHD")
    dicom.add_argument("--series-id")
    dicom.add_argument("input", type=Path)
    dicom.add_argument("output", type=Path)

    structures=subparsers.add_parser('rtstruct',help='convert DICOM RTSTRUCT contours to CT-aligned masks')
    structures.add_argument('input',type=Path)
    structures.add_argument('output',type=Path)
    structures.add_argument('--ct',type=Path,required=True)
    structures.add_argument('--series-id')

    crop = subparsers.add_parser("crop", help="crop an existing CT image")
    crop.add_argument("input", type=Path)
    crop.add_argument("output", type=Path)
    crop.add_argument(
        "--index",
        nargs=3,
        type=int,
        required=True,
        metavar=("X", "Y", "Z"),
    )
    crop.add_argument(
        "--size",
        nargs=3,
        type=int,
        required=True,
        metavar=("NX", "NY", "NZ"),
    )

    for subparser in (dicom, crop):
        subparser.add_argument("--hu-min", type=int, default=DEFAULT_HU_RANGE[0])
        subparser.add_argument("--hu-max", type=int, default=DEFAULT_HU_RANGE[1])



def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    add_arguments(parser)
    return parser.parse_args()


def main(args=None) -> None:
    args = parse_args() if args is None else args
    if args.command=='rtstruct':
        from .structures import convert_rtstruct
        print(convert_rtstruct(args.input,read_ct(args.ct,args.series_id),args.output))
        return
    if args.hu_min >= args.hu_max:
        raise ValueError("--hu-min must be smaller than --hu-max")

    if args.command == "dicom":
        convert_dicom_to_mhd(args.input, args.output, args.hu_min, args.hu_max, args.series_id)
    else:
        crop_mhd(
            args.input,
            args.output,
            parse_triplet(args.index, "--index"),
            parse_triplet(args.size, "--size"),
            args.hu_min,
            args.hu_max,
        )


if __name__ == "__main__":
    main()
