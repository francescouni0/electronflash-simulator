"""Bundle one explicitly selected CT series and RTSTRUCT without identifying headers."""
import argparse
from copy import deepcopy
import json
from pathlib import Path
import re

import pydicom
from pydicom.dataset import FileDataset,FileMetaDataset,Dataset
from pydicom.sequence import Sequence
from pydicom.uid import generate_uid,ExplicitVRLittleEndian
import SimpleITK as sitk

from minibeam.io.ct import load_ct
from minibeam.io.structures import convert_rtstruct
from minibeam.io.runs import fingerprint


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dicom',type=Path,required=True)
    parser.add_argument('--series-id')
    parser.add_argument('--rtstruct',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--case-name',required=True)
    parser.add_argument('--body-name',default='BODY')
    parser.add_argument('--target-name',default='PTV')
    args=parser.parse_args()
    if not re.fullmatch(r'[A-Za-z0-9_-]+',args.case_name):raise ValueError('Use a simple research case name')
    if args.output.exists():raise FileExistsError('Choose a fresh patient output directory')
    _,source=load_ct(args.dicom,args.series_id)
    if source['format']!='DICOM series':raise ValueError('Select a CT DICOM directory')
    rt=pydicom.dcmread(args.rtstruct)
    if rt.get('Modality')!='RTSTRUCT':raise ValueError('The structure file must be RTSTRUCT')
    uid_map={}
    def replace_uids(dataset):
        for element in dataset:
            if element.VR=='SQ':
                for item in element.value:replace_uids(item)
            elif element.VR=='UI' and 'ClassUID' not in element.keyword and element.keyword!='TransferSyntaxUID':
                def replacement(value):return uid_map.setdefault(str(value),generate_uid()) if value else value
                element.value=[replacement(v) for v in element.value] if element.VM>1 else replacement(element.value)
    def clean_dataset(original,keywords):
        meta=FileMetaDataset();meta.TransferSyntaxUID=ExplicitVRLittleEndian
        clean=FileDataset(None,{},file_meta=meta,preamble=b'\0'*128)
        for keyword in keywords:
            if keyword in original:clean.add(deepcopy(original.data_element(keyword)))
        clean.SOPClassUID=original.SOPClassUID;clean.SOPInstanceUID=original.SOPInstanceUID
        replace_uids(clean)
        clean.PatientName=args.case_name;clean.PatientID=args.case_name
        clean.PatientBirthDate='';clean.PatientSex='';clean.StudyDate='';clean.StudyTime=''
        clean.AccessionNumber='';clean.ReferringPhysicianName=''
        clean.StudyID=args.case_name;clean.PatientIdentityRemoved='YES'
        clean.DeidentificationMethod='Research copy; rebuilt headers; remapped UIDs'
        meta.MediaStorageSOPClassUID=clean.SOPClassUID;meta.MediaStorageSOPInstanceUID=clean.SOPInstanceUID
        return clean
    ct_dir=args.output/'dicom/ct';ct_dir.mkdir(parents=True)
    keywords=('StudyInstanceUID','SeriesInstanceUID','FrameOfReferenceUID','Modality','ImageType',
        'SeriesNumber','InstanceNumber','PatientPosition','ImagePositionPatient','ImageOrientationPatient',
        'PixelSpacing','SliceThickness','SpacingBetweenSlices','Rows','Columns','SamplesPerPixel',
        'PhotometricInterpretation','PixelRepresentation','BitsAllocated','BitsStored','HighBit',
        'RescaleSlope','RescaleIntercept','RescaleType','PixelPaddingValue','PixelPaddingRangeLimit',
        'KVP','ConvolutionKernel','WindowCenter','WindowWidth')
    for i,item in enumerate(source['files']):
        original=pydicom.dcmread(item['path'])
        if int(original.get('NumberOfFrames',1))!=1:raise ValueError('This bundle tool supports classic single-frame CT slices')
        if str(original.get('BurnedInAnnotation','NO')).upper()=='YES':raise ValueError('CT declares burned-in annotation; review the images before bundling')
        clean=clean_dataset(original,keywords);pixels=original.pixel_array
        clean.PixelData=pixels.astype(pixels.dtype.newbyteorder('<'),copy=False).tobytes()
        clean.SeriesDescription=args.case_name+' research CT';clean.BurnedInAnnotation='NO'
        pydicom.dcmwrite(ct_dir/f'{i+1:04d}.dcm',clean,write_like_original=False)
    rt_clean=clean_dataset(rt,('StudyInstanceUID','SeriesInstanceUID','Modality','SeriesNumber',
        'ReferencedFrameOfReferenceSequence','StructureSetROISequence','ROIContourSequence'))
    rt_clean.StructureSetLabel=args.case_name;rt_clean.StructureSetName=args.case_name+' structures'
    rt_clean.StructureSetDate='';rt_clean.StructureSetTime=''
    observations=[]
    for item in rt.get('RTROIObservationsSequence',[]):
        observation=Dataset()
        for keyword in ('ObservationNumber','ReferencedROINumber','ROIObservationLabel','RTROIInterpretedType'):
            if keyword in item:observation.add(deepcopy(item.data_element(keyword)))
        observation.ROIInterpreter='';observations.append(observation)
    rt_clean.RTROIObservationsSequence=Sequence(observations)
    rt_path=args.output/'dicom/structures.dcm'
    pydicom.dcmwrite(rt_path,rt_clean,write_like_original=False)
    image,prepared=load_ct(ct_dir)
    volume=sitk.GetImageFromArray(sitk.GetArrayViewFromImage(image));volume.CopyInformation(image)
    sitk.WriteImage(volume,str(args.output/'ct.nii.gz'),useCompression=True)
    manifest=convert_rtstruct(rt_path,image,args.output/'structures')
    structure_report=json.loads(manifest.read_text());structure_report['source']['path']='../dicom/structures.dcm'
    manifest.write_text(json.dumps(structure_report,indent=2)+'\n')
    entries=structure_report['structures']
    by_name={entry['name']:entry for entry in entries}
    for name in (args.body_name,args.target_name):
        if name not in by_name or not by_name[name]['voxel_count'] or by_name[name]['clipped_contours']:
            raise ValueError(f'{name}: required body/target must have a nonempty, unclipped mask')
    metadata=dict(schema_version=1,case=args.case_name,ct='ct.nii.gz',dicom_directory='dicom/ct',
        ct_series_id=prepared['series_id'],frame_of_reference_uid=prepared['frame_uid'],structures='structures/structures.json',rtstruct='dicom/structures.dcm',
        body_mask='structures/'+by_name[args.body_name]['path'],target_mask='structures/'+by_name[args.target_name]['path'],
        default_body=args.body_name,default_target=args.target_name,slices=prepared['slices'],
        anonymization='Whitelisted DICOM fields, research identifier, regenerated linked UIDs; volume and masks retain only physical geometry/pixels',
        provenance=f'User-selected {args.case_name} research copy from local archive; original patient database remains ignored')
    (args.output/'patient.json').write_text(json.dumps(metadata,indent=2)+'\n')
    files=[fingerprint(p) for p in sorted(args.output.rglob('*')) if p.is_file()]
    for item in files:item['path']=str(Path(item['path']).relative_to(args.output.resolve()))
    (args.output/'manifest.json').write_text(json.dumps(dict(schema_version=1,records=files),indent=2)+'\n')
    print(json.dumps(dict(case=args.case_name,slices=prepared['slices'],structures=len(entries),output=str(args.output)),indent=2))


if __name__=='__main__':main()
