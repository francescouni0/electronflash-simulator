"""Physical-coordinate RTSTRUCT conversion and aligned structure manifests."""
import json
from pathlib import Path
import re

import numpy as np
import SimpleITK as sitk
from matplotlib.path import Path as PolygonPath

from .runs import fingerprint
from minibeam.simulation.ct_geometry import aligned_mask

PALETTE=('#22c55e','#f97316','#e879f9','#38bdf8','#facc15','#fb7185','#a78bfa','#2dd4bf')
IMAGE_SUFFIXES=('.nii.gz','.nii','.mha','.mhd','.nrrd','.nhdr')


def mask_name(path):
    name=Path(path).name
    return next((name[:-len(s)] for s in IMAGE_SUFFIXES if name.lower().endswith(s)),name)


def structure_definitions(path):
    """List all explicit manifest entries or mask files in a selected directory."""
    path=Path(path).expanduser().resolve()
    if path.is_dir() and (path/'structures.json').is_file():path=path/'structures.json'
    if path.is_file() and path.suffix.lower()=='.json':
        data=json.loads(path.read_text());entries=[]
        if not isinstance(data.get('structures'),list):raise ValueError('Structure manifest must contain a structures list')
        for i,item in enumerate(data['structures']):
            mask = item.get('mask') if isinstance(item, dict) else None
            mask_path = (item.get('path') or (mask.get('path') if isinstance(mask, dict) else None)) if isinstance(item, dict) else None
            if not mask_path or not item.get('name'):raise ValueError('Each structure needs a name and mask path')
            entry=dict(item);entry['path']=str((path.parent/mask_path).resolve())
            entry.setdefault('color',PALETTE[i%len(PALETTE)]);entries.append(entry)
    elif path.is_dir():
        files=sorted(p for p in path.iterdir() if p.is_file() and str(p).lower().endswith(IMAGE_SUFFIXES))
        entries=[dict(name=mask_name(p),path=str(p),color=PALETTE[i%len(PALETTE)]) for i,p in enumerate(files)]
    else:raise ValueError('Select structures.json or a directory of aligned masks; import RTSTRUCT to masks first')
    names=[item['name'] for item in entries]
    if not names or len(names)!=len(set(names)):raise ValueError('Structures need nonempty, unique names')
    for item in entries:
        if not Path(item['path']).is_file():raise FileNotFoundError(item['path'])
    return entries


def read_structure(entry, ct):
    mask=sitk.ReadImage(str(entry['path']))
    aligned_mask(ct,mask,entry['name'])
    return sitk.Cast(mask>0,sitk.sitkUInt8)


def convert_rtstruct(path, ct, output):
    """Rasterize planar contours on the selected CT grid without flips or resizing."""
    import pydicom
    from matplotlib.colors import to_hex
    dataset=pydicom.dcmread(path)
    if dataset.get('Modality')!='RTSTRUCT':raise ValueError('Select a DICOM RTSTRUCT file')
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    if (output/'structures.json').exists():raise FileExistsError('Choose a fresh structure import directory')
    names={int(roi.ROINumber):str(roi.ROIName) for roi in dataset.StructureSetROISequence}
    roi_frames={int(roi.ROINumber):str(roi.get('ReferencedFrameOfReferenceUID','')) for roi in dataset.StructureSetROISequence}
    frame=ct.GetMetaData('DICOMFrameOfReferenceUID') if ct.HasMetaDataKey('DICOMFrameOfReferenceUID') else None
    size=np.asarray(ct.GetSize());spacing=np.asarray(ct.GetSpacing());origin=np.asarray(ct.GetOrigin())
    direction=np.asarray(ct.GetDirection()).reshape(3,3);entries=[]
    for index,roi in enumerate(dataset.ROIContourSequence):
        number=int(roi.ReferencedROINumber)
        if number not in names:raise ValueError('RTSTRUCT contour references an undefined ROI')
        if frame and roi_frames[number] and roi_frames[number]!=frame:
            raise ValueError('RTSTRUCT and CT FrameOfReferenceUID do not match')
        mask=np.zeros(tuple(size[::-1]),dtype=np.uint8);clipped=0
        contours=list(roi.get('ContourSequence',[]));types={str(c.ContourGeometricType) for c in contours}
        if not types.issubset({'CLOSED_PLANAR','CLOSEDPLANAR_XOR'}) or len(types)>1:
            raise ValueError(f'{names[number]}: only consistent closed planar / XOR contours are supported')
        for contour in contours:
            points=np.asarray(contour.ContourData,dtype=float).reshape(-1,3)
            if len(points)<3 or not np.isfinite(points).all():raise ValueError('A contour needs three or more finite points')
            positions=((points-origin)@direction)/spacing
            k=int(round(float(positions[:,2].mean())))
            if np.max(np.abs(positions[:,2]-k))>.05:
                raise ValueError(f'{names[number]}: contour is not aligned with a CT slice')
            outside=np.any(positions<-.5) or np.any(positions>size-.5)
            if outside:clipped+=1
            if not 0<=k<size[2]:continue
            lo=np.maximum(0,np.floor(positions[:,:2].min(axis=0)).astype(int))
            hi=np.minimum(size[:2],np.ceil(positions[:,:2].max(axis=0)).astype(int)+1)
            if np.any(hi<=lo):continue
            xx,yy=np.meshgrid(np.arange(lo[0],hi[0]),np.arange(lo[1],hi[1]))
            polygon=PolygonPath(positions[:,:2])
            inside=polygon.contains_points(np.column_stack((xx.ravel(),yy.ravel())),radius=1e-7).reshape(xx.shape)
            region=mask[k,lo[1]:hi[1],lo[0]:hi[0]]
            if str(contour.ContourGeometricType)=='CLOSEDPLANAR_XOR':region^=inside.astype(np.uint8)
            else:region|=inside.astype(np.uint8)
        safe=re.sub(r'[^A-Za-z0-9_-]+','_',names[number]).strip('_') or f'roi{number}'
        filename=f'{number:03d}_{safe}.nii.gz'
        image=sitk.GetImageFromArray(mask);image.CopyInformation(ct)
        sitk.WriteImage(image,str(output/filename),useCompression=True)
        color=to_hex(np.clip(np.asarray(roi.get('ROIDisplayColor',[56,189,248]),dtype=float)/255,0,1))
        entries.append(dict(name=names[number],number=number,path=filename,color=color,
            voxel_count=int(np.count_nonzero(mask)),contours=len(contours),clipped_contours=clipped))
    report=dict(schema_version=1,source=fingerprint(path),frame_check='matched' if frame else 'CT frame UID unavailable; physical coordinates only',
        conversion='Physical LPS points to CT continuous indices; voxel-centre polygon fill; CLOSED_PLANAR union / CLOSEDPLANAR_XOR parity',
        ct_geometry=dict(size=list(ct.GetSize()),spacing_mm=list(ct.GetSpacing()),origin_mm=list(ct.GetOrigin()),direction=list(ct.GetDirection())),structures=entries)
    (output/'structures.json').write_text(json.dumps(report,indent=2)+'\n')
    return output/'structures.json'
