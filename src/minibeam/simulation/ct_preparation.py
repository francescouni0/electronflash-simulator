"""Shared read-only CT preparation, independent of beam placement and histories."""
from contextlib import contextmanager
import errno
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import shlex
import uuid

import numpy as np
import scipy
import SimpleITK as sitk

from minibeam.io.phase_space_cache import identity, implementation, read_json, write_json
from minibeam.io.ct import load_ct
from .ct_resources import calculation_zone, transport_image
from .ct_geometry import aligned_mask


DEFAULT_CACHE = Path(__file__).resolve().parents[3]/'data/local/ct-cache'
AIR_TAG = -32768.
AIR_MATERIAL_ROW = [AIR_TAG-.5, AIR_TAG+.5, 'G4_AIR']


def source_files(path):
    """Include detached pixels, and DICOM additions/removals, in invalidation."""
    path = Path(path).expanduser().resolve()
    if path.is_dir():
        return sorted(p for p in path.rglob('*') if p.is_file())
    files = [path]
    if path.suffix.lower() in ('.mhd', '.nhdr', '.nrrd'):
        with path.open('rb') as stream:
            for _ in range(1000):
                line = stream.readline()
                if not line.strip():
                    break
                text = line.decode('utf-8', errors='replace').strip()
                separator = '=' if path.suffix.lower()=='.mhd' else ':'
                key, found, value = text.partition(separator)
                if found and key.strip().lower() in ('elementdatafile', 'data file'):
                    value = value.strip().strip('"')
                    if value.upper() == 'LOCAL':
                        break
                    if value.upper().startswith('LIST'):
                        files.extend((path.parent/line.decode('utf-8').strip().strip('"')).resolve()
                                     for line in stream if line.strip() and not line.lstrip().startswith(b'#'))
                    elif '%' in value and len(shlex.split(value)) == 4:
                        pattern, first, last, step = shlex.split(value)
                        first, last, step = int(first), int(last), int(step)
                        files.extend((path.parent/(pattern % i)).resolve()
                                     for i in range(first, last+(1 if step>0 else -1), step))
                    else:
                        files.append((path.parent/value).resolve())
                    break
    return files


def input_identity(path):
    return [identity(p) for p in source_files(path)] if path else None


def cache_root():
    return Path(os.environ.get('EFSIM_CT_CACHE', DEFAULT_CACHE)).expanduser().resolve()


def artifact_identity(path):
    # Adding a read-only hard link changes ctime, not the artifact's contents.
    return [identity(p, include_ctime=False) for p in source_files(path)]


def sync_file(path):
    with Path(path).open('rb') as stream:
        os.fsync(stream.fileno())


def sync_directory(path):
    descriptor = os.open(path, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


@contextmanager
def cached_entry(kind, inputs, build):
    """One builder per key; interrupted entries are never published as complete."""
    root = cache_root(); root.mkdir(parents=True, exist_ok=True)
    key = hashlib.sha256(json.dumps([kind, inputs], sort_keys=True).encode()).hexdigest()
    folder = root/key
    with (root/(key+'.lock')).open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        saved = read_json(folder/'manifest.json')
        valid = (isinstance(saved, dict) and saved.get('schema_version') == 1
                 and isinstance(saved.get('artifacts'), dict) and bool(saved['artifacts'])
                 and isinstance(saved.get('report'), dict))
        if valid:
            try:
                valid = all(artifact_identity(folder/name)==record for name, record in saved['artifacts'].items())
            except (OSError, KeyError, ValueError):
                valid = False
        hit = bool(valid)
        if not valid:
            if folder.exists():
                folder.rename(root/(key+'.invalid-'+uuid.uuid4().hex[:8]))
            stage = root/(key+'.building-'+uuid.uuid4().hex[:8])
            stage.mkdir()
            try:
                report, names = build(stage)
                # Artifact paths in identities must point at their final names.
                for name in names:
                    for path in source_files(stage/name):
                        path.chmod(0o444)
                        sync_file(path)
                stage.rename(folder)
                saved = dict(schema_version=1, kind=kind, inputs=inputs, report=report,
                             artifacts={name:artifact_identity(folder/name) for name in names})
                write_json(folder/'manifest.json', saved)
                sync_file(folder/'manifest.json')
                sync_directory(folder)
                sync_directory(root)
            finally:
                if stage.exists():
                    shutil.rmtree(stage)
        print(f'CT {kind} cache: {"reuse" if hit else "prepared"} {key[:12]}', flush=True)
        yield folder, saved['report'], dict(key=key, hit=hit, path=str(folder))


def load_cached_ct(path, series_id=None):
    path = Path(path).expanduser().resolve()
    root = cache_root()
    if path.is_dir() and (root == path or path in root.parents):
        raise ValueError('Place EFSIM_CT_CACHE outside the input DICOM directory')
    inputs = dict(source=input_identity(path), series_id=series_id,
                  implementation=implementation(Path(__file__).with_name('ct_preparation.py')),
                  ct_reader=implementation(Path(__file__).parents[1]/'io/ct.py'),
                  itk=sitk.Version_VersionString())
    def build(folder):
        image, report = load_ct(path, series_id)
        voxel_hash = hashlib.sha256(sitk.GetArrayViewFromImage(image)).hexdigest()
        # Geometry is stored by MetaImage; provenance/frame UID live in the
        # manifest. Drop format-specific NIfTI dictionary entries, not pixels.
        for key in image.GetMetaDataKeys():
            image.EraseMetaData(key)
        sitk.WriteImage(image, str(folder/'native.mhd'))
        if input_identity(path) != inputs['source']:
            raise RuntimeError('CT source changed during preparation')
        return dict(ct_input=report, voxel_sha256=voxel_hash), ['native.mhd']
    with cached_entry('native', inputs, build) as (folder, report, info):
        image = sitk.ReadImage(str(folder/'native.mhd'))
        if report['ct_input'].get('frame_uid'):
            image.SetMetaData('DICOMFrameOfReferenceUID', report['ct_input']['frame_uid'])
        if input_identity(path) != inputs['source']:
            raise RuntimeError('CT source changed while loading its prepared image')
        return image, report['ct_input'], report['voxel_sha256'], info


def conservative_protection(mask, output_size):
    """Any native protected cell overlapping a transport cell protects that cell."""
    result = np.asarray(mask, dtype=bool)
    target = np.asarray(output_size, dtype=int)[::-1]
    for axis in np.argsort(np.asarray(result.shape)/target)[::-1]:
        count = result.shape[axis]
        if target[axis] == count:
            continue
        shape = list(result.shape); shape[axis] = int(target[axis])
        reduced = np.empty(shape, dtype=bool)
        for i in range(target[axis]):
            lo = int(np.floor(i*count/target[axis]+1e-10))
            hi = int(np.ceil((i+1)*count/target[axis]-1e-10))
            source = [slice(None)]*3; source[axis] = slice(lo, hi)
            dest = [slice(None)]*3; dest[axis] = i
            reduced[tuple(dest)] = np.any(result[tuple(source)], axis=axis)
        result = reduced
    return result


def exterior_air(image, body, transport, keep=None, support_threshold=-500., support_min_mm3=.05):
    """Protect Body, meaningful dense components and an explicit support/keep mask.

    Isolated high-HU noise is not treated as support. This is a draft material
    classification: inspect the exported masks; foam and missed anatomy can
    require a keep mask. Boundary cells retain their original CT mapping.
    """
    from scipy import ndimage
    aligned_mask(image, body, 'Body')
    if not np.any(sitk.GetArrayViewFromImage(body)):
        raise ValueError('Body exterior-air assignment requires a nonempty Body mask')
    if keep is not None:
        aligned_mask(image, keep, 'Exterior-air keep')
    labels, _ = ndimage.label(sitk.GetArrayViewFromImage(image) >= support_threshold)
    counts = np.bincount(labels.ravel())
    selected = counts*np.prod(image.GetSpacing()) >= support_min_mm3
    selected[0] = False
    protected = selected[labels]
    del labels
    protected |= sitk.GetArrayViewFromImage(body) > 0
    if keep is not None:
        protected |= sitk.GetArrayViewFromImage(keep) > 0
    coarse_protected = conservative_protection(protected, transport.GetSize())
    air = ~coarse_protected
    values = sitk.GetArrayViewFromImage(transport)
    tagged = np.array(values, dtype=np.result_type(values.dtype, np.float32))
    tagged[air] = AIR_TAG
    material_image = sitk.GetImageFromArray(tagged); material_image.CopyInformation(transport)
    air_mask = sitk.GetImageFromArray(air.astype(np.uint8)); air_mask.CopyInformation(transport)
    preserve_mask = sitk.GetImageFromArray(coarse_protected.astype(np.uint8)); preserve_mask.CopyInformation(transport)
    return material_image, air_mask, preserve_mask, dict(
        mode='body', material='G4_AIR', material_tag=AIR_TAG,
        support_threshold_hu=float(support_threshold), support_min_volume_mm3=float(support_min_mm3),
        boundary_policy='Protect any transport cell overlapping a native Body/support/keep voxel',
        air_voxels=int(air.sum()), protected_voxels=int(coarse_protected.sum()),
        status='Draft exterior-air assignment; inspect exported masks, preserve foam/missed anatomy explicitly')


def prepare_ct(args, original, body, native_key, material_tables):
    """Cache cropping, clamping, resampling and material tagging across fields."""
    mode = getattr(args, 'ct_exterior_air', 'off')
    keep_path = getattr(args, 'ct_air_keep_mask', None)
    body_path = getattr(args, 'body_mask', None)
    enclosure_mode = getattr(args, 'ct_egg_enclosure', 'off')
    enclosure_enabled = enclosure_mode != 'off'
    if mode == 'body' and body is None:
        raise ValueError('Body exterior-air assignment requires an aligned Body mask')
    inputs = dict(native_key=native_key, body=input_identity(body_path), keep=input_identity(keep_path),
        region=getattr(args, 'ct_region', 'full'), bounds=getattr(args, 'ct_region_mm', None),
        margin_mm=getattr(args, 'ct_region_margin_mm', 5.),
        transport_spacing=getattr(args, 'ct_voxel_mm', None), calibration=args.ct_calibration,
        density_tolerance=args.density_tolerance_g_cm3, exterior_air=mode,
        support_threshold=getattr(args, 'ct_air_support_hu', -500.),
        support_min_mm3=getattr(args, 'ct_air_support_min_mm3', .05),
        tables={str(p):implementation(p) for p in material_tables},
        code={name:implementation(Path(__file__).with_name(name)) for name in
              ('ct_preparation.py','ct_resources.py','ct_calibration.py','ct_geometry.py')},
        itk=sitk.Version_VersionString(), numpy=np.__version__, scipy=scipy.__version__)
    if enclosure_enabled:
        from . import egg_enclosure
        inputs['enclosure'] = input_identity(egg_enclosure.ENCLOSURE_STL)
        inputs['enclosure_mode'] = enclosure_mode
        inputs['egg_air_cell'] = input_identity(egg_enclosure.AIR_CELL)
        inputs['code']['egg_enclosure.py'] = implementation(Path(egg_enclosure.__file__))

    def verify_inputs():
        if input_identity(body_path) != inputs['body'] or input_identity(keep_path) != inputs['keep']:
            raise RuntimeError('CT masks changed during preparation')
        if enclosure_enabled and (input_identity(egg_enclosure.ENCLOSURE_STL) != inputs['enclosure']
                or input_identity(egg_enclosure.AIR_CELL) != inputs['egg_air_cell']):
            raise RuntimeError('Egg enclosure inputs changed during preparation')

    def build(folder):
        image, zone = calculation_zone(original, inputs['region'], inputs['bounds'], body, inputs['margin_mm'])
        crop_body = sitk.RegionOfInterest(body, zone['size_xyz'], zone['index_xyz']) if body is not None else None
        names = ['crop.mhd', 'transport_hu.mhd', 'gate.mhd']
        sitk.WriteImage(image, str(folder/'crop.mhd'))
        if crop_body is not None:
            sitk.WriteImage(crop_body, str(folder/'body.mhd')); names.append('body.mhd')
        clamped = sum(int(np.count_nonzero((p < -1000) | (p > 3000))) for p in sitk.GetArrayViewFromImage(image))
        if args.ct_calibration == 'egs-ge-provisional':
            image = sitk.Clamp(image, lowerBound=-1000, upperBound=3000)
        transport, grid = transport_image(image, inputs['transport_spacing'])
        sitk.WriteImage(transport, str(folder/'transport_hu.mhd'))
        hu_hash = hashlib.sha256(sitk.GetArrayViewFromImage(transport)).hexdigest()
        material = transport; air_report = dict(mode='off')
        keep = None
        if mode == 'body':
            if keep_path:
                keep = sitk.ReadImage(str(keep_path)); aligned_mask(original, keep, 'Exterior-air keep')
                keep = sitk.RegionOfInterest(keep, zone['size_xyz'], zone['index_xyz'])
            material, air, protected, air_report = exterior_air(
                image, crop_body, transport, keep, inputs['support_threshold'], inputs['support_min_mm3'])
        enclosure = None
        if enclosure_enabled:
            if np.count_nonzero(sitk.GetArrayViewFromImage(crop_body)) != np.count_nonzero(sitk.GetArrayViewFromImage(body)):
                raise ValueError('The acrylic enclosure requires a calculation zone containing the whole egg Body')
            material, masks, region, enclosure = egg_enclosure.add_enclosure(
                original, body, material, crop_body, AIR_TAG, water_fill=enclosure_mode == 'water', keep=keep)
            for name, pixels in masks.items():
                mask = sitk.GetImageFromArray(pixels.astype(np.uint8))
                mask.CopyInformation(material)
                sitk.WriteImage(mask, str(folder/name))
                names.append(name)
            grid.update(anatomy_grid=grid.copy(), size_xyz=list(material.GetSize()),
                        origin_mm=list(material.GetOrigin()), voxels=int(np.prod(material.GetSize())),
                        extent_mm=(np.asarray(material.GetSize()) * material.GetSpacing()).tolist())
            if mode == 'body':
                # Keep the QC masks on the same grid as the mounted assembly.
                outside = (sitk.GetArrayViewFromImage(material) == AIR_TAG).astype(np.uint8)
                retained = np.zeros(outside.shape, dtype=np.uint8)
                retained[region] = sitk.GetArrayViewFromImage(protected)
                for pixels in masks.values():
                    retained[region] &= ~pixels[region]
                air_report.update(air_voxels=int(outside.sum()), protected_voxels=int(retained.sum()))
                air, protected = (sitk.GetImageFromArray(values) for values in (outside, retained))
                air.CopyInformation(material)
                protected.CopyInformation(material)
        if mode == 'body':
            for name, mask in [('exterior_air_mask.mhd', air), ('protected_material_mask.mhd', protected)]:
                sitk.WriteImage(mask, str(folder/name)); names.append(name)
        grid['voxel_sha256'] = hashlib.sha256(sitk.GetArrayViewFromImage(material)).hexdigest()
        if mode == 'body':
            grid.update(transport_hu_sha256=hu_hash, exterior_air=air_report)
        output_frame = None
        if not np.allclose(material.GetDirection(), np.eye(3).ravel(), atol=1e-10):
            output_frame = dict(origin_mm=list(material.GetOrigin()), direction=list(material.GetDirection()))
            material = sitk.Image(material); material.SetDirection(np.eye(3).ravel().tolist())
        sitk.WriteImage(material, str(folder/'gate.mhd'))
        verify_inputs()
        report = dict(zone=zone, transport=grid, clamped_voxels=clamped, output_frame=output_frame)
        if enclosure:
            report['egg_enclosure'] = enclosure
        return report, names
    with cached_entry('transport', inputs, build) as (folder, report, info):
        image = sitk.ReadImage(str(folder/'crop.mhd'))
        cropped_body = sitk.ReadImage(str(folder/'body.mhd')) if body is not None else None
        material = sitk.ReadImage(str(folder/'gate.mhd'))
        verify_inputs()
        return image, cropped_body, material, report, folder, info


def install_image(source, destination):
    """Private run header, shared read-only raw pixels; native jobs may link it too."""
    source, destination = Path(source), Path(destination)
    raw = destination.with_suffix('.raw')
    temporary_raw = raw.with_name(raw.name+'.'+uuid.uuid4().hex+'.tmp')
    try:
        try:
            os.link(source.with_suffix('.raw'), temporary_raw)
        except OSError as error:
            if error.errno != errno.EXDEV:
                raise
            shutil.copyfile(source.with_suffix('.raw'), temporary_raw)
            temporary_raw.chmod(0o444)
        temporary_raw.replace(raw)
    finally:
        temporary_raw.unlink(missing_ok=True)
    header = source.read_text().splitlines()
    header = ['ElementDataFile = '+raw.name if line.partition('=')[0].strip()=='ElementDataFile' else line for line in header]
    temporary = destination.with_suffix('.mhd.tmp')
    temporary.write_text('\n'.join(header)+'\n'); temporary.replace(destination)
