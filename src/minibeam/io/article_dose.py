"""Physical-coordinate dose inputs for the article analysis and cross-code checks."""
from itertools import chain, islice
from pathlib import Path
import numpy as np
import SimpleITK as sitk


def read_3ddose(path):
    """Read DOSXYZnrc XYZ boundaries (cm), x-fast dose and relative uncertainty.

    The returned image uses the file's axes in mm; it does not imply that those
    axes are registered to a patient. True nonuniform grids cannot be represented
    by a SimpleITK image and are rejected, rather than silently distorted.
    """
    path = Path(path)
    with path.open() as stream:
        tokens = chain.from_iterable(line.split() for line in stream)
        try:
            size = [int(next(tokens)) for _ in range(3)]
            if any(n <= 0 for n in size):
                raise ValueError("Dose dimensions must be positive")
            edges = [np.array([float(v) for v in islice(tokens, n+1)])*10 for n in size]
            if any(len(e) != n+1 for e, n in zip(edges, size)):
                raise ValueError("Truncated dose boundaries")
            steps = [np.diff(e) for e in edges]
            if any(not np.isfinite(e).all() or np.any(d <= 0) for e, d in zip(edges, steps)):
                raise ValueError("Dose boundaries must be finite and increasing")
            spacing = [float((e[-1]-e[0])/n) for e, n in zip(edges, size)]
            if any(not np.allclose(d, s, rtol=1e-4, atol=1e-5) for d, s in zip(steps, spacing)):
                raise ValueError("Nonuniform 3ddose grid: explicitly resample its voxel boundaries before image conversion")
            count = int(np.prod(size))
            dose = np.fromiter((float(v) for v in islice(tokens, count)), dtype=np.float64)
            if dose.size != count or not np.isfinite(dose).all() or np.any(dose < 0):
                raise ValueError("Dose requires the stated number of finite nonnegative values")
            remaining = np.fromiter((float(v) for v in tokens), dtype=np.float64)
            if remaining.size not in (0, count) or not np.isfinite(remaining).all() or np.any(remaining < 0):
                raise ValueError("Relative uncertainty must be absent or contain one finite nonnegative value per voxel")
        except (StopIteration, OverflowError) as error:
            raise ValueError("Truncated or invalid 3ddose input") from error
    image = sitk.GetImageFromArray(dose.reshape(size[::-1]).astype(np.float32))
    image.SetSpacing(spacing)
    image.SetOrigin([float(e[0]+s/2) for e, s in zip(edges, spacing)])
    uncertainty = remaining.reshape(size[::-1]) if remaining.size else None
    report = dict(format="DOSXYZnrc 3ddose", input_length_unit="cm", output_length_unit="mm",
                  array_order="zyx; x fastest", coordinate_frame="file axes; registration must be declared",
                  voxel_edges_mm=[e.tolist() for e in edges],
                  maximum_spacing_roundoff_mm=[float(np.max(np.abs(d-s))) for d, s in zip(steps, spacing)],
                  dose_normalization="as stored; inspect EGSnrc history/fluence metadata before transport comparison",
                  uncertainty="relative statistical uncertainty" if uncertainty is not None else "not supplied")
    return image, uncertainty, report


def resolve(path, base_dir):
    path = Path(path).expanduser()
    return path.resolve() if path.is_absolute() else (Path(base_dir)/path).resolve()


def read_rtdose(path):
    try:
        import pydicom
    except ImportError as error:
        raise ImportError("DICOM dose needs pydicom; install the project's article-analysis extra") from error
    ds = pydicom.dcmread(path)
    if getattr(ds, "Modality", None) != "RTDOSE" or ds.DoseUnits.upper() != "GY":
        raise ValueError("Reference DICOM must be RTDOSE with absolute GY units")
    array = np.asarray(ds.pixel_array, dtype=float)*float(ds.DoseGridScaling)
    if array.ndim == 2:
        array = array[None]
    orientation = np.asarray(ds.ImageOrientationPatient, dtype=float)
    u, v = orientation[:3], orientation[3:]
    normal = np.cross(u, v)
    offsets = np.asarray(ds.GridFrameOffsetVector, dtype=float)
    origin = np.asarray(ds.ImagePositionPatient, dtype=float)
    if offsets.size != array.shape[0] or not np.allclose([np.linalg.norm(u), np.linalg.norm(v), np.dot(u, v)], [1, 1, 0]):
        raise ValueError("Invalid RTDOSE orientation or frame offsets")
    if offsets.size > 1:
        differences = np.diff(offsets)
        if np.any(differences == 0) or not np.allclose(differences, differences[0], rtol=1e-5, atol=1e-5):
            raise ValueError("RTDOSE needs uniformly spaced frames")
        if offsets[0] != 0:
            if not np.allclose(orientation, [1, 0, 0, 0, 1, 0]) or not np.isclose(offsets[0], origin[2]):
                raise ValueError("Unsupported absolute RTDOSE frame-offset convention")
            offsets = offsets-origin[2]
        origin += offsets[0]*normal
        if differences[0] < 0:
            array = array[::-1]
            origin += (offsets[-1]-offsets[0])*normal
        dz = abs(float(differences[0]))
    else:
        dz = float(getattr(ds, "SliceThickness", 0))
        if dz <= 0:
            raise ValueError("Single-frame RTDOSE requires SliceThickness")
        origin += offsets[0]*normal
    image = sitk.GetImageFromArray(array.astype(np.float32))
    image.SetOrigin(origin.tolist())
    image.SetSpacing([float(ds.PixelSpacing[1]), float(ds.PixelSpacing[0]), dz])
    image.SetDirection(np.column_stack([u, v, normal]).ravel().tolist())
    return image


def read_dose(spec, base_dir=Path(".")):
    """Load a dose and apply an explicit rigid source-to-reference physical transform.

    .3ddose requires coordinate_system='LPS'/'RAS' or source_to_reference_mm.
    Image/NIfTI and RTDOSE geometry is respected without dataset-specific flips.
    """
    spec = {"path": str(spec)} if isinstance(spec, (str, Path)) else dict(spec)
    path = resolve(spec["path"], base_dir)
    if not path.is_file():
        raise FileNotFoundError(path)
    if path.suffix.lower() == ".3ddose":
        if "coordinate_system" not in spec and "source_to_reference_mm" not in spec:
            raise ValueError("3ddose axes are not patient registration: declare coordinate_system or source_to_reference_mm")
        image, _, _ = read_3ddose(path)
    elif path.suffix.lower() == ".dcm" or spec.get("format") == "rtdose":
        image = read_rtdose(path)
    else:
        image = sitk.ReadImage(str(path), sitk.sitkFloat32)
    if image.GetDimension() != 3:
        raise ValueError("Dose must be a 3D image")
    image = transform_image(image, spec)
    scale = float(spec.get("scale", 1.))
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError("Explicit dose scale must be finite and positive")
    if scale != 1:
        image = image*scale
    data = sitk.GetArrayViewFromImage(image)
    if not np.isfinite(data).all() or np.any(data < 0):
        raise ValueError("Dose must contain finite nonnegative values")
    return image


def align_dose(image, reference, required_mask=None):
    """Resample in physical space, padding outside source only outside required tissue."""
    support = sitk.Image(image.GetSize(), sitk.sitkUInt8)+1
    support.CopyInformation(image)
    support = sitk.Resample(support, reference, sitk.Transform(), sitk.sitkNearestNeighbor, 0, sitk.sitkUInt8)
    if required_mask is not None and np.any(np.asarray(required_mask, dtype=bool) & (sitk.GetArrayViewFromImage(support) == 0)):
        raise ValueError("Dose coverage misses selected Body voxels; provide the correct registration or scoring extent")
    return sitk.Resample(image, reference, sitk.Transform(), sitk.sitkLinear, 0., sitk.sitkFloat32)


def transform_image(image, specification):
    """Apply a declared source-frame/rigid registration to image geometry only."""
    spec = dict(specification)
    transform = np.asarray(spec.get("source_to_reference_mm", np.eye(4)), dtype=float)
    if (transform.shape != (4, 4) or not np.isfinite(transform).all() or not np.allclose(transform[3], [0, 0, 0, 1])
            or not np.allclose(transform[:3, :3].T@transform[:3, :3], np.eye(3), atol=1e-6)
            or not np.isclose(np.linalg.det(transform[:3, :3]), 1, atol=1e-6)):
        raise ValueError("source_to_reference_mm must be a rigid right-handed 4x4 physical transform")
    frame = spec.get("coordinate_system", "LPS").upper()
    if frame not in ("LPS", "RAS"):
        raise ValueError("coordinate_system must be LPS or RAS")
    if frame == "RAS":
        transform = transform@np.diag([-1., -1., 1., 1.])
    image.SetOrigin((transform[:3, :3]@image.GetOrigin()+transform[:3, 3]).tolist())
    image.SetDirection((transform[:3, :3]@np.asarray(image.GetDirection()).reshape(3, 3)).ravel().tolist())
    return image
