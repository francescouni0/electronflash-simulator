"""Read run outputs without traversing private job state or loading entire volumes into Tk."""
import json
import os
from pathlib import Path


IMAGE_TYPES = ('.mhd', '.mha', '.nii', '.nii.gz', '.nrrd', '.nhdr', '.npy')
RESULT_TYPES = (*IMAGE_TYPES, '.json', '.csv', '.png', '.root', '.txt')
INTERNAL = {'campaign', 'recovery-history', 'resume-history', '__pycache__'}
PRIMARY = ('run.json', 'workflow.json', 'phase_space.root', 'combined_dose.mhd',
           'ct_dose.mhd', 'phantom_dose.mhd', 'analytical_dose.mha')


def result_paths(folder, limit=1000):
    """Prioritize the selected folder and stop walking once the UI limit is reached."""
    paths = []
    order = {name: index for index, name in enumerate(PRIMARY)}
    for directory, subdirs, files in os.walk(folder):
        subdirs[:] = sorted(d for d in subdirs if d not in INTERNAL and not d.startswith('.'))
        files = sorted((name for name in files if name.lower().endswith(RESULT_TYPES)),
                       key=lambda name: (order.get(name, len(order)), name))
        for name in files:
            if len(paths) == limit:
                return paths, True
            paths.append(Path(directory) / name)
    return paths, False


def main_result(paths, folder, phase_only):
    preferred = ('phase_space.root', 'run.json') if phase_only else ('run.json', 'workflow.json')
    by_path = {path: item for item, path in paths.items()}
    for name in preferred:
        if folder / name in by_path:
            return by_path[folder / name]
    return None


def read_volume(path):
    import numpy as np
    import SimpleITK as sitk

    if path.suffix.lower() == '.npy':
        array = np.load(path, mmap_mode='r', allow_pickle=False)
        spacing = (1.,) * array.ndim
        units = 'pixels'
        image = None
    else:
        image = sitk.ReadImage(str(path))
        if image.GetNumberOfComponentsPerPixel() != 1:
            raise ValueError('Choose a scalar image')
        array = sitk.GetArrayViewFromImage(image)
        spacing = image.GetSpacing()
        units = 'mm'
    if array.dtype.kind not in 'buif':
        raise ValueError('Choose an image containing real numeric values')
    if array.ndim not in (2, 3) or min(array.shape) == 0:
        raise ValueError('Preview supports scalar 2D and 3D images')
    # Keep the SimpleITK owner alive for the lifetime of the read-only array.
    return image, array, spacing, units


def read_preview(path, format_report):
    """Read files in the background. All canvas drawing belongs to the Tk thread."""
    suffix = path.suffix.lower()
    if suffix in ('.json', '.txt'):
        if path.stat().st_size > 2_000_000:
            raise ValueError('Report exceeds the 2 MB preview limit')
        text = path.read_text()
        return format_report(json.loads(text)) if suffix == '.json' else text
    if suffix == '.csv':
        import numpy as np
        data = np.genfromtxt(path, delimiter=',', names=True, ndmin=1)
        if not data.dtype.names or len(data.dtype.names) < 2:
            raise ValueError('A profile needs position and dose columns')
        return data
    if suffix == '.png':
        from matplotlib.image import imread
        return imread(path)
    if path.name.lower().endswith(IMAGE_TYPES):
        return read_volume(path)

    from minibeam.simulation.phase_space_source import input_metadata, phase_plane_metadata
    upstream, stage = input_metadata(path)
    plane = phase_plane_metadata(path, upstream) or {}
    coordinate = ''
    if 'position_mm' in plane:
        coordinate = f"World {plane['axis'].upper()} = {plane['position_mm']:g} mm\n"
    elif 'z_mm' in plane:
        coordinate = f"World Z = {plane['z_mm']:g} mm\n"
    purpose = 'Diagnostic phase-space recording.' if stage == 'diagnostic' else 'Saved particle phase space.'
    return f"{path.name}\n\n{coordinate}{purpose}\nCommand line: minibeam phase-space <file.root>"
