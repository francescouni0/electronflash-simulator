"""Restore native CT coordinates after scoring in Gate's identity image frame."""
from pathlib import Path
import numpy as np


def restore_native_coordinates(metadata, output):
    frame=metadata.get('ct_output_frame')
    if not frame:
        return
    import SimpleITK as sitk
    origin=np.asarray(frame['origin_mm'])
    direction=np.asarray(frame['direction']).reshape(3,3)
    # All child images remain in Gate's frame for native moment merging. Only
    # final scored headers are transformed, without touching raw pixel values.
    for path in sorted([*Path(output).glob('ct_*.mhd'),*Path(output).glob('materials.mhd')]):
        reader=sitk.ImageFileReader();reader.SetFileName(str(path));reader.ReadImageInformation()
        new_origin=origin+direction@(np.asarray(reader.GetOrigin())-origin)
        new_direction=direction@np.asarray(reader.GetDirection()).reshape(3,3)
        # MetaImage serializes TransformMatrix in column-major order.
        values={'TransformMatrix':new_direction.T.ravel(),'Offset':new_origin}
        lines=[]
        for line in path.read_text().splitlines():
            key=line.partition('=')[0].strip()
            if key in values:
                line=key+' = '+' '.join(format(float(value),'.17g') for value in values[key])
            lines.append(line)
        temporary=path.with_suffix('.mhd.tmp')
        temporary.write_text('\n'.join(lines)+'\n');temporary.replace(path)
