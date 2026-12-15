"""Orient a fixed native water box against a beam transported along world +z."""
import numpy as np
from .ct_geometry import get_ct_rotation, unit_direction, transformed_bounds


def requested(args):
    return getattr(args,'water_native_placement',False) or args.beam_direction!='+z' or args.beam_vector is not None or args.gantry_angle_deg is not None or args.beam_target_mm is not None


def placement(size, direction='+z', vector=None, target=None, plane_z=0., clearance=1., axis_xy=(0.,0.)):
    size=np.asarray(size,dtype=float)
    native_center=np.array([0.,0.,size[2]/2])
    target=native_center if target is None else np.asarray(target,dtype=float)
    if (target.shape!=(3,) or not np.isfinite(target).all() or
            np.any(target<[-size[0]/2,-size[1]/2,0]) or np.any(target>[size[0]/2,size[1]/2,size[2]])):
        raise ValueError('Water isocentre must lie inside the box: X/Y from its centre, Z from its native entrance')
    rotation=get_ct_rotation(direction,np.eye(3),vector)
    half=np.abs(rotation)@(size/2)
    center=np.array([*axis_xy,plane_z+clearance+half[2]])
    center[:2]-=(rotation@(target-native_center))[:2]
    lower,upper=transformed_bounds(center,rotation,size)
    return dict(native_center_mm=native_center.tolist(),water_center_world_mm=center.tolist(),
        native_to_world_rotation=rotation.tolist(),native_target_mm=target.tolist(),
        beam_native_physical_direction=unit_direction(direction,vector).tolist(),
        world_bounds_mm=[lower.tolist(),upper.tolist()],plane_z_mm=float(plane_z),clearance_mm=float(clearance),
        native_coordinates='X/Y from box centre; Z from native entrance face; mm')


def native_dose(image, run):
    """Map the scored image header back by the exact rigid box placement; no resampling."""
    import SimpleITK as sitk
    plan=run.get('water_placement')
    if plan:
        rotation=np.asarray(plan['native_to_world_rotation'])
        world_center=np.asarray(plan['water_center_world_mm'])
        native_center=np.asarray(plan['native_center_mm'])
    else:
        rotation=np.eye(3)
        world_center=np.array([0.,0.,run['geometry']['phantom_z_mm']])
        native_center=np.array([0.,0.,run['geometry']['phantom_size_mm'][2]/2])
    result=sitk.Image(image)
    result.SetOrigin((native_center+rotation.T@(np.asarray(image.GetOrigin())-world_center)).tolist())
    result.SetDirection((rotation.T@np.asarray(image.GetDirection()).reshape(3,3)).ravel().tolist())
    return result
