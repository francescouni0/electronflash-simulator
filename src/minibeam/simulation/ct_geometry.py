"""CT placement in millimetres, shared by transport, preview and notebooks.

The source stays on world +z. We rotate and translate the CT so the selected
native physical direction follows +z and the beam axis passes through the
selected anatomical point. Clearance is measured from the scoring plane to
the upstream face of the CT bounding box, not to the skin.
"""
import numpy as np


DIRECTIONS = {"+x": [1, 0, 0], "-x": [-1, 0, 0], "+y": [0, 1, 0],
              "-y": [0, -1, 0], "+z": [0, 0, 1], "-z": [0, 0, -1]}


def read_image_geometry(image):
    if image.GetDimension() != 3:
        raise ValueError("CT must be a 3D image")
    size = np.asarray(image.GetSize(), dtype=int)
    spacing = np.asarray(image.GetSpacing(), dtype=float)
    direction = np.asarray(image.GetDirection()).reshape(3, 3)
    if not np.isfinite([*spacing, *image.GetOrigin(), *direction.ravel()]).all() or np.any(spacing <= 0):
        raise ValueError("CT geometry must be finite with positive spacing")
    return dict(size=size, spacing=spacing, extent=size * spacing, direction=direction)


def unit_direction(beam_direction="+y", vector=None):
    beam = np.asarray(DIRECTIONS[beam_direction] if vector is None else vector, dtype=float)
    if beam.shape != (3,) or not np.isfinite(beam).all() or np.linalg.norm(beam) == 0:
        raise ValueError("Beam direction must contain three finite components and be nonzero")
    return beam/np.linalg.norm(beam)


def angular_direction(gantry_deg, couch_deg=0.):
    """LPS polar angles: gantry from +z, couch azimuth from +x toward +y."""
    if not np.isfinite([gantry_deg, couch_deg]).all():
        raise ValueError("Beam angles must be finite degrees")
    theta, phi = np.radians([gantry_deg, couch_deg])
    return [float(np.sin(theta)*np.cos(phi)), float(np.sin(theta)*np.sin(phi)), float(np.cos(theta))]


def get_ct_rotation(beam_direction, native_direction, beam_vector=None):
    beam = unit_direction(beam_direction, beam_vector)
    transverse = np.array([1., 0., 0.]) if abs(beam[0]) < .9 else np.array([0., 1., 0.])
    transverse -= np.dot(transverse, beam)*beam
    transverse /= np.linalg.norm(transverse)
    physical_to_world = np.stack([transverse, np.cross(beam, transverse), beam])
    rotation = physical_to_world @ native_direction
    if not np.allclose(rotation.T @ rotation, np.eye(3), atol=1e-9) or not np.isclose(np.linalg.det(rotation), 1):
        raise ValueError("CT direction must define an orthogonal, right-handed rotation")
    return rotation


def transformed_bounds(center, rotation, extent):
    half = np.abs(rotation) @ (np.asarray(extent) / 2)
    return np.asarray(center) - half, np.asarray(center) + half


def get_ct_center(requested_center, rotation, extent, phase_z_max, clearance):
    if requested_center is not None:
        center = np.asarray(requested_center, dtype=float)
        if center.shape != (3,) or not np.isfinite(center).all():
            raise ValueError("CT center must have three finite coordinates")
        return center
    lower, _ = transformed_bounds(np.zeros(3), rotation, extent)
    return np.array([0., 0., phase_z_max + clearance - lower[2]])


def placement(image, beam_direction="+y", target_mm=None, phase_z_mm=51.55,
              clearance_mm=.631, center_mm=None, beam_vector=None):
    """Return a JSON-compatible placement; target_mm uses native CT coordinates."""
    native = read_image_geometry(image)
    rotation = get_ct_rotation(beam_direction, native["direction"], beam_vector)
    image_center = np.asarray(image.TransformContinuousIndexToPhysicalPoint(
        ((native["size"] - 1) / 2).tolist()))
    target = image_center if target_mm is None else np.asarray(target_mm, dtype=float)
    if target.shape != (3,) or not np.isfinite(target).all():
        raise ValueError("Beam target must have three finite physical coordinates")
    target_index = np.asarray(image.TransformPhysicalPointToContinuousIndex(target.tolist()))
    if np.any(target_index < -.5) or np.any(target_index > native["size"] - .5):
        raise ValueError("Beam target must lie inside the CT")
    if not np.isfinite([phase_z_mm, clearance_mm]).all() or clearance_mm <= 0:
        raise ValueError("CT clearance must be finite and positive")
    center = get_ct_center(center_mm, rotation, native["extent"], phase_z_mm, clearance_mm)
    if center_mm is not None and target_mm is not None:
        raise ValueError("Choose a beam target or an explicit world CT center, not both")
    physical_to_world = rotation @ native["direction"].T
    if center_mm is None:
        center[:2] = -(physical_to_world @ (target - image_center))[:2]
    else:
        # For legacy explicit placements, report the actual beam-axis point at
        # the selected depth rather than implying that the CT center is aimed.
        offset_world = physical_to_world @ (target - image_center) + center
        target -= physical_to_world.T @ np.array([offset_world[0], offset_world[1], 0.])
        target_index = np.asarray(image.TransformPhysicalPointToContinuousIndex(target.tolist()))
    lower, upper = transformed_bounds(center, rotation, native["extent"])
    actual_clearance = lower[2] - phase_z_mm
    if actual_clearance <= 0:
        raise ValueError("CT must lie downstream of the phase-space positions")
    return dict(beam_direction=beam_direction, beam_target_mm=target.tolist(),
                beam_native_physical_direction=unit_direction(beam_direction, beam_vector).tolist(),
                target_index_xyz=target_index.tolist(), ct_center_mm=center.tolist(),
                ct_rotation=rotation.tolist(), ct_world_bounds_mm=[lower.tolist(), upper.tolist()],
                phase_z_mm=float(phase_z_mm), clearance_mm=float(actual_clearance))


def aperture_settings(components):
    """Nominal opening for CT overlays, from the same collimator configuration."""
    components=components or {}
    jaws=components.get('jaw_settings')
    result=dict(collimator_angle_deg=(components.get('collimator_settings') or {}).get('rotation_deg',
                                                                                       (jaws or {}).get('rotation_deg', 0.)))
    if jaws:result['jaw_positions_mm']=jaws['positions_mm']
    pattern=components.get('pattern_settings')
    if pattern:result['slit_pattern']=pattern
    return result


def aligned_mask(image, mask, label):
    """Require physical alignment instead of silently resizing a segmentation."""
    if (mask.GetSize()!=image.GetSize() or
            any(not np.allclose(a,b,rtol=0,atol=1e-6) for a,b in (
                (mask.GetSpacing(),image.GetSpacing()),(mask.GetOrigin(),image.GetOrigin()),
                (mask.GetDirection(),image.GetDirection())))):
        raise ValueError(f'{label} mask must share the CT physical grid')


def mask_properties(image, mask, label):
    import SimpleITK as sitk
    aligned_mask(image,mask,label)
    stats=sitk.LabelShapeStatisticsImageFilter();stats.Execute(sitk.Cast(mask>0,sitk.sitkUInt8))
    if not stats.HasLabel(1):raise ValueError(f'{label} mask is empty')
    return dict(centroid_mm=list(stats.GetCentroid(1)),bounding_box_xyz=list(stats.GetBoundingBox(1)))


def patient_placement(image, body, target_mask, beam_direction='+y', target_mm=None,
                      phase_z_mm=0., clearance_mm=1., beam_vector=None, target_properties=None):
    """Aim at target centroid; set the centre-ray entry gap from the Body surface."""
    import SimpleITK as sitk
    from scipy.ndimage import map_coordinates
    aligned_mask(image,target_mask,'Target');aligned_mask(image,body,'Body')
    target_info=target_properties if target_properties is not None else mask_properties(image,target_mask,'Target')
    target=np.asarray(target_info['centroid_mm'] if target_mm is None else target_mm,dtype=float)
    plan=placement(image,beam_direction,target,phase_z_mm,clearance_mm,beam_vector=beam_vector)
    native=read_image_geometry(image);beam=unit_direction(beam_direction,beam_vector)
    length=np.linalg.norm(native['extent']);step=float(min(native['spacing'])/2)
    distances=np.linspace(-length,0.,int(np.ceil(length/step))+1)
    points=target[:,None]+beam[:,None]*distances
    indices=(native['direction'].T@(points-np.asarray(image.GetOrigin())[:,None]))/native['spacing'][:,None]
    values=sitk.GetArrayViewFromImage(body)
    def inside(index):
        return map_coordinates(values,np.asarray(index)[::-1],order=0,mode='constant',cval=0)>0
    hits=inside(indices)
    if not hits[-1]:raise ValueError('The selected target centre must lie inside the Body mask')
    first=int(np.flatnonzero(hits)[0])
    if first==0:raise ValueError('Cannot locate the upstream Body surface')
    lo,hi=distances[first-1:first+1]
    for _ in range(20):
        middle=(lo+hi)/2
        point=target+beam*middle
        index=(native['direction'].T@(point-np.asarray(image.GetOrigin())))/native['spacing']
        if inside(index[:,None])[0]:hi=middle
        else:lo=middle
    entry=target+beam*hi
    image_center=np.asarray(image.TransformContinuousIndexToPhysicalPoint(((native['size']-1)/2).tolist()))
    physical_to_world=np.asarray(plan['ct_rotation'])@native['direction'].T
    center=np.asarray(plan['ct_center_mm'])
    entry_world=center+physical_to_world@(entry-image_center)
    center[2]+=phase_z_mm+clearance_mm-entry_world[2]
    lower,upper=transformed_bounds(center,np.asarray(plan['ct_rotation']),native['extent'])
    plan.update(ct_center_mm=center.tolist(),ct_world_bounds_mm=[lower.tolist(),upper.tolist()],
        positioning='patient',aim_mode='target centroid' if target_mm is None else 'manual override',
        target_centroid_mm=target_info['centroid_mm'],body_entry_native_mm=entry.tolist(),
        body_entry_world_mm=(center+physical_to_world@(entry-image_center)).tolist(),
        clearance_mm=float(clearance_mm),clearance_reference='Body surface on the central beam ray',
        surface_search_step_mm=step)
    return plan


def beams_eye_slice(image, plan, mask=None, pixels=256, width_mm=None):
    """Physical-mm slice perpendicular to the beam at the selected target."""
    import SimpleITK as sitk
    from scipy.ndimage import map_coordinates
    native=read_image_geometry(image)
    basis=np.asarray(plan['ct_rotation'])@native['direction'].T
    half=float(np.linalg.norm(native['extent'])/2 if width_mm is None else width_mm/2)
    axis=np.linspace(-half,half,pixels);xx,yy=np.meshgrid(axis,axis)
    points=np.asarray(plan['beam_target_mm'])[:,None,None]+basis.T[:,0,None,None]*xx+basis.T[:,1,None,None]*yy
    indices=np.einsum('ij,jkl->ikl',native['direction'].T,points-np.asarray(image.GetOrigin())[:,None,None])/native['spacing'][:,None,None]
    ct=map_coordinates(sitk.GetArrayViewFromImage(image),indices[::-1],order=1,mode='constant',cval=-1000)
    outline=None
    if mask is not None:
        aligned_mask(image,mask,'Target')
        outline=map_coordinates(sitk.GetArrayViewFromImage(mask),indices[::-1],order=0,mode='constant',cval=0)>0
    return ct,outline,[-half,half,-half,half]


def align_saved_axis(plan, upstream):
    """Keep anatomical aiming correct for a saved beam with a translated axis."""
    xy=np.asarray((upstream or {}).get('geometry',{}).get('beam_center_xy_mm',[0.,0.]),dtype=float)
    if xy.shape!=(2,) or not np.isfinite(xy).all():raise ValueError('Saved beam axis needs two finite transverse coordinates')
    delta=np.array([*xy,0.])
    plan['ct_center_mm']=(np.asarray(plan['ct_center_mm'])+delta).tolist()
    plan['ct_world_bounds_mm']=(np.asarray(plan['ct_world_bounds_mm'])+delta).tolist()
    if 'body_entry_world_mm' in plan:plan['body_entry_world_mm']=(np.asarray(plan['body_entry_world_mm'])+delta).tolist()
    plan['world_beam_axis_xy_mm']=xy.tolist()
    return plan


def check_collimator_ct_clearance(plan, collimator):
    """Require the calculation image box to be downstream of physical shaping.

    Patient placement measures clearance from Body, which may be surrounded by
    image air padding. Air-valued voxels still belong to the Image volume, so
    placing a sibling collimator or escape guard inside that box is invalid.
    This conservative axial separation also covers rotated jaws and guards.
    The caller must use the final calculation-zone bounds, after explicit crop.
    """
    if collimator['mode']=='open':
        return None
    upstream_z=float(plan['ct_world_bounds_mm'][0][2])
    exit_z=float(collimator['downstream_z_mm'])
    gap=upstream_z-exit_z
    if gap < 0.:
        if plan.get('body_entry_world_mm') is not None:
            # One micrometre of positive separation avoids a rounded suggestion
            # leaving the two faces coincident at a numerically located surface.
            minimum=float(plan['body_entry_world_mm'][2])-upstream_z+.001
            remedy=f'For this calculation zone, Body-entry clearance must be at least {minimum:.6g} mm. '
        else:
            remedy='Use CT-box placement with a positive clearance. '
        raise ValueError(
            f'The calculation CT box reaches world z={upstream_z:.6g} mm, '
            f'inside the direct-disc collimator/guard axial range ending at z={exit_z:.6g} mm. '
            +remedy+'Increase clearance, use CT-box positioning, or select an appropriate '
            'calculation zone that excludes unnecessary air padding.')
    return gap

