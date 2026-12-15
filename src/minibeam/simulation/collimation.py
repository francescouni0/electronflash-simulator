"""Shared physical collimator choice for Full beamline and Disc."""
from dataclasses import asdict
import math
import numpy as np
from .setups import PATTERNS
from .egs_machine import read_jaws, REFERENCE, build_jaws

TEMPLATES = {10:('slits5',),70:('slits17','slits23_1_1')}


def template_options(diameter_mm):
    return TEMPLATES.get(int(diameter_mm),())


def settings(diameter_mm, mode='open', pattern=None, gap_mm=0., angle_deg=0., positions_mm=(-5,5,-5,5),exit_z_mm=0.,
             jaw_thickness_mm=None, jaw_thickness_scale=1.):
    if mode not in ('open','jaws','template'):
        raise ValueError('Choose open field, rectangular collimator or a minibeam template')
    if not np.isfinite([gap_mm,angle_deg,exit_z_mm]).all() or gap_mm<0:
        raise ValueError('Collimator gap must be finite and nonnegative; angle and exit position must be finite')
    if jaw_thickness_mm is not None and mode!='jaws':
        raise ValueError('Jaw thickness is only an option for the rectangular shaper; template thickness stays unchanged')
    result=dict(mode=mode,applicator_mm=int(diameter_mm),gap_mm=float(gap_mm),rotation_deg=float(angle_deg),
        upstream_z_mm=float(exit_z_mm+gap_mm),downstream_z_mm=float(exit_z_mm),pattern='open',volume_names=[])
    if mode=='open':return result
    if mode=='template':
        if pattern not in template_options(diameter_mm):
            allowed=', '.join(template_options(diameter_mm)) or 'no templates'
            raise ValueError(f'Applicator {diameter_mm} mm supports {allowed}')
        shape=asdict(PATTERNS[pattern]);shape['center_z_mm']=exit_z_mm+gap_mm+shape['block_size_mm'][2]/2
        result.update(pattern=pattern,template=shape,downstream_z_mm=exit_z_mm+gap_mm+shape['block_size_mm'][2])
        return result
    jaw=read_jaws(REFERENCE/'jaws/jaw9MeV_1cm.egsinp',jaw_thickness_mm,jaw_thickness_scale)
    positions=np.asarray(positions_mm,dtype=float)
    if positions.shape!=(4,) or not np.isfinite(positions).all():
        raise ValueError('Rectangular limits need four finite values: Xmin Xmax Ymin Ymax')
    for pair in jaw['pairs']:
        axis=0 if pair['axis']=='x' else 1
        low,high=positions[2*axis:2*axis+2]
        if not -pair['half_width_mm']<low<high<pair['half_width_mm']:
            raise ValueError(f"Rectangular {pair['axis']} limits must be ordered within ±{pair['half_width_mm']:g} mm")
    jaw.update(positions_mm=positions.tolist(),z_anchor_mm=float(exit_z_mm+gap_mm),rotation_deg=float(angle_deg))
    result.update(jaws=jaw,downstream_z_mm=exit_z_mm+gap_mm+max(p['z_max_mm'] for p in jaw['pairs']))
    return result


def build(sim, config, cut_mm=.01):
    if config['mode']=='open':return config
    if config['mode']=='jaws':
        report=build_jaws(sim,jaw_positions_mm=config['jaws']['positions_mm'],z_mm=config['upstream_z_mm'],
            rotation_deg=config['rotation_deg'],model=config['jaws'])
        config=dict(config,jaws=report,volume_names=report['volume_names'])
    else:
        import opengate as gate
        shape=config['template'];size=shape['block_size_mm']
        block=gate.geometry.volumes.BoxVolume(name='template_base');block.size=size
        centres=(np.arange(shape['count'])-(shape['count']-1)/2)*shape['pitch_mm']
        for index,x in enumerate(centres):
            slit=gate.geometry.volumes.BoxVolume(name=f'template_slot_{index}')
            slit.size=[shape['width_mm'],shape['length_mm'],size[2]+.5]
            block=gate.geometry.volumes.subtract_volumes(block,slit,translation=[float(x),0.,0.])
        theta=math.radians(config['rotation_deg'])
        block.name='collimator';block.material='G4_W';block.mother='world'
        block.translation=[0.,0.,shape['center_z_mm']]
        block.rotation=np.array([[math.cos(theta),-math.sin(theta),0.],[math.sin(theta),math.cos(theta),0.],[0.,0.,1.]])
        sim.add_volume(block)
        config=dict(config,volume_names=['collimator'])
    for name in config['volume_names']:
        sim.physics_manager.set_production_cut(name,'all',cut_mm)
    return config
