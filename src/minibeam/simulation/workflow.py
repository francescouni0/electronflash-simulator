"""Shared Full beamline / Disc configuration, transport and geometry preview."""
import argparse
import os
from copy import copy, deepcopy
import importlib.util
import json
from pathlib import Path
import numpy as np

from minibeam.io.source import DEFAULT_SPECTRUM, PHYSICS, events_per_worker
from minibeam.io.runs import fingerprint, prepare_output, run_simulation
from . import collimation
from .setups import APPLICATORS, PATTERNS, EXPERIMENTS, water_target
from .egs_machine import ENERGIES_MEV, APPLICATORS_MM, load_machine
from .energy_geometry import PROFILES
from .materials import APPLICATOR_MATERIALS, TARGET_MATERIALS
from .phase_space_source import input_metadata, phase_plane_metadata, require_target_free, original_histories, add_particle_source
from .ct_geometry import DIRECTIONS, angular_direction, unit_direction

REPO=Path(__file__).resolve().parents[3]


def arguments(parser):
    from .native_jobs import job_count
    parser.add_argument('--source-model',choices=('full-machine','exit-disc','phase-space','egs-machine'),default='full-machine')
    parser.add_argument('--target',choices=('beam','water','ct'),default='water')
    parser.add_argument('--energy-mev',type=int,choices=ENERGIES_MEV,default=9)
    parser.add_argument('--applicator-mm',type=int,choices=APPLICATORS_MM)
    parser.add_argument('--applicator',choices=tuple(APPLICATORS))
    parser.add_argument('--geometry-profile',choices=PROFILES,default='estimated-energy',
        help='Above 9 MeV: provisional length/jaw estimates, or original reference dimensions')
    parser.add_argument('--applicator-length-mm',type=float,help='Full-beamline applicator axial length; extends only the final straight PMMA tube')
    parser.add_argument('--applicator-bore-mm', type=float, help='Full-beamline exit bore diameter, preserving the reference wall thickness')
    parser.add_argument('--applicator-material', choices=tuple(APPLICATOR_MATERIALS), default='reference')
    parser.add_argument('--jaw-thickness-mm',type=float,help='Explicit tungsten thickness of each rectangular jaw pair; templates are unchanged')
    parser.add_argument('--case',choices=tuple(EXPERIMENTS))
    parser.add_argument('--field-mode',choices=('open','jaws','template'))
    parser.add_argument('--pattern',choices=tuple(PATTERNS))
    parser.add_argument('--jaw-positions-mm',type=float,nargs=4,default=(-5,5,-5,5))
    parser.add_argument('--collimator-gap-mm','--jaw-gap-mm',dest='collimator_gap_mm',type=float,default=0.)
    parser.add_argument('--collimator-angle-deg',type=float,default=0.)
    parser.add_argument('--events',type=int)
    parser.add_argument('--prescription-gy',type=float)
    parser.add_argument('--prescription-isodose-percent',type=float,default=100.,help='Only with --prescription-reference dmax (legacy)')
    parser.add_argument('--prescription-reference',default='auto',
        choices=('auto','target-mean','target-d50','target-d95','isocentre','dmax'),
        help='Where the prescription dose applies; auto = target mean, else the isocentre')
    parser.add_argument('--working-point',default='1.6',help='ElectronFlash working point (Wp) for absolute dose and pulses; "conv" for conventional mode')
    parser.add_argument('--threads',type=int,default=2)
    parser.add_argument('--jobs', type=job_count, default='auto',
                        help='Native jobs (auto by workload, 1 for single transport). Events is the total.')
    parser.add_argument('--job-workers',type=int,default=1,help='Maximum simultaneous native jobs; each uses its own thread count')
    parser.add_argument('--prepare-only',action='store_true',
                        help='Split into native jobs without running them, to finish on a cluster or shared machine with efsim-run')
    parser.add_argument('--replay-threads',type=int,default=1)
    parser.add_argument('--seed',type=int,default=20261102)
    parser.add_argument('--batch-size',type=int,default=10000)
    parser.add_argument('--phase-space',type=Path)
    parser.add_argument('--phase-space-stage',choices=('auto','applicator-exit','post-collimator'),default='auto')
    parser.add_argument('--phase-space-only',action='store_true')
    parser.add_argument('--phase-space-planes-mm', '--phase-space-z-planes-mm', nargs='+', type=float,
                        help='Additional recording planes at world Z in mm; the applicator exit is Z=0')
    for axis in 'xy':
        parser.add_argument(f'--phase-space-{axis}-planes-mm', nargs='+', type=float,
                            help=f'Downstream diagnostic planes at world {axis.upper()} in mm')
    parser.add_argument('--water-size-mm',type=float,nargs=3)
    parser.add_argument('--target-material', choices=tuple(TARGET_MATERIALS), default='water',
                        help='Physical composition of the homogeneous scored box')
    parser.add_argument('--dose-spacing-mm',type=float,nargs=3)
    parser.add_argument('--clearance-mm',type=float,default=1.)
    parser.add_argument('--beam-start-mm',type=float,nargs=3)
    parser.add_argument('--water-native-placement',action='store_true',help='Place water using native direction/isocentre; used by multiple-field plans')
    parser.add_argument('--spectrum',type=Path)
    parser.add_argument('--source-radius-mm',type=float)
    parser.add_argument('--particle',choices=('e-','e+','gamma'),default='e-')
    parser.add_argument('--physics')
    for key in ('world','collimator','phantom'):
        parser.add_argument(f'--{key}-cut-mm',type=float)
    parser.add_argument('--ct',type=Path)
    parser.add_argument('--ct-series-id')
    parser.add_argument('--ct-voxel-mm',type=float,nargs=3,help='Transport CT spacing; blank keeps native CT. Each axis can only be coarsened.')
    from .ct_resources import add_calculation_arguments
    add_calculation_arguments(parser)
    parser.add_argument('--structures',type=Path)
    parser.add_argument('--body-mask',type=Path)
    parser.add_argument('--ct-positioning',choices=('mouse','patient'),default='mouse')
    parser.add_argument('--target-mask',type=Path)
    parser.add_argument('--beam-direction',choices=tuple(DIRECTIONS),help='Native target coordinates; default +y for CT, +z for water')
    parser.add_argument('--beam-vector',type=float,nargs=3)
    parser.add_argument('--beam-target-mm',type=float,nargs=3)
    parser.add_argument('--gantry-angle-deg',type=float)
    parser.add_argument('--couch-angle-deg',type=float,default=0.)
    parser.add_argument('--ct-calibration',choices=('egs-ge-provisional','schneider'),default='egs-ge-provisional')
    parser.add_argument('--density-tolerance-g-cm3',type=float,default=.05)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--dry-run',action='store_true')


def normalize(values):
    parser=argparse.ArgumentParser();arguments(parser)
    args=parser.parse_args(['--output',str(values.output)])
    vars(args).update(vars(copy(values)))
    if args.source_model=='egs-machine':args.source_model='full-machine'
    if args.phase_space_only:args.target='beam'
    args.beam_direction=args.beam_direction or ('+y' if args.target=='ct' else '+z')
    if args.phase_space is not None and args.source_model!='phase-space':raise ValueError('--phase-space requires the saved phase-space source model')
    case=EXPERIMENTS[args.case] if args.case else None
    name=args.applicator or (case.applicator if case else 'disc70')
    diameter=int(name.removeprefix('disc'))
    if args.applicator_mm is not None:
        if args.applicator and diameter!=args.applicator_mm:raise ValueError('Applicator diameter options disagree')
        diameter=args.applicator_mm
    args.applicator_mm=diameter;args.applicator=f'disc{diameter}'
    if args.field_mode is None:
        args.pattern=args.pattern or (case.pattern if case else 'open')
        args.field_mode='open' if args.pattern=='open' else 'template'
    if args.field_mode=='template' and args.pattern in (None,'open'):
        choices=collimation.template_options(diameter)
        args.pattern=choices[0] if choices else None
    elif args.field_mode!='template':
        if args.pattern not in (None,'open'):raise ValueError('Rectangular collimator and template are alternative choices')
        args.pattern='open'
    args.water_size_mm=args.water_size_mm or (case.phantom_size_mm if case else (100.,100.,100.))
    args.dose_spacing_mm=args.dose_spacing_mm or (case.dose_spacing_mm if case else (1.25,1.25,1.25))
    if args.source_model!='phase-space' and args.events is None:args.events=10000
    if args.jobs == 'auto':
        from .native_jobs import resolve_automatic_jobs
        threads = args.replay_threads if args.source_model == 'phase-space' else args.threads
        resolve_automatic_jobs(args, args.events, threads)
    upstream={}
    if args.source_model=='phase-space' and args.phase_space and args.phase_space.is_file():
        upstream,_=input_metadata(args.phase_space);upstream=upstream or {}
    physics=upstream.get('physics',{})
    args.physics=args.physics or physics.get('name','standard')
    for key,default in (('world_cut_mm',.1),('collimator_cut_mm',.01),('phantom_cut_mm',.01)):
        if getattr(args,key) is None:setattr(args,key,physics.get(key,default))
    return args


def selected_head(args):
    return load_machine(args.applicator_mm,args.energy_mev,geometry_profile=args.geometry_profile,
        applicator_length_mm=args.applicator_length_mm,applicator_bore_mm=args.applicator_bore_mm,
        applicator_material=args.applicator_material) if args.source_model=='full-machine' else None


def selected_collimation(args,head=None):
    scale=head['energy_geometry']['rectangular_jaw_thickness_scale'] if head is not None else 1.
    return collimation.settings(args.applicator_mm,args.field_mode,args.pattern,args.collimator_gap_mm,
        args.collimator_angle_deg,args.jaw_positions_mm,jaw_thickness_mm=args.jaw_thickness_mm,jaw_thickness_scale=scale)


def phase_planes(collimation, extra, head=None, *, x_positions=None, y_positions=None):
    downstream = collimation['downstream_z_mm']
    thickness = .001
    planes = [dict(filename='phase_space.root', actor='PhaseSpace', z_mm=downstream + .002,
                   thickness_mm=thickness, stage='post-collimator')]
    for i, z in enumerate(extra or (), start=1):
        if not np.isfinite(2 * z):
            raise ValueError('Phase-space Z positions must be finite and fit the world extent')
        if any(abs(z - plane['z_mm']) <= thickness + 1e-9 for plane in planes):
            raise ValueError('Phase-space planes must be separated by more than 0.001 mm')
        if z - thickness / 2 >= downstream:
            stage = 'post-collimator'
        elif z - thickness / 2 >= 0 and z + thickness / 2 <= collimation['upstream_z_mm']:
            stage = 'applicator-exit'
        else:
            stage = 'diagnostic'
        plane = dict(filename=f'phase_space_{i:02}.root', actor=f'PhaseSpace{i:02}',
                     z_mm=z, thickness_mm=thickness, stage=stage)
        low, high = z - thickness / 2, z + thickness / 2
        if head:
            # Keep the scoring disc within one air-filled conical segment.
            for index, layer in enumerate(head['layers'], start=1):
                start, end = (layer[key] - head['exit_z_mm'] for key in ('z_min_mm', 'z_max_mm'))
                if high <= start or low >= end:
                    continue
                bore = layer['regions'][0]
                if low <= start or high >= end or bore['material'] != 'AIR521ICRU':
                    raise ValueError(f'Phase-space Z={z:g} mm must lie fully within one air-filled beamline segment')
                radius = np.interp([low, high], [start, end], [bore['rmax1_mm'], bore['rmax2_mm']]).min() - .001
                if radius <= 0:
                    raise ValueError(f'The air bore is too narrow for a recording plane at Z={z:g} mm')
                plane.update(mother=f'electronflash_layer_{index}_region_1', radius_mm=float(radius),
                             local_z_mm=float(z - (start + end) / 2))
                break
        if (collimation['mode'] != 'open' and high > collimation['upstream_z_mm']
                and low < downstream):
            raise ValueError(f'Phase-space Z={z:g} mm overlaps the collimator. Place the plane before or after it.')
        planes.append(plane)
    for axis, positions in (('x', x_positions), ('y', y_positions)):
        seen = []
        for position in positions or ():
            if not np.isfinite(2 * position):
                raise ValueError(f'Phase-space {axis.upper()} positions must be finite and fit the world extent')
            if any(abs(position - previous) <= thickness + 1e-9 for previous in seen):
                raise ValueError(f'Phase-space {axis.upper()} planes must be separated by more than 0.001 mm')
            seen.append(position)
            index = len(planes)
            planes.append(dict(filename=f'phase_space_{index:02}.root', actor=f'PhaseSpace{index:02}',
                               axis=axis, position_mm=position, stage='diagnostic',
                               thickness_mm=thickness, z_start_mm=downstream + thickness))
    return planes


def add_phase_planes(sim, planes, width):
    axes = {'x': 0, 'y': 1}
    world_size = np.asarray(sim.world.size, dtype=float)
    if len(planes) > 1:
        world_size = np.maximum(world_size, [width + 2, width + 2,
            2 * (max(abs(plane['z_mm']) for plane in planes if 'z_mm' in plane) + 10)])
    for settings in planes:
        if settings.get('axis') in axes:
            axis = axes[settings['axis']]
            world_size[axis] = max(world_size[axis], 2 * (abs(settings['position_mm']) + 10))
    if len(planes) > 1:
        sim.world.size = world_size.tolist()
    side_worlds = {}
    for index, settings in enumerate(planes):
        name = 'phase_plane' if index == 0 else f'phase_plane_{index:02}'
        if 'mother' in settings:
            plane = sim.add_volume('Tubs', name)
            plane.mother = settings['mother']
            plane.rmin, plane.rmax = 0., settings['radius_mm']
            plane.sphi, plane.dphi = 0., 2 * np.pi
            plane.dz = settings['thickness_mm'] / 2
            plane.translation = [0., 0., settings['local_z_mm']]
        elif settings.get('axis') in axes:
            normal = settings['axis']
            axis = axes[normal]
            if normal not in side_worlds:
                # Intersecting X and Y scorers must belong to separate geometries.
                side_worlds[normal] = f'phase_space_{normal}_world'
                sim.add_parallel_world(side_worlds[normal])
            plane = sim.add_volume('Box', name)
            plane.mother = side_worlds[normal]
            z_start, z_stop = settings['z_start_mm'], world_size[2] / 2 - 1
            size = [width, width, z_stop - z_start]
            size[axis] = settings['thickness_mm']
            translation = [0., 0., (z_start + z_stop) / 2]
            translation[axis] = settings['position_mm']
            plane.size, plane.translation = size, translation
            settings['size_mm'], settings['center_mm'] = size, translation
        else:
            plane = sim.add_volume('Box', name)
            plane.size = [width, width, settings['thickness_mm']]
            plane.translation = [0., 0., settings['z_mm']]
        plane.material = sim.world.material
        actor = sim.add_actor('PhaseSpaceActor', settings['actor'])
        actor.attached_to = plane.name
        actor.output_filename = settings['filename']
        actor.attributes = ['KineticEnergy', 'Weight', 'PrePosition', 'PreDirection', 'PDGCode', 'EventID', 'TrackID']
        actor.steps_to_store = 'entering'


def validate(args):
    from .native_jobs import validate_options
    validate_options(args)
    from .ct_resources import validate_calculation
    validate_calculation(args)
    if args.target != 'beam' and (args.phase_space_planes_mm or args.phase_space_x_planes_mm
                                  or args.phase_space_y_planes_mm):
        raise ValueError('Additional phase-space planes apply only to Save phase space')
    if args.target != 'water' and args.target_material != 'water':
        raise ValueError('Target material applies only to homogeneous box dose')
    if args.source_model != 'full-machine' and (args.applicator_bore_mm is not None or args.applicator_material != 'reference'):
        raise ValueError('Applicator bore and material apply only to the physical Full beamline applicator')
    if args.target != 'ct' and (args.ct_region != 'full' or args.ct_region_mm is not None):
        raise ValueError('Calculation zone applies only to CT targets')
    if args.target != 'ct' and args.ct_exterior_air != 'off':
        raise ValueError('Exterior-air assignment applies only to CT targets')
    if args.target != 'ct' and args.ct_egg_enclosure != 'off':
        raise ValueError('The acrylic egg enclosure applies only to the bundled egg CT')
    from minibeam.analysis.prescription import validate_prescription
    validate_prescription(args.prescription_gy,args.prescription_isodose_percent,args.prescription_reference)
    if args.prescription_gy is not None and args.target=="beam":
        raise ValueError("Prescription applies to dose targets, not phase-space generation")
    from minibeam.analysis.output_calibration import working_point
    args.working_point=working_point(args.working_point)
    if args.ct_voxel_mm is not None:
        spacing=np.asarray(args.ct_voxel_mm,dtype=float)
        if spacing.shape!=(3,) or not np.isfinite(spacing).all() or np.any(spacing<=0):
            raise ValueError('CT transport spacing needs three finite positive values')
        if args.target!='ct':raise ValueError('CT transport spacing only applies to CT targets')
    if args.applicator_mm not in APPLICATORS_MM:raise ValueError('Choose a supported applicator diameter')
    if min(args.threads,args.replay_threads,args.seed,args.batch_size)<=0:raise ValueError('Threads, seed and batch size must be positive')
    if not np.isfinite(args.clearance_mm) or args.clearance_mm<=0:raise ValueError('Target clearance must be finite and positive')
    for key in ('world_cut_mm','collimator_cut_mm','phantom_cut_mm'):
        if not np.isfinite(getattr(args,key)) or getattr(args,key)<0:raise ValueError('Production cuts must be finite and nonnegative')
    if args.events is not None:events_per_worker(args.events,args.replay_threads if args.source_model=='phase-space' else args.threads)
    if args.source_model=='phase-space':
        if args.phase_space is None:raise ValueError('Select an existing saved phase space')
        if args.target=='beam':raise ValueError('Save phase space generates a fresh target-free beam; select Full beamline or Disc')
        if args.source_radius_mm is not None or args.spectrum is not None or args.particle!='e-':raise ValueError('Replay preserves saved species, energies and positions')
        if args.field_mode!='open':raise ValueError('Replay inherits the saved final collimation; it cannot apply a second collimator')
        if args.applicator_length_mm is not None or args.jaw_thickness_mm is not None or args.geometry_profile!='estimated-energy':
            raise ValueError('Replay inherits saved dimensions; regenerate the phase space to change the applicator or shaper')
    else:
        if args.source_model=='exit-disc' and args.energy_mev!=9:raise ValueError('Disc uses its supplied 9 MeV CSV; change the spectrum CSV explicitly instead of selecting an upstream energy')
        if args.source_model!='full-machine' and args.applicator_length_mm is not None:
            raise ValueError('Applicator length only applies to Full beamline; Disc has no upstream applicator tube')
        head = selected_head(args)
        coll = selected_collimation(args, head)
        if args.target == 'beam':
            phase_planes(coll, args.phase_space_planes_mm, head, x_positions=args.phase_space_x_planes_mm,
                         y_positions=args.phase_space_y_planes_mm)
        if args.source_model=='full-machine':
            from .electronflash_full import validate_applicator
            validate_applicator(args.applicator,args.source_radius_mm,args.particle,args.spectrum)
        elif args.source_radius_mm is not None and (not np.isfinite(args.source_radius_mm) or args.source_radius_mm<=0):
            raise ValueError('Disc radius must be finite and positive')
    if args.beam_start_mm is not None and args.target!='water':raise ValueError('Beam-start translation is a water-target placement option')
    if args.target=='water' and args.beam_start_mm is not None:
        from .water_placement import requested
        if requested(args):raise ValueError('Choose native water direction/isocentre or the legacy +z beam-start translation, not both')
    if args.target=='water':water_target(EXPERIMENTS['film17'],args.water_size_mm,args.dose_spacing_mm)
    elif not np.isfinite(args.dose_spacing_mm).all() or min(args.dose_spacing_mm)<=0:raise ValueError('Dose voxel spacing must be finite and positive')
    if args.target=='ct':
        if args.source_model not in ('phase-space','exit-disc'):raise ValueError('CT dose supports saved phase space or a direct exit disc')
        if args.ct is None or args.body_mask is None:raise ValueError('Select the CT and its aligned Body mask')
        if args.ct_positioning=='patient' and args.target_mask is None:raise ValueError('Patient positioning requires an aligned target/lesion mask')
    if args.beam_vector is not None and args.gantry_angle_deg is not None:raise ValueError('Choose a beam vector or polar/azimuth angles')
    unit_direction(args.beam_direction,beam_vector(args))


def beam_vector(args):
    return angular_direction(args.gantry_angle_deg,args.couch_angle_deg) if args.gantry_angle_deg is not None else args.beam_vector


def saved_metadata(path,requested_stage='auto'):
    upstream,stage=input_metadata(path)
    if stage == 'diagnostic':
        raise ValueError('This diagnostic phase-space plane cannot be replayed. Select a downstream Z recording.')
    if stage not in ('applicator-exit','post-collimator'):raise ValueError('Saved phase-space stage is missing from its provenance')
    if requested_stage!='auto' and requested_stage!=stage:raise ValueError('Requested replay stage disagrees with saved file metadata')
    if upstream is None or upstream.get('status')!='complete':raise ValueError('Replay needs completed source metadata next to the phase-space file')
    require_target_free(upstream)
    if stage=='applicator-exit' and upstream.get('components',{}).get('collimator_present'):
        raise ValueError('Select phase space after the final collimator, not the pre-collimator recording')
    return upstream


def saved_input(path,requested_stage='auto'):
    from minibeam.analysis.phase_space import geometry
    return saved_metadata(path,requested_stage),geometry(path)


def final_exit(upstream,phase):
    g=upstream.get('geometry',{})
    if g.get('final_collimator_exit_mm') is not None:return float(g['final_collimator_exit_mm'][2])
    if upstream.get('components',{}).get('collimator_present') and g.get('collimator_size_mm'):
        return float(g['collimator_z_mm']+g['collimator_size_mm'][2]/2)
    return float(upstream.get('source',{}).get('exit_z_mm',phase['z_max']))


def geometry_report(args,upstream=None,phase=None):
    diameter=args.applicator_mm;radius=diameter/2
    head=selected_head(args)
    if head is not None:
        radius = head['applicator_geometry']['inner_diameter_mm'] / 2
    coll=selected_collimation(args,head)
    source_z=-head['exit_z_mm'] if head is not None else 0.
    if upstream is not None:
        inherited=upstream.get('components',{})
        app_name=inherited.get('applicator','')
        diameter=int(inherited.get('applicator_mm',upstream.get('source',{}).get('applicator_mm',app_name.removeprefix('disc') if app_name.startswith('disc') else diameter)))
        radius=(inherited.get('applicator_settings') or {}).get('radius_mm',diameter/2)
        coll=deepcopy(inherited.get('collimator_settings'))
        if coll is None:
            shape=deepcopy(inherited.get('pattern_settings'));jaws=deepcopy(inherited.get('jaw_settings'))
            mode='jaws' if jaws else 'template' if shape and inherited.get('collimator_present') else 'open'
            coll=dict(mode=mode,downstream_z_mm=final_exit(upstream,phase),pattern=inherited.get('pattern','open'),
                template=shape if mode=='template' else None,jaws=jaws,rotation_deg=(jaws or {}).get('rotation_deg',0.))
        source_z=phase['z_mean']
    if args.source_model=='exit-disc' and args.source_radius_mm is not None:radius=args.source_radius_mm
    last=coll['downstream_z_mm']
    front=last+args.clearance_mm
    if args.target=='water' and phase and phase['z_max']>=front:raise ValueError('Target gap must place the target downstream of every saved incident position')
    shape=coll.get('template')
    jaws=coll.get('jaws')
    jaw_edge=max(pair['half_width_mm'] for pair in jaws['pairs']) if jaws else None
    size=list(args.water_size_mm);spacing=list(args.dose_spacing_mm)
    g=dict(name='electronFLASH',source_z_mm=source_z,source_radius_mm=radius,
        phantom_size_mm=size,phantom_z_mm=front+size[2]/2,water_entrance_mm=[0.,0.,front],
        dose_spacing_mm=spacing,dose_grid_size=np.rint(np.asarray(size)/spacing).astype(int).tolist(),
        target_present=args.target=='water',phase_plane_recorded=args.target=='beam',phase_plane_z_mm=last+.002,phase_plane_thickness_mm=.001,
        phase_space_stage='post-collimator',final_collimator_exit_mm=[0.,0.,last],
        collimator_z_mm=(shape['center_z_mm'] if shape else (coll.get('upstream_z_mm',last)+last)/2),
        collimator_size_mm=shape['block_size_mm'] if shape else [2*jaw_edge,2*jaw_edge,max(p['z_max_mm'] for p in jaws['pairs'])] if jaws else None,
        slits=shape['count'] if shape else 0,slit_width_mm=shape['width_mm'] if shape else None,
        slit_length_mm=shape['length_mm'] if shape else None,pitch_mm=shape['pitch_mm'] if shape else None)
    if head is not None:g.update(head_layers=head['layers'],head_offset_mm=source_z,head_start_z_mm=source_z)
    if args.target == 'beam':
        g['phase_space_planes'] = phase_planes(coll, args.phase_space_planes_mm, head,
                                               x_positions=args.phase_space_x_planes_mm,
                                               y_positions=args.phase_space_y_planes_mm)
    if upstream is not None:
        g['phase_plane_z_mm'] = float(phase['z_mean'])
        for key in ('head_layers','head_offset_mm','head_start_z_mm','beam_center_xy_mm'):
            if key in upstream.get('geometry',{}):g[key]=deepcopy(upstream['geometry'][key])
    components=dict(machine='electronFLASH',source_model=args.source_model,model_revision='full-beamline-hco-v1' if args.source_model=='full-machine' else 'exit-disc-v1',
        applicator=f'disc{diameter}',applicator_mm=diameter,applicator_settings=dict(radius_mm=radius,exit_z_mm=0.),
        field_mode=coll['mode'],pattern=coll.get('pattern','open'),collimator_present=args.source_model!='phase-space' and coll['mode']!='open',collimator_settings=coll,
        pattern_settings=shape,jaw_settings=coll.get('jaws'))
    if head is not None:
        components['energy_geometry']=deepcopy(head['energy_geometry'])
        components['applicator_settings'].update(head['applicator_geometry'])
        if head['energy_geometry']['validation_status']!='reference geometry':components['model_revision']='full-beamline-hco-energy-v2'
    if upstream is not None:
        components.update(inherited_beam_components=deepcopy(upstream.get('components')),
            model_revision=inherited.get('model_revision','historical saved beam'),
            applicator_settings=deepcopy(inherited.get('applicator_settings',dict(radius_mm=radius,exit_z_mm=0.))))
        if inherited.get('energy_geometry'):components['energy_geometry']=deepcopy(inherited['energy_geometry'])
    result=dict(kind='beam_phase_space' if args.target=='beam' else 'water_box',geometry=g,components=components)
    if args.target=='water':
        label, material = TARGET_MATERIALS[args.target_material]
        result['target_material'] = dict(id=args.target_material, label=label, token=material)
        from .water_placement import requested,placement
        if requested(args):
            plan=placement(size,args.beam_direction,beam_vector(args),args.beam_target_mm,
                phase['z_max'] if phase is not None else last,args.clearance_mm,g.get('beam_center_xy_mm',[0.,0.]))
            result['water_placement']=plan
            g.update(phantom_z_mm=plan['water_center_world_mm'][2],water_world_bounds_mm=plan['world_bounds_mm'],
                phantom_center_world_mm=plan['water_center_world_mm'],phantom_rotation=plan['native_to_world_rotation'])
            rotation=np.asarray(plan['native_to_world_rotation'])
            native_center=np.asarray(plan['native_center_mm']);world_center=np.asarray(plan['water_center_world_mm'])
            g['water_entrance_mm']=(world_center+rotation@(np.array([0.,0.,0.])-native_center)).tolist()
            g['water_entrance_definition']='Native z=0 face centre in world coordinates; not the beam-entry face for oblique fields'
    return result


def build(values):
    args=normalize(values);validate(args)
    if args.target=='ct':return build_ct(args)
    import opengate as gate
    from minibeam.io.phase_space_cache import prepare_forward, cached_fingerprint
    output=prepare_output(args.output)
    sim=gate.Simulation();sim.output_dir=str(output);sim.number_of_threads=args.threads;sim.random_seed=args.seed
    sim.progress_bar=os.environ.get("EFSIM_PROGRESS") == "1";sim.visu=False;sim.check_volumes_overlap=True
    sim.world.size=[4000.,4000.,4000.];sim.world.material='G4_AIR'
    upstream=phase=None
    if args.source_model=='phase-space':upstream,phase=saved_input(args.phase_space,args.phase_space_stage)
    record=geometry_report(args,upstream,phase)
    if upstream:
        from .phase_space_source import inherit_air
        sim.world.material=inherit_air(sim,upstream)
    coll=record['components']['collimator_settings'];g=record['geometry']
    if args.source_model=='full-machine':
        from .electronflash_full import add_full_machine
        source,files=add_full_machine(sim,args.applicator,0.,events_per_worker(args.events,args.threads),args.energy_mev,
            geometry_profile=args.geometry_profile,applicator_length_mm=args.applicator_length_mm,
            applicator_bore_mm=args.applicator_bore_mm,applicator_material=args.applicator_material)
        sim.world.material=source['air_material']
    elif args.source_model=='exit-disc':
        from .electronflash import add_exit_source
        from .setups import Applicator
        radius=args.source_radius_mm or args.applicator_mm/2
        spectrum=args.spectrum or DEFAULT_SPECTRUM
        add_exit_source(sim,Applicator(radius_mm=radius,exit_z_mm=0.),spectrum,events_per_worker(args.events,args.threads),args.particle)
        source=dict(air_material='G4_AIR',model='effective applicator-exit disc',particle=args.particle,radius_mm=radius,exit_z_mm=0.,source_z_mm=0.,direction=[0,0,1],spectrum=fingerprint(spectrum),approximation=True)
        files=[fingerprint(Path(__file__).with_name('electronflash.py'))]
    else:
        from .phase_space_source import replay_execution
        execution=replay_execution(args.events,args.replay_threads,phase['forward_entries'])
        count=execution['events'];args.replay_threads=execution['threads'];sim.number_of_threads=args.replay_threads
        incident=output/'incident.root';prepare_forward(args.phase_space,incident,overwrite=True,max_records=None if count==phase["forward_entries"] else count)
        add_particle_source(sim,incident,count,args.replay_threads,args.batch_size)
        source=dict(model='saved phase-space replay',phase_space=cached_fingerprint(args.phase_space),original_source_histories=original_histories(upstream),
            available_forward_records=phase['forward_entries'],replayed_records=count,replay_all_forward_records=count==phase['forward_entries'],
            upstream_run=upstream,phase_space_geometry=phase,recycling=False,replay_execution=execution,air_material=sim.world.material)
        args.events=count;files=[fingerprint(Path(__file__).with_name('phase_space_source.py'))]
    physics=dict(name=PHYSICS.get(args.physics,args.physics),world_cut_mm=args.world_cut_mm,collimator_cut_mm=args.collimator_cut_mm,phantom_cut_mm=args.phantom_cut_mm)
    sim.physics_manager.physics_list_name=physics['name'];sim.physics_manager.set_production_cut('world','all',args.world_cut_mm)
    if args.source_model!='phase-space':
        coll=collimation.build(sim,coll,args.collimator_cut_mm)
        record['components'].update(collimator_settings=coll,jaw_settings=coll.get('jaws'))
    if args.target=='beam':
        width = 2 * max(abs(source.get('bounds_min_mm', [-g['source_radius_mm']])[0]), g['source_radius_mm']) + 2.
        add_phase_planes(sim, g['phase_space_planes'], max(width, 1002.))
    else:
        size=np.asarray(args.water_size_mm);front=g['water_entrance_mm'][2]
        sim.world.size=np.maximum(sim.world.size,2*(size/2+[0,0,front+size[2]/2]+10)).tolist()
        material = record['target_material']['token']
        if not material.startswith('G4_'):
            from .egs_machine import register_materials
            record['target_material']['definition'] = definition = register_materials(sim, [material])[material]
            material = definition['gate_name']
        record['target_material']['gate_name'] = material
        phantom=sim.add_volume('Box','phantom');phantom.size=size.tolist();phantom.translation=[0.,0.,g['phantom_z_mm']];phantom.material=material
        if record.get('water_placement'):
            plan=record['water_placement'];phantom.translation=plan['water_center_world_mm'];phantom.rotation=np.asarray(plan['native_to_world_rotation'])
            bounds=np.asarray(plan['world_bounds_mm'])
            sim.world.size=np.maximum(sim.world.size,2*(np.max(np.abs(bounds),axis=0)+10)).tolist()
        sim.physics_manager.set_production_cut('phantom','all',args.phantom_cut_mm)
        actor=sim.add_actor('DoseActor','phantom_dose');actor.attached_to='phantom';actor.output_filename='phantom.mhd';actor.output_coordinate_system='global'
        actor.size=g['dose_grid_size'];actor.spacing=args.dose_spacing_mm;actor.dose.active=True;actor.edep_uncertainty.active=True
        if args.target_material != 'water':
            actor.score_in = 'material'
    stats=sim.add_actor('SimulationStatisticsActor','stats');stats.output_filename='stats.json';stats.track_types_flag=True
    from . import source_counts
    record.update(schema_version=2,transport_engine='OpenGATE',simulation_script=fingerprint(__file__),source=source,physics=physics,
        model_files=[fingerprint(__file__),fingerprint(collimation.__file__),fingerprint(source_counts.__file__),*files],
        run=dict(events=args.events,threads=sim.number_of_threads,seed=args.seed,event_units='replayed particle records' if upstream is not None else 'source particle histories'),
        transport_mode='phase-space replay' if upstream is not None else 'coupled source, collimator and target' if args.target=='water' else 'target-free beam generation',
        dose_units='Gy accumulated over transported particles; original source-history normalization is separate')
    if args.target=='water' and args.target_material != 'water':
        record['dose_units'] = f"Gy to {record['target_material']['label']}, accumulated over transported particles"
    if record.get('water_placement'):
        record['model_files'].append(fingerprint(Path(__file__).with_name('water_placement.py')))
    if args.beam_start_mm is not None:
        from .beam_placement import apply
        apply(sim,record,args.beam_start_mm)
    return sim,stats,record


def build_ct(args):
    spec=importlib.util.spec_from_file_location('electronflash_ct',REPO/'simulations/ct.py')
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    options=copy(args);options.threads=args.replay_threads if args.source_model=='phase-space' else args.threads
    options.ct_center_mm=None;options.beam_vector=beam_vector(args)
    if args.source_model=='phase-space':saved_metadata(args.phase_space,args.phase_space_stage)
    return module.build(options)


def configuration_tokens(values,repo,output=None):
    parser=argparse.ArgumentParser();arguments(parser)
    tokens=['--output',str(output or Path(repo)/'runs/geometry-preview')]
    fields={action.dest:action for action in parser._actions}
    for key,value in values.items():
        dest=key.replace('-','_')
        if dest not in fields or dest in ('output','dry_run') or value in ('',None):continue
        action=fields[dest]
        if isinstance(action,argparse._StoreTrueAction):
            if value is True:tokens.append('--'+key)
        else:
            parts=[str(part) for part in value] if isinstance(value,(list,tuple)) else str(value).replace(',',' ').split()
            if dest in ('phase_space','ct','body_mask','target_mask','spectrum','structures','ct_air_keep_mask'):parts=[str(Path(repo)/str(value)) if not Path(str(value)).expanduser().is_absolute() else str(Path(str(value)).expanduser())]
            if action.type in (float,int):
                from decimal import Decimal
                try:parts=[format(Decimal(part),'f') if 'e' in part.lower() else part for part in parts]
                except ArithmeticError:raise ValueError(f'Invalid numeric setting: {key}') from None
            if action.nargs is None:parts=[' '.join(parts)]
            if key=='beam-direction':tokens.append('--beam-direction='+str(value))
            else:tokens.extend(['--'+key,*parts])
    return tokens


def preview(values,repo):
    parser=argparse.ArgumentParser();arguments(parser)
    try:args=normalize(parser.parse_args(configuration_tokens(values,repo)))
    except SystemExit:raise ValueError('Check the simulation settings for the geometry preview') from None
    validate(args)
    upstream=phase=None
    if args.source_model=='phase-space':
        upstream=saved_metadata(args.phase_space,args.phase_space_stage)
        plane = phase_plane_metadata(args.phase_space, upstream)
        g=upstream.get('geometry',{});z=plane['z_mm'] if plane else g.get('phase_plane_z_mm')
        if z is None:raise ValueError('Saved phase-space plane coordinates are missing')
        phase=dict(z_mean=z,z_max=z+(plane['thickness_mm'] if plane else g.get('phase_plane_thickness_mm',.001))/2)
    report=geometry_report(args,upstream,phase)
    if args.target=='ct':
        if phase is None:phase=dict(z_max=report['components']['collimator_settings']['downstream_z_mm'])
        import SimpleITK as sitk
        from .ct_geometry import placement,patient_placement,read_image_geometry,align_saved_axis
        from minibeam.io.ct import read_ct
        image=read_ct(args.ct,args.ct_series_id);native=read_image_geometry(image)
        if args.ct_positioning=='patient':
            plan=patient_placement(image,sitk.ReadImage(str(args.body_mask)),sitk.ReadImage(str(args.target_mask)),
                args.beam_direction,args.beam_target_mm,phase['z_max'],args.clearance_mm,beam_vector(args))
        else:
            target=args.beam_target_mm
            if target is None and args.target_mask:
                from .ct_geometry import mask_properties
                target=mask_properties(image,sitk.ReadImage(str(args.target_mask)),'Target')['centroid_mm']
            plan=placement(image,args.beam_direction,target,phase['z_max'],args.clearance_mm,beam_vector=beam_vector(args))
        plan=align_saved_axis(plan,upstream)
        from .ct_geometry import aperture_settings
        plan.update(aperture_settings(report['components']))
        report.update(kind='ct_direct' if args.source_model=='exit-disc' else 'ct_replay',beam_placement=plan)
        report['geometry'].update(target_present=True,ct_extent_mm=native['extent'].tolist(),ct_center_mm=plan['ct_center_mm'],
            ct_rotation=plan['ct_rotation'],ct_world_bounds_mm=plan['ct_world_bounds_mm'],
            phantom_size_mm=native['extent'].tolist(),phantom_z_mm=plan['ct_center_mm'][2],
            dose_grid_size=np.ceil(native['extent']/args.dose_spacing_mm).astype(int).tolist())
    if args.beam_start_mm is not None:
        from .beam_placement import placement,update_report
        report['source']=dict(upstream_run=upstream,phase_space_stage='post-collimator')
        update_report(report,placement(report,args.beam_start_mm))
    return report


def main(argv=None,defaults=None):
    parser=argparse.ArgumentParser(description=__doc__);arguments(parser)
    if defaults:parser.set_defaults(**defaults)
    requested = parser.parse_args(argv)
    args=normalize(requested);validate(args)
    settings={key:str(value) if isinstance(value,Path) else value for key,value in vars(args).items()}
    if args.dry_run:print(json.dumps(settings,indent=2));return
    if args.jobs != 1 or args.prepare_only:
        from .native_jobs import api
        api()  # Fail before preparing large source/CT inputs on an old Gate.
    root=prepare_output(args.output)
    import faulthandler
    from minibeam.io.resources import ResourceRecorder
    from .resume import run_lock
    faulthandler.enable()
    # The CLI already has its own process. In a field plan the parent launches
    # one CLI per field, so a second Gate subprocess duplicates state needlessly.
    with run_lock(root):
        if (root/'run.json').exists():raise FileExistsError('This folder already contains a run. Choose a new output folder to preserve it.')
        from minibeam.io.phase_space_cache import write_json
        from minibeam.io.resources import check_capacity
        from .native_jobs import resolve_automatic_jobs
        check_capacity(root)
        write_json(root/'settings.json', settings)
        with ResourceRecorder(root/'resources.jsonl') as resources:
            sim,_,record=build(args)
            run = record['run']
            if args.jobs == 'auto':
                resolve_automatic_jobs(args, run['events'], run['threads'])
                settings.update(jobs=args.jobs, job_workers=args.job_workers)
                write_json(root/'settings.json', settings)
            if requested.job_workers > args.job_workers:
                print(f'Automatic sizing reduced the worker limit from {requested.job_workers} '
                      f'to {args.job_workers}.', flush=True)
            job_label = 'job' if args.jobs == 1 else 'jobs'
            thread_label = 'thread' if run['threads'] == 1 else 'threads'
            print(f"Transport: {run['events']:,} total events · {args.jobs} {job_label} · "
                  f"{args.job_workers} simultaneous × {run['threads']} {thread_label}", flush=True)
            check_capacity(root, record, args.jobs, args.job_workers)
            record['execution']=dict(transport_in_workflow_process=args.jobs==1,resource_log=resources.path.name)
            if args.target!='beam':
                record['delivery_request']=dict(working_point=args.working_point)
            if args.prescription_gy is not None:
                record['prescription_request']=dict(dose_gy=args.prescription_gy,isodose_percent=args.prescription_isodose_percent,
                                                    reference=args.prescription_reference)
            if args.prepare_only:
                from .native_jobs import prepare
                bundle = prepare(sim, record, root, args.jobs, args.job_workers)
                print(f"Prepared {args.jobs} native jobs for a cluster or shared machine: {root}", flush=True)
                print(f"Next steps: {bundle['readme']}", flush=True)
                return
            if args.jobs>1:
                from .native_jobs import execute
                run_simulation(sim,record,root,transport=lambda:execute(sim,record,root,args.jobs,args.job_workers))
            else:
                run_simulation(sim,record,root,start_new_process=False)
    print('Completed:',root)
