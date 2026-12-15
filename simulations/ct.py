"""Score dose from a saved beam or an effective disc through a native-coordinate CT."""
from __future__ import annotations

import argparse
import os
import json
from pathlib import Path
import numpy as np

from minibeam.analysis.phase_space import geometry as phase_geometry
from minibeam.io.source import PHYSICS
from minibeam.io.runs import fingerprint, prepare_output, run_simulation


# Re-export these helpers for existing scripts and notebooks.
from minibeam.simulation.ct_geometry import (
    DIRECTIONS, read_image_geometry, get_ct_rotation, transformed_bounds,
    get_ct_center, placement, patient_placement, mask_properties, align_saved_axis,
)
from minibeam.simulation.phase_space_source import add_particle_source, input_metadata, original_histories, require_target_free, inherit_air, replay_execution


def build(args):
    import opengate as gate
    # Load Gate before ITK to avoid the installed Gate 10.0.2 static-TLS conflict.
    import SimpleITK as sitk
    from opengate.geometry.materials import HounsfieldUnit_to_material

    for value in [args.clearance_mm, args.density_tolerance_g_cm3]:
        if not np.isfinite(value) or value <= 0:
            raise ValueError("Clearance, dose spacing and density tolerance must be finite and positive")
    requested_spacing = np.asarray(args.dose_spacing_mm, dtype=float)
    if requested_spacing.shape not in ((), (3,)) or not np.isfinite(requested_spacing).all() or np.any(requested_spacing <= 0):
        raise ValueError("CT dose spacing must be one or three finite positive dimensions")
    if args.batch_size <= 0 or args.seed <= 0:
        raise ValueError("Batch size and seed must be positive")
    from minibeam.simulation.ct_preparation import load_cached_ct, prepare_ct, install_image, AIR_MATERIAL_ROW
    print(f"Loading CT: {args.ct}",flush=True)
    image, ct_input, native_hash, native_cache = load_cached_ct(args.ct, getattr(args, "ct_series_id", None))
    original_image = image
    body = sitk.ReadImage(str(args.body_mask)) if getattr(args,'body_mask',None) else None
    from minibeam.simulation.ct_resources import grid_geometry
    planned_grid = grid_geometry(image,getattr(args,"ct_voxel_mm",None))
    print(f"CT grid: {np.prod(image.GetSize()):,} native voxels -> {planned_grid['voxels']:,} transport voxels",flush=True)
    calibration = getattr(args, "ct_calibration", "schneider")
    if calibration not in ("schneider", "egs-ge-provisional"):
        raise ValueError("Unknown CT calibration profile")
    native = read_image_geometry(image)
    direct = getattr(args,'source_model','phase-space')=='exit-disc'
    upstream = None
    if direct:
        from minibeam.simulation.workflow import selected_collimation
        coll = selected_collimation(args)
        radius = args.source_radius_mm or args.applicator_mm/2
        phase = dict(z_max=coll['downstream_z_mm'], bounds_min_mm=[-radius,-radius,0.], bounds_max_mm=[radius,radius,coll['downstream_z_mm']])
        print(f'Direct CT disc: {2*radius:g} mm diameter, parallel source at world z=0 mm',flush=True)
    else:
        upstream, stage = input_metadata(args.phase_space)
        if stage == "diagnostic":
            raise ValueError("CT replay needs a final downstream phase-space recording")
        if stage == "applicator-exit" and (upstream or {}).get("components", {}).get("collimator_present", True):
            raise ValueError("CT replay needs the beam after tungsten; use phase_space.root")
        if not upstream or upstream.get("status") != "complete":
            raise ValueError("CT replay requires completed upstream run metadata")
        require_target_free(upstream)
        print("Preparing phase space; cached validation is reused when the input is unchanged.",flush=True)
        phase = phase_geometry(args.phase_space)
        execution = replay_execution(args.events, args.threads, phase["forward_entries"])
        args.events, args.threads = execution['events'], execution['threads']
    if getattr(args, 'ct_positioning', 'mouse') == 'patient':
        if not getattr(args, 'body_mask', None) or not getattr(args, 'target_mask', None):
            raise ValueError('Patient positioning requires aligned Body and target masks')
        if getattr(args, 'ct_center_mm', None) is not None:
            raise ValueError('Patient positioning uses an isocentre override, not a world CT centre')
        plan = patient_placement(image, body,
            sitk.ReadImage(str(args.target_mask)), args.beam_direction,
            getattr(args, 'beam_target_mm', None), phase['z_max'], args.clearance_mm,
            getattr(args, 'beam_vector', None))
        plan.update(body_mask=fingerprint(args.body_mask), target_mask=fingerprint(args.target_mask))
    else:
        target = getattr(args,'beam_target_mm',None)
        if target is None and getattr(args,'target_mask',None):
            target = mask_properties(image,sitk.ReadImage(str(args.target_mask)),'Target')['centroid_mm']
        plan = placement(image, args.beam_direction, target,
            phase["z_max"], args.clearance_mm, getattr(args, 'ct_center_mm', None), getattr(args, "beam_vector", None))
    plan = align_saved_axis(plan, upstream)
    from minibeam.simulation.ct_resources import validate_calculation
    validate_calculation(args)
    tables = Path(gate.__file__).resolve().parent / 'data'
    from minibeam.simulation.ct_calibration import ANCHORS
    image, body, transport, preparation, prepared_folder, prepared_cache = prepare_ct(
        args, original_image, body, native_cache['key'],
        [tables/'Schneider2000MaterialsTable.txt', tables/'Schneider2000DensitiesTable.txt', ANCHORS])
    zone = preparation['zone']
    if zone['cropped']:
        target_index = np.asarray(image.TransformPhysicalPointToContinuousIndex(plan['beam_target_mm']))
        if np.any(target_index < -.5) or np.any(target_index > np.asarray(image.GetSize())-.5):
            raise ValueError('The beam isocentre must lie inside the calculation zone')
        if getattr(args,'target_mask',None):
            bounds = mask_properties(original_image,sitk.ReadImage(str(args.target_mask)),'Target')['bounding_box_xyz']
            lo, hi = np.asarray(zone['index_xyz']), np.asarray(zone['index_xyz'])+zone['size_xyz']
            if np.any(np.asarray(bounds[:3]) < lo) or np.any(np.asarray(bounds[:3])+bounds[3:] > hi):
                raise ValueError('Calculation zone would truncate the selected target structure')
        def physical_center(volume):
            return np.asarray(volume.TransformContinuousIndexToPhysicalPoint(((np.asarray(volume.GetSize())-1)/2).tolist()))
        physical_to_world = np.asarray(plan['ct_rotation'])@native['direction'].T
        plan['ct_center_mm'] = (np.asarray(plan['ct_center_mm'])+physical_to_world@(physical_center(image)-physical_center(original_image))).tolist()
        lower, upper = transformed_bounds(plan['ct_center_mm'],np.asarray(plan['ct_rotation']),read_image_geometry(image)['extent'])
        plan['ct_world_bounds_mm'] = [lower.tolist(),upper.tolist()]
        plan['calculation_zone_box_clearance_mm'] = float(lower[2]-phase['z_max'])
        plan.setdefault('clearance_reference','Original uncropped CT bounding box; anatomical placement preserved')
    scoring_offset = np.zeros(3)
    enclosure = preparation.get('egg_enclosure')
    water_fill = enclosure.get('water_fill') if enclosure else None
    if enclosure:
        from minibeam.simulation.egg_enclosure import position_assembly
        scoring_offset = position_assembly(plan, image, transport, phase['z_max'], args.clearance_mm)
        zone['outside_zone'] = 'World air and the acrylic enclosure; CT anatomy is limited to the calculation zone'
        print(f"Egg enclosure: tip seated {enclosure['insertion_depth_mm']:.2f} mm into the shelf opening", flush=True)
        if water_fill:
            zone['outside_zone'] = 'World air and the water-filled acrylic enclosure; CT anatomy is limited to the calculation zone'
            print(f"Egg enclosure water: {water_fill['volume_ml']:.0f} mL to the open rim", flush=True)
    if direct:
        from minibeam.simulation.ct_geometry import check_collimator_ct_clearance
        gap=check_collimator_ct_clearance(plan,coll)
        if gap is not None:plan['collimator_ct_box_clearance_mm']=gap
    zone['mask'] = fingerprint(args.body_mask) if getattr(args,'ct_region','full')=='body' else None
    clamped_voxels = preparation['clamped_voxels']
    print(f"Calculation zone: {zone['voxels']:,} / {zone['native_voxels']:,} native voxels. {zone['outside_zone']}", flush=True)
    rotation = np.asarray(plan["ct_rotation"])
    center = np.asarray(plan["ct_center_mm"])
    lower, upper = np.asarray(plan["ct_world_bounds_mm"])
    clearance = plan["clearance_mm"]
    physics = dict(name="livermore", world_cut_mm=.1, phantom_cut_mm=.01)
    if upstream:
        physics = dict(upstream["physics"])
    if args.physics:
        physics["name"] = args.physics
    for name in ("world_cut_mm", "phantom_cut_mm"):
        value = getattr(args, name, None)
        if value is not None:
            if not np.isfinite(value) or value < 0:
                raise ValueError("Production cuts must be finite and nonnegative")
            physics[name] = value
    physics_name = PHYSICS.get(physics["name"], physics["name"])
    out = prepare_output(args.output)
    sim = gate.Simulation()
    sim.output_dir = str(out)
    sim.number_of_threads = args.threads
    sim.random_seed = args.seed
    sim.progress_bar = os.environ.get("EFSIM_PROGRESS") == "1"
    sim.visu = False
    sim.check_volumes_overlap = True
    mm = gate.g4_units.mm
    world_half = np.maximum.reduce([np.abs(lower), np.abs(upper),
        np.abs(phase["bounds_min_mm"]), np.abs(phase["bounds_max_mm"]), np.full(3, 490.)]) + 10.
    sim.world.size = 2 * world_half * mm
    sim.world.material = inherit_air(sim, upstream)
    from minibeam.simulation.ct_resources import unmapped_voxels, score_grid
    transport_report = preparation['transport']
    print(f"CT transport: {np.prod(image.GetSize()):,} native -> {transport_report['voxels']:,} voxels; "
          f"spacing {transport_report['spacing_mm']} mm", flush=True)
    ct = sim.add_volume("Image", "ct")
    output_frame = preparation['output_frame']
    install_image(prepared_folder/'gate.mhd', out/'calibrated_ct.mhd')
    ct.image = str(out/'calibrated_ct.mhd')
    exterior_air = getattr(args, 'ct_exterior_air', 'off') == 'body'
    qc = None
    if exterior_air or enclosure:
        qc = dict(structures=[dict(name='BODY', path=str(args.body_mask.resolve()), color='#22c55e')])
    if exterior_air:
        for name in ('exterior_air_mask.mhd', 'protected_material_mask.mhd'):
            install_image(prepared_folder/name, out/name)
        qc['structures'].extend([
            dict(name='Exterior air (G4_AIR)', path='exterior_air_mask.mhd', color='#38bdf8'),
            dict(name='Protected CT materials', path='protected_material_mask.mhd', color='#f59e0b')])
        qc.update(policy=transport_report['exterior_air'],
                  keep_mask=str(args.ct_air_keep_mask) if getattr(args,'ct_air_keep_mask',None) else None)
        print(f"Exterior air: {transport_report['exterior_air']['air_voxels']:,} G4_AIR voxels. "
              f"Inspect {out/'material_qc.json'}", flush=True)
    if enclosure:
        name = 'egg_enclosure_mask.mhd'
        install_image(prepared_folder / name, out / name)
        qc['structures'].append(dict(name='Acrylic enclosure (PMMA)', path=name, color='#c084fc'))
        qc['egg_enclosure'] = enclosure
    if water_fill:
        name = 'egg_water_mask.mhd'
        install_image(prepared_folder / name, out / name)
        qc['structures'].append(dict(name='Enclosure water', path=name, color='#3b82f6'))
    if qc:
        (out/'material_qc.json').write_text(json.dumps(qc,indent=2)+'\n')
    ct.material = "G4_AIR"
    ct.translation = center * mm
    ct.rotation = rotation
    if calibration == "egs-ge-provisional":
        from minibeam.simulation.ct_calibration import provisional_materials
        ct.voxel_materials, calibration_report = provisional_materials(sim,
            tables/"Schneider2000MaterialsTable.txt", args.density_tolerance_g_cm3)
        calibration_report["clamped_voxels"] = clamped_voxels
    else:
        ct.voxel_materials, _ = HounsfieldUnit_to_material(sim,
            args.density_tolerance_g_cm3 * gate.g4_units.g_cm3,
            str(tables / "Schneider2000MaterialsTable.txt"), str(tables / "Schneider2000DensitiesTable.txt"))
        calibration_report = dict(profile="stock Schneider", status="standard mapping")
    extra_materials = [list(AIR_MATERIAL_ROW)] if exterior_air or enclosure else []
    if enclosure:
        from minibeam.simulation.egg_enclosure import ACRYLIC_MATERIAL_ROW
        extra_materials.append(list(ACRYLIC_MATERIAL_ROW))
    if water_fill:
        from minibeam.simulation.egg_enclosure import WATER_MATERIAL_ROW
        extra_materials.append(list(WATER_MATERIAL_ROW))
    if extra_materials:
        ct.voxel_materials = [*extra_materials, *[list(row) for row in ct.voxel_materials]]
    if exterior_air:
        calibration_report['exterior_air'] = transport_report['exterior_air']
    missing = unmapped_voxels(transport, ct.voxel_materials)
    if missing:
        raise ValueError(f"{missing} CT voxels are outside the material-table HU domain")
    # Native children must not race to overwrite one absolute debug path.
    ct.dump_label_image = "materials.mhd" if getattr(args,'jobs',1)>1 else str(out / "materials.mhd")
    from minibeam.io.phase_space_cache import prepare_forward, cached_fingerprint
    if direct:
        from minibeam.simulation.electronflash import add_exit_source
        from minibeam.simulation.setups import Applicator
        from minibeam.io.source import DEFAULT_SPECTRUM, events_per_worker
        spectrum = args.spectrum or DEFAULT_SPECTRUM
        add_exit_source(sim,Applicator(radius_mm=radius,exit_z_mm=0.),spectrum,events_per_worker(args.events,args.threads),args.particle)
        from minibeam.simulation import collimation
        coll = collimation.build(sim,coll,args.collimator_cut_mm)
        source_report = dict(model='effective exit disc',particle=args.particle,radius_mm=radius,
            direction=[0.,0.,1.],spectrum=fingerprint(spectrum),air_material=sim.world.material,
            position_distribution='uniform disc at world z=0',direction_distribution='parallel +z')
    else:
        incident = out / "incident.root"
        prepare_forward(args.phase_space, incident, overwrite=True,
                        max_records=None if args.events == phase["forward_entries"] else args.events)
        add_particle_source(sim, incident, args.events, args.threads, args.batch_size, "replay")
        source_report = dict(air_material=sim.world.material, model="saved phase-space replay", original_source_histories=original_histories(upstream),
            available_forward_records=phase["forward_entries"], replayed_records=args.events,
            replay_all_forward_records=args.events==phase["forward_entries"], replay_execution=execution, upstream_run=upstream)
    dose = sim.add_actor("DoseActor", "ct_dose")
    dose.attached_to = "ct"
    dose.output_filename = "ct.mhd"
    dose.output_coordinate_system = "attached_to_image"
    bounds = None
    crop_report = None
    if getattr(args, "body_mask", None) is not None:
        bounds = mask_properties(image, body, 'Body')['bounding_box_xyz'] if zone['mode']=='full' else None
        scoring_bounds = bounds if bounds is not None else [0,0,0,*image.GetSize()]
        lo = np.asarray(scoring_bounds[:3]); hi = lo + np.asarray(scoring_bounds[3:])
        crop_report = dict(mask=fingerprint(args.body_mask), index_xyz=lo.tolist(), size_xyz=(hi-lo).tolist())
    scoring = score_grid(image, args.dose_spacing_mm, bounds)
    score_extent = np.asarray(scoring['extent_mm'])
    dose.size = scoring['size_xyz']
    dose.spacing = np.asarray(scoring['spacing_mm'])*mm
    dose.translation = ((np.asarray(scoring['translation_mm']) - scoring_offset) * mm).tolist()
    print(f"CT scoring: {scoring['voxels']:,} dose voxels, {args.threads} workers. "
          "Dose spacing and transport CT spacing are independent.", flush=True)
    dose.dose.active = True
    dose.edep_uncertainty.active = True
    stats = sim.add_actor("SimulationStatisticsActor", "stats")
    stats.output_filename = "stats.json"
    stats.track_types_flag = True
    sim.physics_manager.physics_list_name = physics_name
    sim.physics_manager.set_production_cut("world", "all", physics["world_cut_mm"] * mm)
    sim.physics_manager.set_production_cut("ct", "all", physics["phantom_cut_mm"] * mm)
    metadata = dict(schema_version=1, kind="ct_direct" if direct else "ct_replay",
        run=dict(events=args.events, threads=args.threads, seed=args.seed,
                 event_units="source particle histories" if direct else "replayed particle records"),
        source=source_report,
        simulation_script=fingerprint(__file__),
        model_files=[fingerprint(Path(__file__).parents[1] / "src/minibeam/simulation" / name)
                     for name in ("ct_geometry.py", "phase_space_source.py", "source_counts.py", "ct_calibration.py", "ct_resources.py", "ct_preparation.py")],
        beam_placement=plan,
        beam_components=(upstream or {}).get("components"),
        original_source_histories=original_histories(upstream),
        physics=dict(physics, name=physics_name),
        upstream_physics=upstream.get("physics") if upstream else None,
        ct=dict(ct_input, voxel_sha256=native_hash,
                voxel_sha256_domain='original HU before material clamping',
                native_origin_mm=list(original_image.GetOrigin()), native_direction=list(original_image.GetDirection())),
        ct_calculation_zone=zone,
        beam_native_physical_direction=plan["beam_native_physical_direction"],
        ct_center_mm=center.tolist(), ct_rotation=rotation.tolist(),
        ct_world_bounds_mm=[lower.tolist(), upper.tolist()], clearance_mm=float(clearance),
        dose_size_xyz=list(dose.size), dose_spacing_mm=(score_extent / dose.size).tolist(),
        body_scoring_crop=crop_report, ct_calibration=calibration_report, ct_transport=transport_report,
        ct_preparation_cache=dict(native=native_cache, transport=prepared_cache),
        ct_material_qc=str(out/'material_qc.json') if qc else None,
        density_tolerance_g_cm3=args.density_tolerance_g_cm3,
        dose_coordinate_system="native CT physical coordinates", dose_units="Gy accumulated over source particles" if direct else "Gy accumulated over replay records")
    if enclosure:
        metadata['egg_enclosure'] = enclosure
        metadata['model_files'].append(fingerprint(Path(__file__).parents[1]/'src/minibeam/simulation/egg_enclosure.py'))
    metadata['geometry_inputs'] = {key: str(path.resolve()) for key in ('body_mask', 'target_mask', 'structures')
                                   if (path := getattr(args, key, None))}
    if direct:
        metadata['components'] = dict(source_model='exit-disc',applicator_mm=args.applicator_mm,
            applicator=f'disc{args.applicator_mm}',applicator_settings=dict(radius_mm=radius,exit_z_mm=0.),
            field_mode=coll['mode'],pattern=coll['pattern'],collimator_present=coll['mode']!='open',
            collimator_settings=coll,pattern_settings=coll.get('template'),jaw_settings=coll.get('jaws'))
        metadata['beam_components'] = metadata['components']
        metadata['model_files'].append(fingerprint(Path(__file__).parents[1]/'src/minibeam/simulation/electronflash.py'))
        metadata['model_files'].append(fingerprint(Path(__file__).parents[1]/'src/minibeam/simulation/collimation.py'))
        metadata['physics']['collimator_cut_mm'] = args.collimator_cut_mm
        from minibeam.simulation.ct_geometry import aperture_settings
        plan.update(aperture_settings(metadata['components']))
    else:
        metadata.update(phase_space=cached_fingerprint(args.phase_space),replay_event_units='transported particle records')
    if output_frame:
        metadata['ct_output_frame']=output_frame
        metadata['model_files'].append(fingerprint(Path(__file__).parents[1]/'src/minibeam/simulation/ct_output.py'))
    if getattr(args,'structures',None):
        from minibeam.io.structures import structure_definitions
        structure_path=args.structures
        if structure_path.is_file() and structure_path.suffix.lower()=='.dcm':
            from minibeam.io.structures import convert_rtstruct
            structure_path=convert_rtstruct(structure_path,original_image,out/'structures')
        definitions=structure_definitions(structure_path)
        metadata['structures']=[dict(name=item['name'],color=item['color'],mask=fingerprint(item['path'])) for item in definitions]
    return sim, stats, metadata


def add_arguments(parser):
    from minibeam.simulation.ct_resources import add_calculation_arguments
    add_calculation_arguments(parser)
    parser.add_argument("--ct", type=Path, required=True)
    parser.add_argument("--ct-voxel-mm",type=float,nargs=3,help="Transport CT spacing; blank keeps the original grid")
    parser.add_argument("--ct-series-id", help="Required when a DICOM directory contains multiple CT series")
    parser.add_argument("--structures", type=Path, help="Structure manifest or aligned mask directory")
    parser.add_argument("--phase-space", type=Path, required=True)
    parser.add_argument("--physics", help="Override physics-list alias or OpenGATE name")
    parser.add_argument("--world-cut-mm", type=float, help="Override inherited world cut")
    parser.add_argument("--phantom-cut-mm", type=float, help="Override inherited CT cut")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--events", type=int, help="Forward records; omitted uses all available")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--seed", type=int, default=20261006)
    parser.add_argument("--batch-size", type=int, default=10000)
    parser.add_argument("--beam-direction", choices=DIRECTIONS, default="+y")
    parser.add_argument("--beam-vector", type=float, nargs=3,
                        help="Arbitrary physical direction in the native CT frame; overrides the axis choice")
    parser.add_argument("--ct-center-mm", type=float, nargs=3)
    parser.add_argument("--beam-target-mm", type=float, nargs=3,
                        help="Point on the beam axis in native CT physical coordinates")
    parser.add_argument("--clearance-mm", type=float, default=.631)
    parser.add_argument("--dose-spacing-mm", type=float, default=.1)
    parser.add_argument("--density-tolerance-g-cm3", type=float, default=.05)
    parser.add_argument("--ct-calibration", choices=("schneider", "egs-ge-provisional"), default="schneider")
    parser.add_argument("--ct-positioning", choices=("mouse", "patient"), default="mouse")
    parser.add_argument("--target-mask", type=Path, help="Aligned target mask for patient positioning")
    parser.add_argument("--body-mask", type=Path, help="Aligned Body mask; crop only the dose matrix, not CT transport")


def main(args=None):
    if args is None:
        parser = argparse.ArgumentParser(description=__doc__)
        add_arguments(parser)
        args = parser.parse_args()
    simulation, stats, metadata = build(args)
    run_simulation(simulation, metadata, args.output)
    print(stats)


if __name__ == "__main__":
    main()
