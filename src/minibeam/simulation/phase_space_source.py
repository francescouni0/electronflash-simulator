"""Replay saved crossings at their original world coordinates, without recycling."""
import json
from pathlib import Path

from minibeam.analysis.phase_space import geometry
from minibeam.io.phase_space_cache import cached_fingerprint, prepare_forward
from minibeam.io.runs import fingerprint
from minibeam.io.source import events_per_worker


STAGES = ("applicator-exit", "post-collimator")


def replay_execution(requested_events, requested_threads, available):
    """Preserve every record in replay-all mode with equally sized worker ranges."""
    count = available if requested_events is None else requested_events
    if type(count) is not int or type(requested_threads) is not int or count <= 0 or requested_threads <= 0:
        raise ValueError("Replay records and threads must be positive integers")
    if count > available:
        raise ValueError("Replay events exceed available records; particle recycling is disabled")
    threads = requested_threads
    if requested_events is None and count % threads:
        threads = next(n for n in range(min(threads, count), 0, -1) if count % n == 0)
        print(f"Replay all {count:,} records: using {threads} threads instead of {requested_threads} "
              "so every record is transported once; no records are dropped or recycled.", flush=True)
    events_per_worker(count, threads)
    return dict(events=count, threads=threads, requested_threads=requested_threads)


def require_target_free(upstream):
    """Reject target influence even when it was inherited through an intermediate replay."""
    while isinstance(upstream, dict):
        source=upstream.get("source", {})
        if upstream.get("kind") in ("slab", "water_box", "ct_replay", "ct_direct") or source.get("upstream_target_present"):
            raise ValueError("Generate target-free phase space; this beam includes a water/CT target's influence")
        upstream=source.get("upstream_run")


def input_metadata(path):
    """Read small provenance files without scanning the ROOT particle records."""
    path = Path(path)
    sidecar = path.with_suffix(".json")
    selection = json.loads(sidecar.read_text()) if sidecar.is_file() else {}
    run_path = path.parent / "run.json"
    upstream = selection.get("upstream_run")
    if upstream is None and run_path.is_file():
        upstream = json.loads(run_path.read_text())
    plane = phase_plane_metadata(path, upstream, selection)
    stage = (plane['stage'] if plane else
             {"applicator_exit.root": "applicator-exit", "phase_space.root": "post-collimator"}.get(
                 path.name, selection.get("phase_space_stage")))
    return upstream, stage


def phase_plane_metadata(path, upstream, selection=None):
    """Use the selected file's plane, including an exported forward-only copy."""
    path = Path(path)
    if selection is None:
        sidecar = path.with_suffix('.json')
        selection = json.loads(sidecar.read_text()) if sidecar.is_file() else {}
    planes = (upstream or {}).get('geometry', {}).get('phase_space_planes', ())
    return selection.get('phase_plane') or next((item for item in planes if item['filename'] == path.name), None)


def inherit_air(sim, upstream):
    """Reuse the incident run's transport medium rather than changing its density."""
    source=(upstream or {}).get('source',{})
    material=source.get('air_material')
    while material is None and source.get('upstream_run'):
        source=source['upstream_run'].get('source',{});material=source.get('air_material')
    if material is None or material=='G4_AIR':return 'G4_AIR'
    from .egs_machine import register_materials
    definitions=register_materials(sim,{'AIR521ICRU'})
    air=definitions['AIR521ICRU']['gate_name']
    if material!=air:raise ValueError(f'Cannot reproduce saved air material: {material}')
    return air


def original_histories(upstream):
    """Keep original histories distinct from records transported by later stages."""
    upstream = upstream or {}
    if upstream.get("status") != "complete":
        return None
    if upstream.get("run", {}).get("event_units") == "replayed particle records" or upstream.get("kind") == "ct_replay":
        return upstream.get("source", {}).get("original_source_histories", upstream.get("original_source_histories"))
    return upstream.get("actual_events")


def add_particle_source(sim, path, events, threads, batch_size=10000, name="beam"):
    """Assign disjoint, contiguous record ranges to the workers."""
    n = events_per_worker(events, threads)
    source = sim.add_source("PhaseSpaceSource", name)
    source.phsp_file = str(Path(path).resolve())
    source.attached_to = "world"
    source.position_key = "PrePosition"
    source.direction_key = "PreDirection"
    source.energy_key = "KineticEnergy"
    source.weight_key = "Weight"
    source.PDGCode_key = "PDGCode"
    source.particle = None
    source.global_flag = True
    from .source_counts import set_source_counts
    set_source_counts(source, n, threads)
    source.batch_size = min(batch_size, n)
    source.entry_start = 0 if threads == 1 else [i*n for i in range(threads)]
    return source


def prepare_replay(args):
    if args.phase_space is None:
        raise ValueError("Choose a ROOT input with --phase-space")
    path = Path(args.phase_space).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f"Phase-space input not found: {path}")
    phase = geometry(path)
    upstream, known_stage = input_metadata(path)
    stage = known_stage if args.phase_space_stage == "auto" else args.phase_space_stage
    args.phase_space_stage = stage
    if stage not in STAGES:
        raise ValueError("Select applicator-exit or post-collimator phase space")
    run_path = path.parent / "run.json"
    if known_stage and known_stage != stage:
        raise ValueError(f"This file was recorded at {known_stage}; select that replay stage")
    components = (upstream or {}).get("components", {})
    upstream_app = components.get("applicator")
    upstream_pattern = components.get("pattern")
    if args.applicator and upstream_app and args.applicator != upstream_app:
        raise ValueError("Replay cannot change the applicator that produced the phase space")
    args.applicator = args.applicator or upstream_app
    if stage == "post-collimator":
        if args.pattern and upstream_pattern and args.pattern != upstream_pattern:
            raise ValueError("To change the minibeam pattern, replay applicator-exit.root instead")
        args.pattern = args.pattern or upstream_pattern
    args.case = args.case or (upstream or {}).get("geometry", {}).get("name", "film17")
    physics = (upstream or {}).get("physics", {})
    args.physics = args.physics or physics.get("name", "standard")
    for name, default in (("world_cut_mm", .1), ("collimator_cut_mm", .01), ("phantom_cut_mm", .01)):
        if getattr(args, name, None) is None:
            setattr(args, name, physics.get(name, default))
    if getattr(args, "source_radius_mm", None) is not None or args.spectrum is not None or args.particle != "e-":
        raise ValueError("Replay preserves the saved particles, spectrum and positions; source overrides do not apply")
    available = phase["forward_entries"]
    if available == 0:
        raise ValueError("The file contains no forward (+z) particle records")
    requested = args.events
    execution = replay_execution(requested, args.threads, available)
    args.events, args.threads = execution['events'], execution['threads']
    if args.batch_size <= 0:
        raise ValueError("Replay batch size must be positive")
    target_present = (upstream or {}).get("kind") in ("slab", "water_box")
    if target_present:
        print("Input was recorded with a target present. Forward selection retains its influence; "
              "use a full --phase-space-only run for a reusable incident beam.", flush=True)
    return dict(model="saved phase-space replay", phase_space=cached_fingerprint(path),
        phase_space_stage=stage, phase_space_geometry=phase, selection="PreDirection_Z > 0",
        available_forward_records=available, replayed_records=args.events,
        replay_all_forward_records=args.events == available, recycling=False,
        replay_execution=execution,
        original_source_histories=original_histories(upstream),
        upstream_target_present=target_present, upstream_run=upstream,
        upstream_metadata=fingerprint(run_path) if run_path.is_file() else None,
        particle="from saved PDGCode", radius_mm=None, direction="from saved PreDirection")


def add_replay_source(sim, args, report, output):
    # Normalize Gate's ROOT schema: direct input can fail subprocess pickling in Gate 10.0.2.
    incident = output / "incident.root"
    prepare_forward(Path(report["phase_space"]["path"]), incident, overwrite=True,
                    max_records=None if report["replay_all_forward_records"] else args.events)
    add_particle_source(sim, incident, args.events, args.threads, args.batch_size)
    report["incident_file"] = fingerprint(incident)
    report["record_selection"] = "All forward records" if report["replay_all_forward_records"] else "First requested forward records"
    return report
