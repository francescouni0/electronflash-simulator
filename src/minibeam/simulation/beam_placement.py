"""Translate an intact beam assembly relative to the fixed water entrance.

X/Y are measured from the box centre. Z is measured from its upstream face,
so negative Z is in air. Direction stays +z. The reference is the exit disc,
the full-machine applicator exit, or the saved replay plane.
"""
import numpy as np


def replay_frame(source, default_exit_mm):
    """Align newly generated downstream volumes with an already placed saved beam."""
    upstream = source.get("upstream_run") or {}
    xy = upstream.get("geometry", {}).get("beam_center_xy_mm", [0., 0.])
    applicator = upstream.get("components", {}).get("applicator_settings") or {}
    return np.asarray([*xy, applicator.get("exit_z_mm", default_exit_mm)-default_exit_mm])


def reference_position(report):
    g = report["geometry"]
    if "beam_reference_position_mm" in g:
        return np.asarray(g["beam_reference_position_mm"])
    model = report["components"]["source_model"]
    xy = g.get("beam_center_xy_mm", [0., 0.])
    z = g["source_z_mm"]
    if model == "full-machine":
        z = report["components"]["applicator_settings"]["exit_z_mm"]
    elif model == "phase-space":
        upstream = report["source"].get("upstream_run") or {}
        geometry = upstream.get("geometry", {})
        xy = geometry.get("beam_center_xy_mm", xy)
        if report["source"].get("phase_space_stage") == "applicator-exit":
            settings = upstream.get("components", {}).get("applicator_settings") or {}
            z = settings.get("exit_z_mm", z-.1) + .1
        else:
            z = geometry.get("phase_plane_z_mm", z)
    return np.asarray([*xy, z], dtype=float)


def placement(report, start_mm):
    start = np.asarray(start_mm, dtype=float)
    if start.shape != (3,) or not np.isfinite(start).all():
        raise ValueError("Beam start needs three finite coordinates (X Y Z in mm)")
    g = report["geometry"]
    model = report["components"]["source_model"]
    entrance = g["phantom_z_mm"] - g["phantom_size_mm"][2]/2
    reference = reference_position(report)
    delta = np.array([start[0], start[1], entrance+start[2]])-reference
    plane_end = g["phase_plane_z_mm"] + delta[2] + g["phase_plane_thickness_mm"]/2
    if start[2] >= 0 or plane_end >= entrance:
        raise ValueError("Move the beam start upstream (negative Z), leaving its scoring plane before the water")
    return dict(start_mm=start.tolist(), translation_mm=delta.tolist(), reference_position_mm=reference.tolist(),
                reference="applicator exit" if model == "full-machine" else "saved beam plane" if model == "phase-space" else "exit disc",
                direction=[0., 0., 1.], origin="water entrance centre; X/Y from box centre; Z along +z; mm")


def update_report(report, plan):
    """Record world coordinates and the water-relative starting point."""
    delta = np.asarray(plan["translation_mm"])
    g = report["geometry"]
    g["beam_reference_position_mm"] = (np.asarray(plan["reference_position_mm"])+delta).tolist()
    g["beam_center_xy_mm"] = g["beam_reference_position_mm"][:2]
    for key in ("source_z_mm", "collimator_z_mm", "phase_plane_z_mm", "head_offset_mm", "head_start_z_mm"):
        if g.get(key) is not None:
            g[key] += float(delta[2])
    if g.get('final_collimator_exit_mm') is not None:
        g['final_collimator_exit_mm']=(np.asarray(g['final_collimator_exit_mm'])+delta).tolist()
    g["source_position_mm"] = [*g["beam_center_xy_mm"], g["source_z_mm"]]
    report["beam_placement"] = plan
    components = report["components"]
    components["applicator_settings"]["exit_z_mm"] += float(delta[2])
    if components.get("pattern_settings"):
        components["pattern_settings"]["center_z_mm"] += float(delta[2])
    coll=components.get('collimator_settings')
    if coll:
        for key in ('upstream_z_mm','downstream_z_mm'):
            if key in coll:coll[key]+=float(delta[2])
    if components.get('jaw_settings'):
        components['jaw_settings']['z_anchor_mm']+=float(delta[2])
    for key in ("source_z_mm", "exit_z_mm"):
        if key in report["source"]:
            report["source"][key] += float(delta[2])
    for key in ('bounds_min_mm','bounds_max_mm'):
        if key in report['source']:report['source'][key]=(np.asarray(report['source'][key])+delta).tolist()
    report["source"]["applied_translation_mm"] = plan["translation_mm"]


def apply(sim, report, start_mm):
    """Move beam volumes and source together; preserve saved energies/directions/weights."""
    import opengate as gate
    plan = placement(report, start_mm)
    delta = np.asarray(plan["translation_mm"]) * gate.g4_units.mm
    for volume in sim.volume_manager.volumes.values():
        if volume.name not in ("world", "phantom") and volume.mother == "world":
            volume.translation = (np.asarray(volume.translation)+delta).tolist()
    for source in sim.source_manager.sources.values():
        if report["components"]["source_model"] == "phase-space":
            source.translate_position = True
        source.position.translation = (np.asarray(source.position.translation)+delta).tolist()
    # This conservative bound retains the original world and every moved component.
    sim.world.size = (np.asarray(sim.world.size)+2*np.abs(delta)).tolist()
    update_report(report, plan)
