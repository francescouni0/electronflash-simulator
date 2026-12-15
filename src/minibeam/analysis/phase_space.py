"""Bounded-memory, weighted diagnostics for the whole phase-space file."""
import json
import time
from pathlib import Path
import numpy as np
import uproot

REQUIRED = ["KineticEnergy", "Weight", "PDGCode", "PrePosition_X", "PrePosition_Y",
            "PrePosition_Z", "PreDirection_X", "PreDirection_Y", "PreDirection_Z"]


PARTICLE_NAMES = {11: "Electrons (e−)", 22: "Photons (γ)", -11: "Positrons (e+)"}


def spatial_maps(path, x_edges_mm, y_edges_mm, forward_only=True):
    """Sum crossing weights in x–y bins for each species, scanning all records.

    Coordinates are world coordinates from the saved scoring plane. These maps
    count crossings, including any recrossings; they are not dose or estimates
    of unique source histories. Divide by bin area for crossing density.
    """
    edges = [np.asarray(values, dtype=float) for values in (x_edges_mm, y_edges_mm)]
    if any(values.ndim != 1 or values.size < 2 or not np.isfinite(values).all()
           or np.any(np.diff(values) <= 0) for values in edges):
        raise ValueError("Spatial bin edges must be finite, increasing 1D arrays")
    x_edges, y_edges = edges
    branches = ["Weight", "PDGCode", "PrePosition_X", "PrePosition_Y",
                "PrePosition_Z", "PreDirection_Z"]
    maps, species = {}, {}
    total = selected = forward = 0
    z_min, z_max = np.inf, -np.inf
    with open(path, "rb") as stream, uproot.open(stream) as source:
        trees = [value for value in source.values() if hasattr(value, "num_entries")]
        if len(trees) != 1 or trees[0].num_entries == 0:
            raise ValueError("Phase space must have exactly one nonempty tree")
        tree = trees[0]
        if not set(branches).issubset(tree.keys()):
            raise ValueError("Phase space missing branches required for spatial maps")
        for batch in tree.iterate(branches, step_size="32 MB", library="np"):
            if not all(np.isfinite(batch[key]).all() for key in branches):
                raise ValueError("Nonfinite phase-space records")
            if np.any(batch["Weight"] < 0):
                raise ValueError("Negative phase-space weight")
            if np.any(batch["PDGCode"] != np.rint(batch["PDGCode"])):
                raise ValueError("Particle PDG identifiers must be integers")
            total += len(batch["Weight"])
            toward_film = batch["PreDirection_Z"] > 0
            forward += int(toward_film.sum())
            keep = toward_film if forward_only else np.ones(len(toward_film), dtype=bool)
            selected += int(keep.sum())
            if not keep.any():
                continue
            z_min = min(z_min, float(batch["PrePosition_Z"][keep].min()))
            z_max = max(z_max, float(batch["PrePosition_Z"][keep].max()))
            for pdg in np.unique(batch["PDGCode"][keep]):
                code = int(pdg)
                mask = keep & (batch["PDGCode"] == pdg)
                x, y, weight = (batch[key][mask] for key in
                                ("PrePosition_X", "PrePosition_Y", "Weight"))
                inside = ((x >= x_edges[0]) & (x <= x_edges[-1]) &
                          (y >= y_edges[0]) & (y <= y_edges[-1]))
                histogram = np.histogram2d(x, y, bins=edges, weights=weight)[0]
                if code not in maps:
                    maps[code] = np.zeros_like(histogram)
                    species[str(code)] = dict(name=PARTICLE_NAMES.get(code, f"PDG {code}"),
                        records=0, weight=0., records_in_map=0, weight_in_map=0.)
                maps[code] += histogram
                item = species[str(code)]
                item["records"] += int(mask.sum())
                item["weight"] += float(weight.sum())
                item["records_in_map"] += int(inside.sum())
                item["weight_in_map"] += float(weight[inside].sum())
    report = dict(entries=total, forward_entries=forward, selected_entries=selected,
        selection="PreDirection_Z > 0" if forward_only else "All crossing directions",
        coordinates="World x and y in mm at the recorded plane crossings",
        z_range_mm=[z_min, z_max] if selected else None,
        x_range_mm=[float(x_edges[0]), float(x_edges[-1])],
        y_range_mm=[float(y_edges[0]), float(y_edges[-1])],
        bins_xy=[len(x_edges)-1, len(y_edges)-1],
        map_quantity="Sum of particle crossing weights per spatial bin; not dose",
        selected_records_outside_map=sum(item["records"]-item["records_in_map"]
                                         for item in species.values()),
        species=species)
    return maps, report


def distributions(path, energy_edges_MeV, angle_edges_deg, position_edges_mm,
                  transverse_angle_edges_deg, forward_only=True):
    """Weighted spectra, polar angles and x/y versus direction-angle maps.

    Every crossing is scanned in chunks, without random subsampling. Angles
    refer to world +z; transverse angles are atan2(direction_x/y, direction_z).
    Each species keeps its population scale. No dose is inferred from counts.
    """
    edges = [np.asarray(values, dtype=float) for values in
             (energy_edges_MeV, angle_edges_deg, position_edges_mm, transverse_angle_edges_deg)]
    if any(values.ndim != 1 or values.size < 2 or not np.isfinite(values).all()
           or np.any(np.diff(values) <= 0) for values in edges):
        raise ValueError("Distribution bin edges must be finite, increasing arrays")
    energy_edges, angle_edges, position_edges, transverse_edges = edges
    results, moments = {}, {}
    entries = forward = selected = 0
    with open(path, "rb") as stream, uproot.open(stream) as source:
        trees = [value for value in source.values() if hasattr(value, "num_entries")]
        if len(trees) != 1 or trees[0].num_entries == 0:
            raise ValueError("Phase space must have exactly one nonempty tree")
        if not set(REQUIRED).issubset(trees[0].keys()):
            raise ValueError("Phase space missing required branches")
        for batch in trees[0].iterate(REQUIRED, step_size="32 MB", library="np"):
            if not all(np.isfinite(batch[key]).all() for key in REQUIRED):
                raise ValueError("Nonfinite phase-space records")
            if np.any(batch["Weight"] < 0) or np.any(batch["KineticEnergy"] < 0):
                raise ValueError("Negative weight or kinetic energy")
            if np.any(batch["PDGCode"] != np.rint(batch["PDGCode"])):
                raise ValueError("Particle PDG identifiers must be integers")
            norm = sum(batch[f"PreDirection_{axis}"]**2 for axis in "XYZ")
            if not np.allclose(norm, 1, atol=1e-5):
                raise ValueError("Phase-space directions must be unit vectors")
            toward = batch["PreDirection_Z"] > 0
            keep = toward if forward_only else np.ones(len(toward), dtype=bool)
            entries += len(toward)
            forward += int(toward.sum())
            selected += int(keep.sum())
            for pdg in np.unique(batch["PDGCode"][keep]):
                code = int(pdg)
                mask = keep & (batch["PDGCode"] == pdg)
                weight, energy, dz = (batch[key][mask] for key in ("Weight", "KineticEnergy", "PreDirection_Z"))
                polar = np.degrees(np.arccos(np.clip(dz, -1., 1.)))
                angles = [np.degrees(np.arctan2(batch[f"PreDirection_{axis}"][mask], dz)) for axis in "XY"]
                if code not in results:
                    results[code] = dict(energy=np.zeros(len(energy_edges)-1),
                        polar_angle=np.zeros(len(angle_edges)-1),
                        x_angle=np.zeros((len(position_edges)-1, len(transverse_edges)-1)),
                        y_angle=np.zeros((len(position_edges)-1, len(transverse_edges)-1)))
                    moments[code] = dict(records=0, weight=0., energy_sum=0., angle_sum=0., angle_square_sum=0.)
                result, item = results[code], moments[code]
                result["energy"] += np.histogram(energy, bins=energy_edges, weights=weight)[0]
                result["polar_angle"] += np.histogram(polar, bins=angle_edges, weights=weight)[0]
                for axis, angle in zip("XY", angles):
                    result[f"{axis.lower()}_angle"] += np.histogram2d(
                        batch[f"PrePosition_{axis}"][mask], angle,
                        bins=(position_edges, transverse_edges), weights=weight)[0]
                item["records"] += int(mask.sum())
                item["weight"] += float(weight.sum())
                item["energy_sum"] += float(np.sum(weight*energy))
                item["angle_sum"] += float(np.sum(weight*polar))
                item["angle_square_sum"] += float(np.sum(weight*polar**2))
    species = {}
    for code, item in moments.items():
        total_weight = item["weight"]
        result = results[code]
        species[str(code)] = dict(name=PARTICLE_NAMES.get(code, f"PDG {code}"),
            records=item["records"], weight=total_weight,
            mean_energy_MeV=item["energy_sum"]/total_weight if total_weight else None,
            mean_polar_angle_deg=item["angle_sum"]/total_weight if total_weight else None,
            rms_polar_angle_deg=float(np.sqrt(item["angle_square_sum"]/total_weight)) if total_weight else None,
            weight_outside_energy_range=max(0., total_weight-float(result["energy"].sum())),
            weight_outside_polar_angle_range=max(0., total_weight-float(result["polar_angle"].sum())),
            weight_outside_x_angle_map=max(0., total_weight-float(result["x_angle"].sum())),
            weight_outside_y_angle_map=max(0., total_weight-float(result["y_angle"].sum())))
    return results, dict(entries=entries, forward_entries=forward, selected_entries=selected,
        selection="PreDirection_Z > 0" if forward_only else "All crossing directions",
        quantity="Weighted particle crossings; not dose", species=species)


def cached_geometry(path):
    from minibeam.io.phase_space_cache import peek_json, implementation
    return peek_json(path,'validation:'+implementation(__file__))


def geometry(path):
    from minibeam.io.phase_space_cache import cached_json, implementation
    return cached_json(path,'validation:'+implementation(__file__),lambda: _geometry(path))


def _geometry(path):
    count = forward = 0
    last_progress = time.monotonic()
    zmin, zmax, zsum = np.inf, -np.inf, 0.0
    weighted = {}
    lower, upper = np.full(3, np.inf), np.full(3, -np.inf)
    # A local file object avoids fsspec asynchronous transport for local data.
    with open(path, "rb") as stream, uproot.open(stream) as f:
        trees = [v for v in f.values() if hasattr(v, "num_entries")]
        if len(trees) != 1 or trees[0].num_entries == 0:
            raise ValueError("Phase space must have exactly one nonempty tree")
        tree = trees[0]
        if not set(REQUIRED).issubset(tree.keys()):
            raise ValueError("Phase space missing required branches")
        for a in tree.iterate(REQUIRED, step_size="32 MB", library="np"):
            if not all(np.isfinite(a[k]).all() for k in REQUIRED):
                raise ValueError("Nonfinite phase-space records")
            if np.any(a["Weight"] < 0) or np.any(a["KineticEnergy"] < 0):
                raise ValueError("Negative weight or kinetic energy")
            if np.any(a["PDGCode"] != np.rint(a["PDGCode"])):
                raise ValueError("Particle PDG identifiers must be integers")
            norm = sum(a[f"PreDirection_{k}"] ** 2 for k in "XYZ")
            if not np.allclose(norm, 1, atol=1e-5):
                raise ValueError("Phase-space directions must be unit vectors")
            z = a["PrePosition_Z"]
            for i, axis in enumerate("XYZ"):
                lower[i] = min(lower[i], a[f"PrePosition_{axis}"].min())
                upper[i] = max(upper[i], a[f"PrePosition_{axis}"].max())
            zmin, zmax = min(zmin, z.min()), max(zmax, z.max())
            zsum += z.sum()
            count += len(z)
            now = time.monotonic()
            if now-last_progress >= 5:
                print(f"Phase-space validation: {count:,}/{tree.num_entries:,} records "
                      f"({100*count/tree.num_entries:.1f}%)",flush=True)
                last_progress = now
            forward += np.count_nonzero(a["PreDirection_Z"] > 0)
            for pdg in np.unique(a["PDGCode"]):
                mask = a["PDGCode"] == pdg
                item = weighted.setdefault(str(int(pdg)), {"records": 0, "weight": 0., "energy_MeV_weighted": 0.})
                item["records"] += int(mask.sum())
                item["weight"] += float(a["Weight"][mask].sum())
                item["energy_MeV_weighted"] += float((a["Weight"][mask] * a["KineticEnergy"][mask]).sum())
    return dict(entries=count, forward_entries=int(forward), z_min=float(zmin), z_max=float(zmax), z_mean=float(zsum / count),
                forward_fraction=float(forward / count), species=weighted,
                bounds_min_mm=lower.tolist(), bounds_max_mm=upper.tolist())


def main(args):
    report = geometry(args.input)
    print(json.dumps(report, indent=2))
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(report, indent=2) + "\n")
    if args.forward_output:
        export_forward(args.input, args.forward_output, overwrite=args.overwrite)


def export_forward(input_path, output_path, overwrite=False, max_records=None):
    """Select incident records without altering their energies, weights or identities."""
    from ..io.phase_space_cache import cached_fingerprint
    if max_records is not None and (not isinstance(max_records,int) or max_records <= 0):
        raise ValueError("Forward record limit must be a positive integer")
    input_path, output_path = Path(input_path), Path(output_path)
    if input_path.resolve() == output_path.resolve():
        raise ValueError("Forward export input and output must be different files")
    if output_path.exists() and not overwrite:
        raise FileExistsError(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    count = scanned = 0
    last_progress = time.monotonic()
    with open(input_path, "rb") as stream, uproot.open(stream) as source, uproot.recreate(output_path) as target:
        tree = next(v for v in source.values() if hasattr(v, "num_entries"))
        created = False
        for batch in tree.iterate(step_size="32 MB", library="np"):
            keep = batch["PreDirection_Z"] > 0
            selected = {k: v[keep] for k, v in batch.items()}
            if max_records is not None:
                selected = {k: v[:max_records-count] for k,v in selected.items()}
            if not created:
                target.mktree("PhaseSpace", {k: v.dtype for k, v in selected.items()})
                created = True
            target["PhaseSpace"].extend(selected)
            count += len(selected["PreDirection_Z"])
            scanned += len(batch["PreDirection_Z"])
            now = time.monotonic()
            if now-last_progress >= 5:
                print(f"Phase-space export: {scanned:,}/{tree.num_entries:,} input records scanned; "
                      f"{count:,} forward records written",flush=True)
                last_progress = now
            if max_records is not None and count == max_records:
                break
    if max_records is not None and count < max_records:
        raise ValueError(f"Requested {max_records} forward records; only {count} are available")
    from minibeam.simulation.phase_space_source import input_metadata, phase_plane_metadata
    upstream, stage = input_metadata(input_path)
    plane = phase_plane_metadata(input_path, upstream)
    output_path.with_suffix(".json").write_text(json.dumps(dict(schema_version=1,
        input=cached_fingerprint(input_path), requested_max_records=max_records, selection="PreDirection_Z > 0", retained_records=count,
        phase_space_stage=stage, phase_plane=plane, upstream_run=upstream), indent=2)+"\n")
