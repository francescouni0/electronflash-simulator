"""Cross-code comparisons: physical contracts first, per-primary dose second."""
from pathlib import Path
import json
import numpy as np
import SimpleITK as sitk

from minibeam.io.runs import fingerprint
from minibeam.io.article_dose import read_dose, read_3ddose, resolve
from minibeam.analysis.article_profiles import physical_roi_mask, sample_beam
from minibeam.analysis.metrics import measure

CONTRACT_KEYS = ("geometry", "materials", "source_distribution", "scoring", "coordinates")


def contract_differences(left, right, prefix=""):
    """Compare explicit experiment specifications, including nested numeric arrays."""
    if isinstance(left, dict) and isinstance(right, dict):
        return [item for key in sorted(set(left)|set(right))
                for item in contract_differences(left.get(key), right.get(key), f"{prefix}.{key}".strip("."))]
    if isinstance(left, (list, tuple)) and isinstance(right, (list, tuple)):
        if len(left) != len(right):
            return [prefix]
        return [item for i, (a, b) in enumerate(zip(left, right)) for item in contract_differences(a, b, f"{prefix}[{i}]")]
    if isinstance(left, (int, float)) and isinstance(right, (int, float)):
        return [] if np.isfinite([left, right]).all() and np.isclose(left, right, rtol=1e-8, atol=1e-8) else [prefix]
    return [] if left == right else [prefix]


def normalization_factor(spec, run=None):
    """Convert accumulated Gate Gy to Gy per original primary; never renormalize first-N replay."""
    run = run or {}
    source = run.get("source", {})
    basis = spec.get("normalization")
    if basis == "per_original_primary":
        return 1.
    if basis != "accumulated":
        raise ValueError("Declare dose normalization as accumulated or per_original_primary")
    replay = source.get("model") == "saved phase-space replay" or run.get("kind") == "ct_replay" or spec.get("replay") is not None
    if replay:
        selection = spec.get("replay", source)
        available = selection.get("available_forward_records")
        used = selection.get("replayed_records", run.get("actual_events"))
        if not selection.get("replay_all_forward_records", False) or available is None or used != available:
            raise ValueError("A first-N/subset replay cannot be silently converted to per-original-primary dose; replay all forward records")
    actual_histories = source.get("original_source_histories") if replay else run.get("actual_events")
    if actual_histories is None and replay:
        actual_histories = run.get("original_source_histories")
    stated = spec.get("original_histories")
    if actual_histories is not None and stated is not None and not np.isclose(actual_histories, stated, rtol=1e-6):
        raise ValueError("Declared original histories disagree with the simulation provenance")
    histories = actual_histories if actual_histories is not None else stated
    if histories is None or not np.isfinite(histories) or histories <= 0:
        raise ValueError("Positive original source-history count is required for accumulated dose")
    return 1./float(histories)


def gamma_1d(reference_x, reference, candidate_x, candidate, dose_fraction=.03, distance_mm=3., cutoff_fraction=.1):
    """Global-reference-dose 1D gamma; no independent candidate peak normalization."""
    rx, r, cx, c = map(lambda v: np.asarray(v, dtype=float), (reference_x, reference, candidate_x, candidate))
    if (len(rx) != len(r) or len(cx) != len(c) or len(rx) < 2 or len(cx) < 2
            or not all(np.isfinite(v).all() for v in (rx, r, cx, c))
            or np.any(np.diff(rx) <= 0) or np.any(np.diff(cx) <= 0)
            or not np.isfinite([dose_fraction, distance_mm, cutoff_fraction]).all()
            or dose_fraction <= 0 or distance_mm <= 0 or not 0 <= cutoff_fraction < 1):
        raise ValueError("Gamma needs finite increasing profiles and positive dose/distance criteria")
    if r.max() <= 0:
        return dict(passing_fraction=None, evaluated_samples=0, reason="zero reference dose")
    selected = (r >= cutoff_fraction*r.max()) & (rx >= cx[0]) & (rx <= cx[-1])
    fine_x = np.unique(np.r_[cx, np.linspace(cx[0], cx[-1], max(2, int(np.ceil((cx[-1]-cx[0])/(distance_mm/10)))+1))])
    fine_c = np.interp(fine_x, cx, c)
    values = []
    for x, dose in zip(rx[selected], r[selected]):
        values.append(float(np.sqrt(np.min(((fine_x-x)/distance_mm)**2+((fine_c-dose)/(dose_fraction*r.max()))**2))))
    return dict(passing_fraction=float(np.mean(np.asarray(values) <= 1)) if values else None,
                evaluated_samples=len(values), gamma=values, dose_fraction=dose_fraction,
                distance_mm=distance_mm, cutoff_fraction=cutoff_fraction,
                normalization="both profiles use the same reference maximum; absolute per-primary scaling retained")


def _load(spec, base):
    spec = dict(spec)
    path_spec = spec["dose"]
    if isinstance(path_spec, str):
        path_spec = dict(path=path_spec)
    image = read_dose(path_spec, base)
    metadata = {}
    if spec.get("run"):
        metadata = json.loads(resolve(spec["run"], base).read_text())
        if metadata.get("status") != "complete":
            raise ValueError("Comparison needs completed simulation metadata")
    factor = normalization_factor(spec, metadata)
    uncertainty = None
    dose_path = resolve(path_spec["path"], base)
    if dose_path.suffix.lower() == ".3ddose":
        _, uncertainty, _ = read_3ddose(dose_path)
    files = [dose_path] + ([resolve(spec["run"], base)] if spec.get("run") else [])
    if dose_path.suffix.lower() == ".mhd":
        for line in dose_path.read_text().splitlines():
            key, _, value = line.partition("=")
            if key.strip() == "ElementDataFile" and value.strip() != "LOCAL":
                files.append(dose_path.parent/value.strip())
    return image*factor, uncertainty, dict(normalization_factor=factor, input_fingerprints=[fingerprint(p) for p in files])


def _grid_difference(left, right):
    if left.GetSize() != right.GetSize():
        return True
    return any(not np.allclose(a, b, rtol=1e-7, atol=1e-5) for a, b in
               ((left.GetSpacing(), right.GetSpacing()), (left.GetOrigin(), right.GetOrigin()),
                (left.GetDirection(), right.GetDirection())))


def _beam_metrics(x, dose, pitch, peak_halfwidth=0., valley_halfwidth=0.):
    try:
        result = measure(x, dose, pitch, peak_halfwidth, valley_halfwidth)
        result["mean_peak_dose_per_primary_Gy"] = float(np.interp(result["peak_positions_mm"], x, dose).mean())
        result["mean_valley_dose_per_primary_Gy"] = float(np.interp(result["valley_positions_mm"], x, dose).mean())
        return result
    except ValueError as error:
        return dict(status="unresolved", reason=str(error))


def validate_case(case, base_dir=Path("."), output=None):
    """A contract is an explicit declaration; absence of evidence never becomes a pass."""
    if case.get("quantity") == "phase_space":
        return validate_phase_spaces(case, base_dir, output)
    report = dict(name=case["name"], family=case.get("family", "unspecified"), status="unvalidated",
                  units="Gy per original primary", analysis_roi_mm=case.get("analysis_roi_mm"),
                  limitations=[], mismatches=[])
    if "gate" not in case or "egs" not in case:
        report["limitations"].append("Both Gate and EGS dose references are required")
        return report
    for engine in ("gate", "egs"):
        missing = [key for key in CONTRACT_KEYS if key not in case[engine].get("contract", {})]
        if missing:
            report["limitations"].append(f"{engine}: missing experiment contract fields: {', '.join(missing)}")
        dose_spec = case[engine].get("dose", {})
        path = dose_spec if isinstance(dose_spec, str) else dose_spec.get("path")
        if path is None or not resolve(path, base_dir).is_file():
            report["limitations"].append(f"{engine}: dose reference not available")
    if report["limitations"]:
        return report
    report["mismatches"] = contract_differences(case["gate"]["contract"], case["egs"]["contract"])
    if report["mismatches"]:
        report["status"] = "not_comparable"
        return report
    try:
        gate, gate_uncertainty, gate_info = _load(case["gate"], base_dir)
        egs, egs_uncertainty, egs_info = _load(case["egs"], base_dir)
    except (ValueError, FileNotFoundError) as error:
        report.update(status="not_comparable", mismatches=[str(error)])
        return report
    report.update(gate=gate_info, egs=egs_info)
    if _grid_difference(gate, egs):
        report.update(status="not_comparable", mismatches=["Actual physical voxel grids differ; no implicit dose regridding"])
        return report
    mask = physical_roi_mask(egs, case["analysis_roi_mm"])
    g, e = sitk.GetArrayFromImage(gate), sitk.GetArrayFromImage(egs)
    delta = g[mask]-e[mask]
    ref_max = float(e[mask].max())
    report["dose_comparison"] = dict(voxels=int(mask.sum()), mean_Gate=float(g[mask].mean()),
        mean_EGS=float(e[mask].mean()), rmse_Gy_per_primary=float(np.sqrt(np.mean(delta**2))),
        bias_Gy_per_primary=float(delta.mean()), max_absolute_error_Gy_per_primary=float(np.abs(delta).max()),
        rmse_percent_reference_max=100*float(np.sqrt(np.mean(delta**2)))/ref_max if ref_max > 0 else None)
    if egs_uncertainty is not None:
        report["egs_voxel_uncertainty"] = dict(median_relative=float(np.median(egs_uncertainty[mask])),
            mean_relative=float(egs_uncertainty[mask].mean()), policy="voxel errors are not propagated as independent ROI/PVDR errors")
    if case["egs"].get("zero_high_uncertainty_voxels", False):
        report["limitations"].append("EGS DOSEZERO suppresses high-uncertainty voxels; this low-statistics result cannot establish transport agreement")
    beam = case.get("beam_sampling")
    if beam:
        a = sample_beam(gate, beam, case["analysis_roi_mm"])
        b = sample_beam(egs, beam, case["analysis_roi_mm"])
        report["ranges"] = {key: dict(gate=a[key], egs=b[key], difference_mm=a[key]-b[key] if a[key] is not None and b[key] is not None else None)
                            for key in ("R90_mm", "R80_mm")}
        report["profiles"] = []
        for pa, pb in zip(a["profiles"], b["profiles"]):
            detail = dict(depth_mm=pa["requested_depth_mm"], gate_coverage_90=pa["coverage_90"], egs_coverage_90=pb["coverage_90"],
                          gate_coverage_80=pa["coverage_80"], egs_coverage_80=pb["coverage_80"])
            if case.get("pitch_mm"):
                detail["gate_metrics"] = _beam_metrics(a["profile_position_mm"], pa["dose_Gy"], case["pitch_mm"],
                                                       case.get("peak_halfwidth_mm", 0.), case.get("valley_halfwidth_mm", 0.))
                detail["egs_metrics"] = _beam_metrics(b["profile_position_mm"], pb["dose_Gy"], case["pitch_mm"],
                                                      case.get("peak_halfwidth_mm", 0.), case.get("valley_halfwidth_mm", 0.))
            report["profiles"].append(detail)
        if output:
            output = Path(output); output.mkdir(parents=True, exist_ok=True)
            np.savetxt(output/"pdd.csv", np.column_stack([a["depth_mm"], a["dose_Gy"], b["dose_Gy"]]),
                       delimiter=",", header="depth_mm,Gate_Gy_per_primary,EGS_Gy_per_primary", comments="")
            for i, (pa, pb) in enumerate(zip(a["profiles"], b["profiles"])):
                np.savetxt(output/f"profile_{i+1}.csv", np.column_stack([a["profile_position_mm"], pa["dose_Gy"], pb["dose_Gy"]]),
                           delimiter=",", header="position_mm,Gate_Gy_per_primary,EGS_Gy_per_primary", comments="")
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig, axes = plt.subplots(1, 2, figsize=(11, 4))
            axes[0].plot(a["depth_mm"], a["dose_Gy"], label="Gate")
            axes[0].plot(b["depth_mm"], b["dose_Gy"], label="EGS")
            for pa, pb in zip(a["profiles"], b["profiles"]):
                axes[1].plot(a["profile_position_mm"], pa["dose_Gy"], label=f"Gate {pa['requested_depth_mm']:g} mm")
                axes[1].plot(b["profile_position_mm"], pb["dose_Gy"], ls="--", label=f"EGS {pb['requested_depth_mm']:g} mm")
            for ax in axes:
                ax.set_ylabel("Dose (Gy/original primary)"); ax.grid(alpha=.2); ax.legend(fontsize=8)
            axes[0].set_xlabel("Depth (mm)"); axes[1].set_xlabel("Transverse position (mm)")
            fig.tight_layout(); fig.savefig(output/"comparison.png", dpi=160); plt.close(fig)
        if case.get("criterion") == "article_broad_3percent_3mm":
            if case.get("family") != "broad":
                raise ValueError("The article broad-field gamma criterion cannot validate minibeams or patient CTs")
            gamma = [gamma_1d(b["depth_mm"], b["dose_Gy"], a["depth_mm"], a["dose_Gy"])]
            gamma.extend(gamma_1d(b["profile_position_mm"], pb["dose_Gy"], a["profile_position_mm"], pa["dose_Gy"])
                         for pa, pb in zip(a["profiles"], b["profiles"]))
            report["gamma"] = gamma
            passes = [v["passing_fraction"] for v in gamma if v["passing_fraction"] is not None]
            if len(passes) == len(gamma) and not report["limitations"]:
                report["status"] = "matched" if min(passes) >= .9 else "failed"
    if report["status"] == "unvalidated" and not report["limitations"]:
        report["limitations"].append("Quantitative comparison available; no validated case-specific acceptance criterion/reference uncertainty supplied")
    report["invariant_policy"] = "No independent peak normalization, D95 matching, automatic alignment or extrapolation"
    return report


def validate_config(config_path, output):
    config_path, output = Path(config_path).resolve(), Path(output).resolve()
    config = json.loads(config_path.read_text())
    output.mkdir(parents=True, exist_ok=True)
    reports = []
    for index, case in enumerate(config["cases"]):
        reports.append(validate_case(case, config_path.parent, output/f"case_{index+1:03d}"))
    report = dict(schema_version=1, input=fingerprint(config_path), cases=reports,
                  counts={status: sum(case["status"] == status for case in reports)
                          for status in ("matched", "failed", "unvalidated", "not_comparable")})
    (output/"validation.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    return report


def _phase_batches(spec, base):
    from minibeam.io.egs_phase_space import iter_particles
    path = resolve(spec["phase_space"], base)
    if spec.get("format") == "native":
        if "z_mm" not in spec:
            raise ValueError("Native phase space needs its scoring-plane z_mm")
        yield from iter_particles(path, float(spec["z_mm"]))
    elif spec.get("format") == "root":
        import uproot
        from minibeam.analysis.phase_space import REQUIRED
        with path.open("rb") as stream, uproot.open(stream) as source:
            trees = [value for value in source.values() if hasattr(value, "num_entries")]
            if len(trees) != 1 or not set(REQUIRED).issubset(trees[0].keys()):
                raise ValueError("ROOT phase space needs one particle tree with the required Gate columns")
            yield from trees[0].iterate(REQUIRED, step_size="32 MB", library="np")
    else:
        raise ValueError("Declare phase-space format native or root; IAEA is not native")


def phase_histograms(spec, edges, roi_xy_mm, base=Path(".")):
    from minibeam.io.egs_phase_space import read_header
    path = resolve(spec["phase_space"], base)
    histories = read_header(path)["original_histories"] if spec.get("format") == "native" else spec.get("original_histories")
    if histories is None or not np.isfinite(histories) or histories <= 0:
        raise ValueError("Phase-space fluence needs a positive original-history count, never the crossing count")
    roi = np.asarray(roi_xy_mm, dtype=float)
    if roi.shape != (2, 2) or not np.isfinite(roi).all() or np.any(roi[0] >= roi[1]):
        raise ValueError("Phase-space ROI needs [[xmin,ymin],[xmax,ymax]] in mm")
    for values in edges.values():
        if len(values) < 2 or not np.isfinite(values).all() or np.any(np.diff(values) <= 0):
            raise ValueError("Phase-space comparison histogram edges must increase")
    species = {}; total = selected = outside = 0
    for batch in _phase_batches(spec, base):
        keys = ("Weight", "PDGCode", "KineticEnergy", "PrePosition_X", "PrePosition_Y", "PreDirection_X", "PreDirection_Y", "PreDirection_Z")
        if not all(np.isfinite(batch[key]).all() for key in keys) or np.any(batch["Weight"] < 0) or np.any(batch["KineticEnergy"] < 0):
            raise ValueError("Phase space contains invalid energy, weights or coordinates")
        if not np.equal(batch["PDGCode"], np.rint(batch["PDGCode"])).all():
            raise ValueError("Particle PDG codes must be integers")
        norm = sum(batch[f"PreDirection_{a}"]**2 for a in "XYZ")
        if not np.allclose(norm,1,atol=1e-5):
            raise ValueError("Phase-space directions must be unit vectors")
        forward = batch["PreDirection_Z"] > 0
        inside = (batch["PrePosition_X"] >= roi[0,0]) & (batch["PrePosition_X"] <= roi[1,0]) & (batch["PrePosition_Y"] >= roi[0,1]) & (batch["PrePosition_Y"] <= roi[1,1])
        keep = forward & inside
        total += len(forward); selected += int(keep.sum()); outside += int((forward & ~inside).sum())
        for pdg in np.unique(batch["PDGCode"][keep]):
            code = str(int(pdg)); mask = keep & (batch["PDGCode"] == pdg)
            weight = batch["Weight"][mask]/histories
            values = dict(energy_MeV=batch["KineticEnergy"][mask],x_mm=batch["PrePosition_X"][mask],
                          y_mm=batch["PrePosition_Y"][mask],angle_deg=np.degrees(np.arccos(np.clip(batch["PreDirection_Z"][mask],-1,1))))
            if code not in species:
                species[code] = dict(weight_per_primary=0.,records=0,histograms={key:np.zeros(len(edge)-1) for key,edge in edges.items()},
                                     weight_outside_histogram_per_primary={key:0. for key in edges})
            item = species[code]; item["weight_per_primary"] += float(weight.sum()); item["records"] += int(mask.sum())
            for key, edge in edges.items():
                counts = np.histogram(values[key],bins=edge,weights=weight)[0]
                item["histograms"][key] += counts
                item["weight_outside_histogram_per_primary"][key] += max(0.,float(weight.sum()-counts.sum()))
    for item in species.values():
        item["histograms"]={key:value.tolist() for key,value in item["histograms"].items()}
    return dict(original_histories=float(histories),records=total,selected_forward_records=selected,
                forward_records_outside_roi=outside,roi_xy_mm=roi.tolist(),species=species,input=fingerprint(path))


def validate_phase_spaces(case, base_dir=Path("."), output=None):
    report=dict(name=case["name"],quantity="phase_space",status="unvalidated",limitations=[],mismatches=[])
    for engine in ("gate","egs"):
        spec=case.get(engine,{})
        missing=[key for key in CONTRACT_KEYS if key not in spec.get("contract",{})]
        if missing:report["limitations"].append(f"{engine}: missing experiment contract fields: {', '.join(missing)}")
        if not spec.get("phase_space") or not resolve(spec["phase_space"],base_dir).is_file():
            report["limitations"].append(f"{engine}: particle reference not available")
    if report["limitations"]:return report
    report["mismatches"]=contract_differences(case["gate"]["contract"],case["egs"]["contract"])
    if report["mismatches"]:
        report["status"]="not_comparable";return report
    edges={key:np.asarray(value,dtype=float) for key,value in case["histogram_edges"].items()}
    if set(edges)!={"energy_MeV","x_mm","y_mm","angle_deg"}:
        raise ValueError("Specify energy_MeV, x_mm, y_mm and angle_deg histogram edges")
    report["gate"]=phase_histograms(case["gate"],edges,case["roi_xy_mm"],base_dir)
    report["egs"]=phase_histograms(case["egs"],edges,case["roi_xy_mm"],base_dir)
    differences={}
    for code in set(report["gate"]["species"])|set(report["egs"]["species"]):
        a=report["gate"]["species"].get(code);b=report["egs"]["species"].get(code)
        if a is None or b is None:
            differences[code]=dict(status="species absent in one source");continue
        weight=b["weight_per_primary"]
        differences[code]=dict(relative_fluence_difference=(a["weight_per_primary"]-weight)/weight if weight else None,
                              histogram_L1_per_reference_weight={key:float(np.abs(np.asarray(a["histograms"][key])-b["histograms"][key]).sum()/weight) if weight else None for key in edges})
    report["differences"]=differences
    report["histogram_edges"]={key:value.tolist() for key,value in edges.items()}
    report["limitations"].append("Species fluence and histogram differences are reported per original primary; no case-specific acceptance tolerance supplied")
    if output:
        output=Path(output);output.mkdir(parents=True,exist_ok=True)
        for key,edge in edges.items():
            columns=[(edge[:-1]+edge[1:])/2];labels=[key]
            for engine in ("gate","egs"):
                for code,species in report[engine]["species"].items():
                    columns.append(species["histograms"][key]);labels.append(f"{engine}_PDG{code}_crossings_per_primary")
            np.savetxt(output/f"phase_{key}.csv",np.column_stack(columns),delimiter=",",header=",".join(labels),comments="")
    return report
