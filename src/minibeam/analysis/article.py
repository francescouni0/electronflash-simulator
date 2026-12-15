"""Config-driven commissioning and article/experimental plan analysis, no transport."""
import csv
import itertools
import json
from pathlib import Path
import re
import numpy as np
import SimpleITK as sitk

from minibeam.io.article_dose import read_dose, resolve, align_dose, transform_image
from minibeam.io.runs import fingerprint
from .article_metrics import CONSTRAINTS, dose_at_volume, normalize_d95, apply_dmf, evaluate_plan, relative_scores, dvh
from .article_profiles import physical_roi_mask, sample_beam


def _json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False)+"\n")


def _image(array, reference):
    image = sitk.GetImageFromArray(np.asarray(array, dtype=np.float32))
    image.CopyInformation(reference)
    return image


def _csv(path, rows):
    if not rows:
        return
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _name(value):
    if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z0-9_-]+", value):
        raise ValueError("Field, structure and sampling names must use letters, digits, underscores or hyphens")
    return value


def _read_reference(spec, base, inputs):
    spec = {"path": str(spec)} if isinstance(spec, str) else spec
    path = resolve(spec["path"], base)
    if path.is_dir():
        reader = sitk.ImageSeriesReader()
        series = reader.GetGDCMSeriesIDs(str(path))
        selected = spec.get("series_uid")
        if not series or selected is None and len(series) != 1 or selected is not None and selected not in series:
            raise ValueError("Choose an explicit valid CT series_uid when the DICOM directory has multiple series")
        files = reader.GetGDCMSeriesFileNames(str(path), selected or series[0])
        reader.SetFileNames(files)
        inputs.extend(Path(p) for p in files)
        return reader.Execute()
    inputs.append(path)
    if path.suffix.lower() in (".3ddose", ".dcm") or spec.get("format") == "rtdose":
        return read_dose(spec, base)
    image = sitk.ReadImage(str(path))
    if image.GetDimension() != 3 or image.GetNumberOfComponentsPerPixel() != 1:
        raise ValueError("Reference CT/grid must be a scalar 3D image")
    return image


def _read_structure(spec, base, output, conversions, inputs):
    spec = {"path": spec} if isinstance(spec, str) else dict(spec)
    if "rtstruct" in spec:
        path, ct = resolve(spec["rtstruct"], base), resolve(spec["ct_dicom"], base)
        key = (path, ct)
        if key not in conversions:
            try:
                from platipy.dicom.io.rtstruct_to_nifti import convert_rtstruct
            except ImportError as error:
                raise ImportError("RTSTRUCT import needs the optional platipy analysis dependency; alternatively provide explicit NIfTI masks") from error
            folder = output/"converted_structures"/str(len(conversions))
            folder.mkdir(parents=True)
            convert_rtstruct(str(ct), str(path), prefix="", output_dir=str(folder), output_img=None,
                             spacing=None, replace_slashes_with="_")
            conversions[key] = folder
            inputs.append(path)
            inputs.extend(Path(p) for p in sitk.ImageSeriesReader.GetGDCMSeriesFileNames(str(ct)))
        filename = spec.get("nifti_filename", spec["roi_name"].replace("/", "_")+".nii.gz")
        if Path(filename).name != filename:
            raise ValueError("RTSTRUCT nifti_filename must be a filename, not a path")
        image = sitk.ReadImage(str(conversions[key]/filename))
    else:
        path = resolve(spec["path"], base)
        inputs.append(path)
        image = sitk.ReadImage(str(path))
    if image.GetNumberOfComponentsPerPixel() > 1:
        if "component" not in spec:
            raise ValueError("Vector segmentation needs an explicit component index")
        image = sitk.VectorIndexSelectionCast(image, int(spec["component"]))
    if image.GetDimension() != 3:
        raise ValueError("Structures must be 3D masks")
    image = transform_image(image, spec)
    return image == int(spec["label_value"]) if "label_value" in spec else image > 0


def _fingerprints(paths):
    expanded = []
    for path in dict.fromkeys(Path(p).resolve() for p in paths):
        expanded.append(path)
        if path.suffix.lower() == ".mhd":
            for line in path.read_text().splitlines():
                key, _, value = line.partition("=")
                if key.strip() == "ElementDataFile" and value.strip() != "LOCAL":
                    expanded.append(path.parent/value.strip())
    return [fingerprint(path) for path in dict.fromkeys(expanded)]


def _export_samples(folder, image, settings, roi, summary):
    import matplotlib.pyplot as plt
    for definition in settings:
        name = _name(definition["name"])
        sampled = sample_beam(image, definition, roi)
        np.savetxt(folder/f"{name}_pdd.csv", np.column_stack([sampled["depth_mm"], sampled["dose_Gy"]]),
                   delimiter=",", header="depth_from_beam_origin_mm,dose_Gy", comments="")
        for i, profile in enumerate(sampled["profiles"]):
            np.savetxt(folder/f"{name}_profile_{i+1:02d}.csv",
                       np.column_stack([sampled["profile_position_mm"], profile["dose_Gy"]]),
                       delimiter=",", header="beam_transverse_position_mm,dose_Gy", comments="")
        fig, axes = plt.subplots(1, 2, figsize=(11, 4))
        axes[0].plot(sampled["depth_mm"], sampled["dose_Gy"])
        axes[0].set(xlabel="Depth from beam origin (mm)", ylabel="Dose (Gy)", title=f"{name}: selected PDD ROI")
        for profile in sampled["profiles"]:
            axes[1].plot(sampled["profile_position_mm"], profile["dose_Gy"], label=f"{profile['sampled_depth_mm']:g} mm")
        axes[1].set(xlabel="Beam-transverse position (mm)", ylabel="Dose (Gy)", title="Selected transverse profiles")
        if sampled["profiles"]:
            axes[1].legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(folder/f"{name}_profiles.png", dpi=150)
        plt.close(fig)
        report = {key: sampled[key] for key in ("R90_mm", "R80_mm", "sampling_step_mm", "pdd_sample_count", "roi_quadrature")}
        report.update(settings=definition, analysis_roi_mm=roi, profiles=[{k: v for k, v in p.items() if k != "dose_Gy"} for p in sampled["profiles"]])
        _json(folder/f"{name}_roi.json", report)
        summary[name] = report


def _export_dvhs(folder, dose, masks, voxel_cc):
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8, 5))
    for name, mask in masks.items():
        values = dvh(dose[mask], voxel_cc)
        np.savetxt(folder/f"dvh_{name}.csv", values, delimiter=",", header="dose_Gy,volume_percent,volume_cc", comments="")
        ax.plot(values[:, 0], values[:, 1], label=name)
    ax.set(xlabel="Dose (Gy)", ylabel="Volume (%)", ylim=(0, 101))
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(folder/"dvhs.png", dpi=150)
    plt.close(fig)


def _overlay(folder, reference, dose, masks, roi):
    import matplotlib.pyplot as plt
    body = masks.get("Body", roi)
    indices = np.argwhere(body & roi)
    z = int(np.rint(indices[:, 0].mean()))
    selected_y, selected_x = np.where(roi[z])
    if not selected_x.size:
        return
    x0, x1, y0, y1 = selected_x.min(), selected_x.max()+1, selected_y.min(), selected_y.max()+1
    ct = sitk.GetArrayViewFromImage(reference)[z, y0:y1, x0:x1]
    plane = dose[z, y0:y1, x0:x1]
    sx, sy = reference.GetSpacing()[:2]
    extent = [x0*sx, x1*sx, y0*sy, y1*sy]
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.imshow(ct, origin="lower", extent=extent, cmap="gray")
    shown = ax.imshow(np.ma.masked_where(~body[z, y0:y1, x0:x1], plane), origin="lower", extent=extent,
                      cmap="magma", alpha=.7)
    fig.colorbar(shown, ax=ax, label="Dose (Gy)")
    for name, mask in masks.items():
        region = mask[z, y0:y1, x0:x1]
        if region.any() and not region.all():
            ax.contour(region, levels=[.5], extent=extent, origin="lower", linewidths=.7)
    ax.set(xlabel="Distance along image x (mm)", ylabel="Distance along image y (mm)",
           title=f"Selected physical ROI; image-z centre {z}; native image axes")
    fig.tight_layout()
    fig.savefig(folder/"dose_overlay_roi.png", dpi=150)
    plt.close(fig)


def run(config, base_dir=Path("."), output=None):
    """Execute one explicit analysis configuration; outputs never overwrite a prior analysis."""
    config = dict(config)
    base = Path(base_dir).resolve()
    mode = config.get("mode")
    if mode not in ("article", "experimental", "commissioning"):
        raise ValueError("mode must be article, experimental or commissioning")
    output = resolve(output or config.get("output", "runs/article-analysis"), base)
    if output.exists() and any(output.iterdir()):
        raise FileExistsError("Choose a new empty analysis output folder")
    output.mkdir(parents=True, exist_ok=True)
    inputs, conversions = [], {}
    reference = _read_reference(config["reference_image"], base, inputs)
    roi = physical_roi_mask(reference, config["analysis_roi_mm"])
    masks, organ_types = {}, {}
    for label, specification in config.get("structures", {}).items():
        _name(label)
        image = _read_structure(specification, base, output, conversions, inputs)
        mask = sitk.Resample(image, reference, sitk.Transform(), sitk.sitkNearestNeighbor, 0, sitk.sitkUInt8)
        original_mask = sitk.GetArrayViewFromImage(mask) > 0
        if label != "Body" and np.any(original_mask & ~roi) and not config.get("allow_partial_structures", False):
            raise ValueError(f"Analysis ROI clips structure {label}; enlarge it or explicitly allow_partial_structures")
        masks[label] = original_mask & roi
        if not masks[label].any():
            raise ValueError(f"Structure {label} is empty in the selected analysis ROI")
        if isinstance(specification, dict) and "organ_type" in specification:
            organ_types[label] = specification["organ_type"]
    if mode != "commissioning":
        if not {"Body", "PTV"}.issubset(masks):
            raise ValueError("Patient analysis requires explicit Body and PTV masks")
        if np.any(masks["PTV"] & ~masks["Body"]):
            raise ValueError("PTV extends outside Body; check structure registration")
    required = masks.get("Body", roi)
    voxel_cc = float(np.prod(reference.GetSpacing())/1000)
    prescription = float(config.get("prescription_Gy", 27.))
    if not np.isfinite(prescription) or prescription <= 0:
        raise ValueError("prescription_Gy must be positive")
    constraints = config.get("constraints", CONSTRAINTS)
    duration = config.get("irradiation_duration_s")
    if duration is not None and (not np.isfinite(duration) or duration <= 0):
        raise ValueError("irradiation_duration_s must be positive when supplied")
    reference_array = reference_report = None
    target_d95 = None
    if "reference_dose" in config:
        inputs.append(resolve(config["reference_dose"]["path"] if isinstance(config["reference_dose"], dict) else config["reference_dose"], base))
        original = align_dose(read_dose(config["reference_dose"], base), reference, required)
        reference_array = sitk.GetArrayFromImage(original)
        if mode != "commissioning":
            reference_report = evaluate_plan(reference_array, masks, organ_types, prescription, voxel_cc, constraints)
            target_d95 = reference_report["structures"]["PTV"]["D95_Gy"]
    if mode == "article" and (target_d95 is None or target_d95 <= 0):
        raise ValueError("Article mode needs a reference dose with positive PTV D95")
    field_list = config.get("fields", [])
    if not field_list or len({f["name"] for f in field_list}) != len(field_list):
        raise ValueError("Choose explicit fields with unique names")
    fields, normalization = {}, {}
    for field in field_list:
        name = _name(field["name"])
        if name == "reference" or name.startswith("pair_"):
            raise ValueError("Field names reference and pair_* are reserved for generated plans")
        specification = field["dose"]
        inputs.append(resolve(specification["path"] if isinstance(specification, dict) else specification, base))
        image = align_dose(read_dose(specification, base), reference, required)
        array = sitk.GetArrayFromImage(image)
        if mode == "article":
            array, factor = normalize_d95(array, masks["PTV"], target_d95)
            normalization[name] = dict(method="individual field to reference PTV D95", factor=factor, target_d95_Gy=target_d95)
        elif mode == "experimental":
            calibration = {**config.get("experimental", {}), **field.get("experimental", {})}
            water_spec = calibration["water_reference"]
            inputs.append(resolve(water_spec["path"] if isinstance(water_spec, dict) else water_spec, base))
            water = read_dose(water_spec, base)
            sampled = sample_beam(water, calibration["water_roi"])
            pdd_max = float(sampled["dose_Gy"].max())
            point_dose = float(calibration["measured_Gy_per_pulse"])
            pulses = calibration["pulses"]
            if not np.isfinite([pdd_max, point_dose, pulses]).all() or pdd_max <= 0 or point_dose <= 0 or type(pulses) is not int or pulses < 1:
                raise ValueError("Experimental calibration needs positive water PDD and Gy/pulse, and integer pulses >=1")
            factor = point_dose*pulses/pdd_max
            array = array*factor
            normalization[name] = dict(method="measured water Gy/pulse × pulse count / simulated water PDD maximum",
                                        factor=factor, measured_Gy_per_pulse=point_dose, pulses=pulses,
                                        water_pdd_max=pdd_max, water_roi=calibration["water_roi"])
        else:
            normalization[name] = dict(method="as stored; no exposure normalization inferred", factor=1.)
        fields[name] = array
    save_maps = config.get("export_dose_maps", [])
    if not isinstance(save_maps, list):
        raise ValueError("export_dose_maps must be an explicit list of plan names")
    sample_settings = config.get("beam_samples", [])
    if mode == "commissioning" and not sample_settings:
        raise ValueError("Commissioning mode needs an explicit beam_samples ROI specification")
    export_names = set(config.get("export_details", (["reference"] if reference_array is not None else [])+list(fields)))
    records, manifest, saved_maps, plan_names = [], [], set(), set()
    oars = np.zeros(roi.shape, dtype=bool)
    for label in organ_types:
        oars |= masks[label]

    def process(name, array, contributions, norm_factor=1., is_reference=False):
        plan_names.add(name)
        folder = output/name
        if name in export_names or name in save_maps:
            folder.mkdir()
            _json(folder/"selection.json", dict(plan=name, analysis_roi_mm=config["analysis_roi_mm"],
                structures=list(masks), beam_samples=sample_settings, normalization_mode=mode))
        report = evaluate_plan(array, masks, organ_types, prescription, voxel_cc, constraints) if mode != "commissioning" else dict(
            mean_dose_in_ROI=float(array[roi].mean()), maximum_dose_in_ROI=float(array[roi].max()))
        equivalents = {key: float(np.max(value)/2.) for key, value in contributions.items()}
        feasible = all(value >= 1-1e-8 for value in equivalents.values()) if equivalents else None
        entry = dict(name=name, normalization_factor=float(norm_factor), pulse_equivalents_at_2Gy_Dmax=equivalents,
                     one_pulse_per_field_feasible=feasible,
                     candidate_status="rejected: less than one pulse equivalent per field" if mode == "article" and feasible is False else "reference" if is_reference else "analyzed",
                     physical=report, sampling={})
        if reference_report is not None:
            entry["scores_relative_to_SRT"] = relative_scores(report, reference_report)
        if name in export_names:
            _overlay(folder, reference, array, masks, roi)
            _export_samples(folder, _image(array, reference), sample_settings, config["analysis_roi_mm"], entry["sampling"])
            if masks:
                _export_dvhs(folder, array, masks, voxel_cc)
        if name in save_maps:
            sitk.WriteImage(_image(array, reference), str(folder/"physical_dose_Gy.mhd"))
            saved_maps.add(name)
        for label, metrics in report.get("structures", {}).items():
            records.append(dict(plan=name, structure=label, **metrics))
        dmf_reports = []
        if mode == "article" and not is_reference and feasible and duration is not None:
            for factor in np.round(np.arange(1.1, 1.701, .05), 2):
                adjusted, eligible = apply_dmf(array, masks["PTV"], oars, float(factor), duration)
                result = evaluate_plan(adjusted, masks, organ_types, prescription, voxel_cc, constraints)
                item = dict(dmf=float(factor), eligible_voxels=int(eligible.sum()),
                            eligible_volume_cc=float(eligible.sum()*voxel_cc), metrics=result)
                if reference_report is not None:
                    item["scores_relative_to_SRT"] = relative_scores(result, reference_report)
                dmf_reports.append(item)
                if name in save_maps:
                    sitk.WriteImage(_image(adjusted, reference), str(folder/f"OAR_effective_DMF_{factor:.2f}_Gy.mhd"))
        entry["dmf"] = dmf_reports
        entry["dmf_status"] = "evaluated" if dmf_reports else "disabled: no explicit irradiation duration" if duration is None else "rejected: pulse feasibility" if feasible is False else "not an article candidate"
        manifest.append(entry)

    if reference_array is not None:
        process("reference", reference_array, {}, is_reference=True)
    for name, array in fields.items():
        process(name, array, {name: float(array.max())})
    if mode == "article":
        for (left, a), (right, b) in itertools.combinations(fields.items(), 2):
            for percent in range(10, 91, 5):
                weight = percent/100
                combined, factor = normalize_d95(weight*a+(1-weight)*b, masks["PTV"], target_d95)
                process(f"pair_{left}_{right}_{percent:02d}_{100-percent:02d}", combined,
                        {left: weight*factor*float(a.max()), right: (1-weight)*factor*float(b.max())}, factor)
    elif mode == "experimental":
        for mix in config.get("experimental_mixtures", []):
            name = _name(mix["name"])
            if name in plan_names:
                raise ValueError("Experimental mixture names must not duplicate fields")
            weights = mix["weights"]
            if not weights or any(k not in fields for k in weights) or not np.isfinite(list(weights.values())).all() or min(weights.values()) < 0 or sum(weights.values()) <= 0:
                raise ValueError("Experimental mixtures need explicit nonnegative weights on named calibrated fields")
            components = {key: float(fields[key].max())*value for key, value in weights.items() if value > 0}
            combined = np.zeros_like(next(iter(fields.values())))
            for key, weight in weights.items():
                combined += fields[key]*weight
            process(name, combined, components)
    unknown = (set(save_maps)|export_names)-plan_names
    if unknown:
        raise ValueError(f"Unknown requested export plans: {sorted(unknown)}")
    _csv(output/"structure_metrics.csv", records)
    rows = []
    for entry in manifest:
        physical = entry["physical"]
        rows.append(dict(plan=entry["name"], candidate_status=entry["candidate_status"], PTV_score=physical.get("PTV_score"),
                         OAR_score=physical.get("OAR_score"), CI=physical.get("CI"), HI_fraction=physical.get("HI_fraction"),
                         HI_percent=physical.get("HI_percent"), DHI=physical.get("DHI"), BI_percent=physical.get("BI_percent"),
                         one_pulse_per_field_feasible=entry["one_pulse_per_field_feasible"]))
    _csv(output/"plan_scores.csv", rows)
    _csv(output/"dmf_scores.csv", [dict(plan=e["name"], dmf=d["dmf"], eligible_volume_cc=d["eligible_volume_cc"],
         PTV_score=d["metrics"]["PTV_score"], OAR_score=d["metrics"]["OAR_score"]) for e in manifest for d in e["dmf"]])
    report = dict(mode=mode, configuration=config, normalization=normalization, plans=manifest,
                  reference_target_d95_Gy=target_d95, prescription_Gy=prescription,
                  dose_coordinate_system="physical LPS mm", voxel_volume_cc=voxel_cc,
                  selected_voxels=int(roi.sum()), saved_dose_plans=sorted(saved_maps),
                  conventions=dict(Dxx="linear quantiles of dose values; no histogram-edge approximation",
                    HI_score="fraction used in 1-HI; percent reported separately",
                    OAR_aggregation="worst rule per organ, weighted sum across explicitly mapped organs",
                    pulse_equivalents="max contribution / 2 Gy; continuous feasibility, not rounded delivery pulses",
                    rate="physical dose / explicitly supplied total irradiation duration",
                    uncertainty="not inferred from voxel errors; incoming phase-space uncertainty not estimated"))
    _json(output/"analysis.json", report)
    _json(output/"inputs.json", dict(inputs=_fingerprints(inputs), configuration=config,
        implementation=[fingerprint(p) for p in (Path(__file__),Path(__file__).with_name("article_metrics.py"),
            Path(__file__).with_name("article_profiles.py"),Path(__file__).parents[1]/"io/article_dose.py")]))
    return report
