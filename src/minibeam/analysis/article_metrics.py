"""Explicit dose/volume conventions for the uploaded article's plan analysis."""
import numpy as np


# Table 2 values are transcribed, not clinical recommendations. Organ rules are
# combined by the worst constraint, stated explicitly in every analysis report.
CONSTRAINTS = {
    "brain_stem": dict(weight=1., kind="serial", rules=[("Dcc", .035, 10., 15.), ("Dmax", None, 15., 16.)]),
    "optic_nerve": dict(weight=.9, kind="serial", rules=[("Dcc", .035, 8., 10.), ("Dmax", None, 10., 11.)]),
    "chiasm": dict(weight=.9, kind="serial", rules=[("Dcc", .2, 8., 8.7), ("Dmax", None, 10., 11.)]),
    "spinal_cord": dict(weight=.9, kind="serial", rules=[("Dcc", .035, 12.4, 14.), ("Dmax", None, 14., 15.)]),
    "brain": dict(weight=.5, kind="parallel", rules=[("Vcc", 10., 8., 10.), ("Vcc", 12., 15., 20.), ("Dmean", None, 50., 53.)]),
    "anterior_chamber": dict(weight=.5, kind="serial", rules=[("Dmax", None, 20., 20.5)]),
    "lens": dict(weight=.25, kind="serial", rules=[("Dcc", .035, 1.5, 1.8)]),
    "eye": dict(weight=.25, kind="serial", rules=[("Dcc", .1, 8., 8.7)]),
}


def dose_at_volume(values, percent):
    values = np.asarray(values)
    if values.size == 0 or not np.isfinite(values).all() or np.any(values < 0):
        raise ValueError("Dose quantiles require a nonempty finite nonnegative region")
    if not np.isfinite(percent) or not 0 <= percent <= 100:
        raise ValueError("Dose-volume percentage must be between zero and 100")
    return float(np.quantile(values, 1-percent/100, method="linear"))


def normalize_d95(dose, ptv, target_d95):
    if not np.isfinite(target_d95) or target_d95 <= 0:
        raise ValueError("Reference target D95 must be finite and positive")
    measured = dose_at_volume(np.asarray(dose)[ptv], 95)
    if measured <= 0:
        raise ValueError("Cannot normalize a field whose PTV D95 is zero")
    factor = float(target_d95/measured)
    return np.asarray(dose, dtype=np.float32)*factor, factor


def apply_dmf(dose, ptv, oars, dmf, duration_s):
    if not np.isfinite([dmf, duration_s]).all() or dmf < 1 or duration_s <= 0:
        raise ValueError("DMF needs a factor >=1 and positive explicit irradiation duration")
    values = np.asarray(dose)
    eligible = oars & ~ptv & (values >= 5.) & (values/duration_s >= 40.)
    adjusted = values.copy()
    adjusted[eligible] /= dmf
    return adjusted, eligible


def dose_volume_metrics(dose, mask, voxel_cc):
    values = np.asarray(dose)[mask]
    if not values.size:
        raise ValueError("Structure has no voxels inside the selected physical ROI")
    result = dict(volume_cc=float(values.size*voxel_cc), Dmean_Gy=float(values.mean()), Dmax_Gy=float(values.max()))
    result.update({f"D{p}_Gy": dose_at_volume(values, p) for p in (2, 5, 90, 95, 98)})
    return result


def evaluate_plan(dose, masks, organ_types, prescription_Gy, voxel_cc, constraints=None):
    ptv, body = masks["PTV"], masks["Body"]
    structures = {label: dose_volume_metrics(dose, mask, voxel_cc) for label, mask in masks.items()}
    target = structures["PTV"]
    ci = float(np.mean(dose[ptv] >= prescription_Gy))
    hi = (target["D2_Gy"]-target["D98_Gy"])/prescription_Gy
    dhi = target["D95_Gy"]/target["D5_Gy"] if target["D5_Gy"] > 0 else None
    bi = float(np.count_nonzero(body & ~ptv & (dose >= prescription_Gy))/np.count_nonzero(ptv)*100)
    rules_by_type = CONSTRAINTS if constraints is None else constraints
    oar_scores = {}
    for label, kind in organ_types.items():
        if kind not in rules_by_type:
            raise ValueError(f"Unknown organ type {kind}; supply its constraints explicitly")
        region = structures[label]
        values = dose[masks[label]]
        rule_reports = []
        definition = rules_by_type[kind]
        for metric, argument, optimal, acceptable in definition["rules"]:
            if not 0 < optimal <= acceptable:
                raise ValueError("OAR constraints must have 0 < optimal <= acceptable")
            if metric == "Dcc":
                measured = dose_at_volume(values, 100*argument/region["volume_cc"]) if argument <= region["volume_cc"] else None
            elif metric == "Vcc":
                measured = float(np.count_nonzero(values >= argument)*voxel_cc)
            elif metric == "Dmax":
                measured = region["Dmax_Gy"]
            elif metric == "Dmean":
                measured = region["Dmean_Gy"]
            else:
                raise ValueError(f"Unsupported constraint metric: {metric}")
            score = None
            if measured is not None:
                if definition["kind"] == "parallel":
                    score = (acceptable-measured)/acceptable
                elif measured > acceptable:
                    score = -1.
                elif measured >= optimal:
                    score = (acceptable-measured)/acceptable
                else:
                    score = .5*(optimal-measured)/optimal
            rule_reports.append(dict(metric=metric, argument=argument, measured=measured,
                                     optimal=optimal, acceptable=acceptable, score=score,
                                     status="ok" if measured is not None else "structure smaller than requested cc"))
        scores = [r["score"] for r in rule_reports]
        oar_scores[label] = dict(organ_type=kind, weight=definition["weight"], rules=rule_reports,
            score=definition["weight"]*min(scores) if scores and all(s is not None for s in scores) else None)
    complete = bool(oar_scores) and all(s["score"] is not None for s in oar_scores.values())
    return dict(structures=structures, CI=ci, HI_fraction=float(hi), HI_percent=float(100*hi), DHI=dhi,
                BI_percent=bi, PTV_score=ci+dhi+1-hi if dhi is not None else None,
                OAR_score=float(sum(s["score"] for s in oar_scores.values())) if complete else None,
                OAR_rules=oar_scores, OAR_rule_aggregation="minimum (worst constraint) within each organ",
                missing_table_organ_types=sorted(set(rules_by_type)-set(organ_types.values())))


def relative_scores(plan, reference):
    result = {}
    for key in ("PTV_score", "OAR_score"):
        value, original = plan.get(key), reference.get(key)
        valid = value is not None and original is not None and original != 0
        result[key] = dict(ratio=float(value/original) if valid else None,
                           change_percent=float(100*(value-original)/abs(original)) if valid else None)
    return result


def dvh(values, voxel_cc, bins=500):
    """Histogram presentation only; reported Dxx values use direct dose quantiles."""
    values = np.asarray(values)
    if values.size == 0 or bins < 2:
        raise ValueError("DVH needs nonempty dose and at least two bins")
    edges = np.linspace(0., float(values.max()) if values.max() > 0 else 1., bins+1)
    counts = np.histogram(values, bins=edges)[0]
    cumulative = np.cumsum(counts[::-1])[::-1]
    return np.column_stack([edges[:-1], cumulative/values.size*100, cumulative*voxel_cc])
