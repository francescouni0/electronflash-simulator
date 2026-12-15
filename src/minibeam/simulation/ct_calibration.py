"""GE scanner mass-density anchors with explicitly provisional tissue composition."""
from pathlib import Path
import numpy as np
from minibeam.io.runs import fingerprint

ANCHORS = Path(__file__).resolve().parents[1]/"resources/ge16_mass_density.csv"


def ge_density(hu):
    table = np.loadtxt(ANCHORS, delimiter=",", skiprows=1)
    values = np.asarray(hu, dtype=float)
    if not np.isfinite(values).all():
        raise ValueError("CT HU values must be finite")
    result = np.interp(values, table[:, 0], table[:, 1])
    slope = (table[-1, 1]-table[-2, 1])/(table[-1, 0]-table[-2, 0])
    return np.where(values > table[-1, 0], table[-1, 1]+slope*(values-table[-1, 0]), result)


def provisional_materials(sim, table_path, tolerance_g_cm3=.05):
    """Use Schneider compositions and GE densities; limit gas relative bin error too."""
    from opengate.geometry.materials import HU_read_materials_table, elements_name_symbol
    import opengate as gate
    if not np.isfinite(tolerance_g_cm3) or tolerance_g_cm3 <= 0:
        raise ValueError("Density tolerance must be finite and positive")
    materials, columns = HU_read_materials_table(table_path)
    table = np.loadtxt(ANCHORS, delimiter=",", skiprows=1)
    # Inverse density interpolation also includes the declared high-HU extrapolation.
    extended_hu = np.r_[table[:, 0], 3001.]
    extended_rho = ge_density(extended_hu)
    rows = []
    for i, material in enumerate(materials):
        lo = max(-1000., float(material["HU"]))
        hi = min(3001., float(materials[i+1]["HU"]) if i+1 < len(materials) else float(material["HU"])+1)
        elements = [key for key in columns[1:-1] if material[key] > 0]
        weights = np.array([material[key] for key in elements], dtype=float)
        if weights.sum() <= 0:
            raise ValueError("CT composition table contains an empty material")
        weights /= weights.sum()
        while lo < hi-1e-8:
            density = float(ge_density(lo))
            delta = min(tolerance_g_cm3, .05*density)
            next_hu = min(hi, float(np.interp(density+delta, extended_rho, extended_hu)))
            if next_hu <= lo+1e-8:
                next_hu = hi
            representative = float(ge_density((lo+next_hu)/2))
            name = f"GE_provisional_{len(rows)}"
            sim.volume_manager.material_database.add_material_weights(
                name, [elements_name_symbol[e] for e in elements], weights.tolist(), representative*gate.g4_units.g_cm3)
            rows.append([lo, next_hu, name])
            lo = next_hu
    return rows, dict(profile="GE16 mass density + Schneider composition", status="provisional",
        density_anchors=fingerprint(ANCHORS), composition_table=fingerprint(table_path),
        interpolation="piecewise linear mass density; upper endpoint slope above HU 1343",
        input_domain=[-1000, 3000], low_hu_handling="HU below -1000 is clamped to air",
        high_hu_handling="HU above 3000 is clamped; densities above 1343 extrapolate last segment",
        density_tolerance_g_cm3=tolerance_g_cm3, maximum_relative_bin_density_span=.05,
        material_count=len(rows))
