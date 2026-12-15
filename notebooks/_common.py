"""Notebook paths and result records; numerical methods live in minibeam.analysis."""
from datetime import datetime, timezone
import json
from pathlib import Path
from uuid import uuid4

from minibeam.io.runs import fingerprint


def require_file(path):
    path = Path(path).expanduser()
    if not path.is_file():
        raise FileNotFoundError(f"Input not found: {path}\nEdit the notebook's Parameters cell, then run again.")
    return path


def require_film_profile(path, root):
    """Resolve the chosen profile and explain the separate TIFF preparation step."""
    root = Path(root)
    path = Path(path).expanduser()
    if not path.is_absolute():
        path = root / path
    if path.is_file():
        return path
    profiles = sorted((root / "runs").glob("film*/gaf*/profile.csv"))
    available = "\n".join(f"  {p.relative_to(root)}" for p in profiles) or "  None yet"
    raise FileNotFoundError(
        f"Prepared film profile not found: {path}\n"
        "First run scripts/prepare_film.py with --before, --after and --output for this scan set.\n"
        f"Available prepared profiles (check their film.json for the scan set):\n{available}\n"
        "Set FILM_PROFILE_CSV to the intended profile and rerun the notebook's Parameters cell."
    )


def new_output(root, task):
    path = root / "runs" / "notebooks" / task / (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S") + "-" + uuid4().hex[:8])
    path.mkdir(parents=True, exist_ok=False)
    return path


def save_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def show_figure(figure):
    """Display even figures created outside pyplot, regardless of notebook backend."""
    from io import BytesIO
    from IPython.display import Image, display

    png = BytesIO()
    figure.savefig(png, format="png", dpi=120)
    display(Image(data=png.getvalue()))


def provenance(output, inputs, parameters):
    files = []
    for path in inputs:
        path = require_file(path).resolve()
        files.append(path)
        # Gate MHD volumes store the scored array in a separate RAW file.
        if path.suffix.lower() == ".mhd":
            for line in path.read_text().splitlines():
                key, _, value = line.partition("=")
                if key.strip() == "ElementDataFile":
                    value = value.strip()
                    if value != "LOCAL":
                        files.append(require_file(path.parent / value).resolve())
    save_json(output / "inputs.json", {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "inputs": [fingerprint(path) for path in dict.fromkeys(files)],
        "parameters": parameters,
    })
    print(f"Saved results: {output}\nFigures and reports are in this analysis folder.")


def show_table(rows):
    """Display a short, readable result table rather than raw nested JSON."""
    import numpy as np
    from IPython.display import display, Markdown

    def format_value(value):
        if value is None:
            return "Not available"
        if isinstance(value, (int, np.integer)):
            return f"{value:,}"
        if isinstance(value, (float, np.floating)):
            return f"{value:.4g}" if np.isfinite(value) else "Not available"
        return str(value).replace("|", "\\|").replace("\n", " ")

    lines = ["| Result / setting | Value |", "| --- | --- |"]
    lines.extend(f"| {label} | {format_value(value)} |" for label, value in rows)
    display(Markdown("\n".join(lines)))


def show_uncertainty(signal_path, uncertainty_path, output):
    """Show matching deposited-energy voxel errors for a slab or CT run."""
    import numpy as np
    import SimpleITK as sitk
    import matplotlib.pyplot as plt
    from IPython.display import display, Markdown
    from minibeam.analysis.uncertainty import summarize

    missing = [str(path.name) for path in (signal_path, uncertainty_path) if not path.is_file()]
    if missing:
        display(Markdown("**Uncertainty unavailable:** this run is missing " + ", ".join(missing) + "."))
        return None
    signal_image = sitk.ReadImage(str(signal_path))
    uncertainty_image = sitk.ReadImage(str(uncertainty_path))
    report = summarize(signal_image, uncertainty_image, threshold=0.01, peak_fraction=0.5)
    rows = []
    for key, label in (("high_dose", "High-signal voxels"), ("lower_dose", "Lower-signal voxels")):
        section = report[key]
        rows.extend([(f"{label}: count", section["voxels"]),
            (f"{label}: mean relative error (%)", 100*section["mean"] if section["mean"] is not None else None),
            (f"{label}: median relative error (%)", 100*section["median"] if section["median"] is not None else None)])
    show_table(rows)
    signal = sitk.GetArrayViewFromImage(signal_image)
    uncertainty = sitk.GetArrayViewFromImage(uncertainty_image)
    selected = signal > 0.01*signal.max()
    fig, ax = plt.subplots(figsize=(9, 4))
    ax.hist(100*uncertainty[selected], bins=50, color="tab:purple")
    ax.set(title="Voxel uncertainty above 1% of maximum signal",
        xlabel="Voxel relative standard error (%)", ylabel="Voxel count")
    fig.savefig(output / "uncertainty.png", dpi=160, bbox_inches="tight")
    plt.show()
    save_json(output / "uncertainty.json", report)
    return report
