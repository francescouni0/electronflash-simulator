"""Independent dosimetry analysis and data-preparation commands."""
import argparse
from pathlib import Path


def positive(value):
    import math
    value = float(value)
    if not math.isfinite(value) or value <= 0:
        raise argparse.ArgumentTypeError("Expected a finite positive value")
    return value


def main():
    parser = argparse.ArgumentParser(description="electronFLASH Simulator — dose analysis and data preparation")
    subs = parser.add_subparsers(dest="command", required=True)
    film = subs.add_parser("film", help="calibrate scans, straighten beam stripes and export a dose profile")
    film.add_argument("--before", type=Path, required=True)
    film.add_argument("--after", type=Path, required=True)
    film.add_argument("--film", required=True)
    film.add_argument("--calibration", type=Path, required=True)
    film.add_argument("--registration", choices=["strict", "center-crop", "top-left-crop"], default="strict")
    film.add_argument("--lateral", choices=["auto", "x", "y"], default="auto")
    film.add_argument("--band-mm", type=positive, default=4.)
    film.add_argument("--roi-radius-mm", type=positive, default=4.5)
    film.add_argument("--output", type=Path, required=True)
    from .analysis.film_preparation import add_straightening_arguments
    add_straightening_arguments(film)
    profile = subs.add_parser("profile", help="extract a transverse profile from a depth slice or projection")
    profile.add_argument("input", type=Path)
    profile.add_argument("--lateral", choices=["x", "y", "z"], default="x")
    profile.add_argument("--beam", choices=["x", "y", "z"], default="z")
    profile.add_argument("--entry", choices=["start", "end"], default="start")
    profile.add_argument("--depth-mm", type=float, default=1.)
    profile.add_argument("--surface-mm", type=float, default=0.)
    profile.add_argument("--depth-reduction", choices=("slice", "mean", "integral"), default="slice",
        help="slice: one depth; mean: average selected depth interval in Gy; integral: dose-length integral in Gy mm")
    profile.add_argument("--depth-range-mm", type=float, nargs=2, metavar=("START", "END"),
        help="Projection interval from the entrance face; omitted uses the full scored depth")
    profile.add_argument("--band-mm", type=positive, default=4.)
    profile.add_argument("--normalize", action="store_true")
    profile.add_argument("--output", type=Path, required=True)
    compare = subs.add_parser("compare", help="compare profiles on common support")
    compare.add_argument("reference", type=Path)
    compare.add_argument("candidate", type=Path)
    compare.add_argument("--roi", type=float, nargs=2, required=True)
    compare.add_argument("--reference-label", default="Reference")
    compare.add_argument("--candidate-label", default="Candidate")
    compare.add_argument("--shift-mm", type=float, default=0.)
    compare.add_argument("--max-shift-mm", type=float, default=0.)
    compare.add_argument("--absolute", action="store_true", help="requires inputs in the same dose units and exposure scale")
    compare.add_argument("--output", type=Path, required=True)
    metrics = subs.add_parser("metrics", help="measure peak widths, spacing and PVDR")
    metrics.add_argument("input", type=Path)
    metrics.add_argument("--roi", type=float, nargs=2, required=True)
    metrics.add_argument("--pitch-mm", type=positive, required=True)
    metrics.add_argument("--peak-window-mm", type=float, default=0.)
    metrics.add_argument("--valley-window-mm", type=float, default=.2)
    metrics.add_argument("--output", type=Path)
    phsp = subs.add_parser("phase-space", help="scan and validate a ROOT phase space in bounded memory")
    phsp.add_argument("input", type=Path)
    phsp.add_argument("--output", type=Path)
    phsp.add_argument("--forward-output", type=Path, help="Export only records travelling along world +z")
    phsp.add_argument("--overwrite", action="store_true", help="Replace an existing forward-export file")
    from .analysis import analytical_dose, ef_field_fit, output_calibration, uncertainty, visualize_ct
    from .io import ct as prepare_ct
    from .io import datasets
    for name, help_text, module in [
        ("analytical-dose", "calculate relative electron dose in water or CT", analytical_dose),
        ("fit-ef-fields", "fit Fermi–Eyges water dose to Campi_EF measurements", ef_field_fit),
        ("uncertainty", "summarize voxel statistical uncertainty", uncertainty),
        ("output-calibration", "absolute dose: measured Gy per pulse against simulated Gy per primary", output_calibration),
        ("view-ct", "render physically aligned CT/dose overlays", visualize_ct),
        ("prepare-ct", "convert or crop CT data", prepare_ct),
        ("verify-data", "verify dataset checksums", datasets),
    ]:
        child = subs.add_parser(name, help=help_text)
        module.add_arguments(child)
        child.set_defaults(handler=module.main)
    args = parser.parse_args()
    if hasattr(args, "handler"):
        args.handler(args)
    else:
        from importlib import import_module
        module = {"compare": "comparison", "profile": "profiles", "phase-space": "phase_space"}.get(args.command, args.command)
        import_module(f"minibeam.analysis.{module}").main(args)
