"""Prepare calibrated, straightened GAF dose maps and comparison-ready CSV profiles."""
import argparse
from pathlib import Path
import re

from minibeam.analysis.film_preparation import add_straightening_arguments, prepare_film

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before", type=Path, default=ROOT / "data/raw/film/before",
                        help="Matching pre-irradiation repeat scans")
    parser.add_argument("--after", type=Path, default=ROOT / "data/raw/film/after",
                        help="Post-irradiation repeat scans, e.g. data/raw/191026")
    parser.add_argument("--film", nargs="+", help="Film identifiers, e.g. gaf7 or gaf1 gaf5 gaf7. Default: every film with before AND after repeats")
    parser.add_argument("--calibration", type=Path, default=ROOT / "configs/film_calibration.json")
    parser.add_argument("--registration", choices=("strict", "center-crop", "top-left-crop"), default="strict")
    parser.add_argument("--lateral", choices=("auto", "x", "y"), default="auto", help="Profile axis perpendicular to the stripes; auto selects the stronger transverse pattern")
    parser.add_argument("--band-mm", type=float, default=4., help="Total averaging width along straightened stripes, in mm")
    parser.add_argument("--output", type=Path, default=ROOT / "runs/film-dose", help="Each film gets its own subfolder")
    add_straightening_arguments(parser)
    args = parser.parse_args()
    if args.film:
        films = args.film
    else:
        def identifiers(folder):
            counts = {}
            for path in folder.iterdir():
                match = re.fullmatch(r"(.+)_\d+\.tiff?", path.name, re.I)
                if match:
                    key = match.group(1).lower()
                    counts[key] = counts.get(key, 0)+1
            return {key for key, count in counts.items() if count >= 3}
        before_ids, after_ids = identifiers(args.before), identifiers(args.after)
        films = sorted(before_ids & after_ids)
        omitted = sorted(before_ids ^ after_ids)
        if omitted:
            print("No paired repeat scans; skipping:", ", ".join(omitted), flush=True)
    if not films:
        parser.error("No films with at least three before and three after scans")
    failed = []
    for film in films:
        if not re.fullmatch(r"[\w-]+", film):
            parser.error("Film identifiers must be names, not paths")
        folder = args.output / film.lower()
        print(f"Preparing {film} → {folder}", flush=True)
        try:
            report = prepare_film(args.before, args.after, film, args.calibration, folder,
                registration=args.registration, lateral=args.lateral, band_mm=args.band_mm,
                band_center_mm=args.band_center_mm, profile_roi_mm=args.profile_roi_mm,
                angle_limit_deg=args.angle_limit_deg, angle_roi_mm=args.angle_roi_mm,
                straighten_angle_deg=args.straighten_angle_deg, min_valid_fraction=args.min_valid_fraction)
        except (ValueError, FileNotFoundError, FileExistsError) as error:
            print(f"{film}: {error}", flush=True)
            failed.append(film)
            continue
        scans = report["scan_averaging"]
        print(f"Scans averaged before calibration: {scans['before_count']} before + {scans['after_count']} after", flush=True)
        print(f"Rotation: {report['straightening']['rotation_deg']:+.3f} degrees; transverse axis: {report['lateral_axis']}", flush=True)
        print(f"CSV: {folder / 'profile.csv'}\nReview: {folder / 'straightening.png'}", flush=True)
    if failed:
        raise SystemExit("Films not exported: " + ", ".join(failed))


if __name__ == "__main__":
    main()
