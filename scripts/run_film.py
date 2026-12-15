"""Calibrate and straighten film scans, then optionally measure/compare their CSV profile."""
from pathlib import Path
from _common import ROOT, parser, require, run


def main():
    cli = parser(__doc__, "film")
    cli.add_argument("--before", type=Path, default=ROOT / "data/raw/film/before")
    cli.add_argument("--after", type=Path, default=ROOT / "data/raw/film/after")
    cli.add_argument("--film", default="gaf5")
    cli.add_argument("--calibration", type=Path, default=ROOT / "configs/film_calibration.json")
    cli.add_argument("--registration", choices=("strict", "center-crop", "top-left-crop"), default="strict")
    cli.add_argument("--lateral", choices=("auto", "x", "y"), default="auto")
    cli.add_argument("--band-mm", type=float, default=4.)
    cli.add_argument("--simulation-profile", type=Path)
    cli.add_argument("--roi", type=float, nargs=2, default=(-25., 25.))
    cli.add_argument("--pitch-mm", type=float, default=3.1)
    cli.add_argument("--valley-window-mm", type=float, default=0., help="Valley averaging half-width; default is point sampling")
    cli.add_argument("--shift-mm", type=float, default=0.)
    cli.add_argument("--max-shift-mm", type=float, default=0.)
    from minibeam.analysis.film_preparation import add_straightening_arguments
    add_straightening_arguments(cli)
    args = cli.parse_args()
    inputs = [args.before, args.after, args.calibration]
    if args.simulation_profile:
        inputs.append(args.simulation_profile)
    require(args, *inputs)
    straighten_options = ["--angle-limit-deg", args.angle_limit_deg,
        "--profile-roi-mm", *args.profile_roi_mm, "--band-center-mm", args.band_center_mm,
        "--min-valid-fraction", args.min_valid_fraction]
    if args.straighten_angle_deg is not None:
        straighten_options.extend(["--straighten-angle-deg", args.straighten_angle_deg])
    if args.angle_roi_mm is not None:
        straighten_options.extend(["--angle-roi-mm", *args.angle_roi_mm])
    run(args, "film", "--before", args.before, "--after", args.after, "--film", args.film,
        "--calibration", args.calibration, "--registration", args.registration,
        "--lateral", args.lateral, "--band-mm", args.band_mm, *straighten_options, "--output", args.output)
    profile = args.output / "profile.csv"
    run(args, "metrics", profile, "--roi", *args.roi, "--pitch-mm", args.pitch_mm,
        "--valley-window-mm", args.valley_window_mm,
        "--output", args.output / "metrics.json")
    if args.simulation_profile:
        run(args, "compare", profile, args.simulation_profile, "--roi", *args.roi,
            "--shift-mm", args.shift_mm, "--max-shift-mm", args.max_shift_mm,
            "--reference-label", "Film", "--candidate-label", "MC",
            "--output", args.output / "comparison")


if __name__ == "__main__":
    main()
