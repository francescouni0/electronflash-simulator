"""Run a native OpenGATE slab example, then extract a profile and beam metrics."""
import json
from _common import parser, require, run, transport_arguments, transport_options


def main():
    cli = parser(__doc__, "slab")
    transport_arguments(cli, "film17")
    cli.add_argument("--depth-mm", type=float, default=.25)
    cli.add_argument("--depth-reduction", choices=("slice", "mean", "integral"), default="mean",
        help="Default: thickness-averaged slab dose in Gy")
    cli.add_argument("--depth-range-mm", type=float, nargs=2,
        help="Depth interval from the entrance face; default is full scored slab")
    cli.add_argument("--band-mm", type=float, default=4.)
    cli.add_argument("--roi", type=float, nargs=2, default=(-25., 25.))
    cli.add_argument("--valley-window-mm", type=float, default=0., help="Valley averaging half-width; default is point sampling")
    args = cli.parse_args()
    require(args)
    run(args, "simulations/slab.py", *transport_options(args), "--output", args.output)
    from minibeam.simulation.setups import resolve_setup
    pattern = resolve_setup(args.case, args.applicator, args.pattern, args.source_radius_mm)[4]
    pitch = pattern.pitch_mm if pattern else None
    profile = args.output / "profile.csv"
    depth_options = ["--depth-reduction", args.depth_reduction]
    if args.depth_range_mm is not None:
        depth_options.extend(["--depth-range-mm", *args.depth_range_mm])
    run(args, "profile", args.output / "phantom_dose.mhd", "--depth-mm", args.depth_mm,
        "--band-mm", args.band_mm, *depth_options, "--output", profile)
    if pitch is not None:
        run(args, "metrics", profile, "--roi", *args.roi, "--pitch-mm", pitch,
            "--valley-window-mm", args.valley_window_mm,
            "--output", args.output / "metrics.json")


if __name__ == "__main__":
    main()
