"""Generate a forward incident beam, replay through local CT, and render an overlay."""
from pathlib import Path
from _common import ROOT, parser, require, run, transport_arguments, transport_options


def main():
    cli = parser(__doc__, "ct-workflow")
    transport_arguments(cli, "mouse10")
    cli.add_argument("--ct", type=Path, default=ROOT / "data/raw/ct/mouse_head.mha")
    cli.add_argument("--replay-events", type=int, default=1000, help="Forward particle records, distinct from source histories")
    cli.add_argument("--replay-threads", type=int, default=1)
    cli.add_argument("--beam-direction", choices=("+x", "-x", "+y", "-y", "+z", "-z"), default="+y")
    cli.add_argument("--beam-target-mm", type=float, nargs=3)
    cli.add_argument("--clearance-mm", type=float, default=.631)
    cli.add_argument("--dose-spacing-mm", type=float, default=.1)
    cli.add_argument("--no-overlay", action="store_true", help="Save simulation outputs only; analyze CT dose in notebooks")
    args = cli.parse_args()
    require(args, args.ct)
    beam, ct = args.output / "beam", args.output / "ct"
    run(args, "simulations/slab.py", *transport_options(args), "--phase-space-only", "--output", beam)
    run(args, "phase-space", beam / "phase_space.root", "--forward-output", beam / "incident.root",
        "--overwrite", "--output", beam / "summary.json")
    options = ["--seed", args.seed] if args.seed is not None else []
    options.extend(["--clearance-mm", args.clearance_mm, "--dose-spacing-mm", args.dose_spacing_mm])
    if args.beam_target_mm is not None:
        options.extend(["--beam-target-mm", *args.beam_target_mm])
    run(args, "simulations/ct.py", "--ct", args.ct,
        "--phase-space", beam / "incident.root", "--events", args.replay_events,
        "--threads", args.replay_threads, f"--beam-direction={args.beam_direction}",
        *options, "--output", ct)
    if not args.no_overlay:
        run(args, "view-ct", "--ct", args.ct, "--dose", ct / "ct_dose.mhd", "--output", ct / "overlay.png")


if __name__ == "__main__":
    main()
