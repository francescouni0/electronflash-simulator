"""Small command runner for the repository examples."""
import argparse
import importlib.util
import shlex
import subprocess
import sys
from pathlib import Path
from minibeam.simulation.setups import APPLICATORS, EXPERIMENTS, PATTERNS

ROOT = Path(__file__).resolve().parents[1]


def parser(description, output):
    result = argparse.ArgumentParser(description=description)
    result.add_argument("--output", type=Path, default=ROOT / "runs" / output)
    result.add_argument("--dry-run", action="store_true", help="Print commands without running or requiring local data")
    return result


def transport_arguments(result, case):
    result.add_argument("--case", choices=tuple(EXPERIMENTS), default=case)
    result.add_argument("--applicator", choices=tuple(APPLICATORS))
    result.add_argument("--source-model", choices=("exit-disc", "full-machine"),
        help="Effective exit disc or reconstructed lab Full beamline")
    result.add_argument("--pattern", choices=tuple(PATTERNS), help="Slit pattern, or open to omit tungsten")
    result.add_argument("--source-radius-mm", type=float, help="Override applicator exit-source radius in mm")
    result.add_argument("--events", type=int, help="Total source particles; defaults to the simulation script")
    result.add_argument("--threads", type=int, help="Defaults to the simulation script")
    result.add_argument("--seed", type=int, help="Defaults to the simulation script")
    result.add_argument("--physics", help="Physics-list alias or Gate name; CT replay inherits the beam physics")
    result.add_argument("--world-cut-mm", type=float, help="World production cut in mm")
    result.add_argument("--collimator-cut-mm", type=float, help="Tungsten production cut in mm")
    result.add_argument("--phantom-cut-mm", type=float, help="Target production cut in mm; also used in CT replay")
    result.add_argument("--particle", choices=("e-", "e+", "gamma"), help="Effective exit-disc particle")
    result.add_argument("--spectrum", type=Path, help="Effective exit spectrum CSV; full-machine uses its upstream spectrum")


def transport_options(args):
    options = ["--case", args.case]
    for name in ("applicator", "source_model", "pattern", "source_radius_mm", "events", "threads", "seed",
                 "physics", "world_cut_mm", "collimator_cut_mm", "phantom_cut_mm", "particle", "spectrum"):
        value = getattr(args, name, None)
        if value is not None:
            options.extend(["--" + name.replace("_", "-"), value])
    return options


def require(args, *paths):
    if args.dry_run:
        return
    if importlib.util.find_spec("minibeam") is None:
        raise SystemExit("Install the project in this Python environment first: python -m pip install -e '.[simulation]'")
    for path in paths:
        if not path.exists():
            raise SystemExit(f"Missing input: {path}. See data/README.md or pass an explicit input path.")


def run(args, *options):
    prefix = [sys.executable, str(ROOT / options[0])] if str(options[0]).endswith(".py") else [sys.executable, "-m", "minibeam", str(options[0])]
    command = [*prefix, *(str(value) for value in options[1:])]
    print(shlex.join(command), flush=True)
    if not args.dry_run:
        try:
            subprocess.run(command, check=True)
        except subprocess.CalledProcessError as error:
            raise SystemExit(error.returncode) from error
