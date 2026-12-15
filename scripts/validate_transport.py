#!/usr/bin/env python3
"""Compare matched EGS/Gate doses, or convert native EGS particles without changing their physics."""
import argparse
import json
from pathlib import Path
from minibeam.analysis.transport_validation import validate_config
from minibeam.io.egs_phase_space import export_root


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    compare = commands.add_parser("compare", help="compare explicit same-experiment contracts and per-primary dose")
    compare.add_argument("--config", type=Path, required=True)
    compare.add_argument("--output", type=Path, required=True)
    convert = commands.add_parser("import-phase-space", help="native MODE0/MODE2 to Gate ROOT; IAEA is not native")
    convert.add_argument("input", type=Path)
    convert.add_argument("output", type=Path)
    convert.add_argument("--z-mm", type=float, required=True, help="scoring-plane position; MODE2 ZLAST is not this position")
    convert.add_argument("--stage", choices=("applicator-exit", "post-collimator"), required=True)
    convert.add_argument("--byte-order", choices=("auto", "<", ">"), default="auto")
    convert.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    if args.command == "compare":
        result = validate_config(args.config, args.output)
        print(json.dumps(result["counts"], indent=2))
        print("Detailed report:", args.output.resolve()/"validation.json")
    else:
        result = export_root(args.input, args.output, args.z_mm, args.stage, args.byte_order, args.overwrite)
        print(json.dumps({key: result[key] for key in ("records", "forward_records", "original_source_histories", "phase_space_stage")}, indent=2))


if __name__ == "__main__":
    main()
