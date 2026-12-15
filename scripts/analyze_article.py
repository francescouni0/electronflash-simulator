#!/usr/bin/env python3
"""Analyze commissioned fields or article/experimental plans from explicit JSON."""
import argparse
import json
from pathlib import Path
import sys
import matplotlib
matplotlib.use("Agg")

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
from minibeam.analysis.article import run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, help="New empty output folder; relative to this working directory")
    args = parser.parse_args()
    config_path = args.config.expanduser().resolve()
    configuration = json.loads(config_path.read_text())
    output = args.output.expanduser().resolve() if args.output else None
    result = run(configuration, config_path.parent, output)
    print(f"Analyzed {len(result['plans'])} plans in {result['mode']} mode")
    print(f"Saved analysis: {output or (config_path.parent/configuration.get('output', 'runs/article-analysis')).resolve()}")


if __name__ == "__main__":
    main()
