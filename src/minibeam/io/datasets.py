"""Verify portable dataset manifests before analysis."""
import argparse
import hashlib
import json
import time
from pathlib import Path


def fingerprint(path, progress=False):
    path = Path(path).resolve()
    digest = hashlib.sha256()
    total = path.stat().st_size
    read = 0
    started = last = time.monotonic()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024 if progress else 1024 * 1024), b""):
            digest.update(block)
            read += len(block)
            now = time.monotonic()
            if progress and now-last >= 5:
                print(f"Phase-space checksum: {100*read/max(total,1):.1f}% · "
                      f"{read/1024**3:.2f}/{total/1024**3:.2f} GiB · "
                      f"{read/1024**2/max(now-started,.001):.1f} MiB/s",flush=True)
                last = now
    return dict(path=str(path), bytes=path.stat().st_size, sha256=digest.hexdigest())


def verify(manifest):
    manifest = Path(manifest).resolve()
    data = json.loads(manifest.read_text())
    if data["schema_version"] != 1:
        raise ValueError("Unsupported manifest version")
    for record in data["records"]:
        path = manifest.parent / record["path"]
        actual = fingerprint(path)
        if actual["sha256"] != record["sha256"] or actual["bytes"] != record["bytes"]:
            raise ValueError(f"Dataset integrity check failed: {path}")
    return len(data["records"])


def add_arguments(parser):
    parser.add_argument("manifest", type=Path)


def main(args):
    count = verify(args.manifest)
    print(f"Verified {count} dataset files.")
