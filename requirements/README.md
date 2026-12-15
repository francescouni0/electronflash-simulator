# Pinned environment

`lock-py312.txt` lists the exact package versions every installation uses:
the desktop installer, headless installs on shared machines and clusters, and
the Apptainer image. A dose computed on a laptop and on a cluster therefore
comes from identical OpenGATE, Geant4 and Python packages.

It is a universal lock for Python 3.12. Platform markers select the right
packages on Linux (x86_64 and aarch64, glibc 2.34 or newer) and macOS
(Intel, and Apple Silicon with macOS 15 or newer). `psutil` is installed only
on macOS.

## Refreshing it

Refresh the lock only after validating a new environment, then regenerate it
constrained to that environment's versions:

```bash
.venv/efsim/bin/python -m pip freeze --exclude-editable > /tmp/constraints.txt  # or uv pip freeze
uv pip compile pyproject.toml --extra simulation --universal --python-version 3.12 \
    -c /tmp/constraints.txt --no-header --no-annotate -o requirements/lock-py312.txt
```

Check that every package still has a binary wheel on each supported platform:

```bash
grep -v '^opengate @\|^wget==' requirements/lock-py312.txt > /tmp/binary.txt
for platform in aarch64-apple-darwin x86_64-apple-darwin x86_64-manylinux_2_34 aarch64-manylinux_2_34; do
    MACOSX_DEPLOYMENT_TARGET=15.0 uv pip compile /tmp/binary.txt --no-deps --only-binary :all: \
        --python-platform "$platform" --python-version 3.12 -q -o /dev/null && echo "$platform ok"
done
```

`opengate` (a pinned GitHub commit) and `wget` are pure-Python source packages
and build anywhere.
