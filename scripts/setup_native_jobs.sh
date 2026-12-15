#!/usr/bin/env bash
set -euo pipefail

efsim_repo="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
efsim_python="${EFSIM_SETUP_PYTHON:-python3}"
efsim_candidate="${1:-$efsim_repo/.venv/native-jobs}"
efsim_commit="2f114462f34d48df2d3847fb6f9334cff3f2668a"

# Only create a new environment; never upgrade an existing simulation venv.
if [[ -e "$efsim_candidate" ]]; then
    printf 'Choose a new environment directory; %s already exists.\n' "$efsim_candidate" >&2
    exit 1
fi
"$efsim_python" -m venv "$efsim_candidate"
"$efsim_candidate/bin/python" -m pip install \
    "opengate @ https://github.com/OpenGATE/opengate/archive/$efsim_commit.zip" -e "$efsim_repo"
printf '\nCandidate Python: %s/bin/python\nSelect it in GUI Settings. The current interpreter was not changed.\n' "$efsim_candidate"
