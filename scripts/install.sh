#!/usr/bin/env bash
# electronFLASH installer for Linux and macOS.
#
# The shared steps live in this file. Each operating system adds its own
# checks, environment and desktop integration in scripts/install/<os>.sh,
# so a change for one system cannot alter the other.
# Written for bash 3.2 (the macOS default): no bash-4 features, no GNU-only flags.
set -euo pipefail

repo="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)"
uv_version="0.9.5"
python_version="3.12"
lock="$repo/requirements/lock-py312.txt"
environment="$repo/.venv/efsim"
headless=false
with_ct=false
notebooks=false
smoke_test=true
geant4_data=""

usage() {
    cat <<'EOF'
Usage: bash scripts/install.sh [options]

Installs electronFLASH, OpenGATE, Geant4 and its physics data into .venv/efsim
and tunes the default threads to this machine. Safe to run again to update.

  --headless          No GUI or desktop entry (shared machine, cluster login node)
  --with-ct           Also download the example CTs with Git LFS
  --notebooks         Also install JupyterLab
  --geant4-data DIR   Keep the Geant4 data (about 2 GB) in DIR, shared by several installs
  --prefix DIR        Install the environment in DIR instead of .venv/efsim
  --no-smoke-test     Skip the 100-event test simulation
  --update            Same as a normal run: reinstall the pinned versions
EOF
}

step() { printf '\n==> %s\n' "$*"; }
fail() { printf '\nelectronFLASH install stopped: %s\n' "$*" >&2; exit 1; }

while [ $# -gt 0 ]; do
    case "$1" in
        --headless) headless=true ;;
        --with-ct) with_ct=true ;;
        --notebooks) notebooks=true ;;
        --geant4-data) [ $# -ge 2 ] || fail "--geant4-data needs a folder"; geant4_data="$2"; shift ;;
        --geant4-data=*) geant4_data="${1#*=}" ;;
        --prefix) [ $# -ge 2 ] || fail "--prefix needs a folder"; environment="$2"; shift ;;
        --prefix=*) environment="${1#*=}" ;;
        --no-smoke-test) smoke_test=false ;;
        --update) ;;
        -h|--help) usage; exit 0 ;;
        *) usage >&2; fail "unknown option $1" ;;
    esac
    shift
done

case "$(uname -s)" in
    Linux) os=linux ;;
    Darwin) os=macos ;;
    *) fail "unsupported system $(uname -s). electronFLASH installs on Linux and macOS." ;;
esac
# shellcheck source-path=SCRIPTDIR source=install/linux.sh
. "$repo/scripts/install/$os.sh"

step "Checking this $os machine"
efsim_os_check
[ -f "$lock" ] || fail "missing $lock"
command -v curl >/dev/null 2>&1 || fail "curl is required to download uv and the Geant4 data"
if [ -e "$environment" ] && [ ! -f "$environment/.efsim-managed" ]; then
    fail "$environment exists but was not created by this installer. Move it, or choose --prefix."
fi

step "Installing uv $uv_version (Python and package manager, in the repository only)"
tools="$(dirname -- "$environment")/tools"
if [ -x "$tools/uv" ]; then
    uv="$tools/uv"
else
    mkdir -p "$tools"
    curl -LsSf "https://astral.sh/uv/$uv_version/install.sh" \
        | env UV_INSTALL_DIR="$tools" UV_NO_MODIFY_PATH=1 sh >/dev/null \
        || fail "could not download uv. Check the internet connection."
    uv="$tools/uv"
fi
# Use uv's own Python everywhere so laptops, shared machines and clusters match.
export UV_PYTHON_PREFERENCE=only-managed

step "Installing Python $python_version"
# --no-bin: do not change which python3.12 the user gets in their shell.
"$uv" python install --no-bin "$python_version"
if [ ! -x "$environment/bin/python" ]; then
    mkdir -p "$(dirname -- "$environment")"
    "$uv" venv --python "$python_version" "$environment"
fi
touch "$environment/.efsim-managed"
python="$environment/bin/python"

step "Installing the pinned electronFLASH, OpenGATE and Geant4 versions"
"$uv" pip install --python "$python" -r "$lock" -e "$repo"
if "$notebooks"; then
    "$uv" pip install --python "$python" -c "$lock" -e "${repo}[notebooks]"
fi
efsim_os_environment
if ! "$headless"; then
    "$python" -c 'import tkinter; tkinter.Tcl()' \
        || fail "Python has no working Tk, which the desktop app needs. Use --headless for terminal-only use."
fi

step "Preparing the Geant4 physics data (about 2 GB on first install)"
# Locate the folder without importing opengate_core: its import downloads missing data.
data_folder="$("$python" -c 'import importlib.util, pathlib; spec = importlib.util.find_spec("opengate_core"); print(pathlib.Path(spec.submodule_search_locations[0])/"geant4_data")')"
if [ -n "$geant4_data" ]; then
    mkdir -p "$geant4_data"
    geant4_data="$(cd -- "$geant4_data" && pwd -P)"
    if [ -L "$data_folder" ]; then
        rm "$data_folder"
    elif [ -d "$data_folder" ]; then
        # Keep data already downloaded here by moving it to the shared folder.
        for item in "$data_folder"/*; do
            [ -e "$item" ] || continue
            [ -e "$geant4_data/$(basename -- "$item")" ] || mv "$item" "$geant4_data/"
        done
        rm -rf "$data_folder"
    fi
    ln -s "$geant4_data" "$data_folder"
fi
"$environment/bin/opengate_download_data"
"$python" -c 'from opengate_core import g4DataSetup as g; import sys; m = g.get_missing_g4_data(); sys.exit("Missing Geant4 data: " + ", ".join(m) if m else 0)' \
    || fail "the Geant4 data download is incomplete. Run the installer again to resume."
"$python" -c 'import opengate, opengate_core, itk, SimpleITK, uproot, minibeam.simulation.workflow' \
    || fail "the installed packages do not import. Run the installer again; if it persists, report the error above."

step "Tuning defaults to this machine"
"$python" -m minibeam.config --write-machine-defaults

if "$with_ct"; then
    step "Downloading the example CTs (Git LFS)"
    git -C "$repo" lfs version >/dev/null 2>&1 || fail "Git LFS is missing. $(efsim_os_lfs_hint)"
    git -C "$repo" lfs install --local
    git -C "$repo" lfs pull
fi

step "Adding commands"
bin="$HOME/.local/bin"
mkdir -p "$bin"
if [ -e "$environment/bin/efsim-run" ]; then
    ln -sf "$environment/bin/efsim-run" "$bin/efsim-run"
fi
if ! "$headless"; then
    ln -sf "$repo/scripts/efsim" "$bin/efsim"
    efsim_os_desktop "$repo"
fi

if "$smoke_test"; then
    step "Test simulation: 100 electrons in water"
    scratch="$(mktemp -d "${TMPDIR:-/tmp}/efsim-install.XXXXXX")"
    if ! "$python" "$repo/simulations/electronflash.py" --target water --events 100 --threads 1 \
            --jobs 1 --output "$scratch/run" >"$scratch/log" 2>&1; then
        tail -n 30 "$scratch/log" >&2
        fail "the test simulation failed. Its log is $scratch/log"
    fi
    "$python" -c 'import json, sys; r = json.load(open(sys.argv[1])); sys.exit(0 if r.get("actual_events") == 100 and r.get("status") == "complete" else "Unexpected test result")' \
        "$scratch/run/run.json" || fail "the test simulation did not report 100 completed events"
    rm -rf "$scratch"
    printf 'Test simulation completed: 100 events.\n'
fi

step "Done"
printf 'Environment:  %s\n' "$environment"
if ! "$headless"; then
    printf 'Start the app: efsim   (or %s/scripts/efsim)\n' "$repo"
fi
[ -e "$bin/efsim-run" ] && printf 'Terminal runs: efsim-run --help\n'
case ":$PATH:" in
    *":$bin:"*) ;;
    *) efsim_os_path_hint "$bin" ;;
esac
