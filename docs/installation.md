# Installation

One command installs electronFLASH, OpenGATE, Geant4 and its physics data on
Linux and macOS. Every installation uses the same pinned versions from
`requirements/lock-py312.txt`, so a dose computed on a laptop, a shared
machine or a cluster comes from identical software.

## Requirements

| System | Supported |
| --- | --- |
| Linux | x86_64 or aarch64 with glibc 2.34 or newer (Ubuntu 22.04+, Debian 12+, RHEL/Rocky 9+) |
| macOS | Apple Silicon with macOS 15 (Sequoia) or newer; Intel Macs with macOS 10.15 or newer |
| Disk | About 4 GB: 2 GB of Geant4 data and 2 GB of packages |
| Network | Needed during installation only |

You need `curl` and `git`. The installer downloads its own Python 3.12 (with
Tk for the desktop app), so the system Python does not matter and no
administrator rights are needed.

On a Linux older than glibc 2.34 (for example RHEL/Rocky 8), use the
[Apptainer image](cluster.md#clusters-with-an-older-linux) instead.

## Desktop install

Clone the repository and run the installer from it:

```bash
GIT_LFS_SKIP_SMUDGE=1 git clone https://github.com/francescouni0/electronflash-simulator.git
cd electronflash-simulator
bash scripts/install.sh
```

The clone is about 130 MB. `GIT_LFS_SKIP_SMUDGE=1` stops Git LFS, if it is
installed, from downloading the 450 MB of example mouse and egg CTs during the clone; add
`--with-ct` to the installer when you want them.

The installer:

1. Checks the system (glibc on Linux, the macOS version on Apple Silicon).
2. Installs [uv](https://docs.astral.sh/uv/) and Python 3.12 inside the repository (`.venv/tools`) without changing your shell's Python.
3. Installs the pinned packages into `.venv/efsim`.
4. Downloads the Geant4 physics data (about 2 GB, first install only).
5. Tunes the default threads per job to this machine and records it in `~/.config/efsim/config.json`.
6. Adds the `efsim` and `efsim-run` commands to `~/.local/bin`, and a desktop entry (Linux) or `~/Applications/electronFLASH.app` (macOS).
7. Runs a 100-event water simulation to prove the installation works.

Start the app with `efsim`, or `./scripts/efsim` from the repository root.

## Step by step on a Mac

1. Check the Mac: Apple menu → **About This Mac**. An Apple chip (M1 to M4)
   needs macOS 15 Sequoia or newer; update first in **System Settings →
   General → Software Update** if needed.
2. Open **Terminal** (Spotlight: ⌘ Space, type `Terminal`).
3. Install Apple's command-line tools, which provide `git`. Run
   `xcode-select --install` and accept the dialog. If it says they are
   already installed, continue.
4. Download and install electronFLASH. The commands below put it in your home
   folder; installation takes 10–20 minutes, mostly the 2 GB physics data:

   ```bash
   cd ~
   GIT_LFS_SKIP_SMUDGE=1 git clone https://github.com/francescouni0/electronflash-simulator.git
   cd electronflash-simulator
   bash scripts/install.sh
   ```

5. Start **electronFLASH** from Launchpad or Spotlight. To also start it by
   typing `efsim`, run the line the installer prints at the end, which adds
   `~/.local/bin` to your PATH, then open a new Terminal window.

To update later, in Terminal: `cd ~/electronflash-simulator && git pull && bash scripts/install.sh`.

The example mouse and egg CTs need Git LFS: install [Homebrew](https://brew.sh),
then `brew install git-lfs`, and run the installer again with `--with-ct`.

Options:

| Option | Effect |
| --- | --- |
| `--headless` | No GUI parts or desktop entry: for shared machines and cluster login nodes |
| `--with-ct` | Also download the example CTs with Git LFS |
| `--notebooks` | Also install JupyterLab |
| `--geant4-data DIR` | Keep the Geant4 data in `DIR` instead of inside the environment. Data already there from another electronFLASH install is reused; missing parts are downloaded. Use a dedicated folder: another Geant4 installation's data only helps if its versions match exactly |
| `--prefix DIR` | Install the environment in `DIR` instead of `.venv/efsim` |
| `--no-smoke-test` | Skip the 100-event test simulation |

Run the installer again at any time. It reinstalls the pinned versions and
keeps your settings, so it also serves as the update command after `git pull`.

## Settings

`~/.config/efsim/config.json` holds per-user settings. The installer fills
in values for this machine; it never overwrites values you change.

| Key | Meaning | Environment override |
| --- | --- | --- |
| `threads` | Default threads per job in the desktop forms | `EFSIM_THREADS` |
| `job_workers` | Default simultaneous jobs | `EFSIM_JOB_WORKERS` |
| `runs_dir` | Where new results are saved | `EFSIM_RUNS_DIR` |
| `beam_library` | Where generated beams are kept for reuse (default `~/efsim-beams`); a group folder on a cluster | `EFSIM_BEAM_LIBRARY` |

The tuned default is half the usable cores, at most 4 threads, and about
2 GB of memory per thread; simultaneous jobs stay at 1 (see
[workstation measurements](workstation-tuning.md)). Results go to
`runs/` in the repository unless `runs_dir` is set or the repository is
read-only, in which case they go to `~/efsim-runs`.

## What differs between Linux and macOS

The shared steps live in `scripts/install.sh`. Each system has its own file
for what differs, so a change for one cannot alter the other:

| | Linux (`scripts/install/linux.sh`) | macOS (`scripts/install/macos.sh`) |
| --- | --- | --- |
| Prerequisite | glibc 2.34+, x86_64 or aarch64 | macOS 15+ on Apple Silicon |
| Geant4 loader setting | `GLIBC_TUNABLES` static TLS reserve | none needed |
| Desktop integration | `~/.local/share/applications/electronflash.desktop` | `~/Applications/electronFLASH.app` |

The app follows the same rule: process and memory checks used for crash
recovery read `/proc` on Linux (`minibeam/platforms/linux.py`) and use
`psutil` on macOS (`minibeam/platforms/macos.py`). Linux never loads the
macOS module.

## Older environments

`.venv/native-jobs` from `scripts/setup_native_jobs.sh` keeps working: the
`efsim` launcher uses `.venv/efsim` first, then `.venv/native-jobs`, then
`~/TPS/opengate_env` and `~/gate/opengate_env`.
