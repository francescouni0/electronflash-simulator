#!/usr/bin/env bash
# Submit a prepared electronFLASH run on a Slurm cluster with only Apptainer and sbatch on the host.
# Usage: containers/efsim-run-apptainer.sh IMAGE.sif RUN_FOLDER [sbatch options, e.g. --partition=short --time=02:00:00]
#
# For clusters whose Linux is too old for OpenGATE 10.1.2 (glibc < 2.34). The image checks the
# run and writes the batch scripts; the host's sbatch submits them in order, each one after the
# previous succeeds. Run it again to resubmit only unfinished jobs.
set -euo pipefail
if [ $# -lt 2 ]; then
    sed -n '3,4p' "$0" | sed 's/^# //' >&2
    exit 2
fi
image="$(cd -- "$(dirname -- "$1")" && pwd -P)/$(basename -- "$1")"
run="$(cd -- "$2" && pwd -P)"
shift 2
# Runs that generate their beam read and extend the beam library (config beam_library).
library="$(apptainer exec "$image" python3 -c 'from minibeam import config; print(config.beam_library())')"
mkdir -p "$library"
apptainer exec --bind "$run" --bind "$library" "$image" python3 -m minibeam.cluster submit "$run" --container "$image" --dry-run
if [ ! -s "$run/cluster/submit-order.txt" ]; then
    exit 0  # Every job is complete; the message above says how to finalize.
fi
previous=""
submitted=""
while IFS= read -r script; do
    [ -n "$script" ] || continue
    if [ -n "$previous" ]; then
        job="$(sbatch --parsable "$@" --dependency=afterok:"$previous" "$run/cluster/$script")"
    else
        job="$(sbatch --parsable "$@" "$run/cluster/$script")"
    fi
    previous="${job%%;*}"
    submitted="$submitted ${script%.slurm}=$previous"
done < "$run/cluster/submit-order.txt"
printf 'Submitted in order, each after the previous succeeds:%s\n' "$submitted"
printf 'Progress: apptainer exec --bind %s %s python3 -m minibeam.cluster status %s\n' "$run" "$image" "$run"
