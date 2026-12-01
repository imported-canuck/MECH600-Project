#!/bin/bash -l
set -eo pipefail
umask 077
run=$1
name=$2
trap 'rc=$?; printf "%s\n" "$rc" > "$run/$name.exit"; if (( rc )); then printf "[%s %s] FAILED (exit %s)\n" "$(date +%T)" "$name" "$rc"; fi' EXIT
module load openfoam/v2312
export FOAM_FILEHANDLER=uncollated OMP_NUM_THREADS=1 MPLBACKEND=Agg
work=$(mktemp -d "${SLURM_TMPDIR:-/tmp}/mech600-final-${SLURM_JOB_ID}.XXXXXX")
printf '[%s %s] Started on %s. Scratch %s\n' "$(date +%T)" "$name" "$(hostname -s)" "$work"
python3 "$run/final-runs.py" "$name" "$work"
