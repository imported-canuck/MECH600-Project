#!/bin/bash -l
set -euo pipefail
umask 077
run=$1
name=$2
module load openfoam/v2312
export FOAM_FILEHANDLER=uncollated OMP_NUM_THREADS=1 MPLBACKEND=Agg
work=$(mktemp -d "${SLURM_TMPDIR:-/tmp}/mech600-matched-${SLURM_JOB_ID}.XXXXXX")
printf '[%s] %s on %s\n' "$(date +%T)" "$name" "$(hostname -s)"
python3 "$run/run-matched.py" "$name" "$work"
printf '[%s] %s done\n' "$(date +%T)" "$name"
