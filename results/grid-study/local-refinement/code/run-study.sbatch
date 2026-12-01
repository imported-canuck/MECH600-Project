#!/bin/bash -l
set -eo pipefail
umask 077

run=$1
task=$2
interval=$3
work=""

finish() {
    result=$?
    if (( result != 0 )); then
        printf '[%s %s] FAILED (exit %s). See %s/%s.slurm.log\n' "$(date +%T)" "$task" "$result" "$run" "$task"
    fi
    printf '%s\n' "$result" > "$run/$task.exit.new"
    mv -- "$run/$task.exit.new" "$run/$task.exit"
}

trap finish EXIT
module load openfoam/v2312
if [[ $task == prep ]]; then module load gmsh/4.13.1; fi
work=$(mktemp -d "${SLURM_TMPDIR:-/tmp}/mech600-refinement-${SLURM_JOB_ID}.XXXXXX")
printf '[%s %s] Started on %s. Scratch %s\n' "$(date +%T)" "$task" "$(hostname -s)" "$work"
export FOAM_FILEHANDLER=uncollated OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 "$run/run-study.py" "$task" "$run" "$work" --progress-every "$interval"
