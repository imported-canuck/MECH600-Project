#!/usr/bin/env bash
#SBATCH --job-name=naca-rans
set -euo pipefail

: "${SCRATCH:?Set SCRATCH to a writable work directory}"
: "${SLURM_SUBMIT_DIR:?Submit with sbatch from the repository root}"
case_id="${1:?Pass a case ID from python3 cases/run_case.py list}"
repo="$SLURM_SUBMIT_DIR"
case_dir="$SCRATCH/naca/$case_id"
exec python3 "$repo/cases/run_case.py" run "$case_id" "$case_dir"
