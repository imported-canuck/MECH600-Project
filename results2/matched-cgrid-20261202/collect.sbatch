#!/bin/bash -l
set -euo pipefail
umask 077
run=$1
name=${run##*/}
work=$(mktemp -d "${SLURM_TMPDIR:-/tmp}/mech600-collect-${SLURM_JOB_ID}.XXXXXX")
cp -- "$run/jobs.tsv" "$work/jobs.tsv"
shopt -s nullglob
for archive in "$run"/spool/*.zip; do
    python3 "$run/collect.py" import "$archive" "$work"
done
bundle="$work/$name-reports.zip"
python3 "$run/collect.py" collect "$work" "$bundle"
cp -- "$bundle" "$HOME/$name-reports.zip.part"
cmp -- "$bundle" "$HOME/$name-reports.zip.part"
mv -- "$HOME/$name-reports.zip.part" "$HOME/$name-reports.zip"
