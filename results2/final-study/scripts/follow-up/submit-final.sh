#!/usr/bin/env bash
set -euo pipefail
umask 077
cd "$(dirname -- "$0")"
run=$PWD
python3 final-runs.py --check
for entry in 'medium_SST-LM_Tu016_15000 4 01:30:00' 'fine_SST-LM_Tu016_15000 7 01:30:00' 'fine_SST-LM_Tu016_SIMPLEC_15000 7 01:30:00' 'medium_SST_Tu016 4 01:30:00' 'medium_SST_Tu100 4 02:00:00'; do
    read -r name ranks limit <<< "$entry"
    if [[ -f jobs.tsv ]] && awk -v task="$name" '$1 == task {found=1} END {exit !found}' jobs.tsv; then continue; fi
    job=$(sbatch --parsable --job-name="$name" --nodes=1 --ntasks="$ranks" --cpus-per-task=1 --mem=8G --time="$limit" --output="$run/$name.slurm.log" final.sbatch "$run" "$name")
    printf '%s\t%s\n' "$name" "${job%%;*}" | tee -a jobs.tsv
done
