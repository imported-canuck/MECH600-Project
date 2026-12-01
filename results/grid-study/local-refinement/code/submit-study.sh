#!/usr/bin/env bash
set -euo pipefail
umask 077

cd "$(dirname -- "$0")"
run=$PWD
interval=${1:-250}
[[ $interval =~ ^[1-9][0-9]*$ ]] || { echo 'Progress interval must be a positive integer.' >&2; exit 2; }
if [[ -e jobs.tsv ]]; then echo 'This study directory already has job IDs.' >&2; exit 2; fi

prep=$(sbatch --parsable --job-name=foil-local-mesh --nodes=1 --ntasks=1 --mem=8G --time=00:15:00 \
    --output="$run/prep.slurm.log" run-study.sbatch "$run" prep "$interval")
prep=${prep%%;*}
printf 'prep\t%s\n' "$prep" | tee jobs.tsv
for model in SST SST-LM; do
    job=$(sbatch --parsable --job-name="foil-local-$model" --nodes=1 --ntasks=4 --cpus-per-task=1 \
        --mem=8G --time=02:30:00 --dependency="afterok:$prep" --kill-on-invalid-dep=yes \
        --output="$run/$model.slurm.log" run-study.sbatch "$run" "$model" "$interval")
    printf '%s\t%s\n' "$model" "${job%%;*}" | tee -a jobs.tsv
done
