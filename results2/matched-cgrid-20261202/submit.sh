#!/bin/bash
set -euo pipefail
umask 077
cd -- "$(dirname -- "$0")"
run=$PWD
mkdir -p logs spool spool-recovery checkpoints
touch jobs.tsv

submit() {
    local name=$1 ranks=$2 limit=$3 result
    shift 3
    result=$(awk -F '\t' -v name="$name" '$1 == name {print $2}' jobs.tsv)
    if [[ -z $result ]]; then
        result=$(sbatch --parsable --job-name="$name" --nodes=1 --ntasks="$ranks" --cpus-per-task=1 \
            --mem=8G --time="$limit" --output="$run/logs/$name.log" "$@" run.sbatch "$run" "$name")
        result=${result%%;*}
        printf '%s\t%s\n' "$name" "$result" >> jobs.tsv
    fi
    printf '%s\t%s\n' "$name" "$result" >&2
    printf '%s\n' "$result"
}

if [[ ${1:-} == --reuse-seed ]]; then
    tar -tzf low-L1-seed.tar.gz > /dev/null
    seed_dependency=()
else
    seed=$(submit low_L1_seed 4 01:15:00)
    seed_dependency=(--dependency="afterok:$seed" --kill-on-invalid-dep=yes)
fi
submit low_L0_control 4 01:45:00 >/dev/null
submit low_L2_control 7 02:45:00 >/dev/null
for arm in A B C D; do
    submit "low_L1_$arm" 4 01:30:00 "${seed_dependency[@]}" >/dev/null
done
submit high_L1_control 8 01:45:00 >/dev/null
submit high_L1_momentum_upwind 8 01:45:00 >/dev/null
ids=$(cut -f2 jobs.tsv | paste -sd: -)
if [[ ! -f collection-job.txt ]]; then
    sbatch --parsable --job-name=matched-CFD-collect --nodes=1 --ntasks=1 --mem=1G --time=00:10:00 \
        --dependency="afterany:$ids" --output="$run/logs/collect.log" collect.sbatch "$run" > collection-job.txt
fi
squeue -j "$(cut -f2 jobs.tsv | paste -sd, -)" -o '%.10i %.26j %.2t %.11M %.11l %.3C %R'
