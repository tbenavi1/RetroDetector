#!/bin/bash
#SBATCH --job-name=rd008_measure
#SBATCH --array=1-12
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=08:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run008/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%A_%a.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%A_%a.err
# Run specification 008, step C: the mates of one run, with the command of the specification.
# The specification allows one job for each run. Task N measures the Nth run of runs.tsv.
# What the command prints on standard error goes to logs/measure.RUN.txt, and the summary job
# puts the twelve files together as logs/measure.txt, in the order of runs.tsv.
# It reads records and takes checksums. It aligns nothing and searches no read.
set -euo pipefail
mkdir -p archive fastq status mates logs
source /scratch/rranallo-benavidez/retrodetector-work/run008/hpc/scripts/common.sh
RUNS=$(tail -n +2 $T/runs.tsv | cut -f2)
if [ "$(echo $RUNS | wc -w)" -ne 12 ]; then
    echo "RUNS is not twelve accessions: $RUNS" >&2
    exit 1
fi
run=$(echo $RUNS | cut -d ' ' -f $SLURM_ARRAY_TASK_ID)
echo "task $SLURM_ARRAY_TASK_ID: $run"
/usr/bin/time -v -o logs/measure.$run.time \
python $S/fastq_mates.py measure \
    --status status/$run.json --out mates/$run.json 2> logs/measure.$run.txt
cat logs/measure.$run.txt
set +x; date -Is; echo "MEASURE_DONE $run"
