#!/bin/bash
#SBATCH --job-name=rd011_addition
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run011/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run011/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run011/hpc/slurm/%x-%j.err
# Run specification 011, an addition of the HPC agent, which the specification does not ask for:
# the rows of step C counted by whether their read is a reading of step B. It reads two tables
# that the main job wrote and changes none of its files.
source /scratch/rranallo-benavidez/retrodetector-work/run011/hpc/scripts/common.sh
set -euo pipefail
mkdir addition
/usr/bin/time -v -o logs/addition.rows_and_readings.time \
python $R/hpc/scripts/rows_and_readings.py all/probe50.rows.tsv readings/probe50.readings.tsv addition/rows_and_readings.tsv
(cd $C && git status --porcelain) > logs/addition.checkout-status.${SLURM_JOB_ID:-none}.txt
set +x; date -Is; echo ADDITION_DONE
