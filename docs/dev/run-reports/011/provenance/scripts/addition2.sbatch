#!/bin/bash
#SBATCH --job-name=rd011_addition2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run011/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run011/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run011/hpc/slurm/%x-%j.err
# Run specification 011, a second addition of the HPC agent, which the specification does not ask
# for: the other rows of each reading of step B. It reads two tables that the main job wrote and
# changes none of its files.
source /scratch/rranallo-benavidez/retrodetector-work/run011/hpc/scripts/common.sh
set -euo pipefail
/usr/bin/time -v -o logs/addition.readings_and_their_rows.time \
python $R/hpc/scripts/readings_and_their_rows.py all/probe50.rows.tsv readings/places.rows.tsv addition/readings_and_their_rows
(cd $C && git status --porcelain) > logs/addition2.checkout-status.${SLURM_JOB_ID:-none}.txt
set +x; date -Is; echo ADDITION2_DONE
