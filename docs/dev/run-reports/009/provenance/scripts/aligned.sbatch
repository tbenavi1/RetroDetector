#!/bin/bash
#SBATCH --job-name=rd009_aligned
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run009/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run009/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run009/hpc/slurm/%x-%j.err
# Run specification 009, an addition to step C by the HPC agent, after the main job: the aligned
# bases of the rows that pass, in bins (window_aligned.py). It reads windows/records.rows.tsv of
# the main job and a table of run report 006, and writes one table. No alignment is read.
set -euo pipefail
source /scratch/rranallo-benavidez/retrodetector-work/run009/hpc/scripts/common.sh
/usr/bin/time -v -o logs/C.window_aligned.time python $R/hpc/scripts/window_aligned.py \
    windows/records.rows.tsv $REP6/compare/probe50.junctions.tsv windows/records.aligned_bases.tsv
cat windows/records.aligned_bases.tsv
(cd $C && git status --porcelain) > logs/aligned.checkout-status.${SLURM_JOB_ID:-none}.txt
set +x; date -Is; echo ALIGNED_DONE
