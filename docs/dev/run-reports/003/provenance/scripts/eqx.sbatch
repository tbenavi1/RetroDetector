#!/bin/bash
#SBATCH --job-name=rd003_eqx
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --array=1-2
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run003/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run003/hpc/slurm/%x-%A_%a.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run003/hpc/slurm/%x-%A_%a.err
set -euo pipefail
mkdir -p replay compare reach introns presets
# Run specification 003, step E items 1 to 3 for one preset, and the control comparison for map-ont.
source /scratch/rranallo-benavidez/retrodetector-work/run003/hpc/scripts/common.sh
case $SLURM_ARRAY_TASK_ID in 1) preset=map-ont; prefix=ont_eqx;; 2) preset=map-hifi; prefix=hifi_eqx;; esac
chain $prefix tx.$preset.eqx.bam
reach_and_introns $prefix tx.$preset.eqx.bam
if [ $prefix = ont_eqx ]; then
  T E.ont_eqx.compare_with_legacy python $S/compare_with_legacy.py $LEGACY_SPANNED \
      replay/ont_eqx/ont_eqx.junction_evidence.tsv compare/ont_eqx
fi
echo EQX_DONE
