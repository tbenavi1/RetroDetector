#!/bin/bash
#SBATCH --job-name=rd003_map
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --array=1-2
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run003/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run003/hpc/slurm/%x-%A_%a.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run003/hpc/slurm/%x-%A_%a.err
set -euo pipefail
mkdir -p replay compare reach introns presets
# Run specification 003, step E: map the reads to the transcripts with one preset (task 1 map-ont, task 2 map-hifi), with --eqx.
source /scratch/rranallo-benavidez/retrodetector-work/run003/hpc/scripts/common.sh
case $SLURM_ARRAY_TASK_ID in 1) preset=map-ont;; 2) preset=map-hifi;; esac
THREADS=31
T E.$preset.index minimap2 -x $preset -d tx.$preset.mmi $TX_FASTA
T E.$preset.map minimap2 -x $preset --eqx --sam-hit-only -P -t $THREADS -a tx.$preset.mmi $READS \
    | samtools view -F 4 -b -o tx.$preset.eqx.bam -
samtools quickcheck tx.$preset.eqx.bam
ls -l tx.$preset.mmi tx.$preset.eqx.bam
echo MAP_DONE
