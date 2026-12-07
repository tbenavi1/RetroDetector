#!/bin/bash
#SBATCH --job-name=rd003_extra
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run003/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run003/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run003/hpc/slurm/%x-%j.err
set -euo pipefail
mkdir -p replay compare reach introns presets
# Run specification 003, extra check by the HPC agent (not in the specification):
# alignment identity of the map-ont supporting records, and whether map-hifi aligns the same reads to the same transcripts.
source /scratch/rranallo-benavidez/retrodetector-work/run003/hpc/scripts/common.sh
X=$R/hpc/scripts/extra_loss.py
mkdir -p extra
E=replay/ont_eqx/ont_eqx.junction_evidence.tsv
samtools view tx.map-ont.eqx.bam | T X.identity python $X identity $E extra/ont_vs_hifi
samtools view tx.map-hifi.eqx.bam | T X.hits python $X hits $E replay/ont_eqx/ont_eqx.junction_support.tsv extra/ont_vs_hifi
T X.summarize python $X summarize reach/ont_eqx.junctions.tsv reach/hifi_eqx.junctions.tsv $FINAL extra/ont_vs_hifi $E
samtools view -c tx.map-ont.eqx.bam > extra/tx.map-ont.eqx.records.txt
samtools view -c tx.map-hifi.eqx.bam > extra/tx.map-hifi.eqx.records.txt
echo EXTRA_DONE
