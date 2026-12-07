#!/bin/bash
#SBATCH --job-name=rd003_hand
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run003/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run003/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run003/hpc/slurm/%x-%j.err
set -euo pipefail
mkdir -p replay compare reach introns presets
# Run specification 003, step D: collect the two alignments of the 20 reads examined by hand (run 001 alignments).
source /scratch/rranallo-benavidez/retrodetector-work/run003/hpc/scripts/common.sh
H=$R/hpc/scripts/hand_reads.py
python $H choose reach/ont_run001.junctions.tsv introns/ont_run001.junctions.tsv \
    replay/ont_run001/ont_run001.junction_evidence.tsv hand
samtools view "$TX_BAM" | python $H txrecords hand
samtools view -N hand/read_names.txt "$GENOME_BAM" > hand/genome.sam
python $H report hand
wc -l hand/genome.sam hand/tx.records.tsv
echo HAND_DONE
