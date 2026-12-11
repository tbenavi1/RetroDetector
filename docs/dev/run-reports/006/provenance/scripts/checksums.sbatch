#!/bin/bash
#SBATCH --job-name=rd006_sha
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run006/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run006/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run006/hpc/slurm/%x-%j.err
# Run specification 006, deliverable 7: path, size, line count, and SHA-256 of each file that stays
# on the cluster, and the table of the inputs with the digests that the checks of the main job
# found to hold. Reads the files of this run only and changes none.
set -euo pipefail
source /scratch/rranallo-benavidez/retrodetector-work/run006/hpc/scripts/common.sh
set +x
W=$R/work
{
printf 'path\tbytes\tlines\tsha256\n'
for f in evidence/ont_run001/ont_run001.junction_evidence.tsv evidence/ont_run001/ont_run001.junction_support.tsv \
    genome/supporting.sam genome/read_names.txt \
    genome/ont_run001.probe50/ont_run001.probe50.genome_evidence.tsv \
    genome/ont_run001.probe25/ont_run001.probe25.genome_evidence.tsv \
    genome/ont_run001.probe100/ont_run001.probe100.genome_evidence.tsv; do
    printf '%s\t%s\t%s\t%s\n' "$W/$f" "$(stat -c %s $f)" "$(wc -l < $f)" "$(sha256sum $f | cut -d ' ' -f 1)"
done
} > logs/left_on_cluster.tsv
cat logs/left_on_cluster.tsv
{
printf 'path\tbytes\tsha256\tchecked_against\n'
while read -r digest path; do
    printf '%s\t%s\t%s\t%s\n' "$R1/$path" "$(stat -c %s $R1/$path)" "$digest" "provenance/counts/merged_bams.sha256 of run report 001"
done < <(grep -E 'A4xISO1_F1/(genome|transcriptome)/long/' $REP1/provenance/counts/merged_bams.sha256)
while read -r digest path; do
    printf '%s\t%s\t%s\t%s\n' "$R3/$path" "$(stat -c %s $R3/$path)" "$digest" "not-copied.tsv of run report 003"
done < logs/not-copied.expected.sha256
while read -r digest path; do
    printf '%s\t%s\t%s\t%s\n' "$REP3/$path" "$(stat -c %s $REP3/$path)" "$digest" "files.sha256 of run report 003"
done < <(grep -E '  (introns|reach)/ont_run001\.junctions\.tsv$' $REP3/files.sha256)
} > logs/inputs.sha256.tsv
cat logs/inputs.sha256.tsv
date -Is; echo SHA_DONE
