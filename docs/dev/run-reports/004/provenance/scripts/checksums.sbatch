#!/bin/bash
#SBATCH --job-name=rd004_sha
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run004/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run004/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run004/hpc/slurm/%x-%j.err
# Run specification 004: size, line count, and SHA-256 of the files that stay on cluster storage.
set -euo pipefail
mkdir -p fa ann pilot aln rows summary places flanks alleles panel logs
ASSEMBLIES="ref iso1 a4 a4old"
J=ann/fly/fly.junctions.tsv
TX=ann/fly/fly.multiexon.fa
source /scratch/rranallo-benavidez/retrodetector-work/run004/hpc/scripts/common.sh
set +x
printf 'path\tbytes\tlines\tsha256\n' > logs/left_on_cluster.tsv
for f in fa/*.fa downloads/*/*_genomic.fna.gz ann/fly/fly.* aln/*.bam pilot/*.bam pilot/tx.fa pilot/rows.*.junctions.tsv pilot/rows.*.per_junction.tsv pilot/summary.*.control.tsv \
    rows/*.junctions.tsv rows/*.per_junction.tsv places/*.flanks.fa flanks/*.sam extra/*.bam extra/*.junctions.tsv extra/*.per_junction.tsv; do
    case $f in *.bam|*.gz) lines=. ;; *) lines=$(wc -l < $f) ;; esac
    printf '%s\t%s\t%s\t%s\n' "$R/work/$f" "$(stat -c %s $f)" "$lines" "$(sha256sum $f | cut -d' ' -f1)" >> logs/left_on_cluster.tsv
done
wc -l logs/left_on_cluster.tsv
date -Is; echo SHA_DONE
