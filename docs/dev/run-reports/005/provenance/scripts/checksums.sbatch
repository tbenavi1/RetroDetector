#!/bin/bash
#SBATCH --job-name=rd005_sha
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run005/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run005/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run005/hpc/slurm/%x-%j.err
# Run specification 005: size, line count, and SHA-256 of the files that stay on cluster storage,
# and of the fourteen inputs that the run read from the directories of run 004 and run 002.
set -euo pipefail
mkdir -p ann rows summary control places flanks alleles strata diagnosis recheck introns logs
ASSEMBLIES="ref iso1 a4 a4old"
SETTINGS="k11_w3 k13_w5"
J=ann/fly/fly.junctions.tsv
TX=ann/fly/fly.multiexon.fa
TE=${TE:-}
source /scratch/rranallo-benavidez/retrodetector-work/run005/hpc/scripts/common.sh
set +x
printf 'path\tbytes\tlines\tsha256\n' > logs/left_on_cluster.tsv
for f in ann/fly/fly.* rows/*.junctions.tsv rows/*.per_junction.tsv places/*.flanks.fa flanks/*/*.sam \
    recheck/*.targets.fa recheck/*.transcripts.fa recheck/*.local_*.junctions.tsv recheck/*.local_*.per_junction.tsv \
    recheck/*.local_*.summary.json \
    introns/*.introns.fa introns/*.paf introns/check.element.fa introns/check.query.fa \
    introns/library.dfam_drosophila.fa introns/library-source/Dfam-curated_only-1.embl.gz \
    introns/library.flybase.fa introns/flybase-source/transposon_sequence_set.fa.gz introns/flybase/*.paf \
    introns/bergman-source/transposon_sequence_set.fa introns/bergman-source/D_mel_transposon_sequence_set.fa \
    introns/bergman-source/transposon_sequence_set.gff introns/bergman-source/transposon_sequence_set.readme.txt \
    step0/*.tsv; do
    case $f in *.gz) lines=. ;; *) lines=$(wc -l < $f) ;; esac
    printf '%s\t%s\t%s\t%s\n' "$R/work/$f" "$(stat -c %s $f)" "$lines" "$(sha256sum $f | cut -d' ' -f1)" >> logs/left_on_cluster.tsv
done
wc -l logs/left_on_cluster.tsv
printf 'path\tbytes\tsha256\n' > logs/inputs.sha256.tsv
for f in $(cat logs/inputs.txt) $R4/ann/fly/fly.multiexon.fa $R4/ann/fly/fly.junctions.tsv $GTF; do
    printf '%s\t%s\t%s\n' "$f" "$(stat -c %s $f)" "$(sha256sum $f | cut -d' ' -f1)" >> logs/inputs.sha256.tsv
done
cat logs/inputs.sha256.tsv
date -Is; echo SHA_DONE
