#!/bin/bash
#SBATCH --job-name=rd007_sha
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run007/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run007/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run007/hpc/slurm/%x-%j.err
# Run specification 007, deliverable 5: path, size, line count, and SHA-256 of each file that stays
# on the cluster (the junction rows, the tables per junction, the flanks, the flank alignments, and
# the logs), and the table of the sixteen inputs with the digests that step A found to hold.
# Reads the files of this run and the inputs, and changes none. It opens nothing of the panel and
# runs no comparison.
set -euo pipefail
R3=/scratch/rranallo-benavidez/retrodetector-work/run003/work
R4=/scratch/rranallo-benavidez/retrodetector-work/run004/work
R5=/scratch/rranallo-benavidez/retrodetector-work/run005/work
source /scratch/rranallo-benavidez/retrodetector-work/run007/hpc/scripts/common.sh
set +x
J=$R5/ann/fly/fly.junctions.tsv
SUPPORT3=$R3/replay/ont_run001/ont_run001.junction_support.tsv
J3=$R3/legacy.junctions.tsv
FINAL1=$REP1/result-files/retrogenes/ncbi_dmel/A4xISO1_F1/long/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.retrogenes.final.results.tsv
OUT=$R/hpc/run/left_on_cluster.tsv
{
printf 'path\tbytes\tlines\tsha256\n'
for f in rows/*.junctions.tsv rows/*.per_junction.tsv places/*.flanks.fa flanks/*/*.sam logs/*; do
    printf '%s\t%s\t%s\t%s\n' "$R/work/$f" "$(stat -c %s $f)" "$(wc -l < $f)" "$(sha256sum $f | cut -d ' ' -f 1)"
done
for f in $R/hpc/slurm/rd007_setup-* $R/hpc/slurm/rd007_main-* $R/hpc/slurm/rd007_panel-*; do
    printf '%s\t%s\t%s\t%s\n' "$f" "$(stat -c %s $f)" "$(wc -l < $f)" "$(sha256sum $f | cut -d ' ' -f 1)"
done
} > $OUT
wc -l $OUT
{
printf 'path\tbytes\tsha256\tchecked_against\n'
while read -r path; do
    printf '%s\t%s\t%s\t%s\n' "$path" "$(stat -c %s $path)" "$(sha256sum $path | cut -d ' ' -f 1)" "left-on-cluster.tsv of run report 004"
done < logs/inputs.txt
printf '%s\t%s\t%s\t%s\n' "$J" "$(stat -c %s $J)" "$(sha256sum $J | cut -d ' ' -f 1)" "the specification, and left-on-cluster.tsv of run report 005"
printf '%s\t%s\t%s\t%s\n' "$SUPPORT3" "$(stat -c %s $SUPPORT3)" "$(sha256sum $SUPPORT3 | cut -d ' ' -f 1)" "the specification (not-copied.tsv of run report 003)"
printf '%s\t%s\t%s\t%s\n' "$J3" "$(stat -c %s $J3)" "$(sha256sum $J3 | cut -d ' ' -f 1)" "the specification (not-copied.tsv of run report 003)"
printf '%s\t%s\t%s\t%s\n' "$FINAL1" "$(stat -c %s $FINAL1)" "$(sha256sum $FINAL1 | cut -d ' ' -f 1)" "the specification (result-files.sha256 of run report 001)"
} > $R/hpc/run/inputs.sha256.tsv
cat $R/hpc/run/inputs.sha256.tsv
date -Is; echo SHA_DONE
