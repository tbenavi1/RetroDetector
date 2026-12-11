#!/bin/bash
#SBATCH --job-name=rd008_summary
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run008/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%j.err
# Run specification 008, step D, with the command of the specification, and then the list of
# the FASTQ files that stay on the cluster (size, MD5 as the status has it, SHA-256) and the
# bytes on scratch. It takes checksums of whole files. It aligns nothing and searches no read.
set -euo pipefail
mkdir -p archive fastq status mates logs
source /scratch/rranallo-benavidez/retrodetector-work/run008/hpc/scripts/common.sh
RUNS=$(tail -n +2 $T/runs.tsv | cut -f2)
if [ "$(echo $RUNS | wc -w)" -ne 12 ]; then
    echo "RUNS is not twelve accessions: $RUNS" >&2
    exit 1
fi
for run in $RUNS; do
    if [ -e logs/measure.$run.txt ]; then cat logs/measure.$run.txt; fi
done > logs/measure.txt
cat logs/measure.txt

# ---- step D ----
python $S/fastq_mates.py summarize --runs $T/runs.tsv \
    --status status --mates mates --out preflight 2> logs/summarize.txt
cat logs/summarize.txt
cat preflight.runs.tsv preflight.lines.tsv

# ---- the files that stay on the cluster ----
{
printf 'path\tbytes\tmd5\tsha256\n'
for f in fastq/*; do
    printf '%s\t%s\t%s\t%s\n' "$R/work/$f" "$(stat -c %s $f)" "$(md5sum $f | cut -d ' ' -f 1)" "$(sha256sum $f | cut -d ' ' -f 1)"
done
} > logs/left_on_cluster.tsv
cat logs/left_on_cluster.tsv
du -sb fastq . | tee logs/bytes_on_scratch.txt
(cd $C && git status --porcelain) > logs/summary.checkout-status.txt
set +x; date -Is; echo "SUMMARY_DONE"
