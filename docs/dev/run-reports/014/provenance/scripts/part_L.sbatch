#!/bin/bash
#SBATCH --job-name=rd014_part_L
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run014/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run014/hpc/slurm/%x-%j.err
# Run specification 014, part L: steps A and B. The commands are those of the specification.
# Added by the HPC agent, and nothing else: common.sh, /usr/bin/time -v around every samtools and
# python command, the standard error of each python command kept in logs/ and printed, and at the
# end the path, size, line count, and SHA-256 of every file that the two steps wrote.
source /scratch/rranallo-benavidez/retrodetector-work/run014/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
S=$C/docs/dev/run-specs/014
REP12=$C/docs/dev/run-reports/012
DRAW_SUM=c3820b1dcbd5b1fcc90eb2f8ca823e285c5439acc2053e0aa617d03cdaa6b384
CHANGED=$C/docs/dev/run-reports/013/compare/rule.changed_rows.tsv
mkdir -p long short
# ---- end of the lines of the specification
begin part_L

echo "===== step A starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/A.molecules.time \
python $S/inspect_draw.py molecules --draw $S/draw.tsv --draw-sha256 $DRAW_SUM \
    --records $RECORDS_L --rows $ROWS_L \
    --introns $REP12/long/aligned.introns.tsv --out long/inspect 2> logs/A.molecules.txt || code=$?
said $code logs/A.molecules.txt
echo "step A: $SECONDS seconds" | tee -a logs/part_L.seconds.$JOB.txt

echo "===== step B starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/B.samtools_view.time samtools view $TX_BAM | /usr/bin/time -v -o logs/B.records.time python $S/inspect_draw.py records \
    --examples long/inspect.examples.tsv --genome-sam $GENOME_L --out long/inspect 2> logs/B.records.txt || code=$?
said $code logs/B.records.txt
echo "step B: $SECONDS seconds" | tee -a logs/part_L.seconds.$JOB.txt

set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes long/inspect.*; } | tee logs/sizes_and_lines.L.tsv
finish part_L
