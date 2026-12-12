#!/bin/bash
#SBATCH --job-name=rd015_part_L
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run015/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run015/hpc/slurm/%x-%j.err
# Run specification 015, steps A and B: part L, the long reads of run 001. The commands are those of
# the specification. Added by the HPC agent, and nothing else: common.sh, /usr/bin/time -v around
# every samtools and python command, the standard output and standard error of each python command
# kept in logs/ and printed, the checksum of the first fourteen columns written down before the line
# that tests it, and the sizes of the files at the end.
source /scratch/rranallo-benavidez/retrodetector-work/run015/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
B=$C/docs/dev/benchmarks
S=$C/docs/dev/run-specs/015
REP9=$C/docs/dev/run-reports/009
REP10=$C/docs/dev/run-reports/010
REP12=$C/docs/dev/run-reports/012
REP13=$C/docs/dev/run-reports/013
DRAW=$C/docs/dev/run-specs/014/draw.tsv
K="1 3 4 5 6 8 10"
RECORDS_L_SUM=70224057baa8a1480151d89d7f5c279937a6ff76fcfa3d039e35b2b9dd46220c
RECORDS_S_SUM=c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763
mkdir -p long short
# ---- end of the lines of the specification
begin part_L

echo "===== step A starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/A.samtools_view.time samtools view $TX_BAM | /usr/bin/time -v -o logs/A.records.time python $B/aligned_at_junction.py records \
    --evidence $E --out long/records.tsv 2> logs/A.records.txt || code=$?
said $code "" logs/A.records.txt
cut -f1-14 long/records.tsv | sha256sum | cut -c1-64 | tee logs/A.first_fourteen.sha256
test "$(cut -f1-14 long/records.tsv | sha256sum | cut -c1-64)" = $RECORDS_L_SUM
echo "the first fourteen columns of long/records.tsv are the table of run 012" | tee logs/A.first_fourteen.txt
echo "step A: $SECONDS seconds" | tee logs/step_A.seconds.$JOB.txt

echo "===== step B starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/B.compare.time \
python $B/aligned_at_junction.py compare --records long/records.tsv --rows $ROWS \
    --introns $REP9/genome/cli.w10/cli.w10.genome_intron_support.tsv \
    --junction-support $REP9/genome/cli.w10/cli.w10.genome_support.tsv \
    --gapless $K --gap-introns $DRAW --out long/aligned > logs/B.compare.out.txt 2> logs/B.compare.txt || code=$?
said $code logs/B.compare.out.txt logs/B.compare.txt
set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes long/records.tsv long/aligned.*; } | tee logs/sizes_and_lines.L.tsv
set -x
code=0
/usr/bin/time -v -o logs/B.same.time \
python $S/same_as_run_012.py --now long/aligned --before $REP12/long/aligned \
    --gapless $K --listed $DRAW > logs/B.same.out.txt 2> logs/B.same.txt || code=$?
said $code logs/B.same.out.txt logs/B.same.txt
echo "step B: $SECONDS seconds" | tee logs/step_B.seconds.$JOB.txt
finish part_L
