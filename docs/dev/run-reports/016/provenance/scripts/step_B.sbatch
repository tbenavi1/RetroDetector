#!/bin/bash
#SBATCH --job-name=rd016_step_B
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run016/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run016/hpc/slurm/%x-%j.err
# Run specification 016, step B: part S, the same on the pairs of ISO1, rows of run 013. The commands
# are those of the specification. Added by the HPC agent, and nothing else: common.sh, the line that
# ends the job when the job of the checks did not find the two files of part S as their reports give
# them, /usr/bin/time -v around each python command, the standard output and standard error of each
# kept in logs/ and printed, and the sizes of the files that the step wrote.
source /scratch/rranallo-benavidez/retrodetector-work/run016/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
B=$C/docs/dev/benchmarks
S=$C/docs/dev/run-specs/016
REP9=$C/docs/dev/run-reports/009
REP13=$C/docs/dev/run-reports/013
REP15=$C/docs/dev/run-reports/015
DRAW=$C/docs/dev/run-specs/014/draw.tsv
PART_S=$C/docs/dev/run-specs/015/introns_of_part_s.tsv
K="1 3 4 5 6 8 10"
PAIRS="gapless_1:gapless_3 gapless_1:gapless_5 aligned_5_and_boundary_aligned:gapless_5"
mkdir -p long short
# ---- end of the lines of the specification
begin step_B
if [ "$(cat logs/part_S.inputs.txt 2> /dev/null)" != "ok" ]; then
    echo "step B is left out: $(cat logs/part_S.inputs.txt 2> /dev/null || echo 'the job of the checks wrote no result')" | tee logs/B.left_out.txt >&2
    exit 1
fi

echo "===== step B starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/B.compare.time \
python $B/aligned_at_junction.py compare --records $W15/short/records.tsv --rows $ROWS13 \
    --introns $REP13/genome/iso1/iso1.genome_intron_support.tsv \
    --junction-support $REP13/genome/iso1/iso1.genome_support.tsv \
    --gapless $K --gap-introns $PART_S --lost $PAIRS --out short/aligned.run013 > logs/B.compare.out.txt 2> logs/B.compare.txt || code=$?
said $code logs/B.compare.out.txt logs/B.compare.txt
set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes short/aligned.run013.*; } | tee logs/sizes_and_lines.B.tsv
set -x
code=0
/usr/bin/time -v -o logs/B.adds_up.time \
python $S/lost_adds_up.py --now short/aligned.run013 \
    --before $REP15/short/aligned.run013 --lost $PAIRS > logs/B.adds_up.out.txt 2> logs/B.adds_up.txt || code=$?
said $code logs/B.adds_up.out.txt logs/B.adds_up.txt
echo "step B: $SECONDS seconds" | tee logs/step_B.seconds.$JOB.txt
finish step_B
