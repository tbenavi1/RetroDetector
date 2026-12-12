#!/bin/bash
#SBATCH --job-name=rd015_step_E
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run015/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run015/hpc/slurm/%x-%j.err
# Run specification 015, step E: part S on the rows of run 013, as the genome stage decides today. It
# starts after steps C and D have ended without an error. The commands are those of the
# specification. Added by the HPC agent, and nothing else: common.sh, the line that ends the job when
# the job of the checks did not find the rows of run 013 as their report gives them, /usr/bin/time -v
# around every python command, the standard output and standard error of each kept in logs/ and
# printed, and the sizes of the files, which are taken before the third command.
# The third command is the last of the job and stays a command that fails: nothing is behind it, and
# with "set -e" its status is that of the job. What it prints is kept in logs/ and printed when the
# job ends, by the trap. It is left out only if step D was left out by the rule under Inputs, and the
# job then writes "D/E comparison unavailable" with the reason.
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
begin step_E
test -s logs/C.first_fourteen.txt
if ! input_is rows013; then
    echo "step E is left out: $(why_not rows013)" | tee logs/E.left_out.txt >&2
    exit 1
fi

echo "===== step E starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/E.compare.time \
python $B/aligned_at_junction.py compare --records short/records.tsv --rows $ROWS13 \
    --introns $REP13/genome/iso1/iso1.genome_intron_support.tsv \
    --junction-support $REP13/genome/iso1/iso1.genome_support.tsv \
    --gapless $K --gap-introns $S/introns_of_part_s.tsv --out short/aligned.run013 > logs/E.compare.out.txt 2> logs/E.compare.txt || code=$?
said $code logs/E.compare.out.txt logs/E.compare.txt
set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes short/aligned.run013.*; } | tee logs/sizes_and_lines.E.tsv
set -x
code=0
/usr/bin/time -v -o logs/E.same.time \
python $S/same_as_run_012.py --now short/aligned.run013 --before $REP13/short/aligned \
    --gapless $K --listed $S/introns_of_part_s.tsv > logs/E.same.out.txt 2> logs/E.same.txt || code=$?
said $code logs/E.same.out.txt logs/E.same.txt
echo "step E, the first two commands: $SECONDS seconds" | tee logs/step_E.seconds.$JOB.txt
finish step_E

if [ -s logs/D.left_out.txt ]; then
    echo "D/E comparison unavailable: $(cat logs/D.left_out.txt)" | tee logs/E.gapless_as.unavailable.txt
    exit 0
fi
trap 'cat logs/E.gapless_as.out.txt; cat logs/E.gapless_as.txt >&2' EXIT
set -x
/usr/bin/time -v -o logs/E.gapless_as.time \
python $S/same_as_run_012.py --now short/aligned.run013 --gapless-as short/aligned --gapless $K > logs/E.gapless_as.out.txt 2> logs/E.gapless_as.txt
