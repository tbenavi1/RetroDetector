#!/bin/bash
#SBATCH --job-name=rd015_step_D
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run015/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run015/hpc/slurm/%x-%j.err
# Run specification 015, step D: part S on the rows of run 010, which run 012 counted. It starts
# after step C has ended without an error. The commands are those of the specification. Added by the
# HPC agent, and nothing else: common.sh, /usr/bin/time -v around every python command, the standard
# output and standard error of each kept in logs/ and printed, and the sizes of the files at the end.
# If the job of the checks did not find the rows of run 010 as their report gives them, this step is
# left out by the rule under Inputs: the job says so in logs/D.left_out.txt and ends without an
# error, so that step E starts, which then leaves out its third command.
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
begin step_D
test -s logs/C.first_fourteen.txt
if ! input_is rows010; then
    echo "step D is left out: $(why_not rows010)" | tee logs/D.left_out.txt
    finish step_D
    exit 0
fi

echo "===== step D starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/D.compare.time \
python $B/aligned_at_junction.py compare --records short/records.tsv \
    --rows $W10/genome/iso1/iso1.genome_evidence.tsv \
    --introns $REP10/genome/iso1/iso1.genome_intron_support.tsv \
    --junction-support $REP10/genome/iso1/iso1.genome_support.tsv \
    --gapless $K --gap-introns $S/introns_of_part_s.tsv --out short/aligned > logs/D.compare.out.txt 2> logs/D.compare.txt || code=$?
said $code logs/D.compare.out.txt logs/D.compare.txt
set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes $(ls short/aligned.* | grep -v '^short/aligned\.run013\.'); } | tee logs/sizes_and_lines.D.tsv
set -x
code=0
/usr/bin/time -v -o logs/D.same.time \
python $S/same_as_run_012.py --now short/aligned --before $REP12/short/aligned \
    --gapless $K --listed $S/introns_of_part_s.tsv > logs/D.same.out.txt 2> logs/D.same.txt || code=$?
said $code logs/D.same.out.txt logs/D.same.txt
echo "step D: $SECONDS seconds" | tee logs/step_D.seconds.$JOB.txt
finish step_D
