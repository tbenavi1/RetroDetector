#!/bin/bash
#SBATCH --job-name=rd016_step_A
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run016/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run016/hpc/slurm/%x-%j.err
# Run specification 016, step A: part L, the molecules that a flank takes away on the long reads.
# The commands are those of the specification. Added by the HPC agent, and nothing else: common.sh,
# /usr/bin/time -v around each python command, the standard output and standard error of each kept
# in logs/ and printed, and the sizes of the files that the step wrote.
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
begin step_A

echo "===== step A starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/A.compare.time \
python $B/aligned_at_junction.py compare --records $W15/long/records.tsv --rows $ROWS \
    --introns $REP9/genome/cli.w10/cli.w10.genome_intron_support.tsv \
    --junction-support $REP9/genome/cli.w10/cli.w10.genome_support.tsv \
    --gapless $K --gap-introns $DRAW --lost $PAIRS --out long/aligned > logs/A.compare.out.txt 2> logs/A.compare.txt || code=$?
said $code logs/A.compare.out.txt logs/A.compare.txt
set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes long/aligned.*; } | tee logs/sizes_and_lines.A.tsv
set -x
code=0
/usr/bin/time -v -o logs/A.adds_up.time \
python $S/lost_adds_up.py --now long/aligned --before $REP15/long/aligned --lost $PAIRS > logs/A.adds_up.out.txt 2> logs/A.adds_up.txt || code=$?
said $code logs/A.adds_up.out.txt logs/A.adds_up.txt
echo "step A: $SECONDS seconds" | tee logs/step_A.seconds.$JOB.txt
finish step_A
