#!/bin/bash
#SBATCH --job-name=rd017_step_A
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run017/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run017/hpc/slurm/%x-%j.err
# Run specification 017, step A: part L, the lost molecules of the long reads once each, the groups, and the draw.
# The commands are those of the specification. Added by the HPC agent, and nothing else: common.sh,
# /usr/bin/time -v around each python command, the standard output and standard error of each kept
# in logs/ and printed, and the sizes of the files that the step wrote.
source /scratch/rranallo-benavidez/retrodetector-work/run017/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
B=$C/docs/dev/benchmarks
S=$C/docs/dev/run-specs/017
REP9=$C/docs/dev/run-reports/009
REP13=$C/docs/dev/run-reports/013
REP15=$C/docs/dev/run-reports/015
REP16=$C/docs/dev/run-reports/016
PAIRS="as_now:gapless_5 gapless_1:gapless_3 gapless_1:gapless_5 aligned_5_and_boundary_aligned:gapless_5"
mkdir -p long short
# ---- end of the lines of the specification
begin step_A

echo "===== step A starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/A.shared.time \
python $B/shared_loss.py --records $W15/long/records.tsv --rows $ROWS \
    --introns $REP9/genome/cli.w10/cli.w10.genome_intron_support.tsv \
    --gapless 1 3 5 --pairs $PAIRS --groups $S/groups.tsv \
    --draw $S/provisional_draw.tsv --out long/shared > logs/A.shared.out.txt 2> logs/A.shared.txt || code=$?
said $code logs/A.shared.out.txt logs/A.shared.txt
set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes long/shared.*; } | tee logs/sizes_and_lines.A.tsv
set -x
code=0
/usr/bin/time -v -o logs/A.adds_up.time \
python $S/shared_adds_up.py --now long/shared --before $REP15/long/aligned \
    --lost $REP16/long/aligned.lost.tsv --pairs $PAIRS --groups $S/groups.tsv \
    --draw $S/provisional_draw.tsv > logs/A.adds_up.out.txt 2> logs/A.adds_up.txt || code=$?
said $code logs/A.adds_up.out.txt logs/A.adds_up.txt
echo "step A: $SECONDS seconds" | tee logs/step_A.seconds.$JOB.txt
finish step_A
