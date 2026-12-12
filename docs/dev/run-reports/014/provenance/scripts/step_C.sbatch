#!/bin/bash
#SBATCH --job-name=rd014_step_C
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run014/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run014/hpc/slurm/%x-%j.err
# Run specification 014, step C: the three introns that are also lost on the pairs of ISO1, in a
# job script of its own. The commands are those of the specification. Added by the HPC agent, and
# nothing else: common.sh, need_S (the job ends here when the job of the checks did not find the
# files of part S as their reports give them), /usr/bin/time -v around every samtools and python
# command, the standard error of each python command kept in logs/ and printed, a line that says
# whether the table of changed rows is in the checkout, and the sizes of the files at the end.
source /scratch/rranallo-benavidez/retrodetector-work/run014/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
S=$C/docs/dev/run-specs/014
REP12=$C/docs/dev/run-reports/012
DRAW_SUM=c3820b1dcbd5b1fcc90eb2f8ca823e285c5439acc2053e0aa617d03cdaa6b384
CHANGED=$C/docs/dev/run-reports/013/compare/rule.changed_rows.tsv
mkdir -p long short
# ---- end of the lines of the specification
begin step_C
need_S

echo "===== step C starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/C.molecules.time \
python $S/inspect_draw.py molecules --draw $S/draw.tsv --draw-sha256 $DRAW_SUM \
    --shared-only --records $RECORDS_S \
    --rows $W10/genome/iso1/iso1.genome_evidence.tsv \
    --introns $REP12/short/aligned.introns.tsv --out short/inspect 2> logs/C.molecules.txt || code=$?
said $code logs/C.molecules.txt
code=0
/usr/bin/time -v -o logs/C.samtools_view.time samtools view $W10/bam/transcripts.bam | /usr/bin/time -v -o logs/C.records.time python $S/inspect_draw.py records \
    --examples short/inspect.examples.tsv --genome-sam $W10/genome/supporting.sam \
    --out short/inspect 2> logs/C.records.txt || code=$?
said $code logs/C.records.txt
if [ -f $CHANGED ]; then
    echo "the table of changed rows is in the checkout" | tee logs/C.changed.is_there.txt
    code=0
    /usr/bin/time -v -o logs/C.changed.time \
    python $S/inspect_draw.py changed --draw $S/draw.tsv --draw-sha256 $DRAW_SUM \
        --shared-only --changed-rows $CHANGED --out short/inspect 2> logs/C.changed.txt || code=$?
    said $code logs/C.changed.txt
else
    echo "the table of changed rows is not in the checkout: the comparison is pending" | tee logs/C.changed.is_there.txt
fi
echo "step C: $SECONDS seconds" | tee -a logs/step_C.seconds.$JOB.txt

set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes short/inspect.*; } | tee logs/sizes_and_lines.C.tsv
finish step_C
