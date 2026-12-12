#!/bin/bash
#SBATCH --job-name=rd015_step_C
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run015/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run015/hpc/slurm/%x-%j.err
# Run specification 015, step C: part S, the records of the pairs of ISO1 at their junctions. The
# command is that of the specification. Added by the HPC agent, and nothing else: common.sh, the line
# that ends the job when the job of the checks did not find bam/transcripts.bam and the evidence
# table of run 010 as their report gives them, /usr/bin/time -v around samtools and python, the
# standard error of python kept in logs/ and printed, the checksum of the first fourteen columns
# written down before the line that tests it, and the sizes of the files at the end.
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
begin step_C
if ! input_is records; then
    echo "steps C, D, and E are left out: $(why_not records)" | tee logs/C.left_out.txt >&2
    exit 1
fi

echo "===== step C starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/C.samtools_view.time samtools view $W10/bam/transcripts.bam | /usr/bin/time -v -o logs/C.records.time python $B/aligned_at_junction.py records \
    --evidence $W10/evidence/iso1/iso1.junction_evidence.tsv --out short/records.tsv 2> logs/C.records.txt || code=$?
said $code "" logs/C.records.txt
cut -f1-14 short/records.tsv | sha256sum | cut -c1-64 | tee logs/C.first_fourteen.sha256
test "$(cut -f1-14 short/records.tsv | sha256sum | cut -c1-64)" = $RECORDS_S_SUM
echo "the first fourteen columns of short/records.tsv are the table of runs 012 and 013" | tee logs/C.first_fourteen.txt
echo "step C: $SECONDS seconds" | tee logs/step_C.seconds.$JOB.txt
set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes short/records.tsv; } | tee logs/sizes_and_lines.C.tsv
finish step_C
