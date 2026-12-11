#!/bin/bash
#SBATCH --job-name=rd006_review_correction
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run006/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run006/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run006/hpc/slurm/%x-%j.err
# Run 006, the review agent's draw: the correction for pull request 39 (notes of 10 December 2026,
# "one correction for pull request 39").
# It makes the trace tables again with the corrected helper, from files that are on scratch.
# It aligns nothing, does not run steps 1 and 2 again, and changes no file of the first job:
# everything it writes goes into two new directories, review/correction and review/first-version
# (copies of the first version, to compare with).
# This script ran twice. The first run, job 41696827, stopped at its last step by an error in my
# review_md.py. Its two directories were then given the names review/correction.first-run-41696827
# and review/first-version.first-run-41696827, the error was corrected, and this script was
# submitted again. The lines that name the first run (ATTEMPT) were added for the second run,
# and nothing else in this script was changed.
set -euo pipefail
source /scratch/rranallo-benavidez/retrodetector-work/run006/hpc/scripts/common.sh
S=$C/docs/dev/run-specs/006
FIRST_JOB=41695985
FIRST_COMMIT=b4e4b99ba0e53e49915d0b36a5ee0f96ab8d0571   # the commit of pull request 39 with the first version
ATTEMPT=41696827
mkdir review/correction review/first-version
K=review/correction/correction.check.txt
{
echo "commit of the checkout: $(git -C $C rev-parse HEAD)"
echo "changes in the checkout: [$(cd $C && git status --porcelain)]"
sha256sum -c review/draw.sha256
} | tee $K

# ---- the first version, as it is in pull request 39 ----
cp -p review/trace.genome_records.tsv review/trace.read_bases.tsv review/trace.transcript_records.tsv review/trace.evidence_rows.tsv review/first-version/
cp -p $R/deliver/review-build/review.md review/first-version/
git -C $R/pr006-review show $FIRST_COMMIT:docs/dev/run-reports/006/files.sha256 > review/correction/files.sha256.of_the_first_commit
committed() {  # file here, path in the report folder: is this file the one of the first commit?
    local want=$(awk -v p="$2" '$2 == p {print $1}' review/correction/files.sha256.of_the_first_commit)
    local have=$(sha256sum "$1" | cut -d ' ' -f 1)
    if [ -n "$want" ] && [ "$want" = "$have" ]; then echo "$1: the file of the first commit ($2)"; else echo "$1: NOT the file of the first commit ($2)"; return 1; fi
}
{
for f in draw.tsv draw.records.txt draw.transcript.sam; do committed review/$f review/$f; done
for f in trace.genome_records.tsv trace.read_bases.tsv trace.transcript_records.tsv trace.evidence_rows.tsv; do committed review/first-version/$f review/provenance/$f; done
committed review/first-version/review.md review/review.md
} | tee -a $K

# ---- the record numbers of the full BAM ----
# retrodetector junction-evidence numbered the alignment records of "samtools view -h $TX_BAM"
# from 1, header lines not counted. So the number of a record is its line in "samtools view".
samtools view $TX_BAM \
    | awk -F'\t' -v OFS='\t' 'NR == FNR {names[$1]; next} ($1 in names) {print FNR, $0} END {print FNR > "review/correction/records_in_the_bam.txt"}' review/names.txt - \
    > review/correction/draw.transcript.numbered.sam
{ printf 'record_number\tread_name\tflag\treference\tposition\n'; cut -f1-5 review/correction/draw.transcript.numbered.sam; } > review/correction/draw.transcript.record_numbers.tsv
{
echo "alignment records in the full transcript BAM: $(cat review/correction/records_in_the_bam.txt)"
echo "records of the twelve reads, with their numbers: $(wc -l < review/correction/draw.transcript.numbered.sam)"
if cut -f2- review/correction/draw.transcript.numbered.sam | cmp - review/draw.transcript.sam; then
    echo "without the numbers they are the records of draw.transcript.sam, in the same order: yes"
else
    echo "without the numbers they are the records of draw.transcript.sam, in the same order: NO"
fi
} | tee -a $K

# ---- the corrected helper ----
python $R/hpc/scripts/review_trace.py review/draw.tsv $J genome/supporting.sam review/draw.transcript.sam \
    review/correction/draw.transcript.record_numbers.tsv evidence/ont_run001/ont_run001.junction_evidence.tsv \
    $S/show_records.py review/correction/trace | tee -a $K
{
for f in trace.genome_records.tsv trace.read_bases.tsv trace.evidence_rows.tsv; do
    if cmp -s review/first-version/$f review/correction/$f; then echo "$f: byte for byte the table of the first version"; else echo "$f: DIFFERS from the first version"; fi
done
echo "records marked as the record of the line, first version: $(awk -F'\t' 'NR > 1 && $NF == "yes"' review/first-version/trace.transcript_records.tsv | wc -l)"
echo "records marked as the record of the line, corrected: $(awk -F'\t' 'NR > 1 && $NF == "yes"' review/correction/trace.transcript_records.tsv | wc -l)"
echo "lines of trace.evidence_rows.tsv after its header: $(tail -n +2 review/correction/trace.evidence_rows.tsv | wc -l)"
} | tee -a $K

# ---- review.md, made again ----
FORMAT=JobID,JobName,State,Start,Elapsed,AllocCPUS,ReqMem,NodeList,ExitCode
python $R/hpc/scripts/review_md.py review review/correction review/first-version $J \
    "$(sacct -X -n -P --format=$FORMAT -j $FIRST_JOB)" "$(sacct -X -n -P --format=$FORMAT -j $SLURM_JOB_ID)" review/correction/review.md \
    review/correction.first-run-$ATTEMPT "$(sacct -X -n -P --format=$FORMAT -j $ATTEMPT)" | tee -a $K
{
if head -c $(stat -c %s review/first-version/review.md) review/correction/review.md | cmp - review/first-version/review.md; then
    echo "review.md: its first $(stat -c %s review/first-version/review.md) bytes are the review.md of the first version, byte for byte"
else
    echo "review.md: its start DIFFERS from the review.md of the first version"
fi
echo "changes in the checkout after the job: [$(cd $C && git status --porcelain)]"
} | tee -a $K
set +x; date -Is; echo REVIEW_CORRECTION_DONE
