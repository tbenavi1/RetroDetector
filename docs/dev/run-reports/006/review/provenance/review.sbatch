#!/bin/bash
#SBATCH --job-name=rd006_review
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run006/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run006/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run006/hpc/slurm/%x-%j.err
# Run 006, the review agent's draw (notes of 10 December 2026, "the review draw of run 006").
# Steps 1 and 2 are the commands of the notes. review/draw.tsv was put there before this job,
# a copy of the file that Rhyker gave me, unchanged.
# Added by the HPC agent, and nothing else:
#   - the check that review/draw.tsv has the digest recorded when it was copied
#   - the check that each line of the draw is a line of reads/probe50.opposed.tsv in its first 20 columns
#   - /usr/bin/time around the two commands, and counts of what they wrote
#   - after step 2: review_trace.py, my helper for step 3, which reads and decides nothing
set -euo pipefail
source /scratch/rranallo-benavidez/retrodetector-work/run006/hpc/scripts/common.sh
S=$C/docs/dev/run-specs/006
git -C $C rev-parse HEAD | tee review/commit.txt
(cd $C && git status --porcelain) | tee review/checkout-status.txt
sha256sum -c review/draw.sha256
python - <<'EOF2' | tee review/draw.check.txt
import csv
rows = lambda path: list(csv.reader(open(path, newline=""), delimiter="\t", quoting=csv.QUOTE_NONE))
draw, opposed = rows("review/draw.tsv"), rows("reads/probe50.opposed.tsv")
print("columns of the draw:", len(draw[0]), "of them the columns of probe50.opposed.tsv, in order:", draw[0][:len(opposed[0])] == opposed[0])
print("columns added:", draw[0][len(opposed[0]):])
lines = {tuple(row) for row in opposed[1:]}
found = [tuple(row[:len(opposed[0])]) in lines for row in draw[1:]]
print("lines of the draw:", len(draw) - 1, "of them lines of probe50.opposed.tsv in their first", len(opposed[0]), "columns:", sum(found))
EOF2

# step 1 of the notes
/usr/bin/time -v -o review/step1.time \
python $S/show_records.py --around 80 review/draw.tsv $J genome/supporting.sam > review/draw.records.txt
grep -c '^== ' review/draw.records.txt

# step 2 of the notes
tail -n +2 review/draw.tsv | cut -f4 | sort -u > review/names.txt
/usr/bin/time -v -o review/step2.time \
samtools view -N review/names.txt $TX_BAM > review/draw.transcript.sam
wc -l review/names.txt review/draw.transcript.sam
cut -f1 review/draw.transcript.sam | sort | uniq -c

# for step 3: my helper
python $R/hpc/scripts/review_trace.py review/draw.tsv $J genome/supporting.sam review/draw.transcript.sam \
    evidence/ont_run001/ont_run001.junction_evidence.tsv $S/show_records.py review/trace
(cd $C && git status --porcelain) > review/checkout-status.after.txt
set +x; date -Is; echo REVIEW_DONE
