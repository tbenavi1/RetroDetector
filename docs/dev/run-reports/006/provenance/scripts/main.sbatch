#!/bin/bash
#SBATCH --job-name=rd006_main
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run006/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run006/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run006/hpc/slurm/%x-%j.err
# Run specification 006: the checksum checks, then steps A to G in the order of the specification,
# in one script. The commands of each step are those of the specification. A check that fails ends
# the script (set -e and the exit lines), and no later step runs.
# Added by the HPC agent, and nothing else:
#   - /usr/bin/time -v around every command of a step, as the specification asks for retrodetector
#     and samtools, and around the Python scripts too
#   - the lines that say which step starts, and the counts that the specification asks to be reported
#   - the check of step C on 1,501 and 3,196, which the specification states in words
#   - STEPS, which names the steps to run (all of them by default), so that a step that has finished
#     need not run again if a later one has to be submitted again
set -euo pipefail
source /scratch/rranallo-benavidez/retrodetector-work/run006/hpc/scripts/common.sh
S=$C/docs/dev/run-specs/006
B=$C/docs/dev/benchmarks
mkdir -p evidence genome compare reads reach
mkdir -p logs
STEPS=${STEPS:-"checks A B C D E F G"}
echo "threads $THREADS" > logs/main.threads.${SLURM_JOB_ID:-none}.txt
echo "STEPS=[$STEPS]"
which samtools retrodetector python; samtools --version | head -2; retrodetector --version; python --version
E=evidence/ont_run001/ont_run001.junction_evidence.tsv

step_checks() {
(cd $R1 && grep -E 'A4xISO1_F1/(genome|transcriptome)/long/' $REP1/provenance/counts/merged_bams.sha256 \
    | sha256sum -c -) | tee logs/check.merged_bams.txt
for path in legacy.junctions.tsv replay/ont_run001/ont_run001.junction_evidence.tsv; do
    awk -F '\t' -v path="$path" '$1 == path {print $4 "  " path}' $REP3/not-copied.tsv
done > logs/not-copied.expected.sha256
if [ "$(wc -l < logs/not-copied.expected.sha256)" -ne 2 ]; then
    echo "not-copied.tsv of run report 003 does not list both files" >&2
    exit 1
fi
(cd $R3 && sha256sum -c $OLDPWD/logs/not-copied.expected.sha256) | tee logs/check.run003_work.txt
(cd $REP3 && grep -E '  (introns|reach)/ont_run001\.junctions\.tsv$' files.sha256 | sha256sum -c -) \
    | tee logs/check.run003_report.txt
if [ "$(cat logs/check.merged_bams.txt logs/check.run003_work.txt logs/check.run003_report.txt | grep -c ': OK$')" -ne 7 ]; then
    echo "not all seven files were checked" >&2
    exit 1
fi
ls -l $TX_BAM $GENOME_BAM $J $OLD > logs/inputs.ls.txt
}

step_A() {
/usr/bin/time -v -o logs/A.samtools_view.time samtools view -h $TX_BAM \
    | /usr/bin/time -v -o logs/A.junction_evidence.time retrodetector junction-evidence \
    --junctions $J --outdir evidence --prefix ont_run001
N=$(head -1 $OLD | awk -F'\t' '{print NF}')
if ! cmp <(cut -f1-$N evidence/ont_run001/ont_run001.junction_evidence.tsv) $OLD; then
    echo "the evidence table differs from that of run 003" >&2
    diff <(cut -f1-$N evidence/ont_run001/ont_run001.junction_evidence.tsv) $OLD | head -20 \
        > logs/A.first_lines_that_differ.txt || true
    exit 1
fi
echo "the evidence table is that of run 003 in its first $N columns" | tee logs/A.comparison.txt
python - $E <<'PY' | tee logs/A.counts.txt
import csv, sys
from collections import Counter
rows = empty_before = empty_after = empty_either = 0
groups = Counter()
with open(sys.argv[1], newline="") as handle:
    reader = csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
    header = next(reader)
    print("columns:", len(header))
    print("last four columns:", header[-4:])
    before, after, group = header.index("read_base_before"), header.index("read_base_after"), header.index("read_group")
    for row in reader:
        rows += 1
        empty_before += row[before] in ("", ".")
        empty_after += row[after] in ("", ".")
        empty_either += row[before] in ("", ".") or row[after] in ("", ".")
        groups[row[group]] += 1
print("rows:", rows)
print("rows with an empty read_base_before:", empty_before)
print("rows with an empty read_base_after:", empty_after)
print("rows with either empty:", empty_either)
print("read groups:", len(groups), dict(groups))
PY
}

step_B() {
cut -f3 evidence/ont_run001/ont_run001.junction_evidence.tsv | tail -n +2 | sort -u > genome/read_names.txt
/usr/bin/time -v -o logs/B.samtools_view.time \
    samtools view -N genome/read_names.txt -o genome/supporting.sam $GENOME_BAM
samtools view -H $GENOME_BAM | grep '^@PG' | tee logs/B.pg_lines.txt
cut -f2 evidence/ont_run001/ont_run001.junction_evidence.tsv | tail -n +2 | sort | uniq -c > logs/B.read_groups.txt
cat logs/B.read_groups.txt
{
echo "names: $(wc -l < genome/read_names.txt)"
awk -F '\t' '
    { records++; names[$1] = 1
      secondary += and($2, 256) > 0; supplementary += and($2, 2048) > 0; unmapped += and($2, 4) > 0
      if (and($2, 2048)) { hard = $6 ~ /H/; soft = $6 ~ /S/
          if (hard && soft) both++; else if (hard) hardonly++; else if (soft) softonly++; else neither++ }
      else if (!and($2, 256)) { primary++; if ($6 ~ /H/) primary_hard++ }
      else { if ($6 ~ /H/) secondary_hard++; if ($10 == "*") secondary_without_sequence++ } }
    END { printf "records: %d\nnames with a record: %d\nsecondary (flag 256): %d\nsupplementary (flag 2048): %d\nunmapped (flag 4): %d\n", records, length(names), secondary, supplementary, unmapped
          printf "supplementary with hard clips only: %d\nsupplementary with soft clips only: %d\nsupplementary with both: %d\nsupplementary with neither: %d\n", hardonly, softonly, both, neither
          printf "primary records: %d\nprimary records with a hard clip: %d\nsecondary records with a hard clip: %d\nsecondary records without a sequence: %d\n", primary, primary_hard, secondary_hard, secondary_without_sequence }
' genome/supporting.sam
} | tee logs/B.counts.txt
}

step_C() {
for probe in 50 25 100; do
    /usr/bin/time -v -o logs/C.genome_evidence.probe$probe.time \
    retrodetector genome-evidence --junctions $J \
        --evidence evidence/ont_run001/ont_run001.junction_evidence.tsv \
        --sam genome/supporting.sam --outdir genome --prefix ont_run001.probe$probe \
        --probe $probe
done
python - <<'PY' | tee logs/C.check.txt
import json, sys
wrong = 0
for probe in (50, 25, 100):
    summary = json.load(open(f"genome/ont_run001.probe{probe}/ont_run001.probe{probe}.genome_evidence.summary.json"))
    called, supported = summary["junctions_meeting_min_support_before"], summary["junctions_with_support_before"]
    same = (called, supported) == (1501, 3196)
    wrong += not same
    print(f"probe {probe}: junctions_meeting_min_support_before {called}, junctions_with_support_before {supported},",
          "as in run 003" if same else "NOT 1,501 AND 3,196 AS IN RUN 003")
    print(f"   genome_records_of_another_length: {summary['genome_records_of_another_length']}")
sys.exit(1 if wrong else 0)
PY
}

step_D() {
for probe in 50 25 100; do
    /usr/bin/time -v -o logs/D.by_class.probe$probe.time \
    python $S/by_class_of_run_003.py genome/ont_run001.probe$probe/ont_run001.probe$probe.genome_support.tsv \
        $REP3/introns/ont_run001.junctions.tsv $REP3/reach/ont_run001.junctions.tsv \
        compare/probe$probe
done
}

step_E() {
for probe in 50 25 100; do
    /usr/bin/time -v -o logs/E.read_by_read.probe$probe.time \
    python $S/read_by_read.py $REP3/introns/ont_run001.junctions.tsv \
        evidence/ont_run001/ont_run001.junction_evidence.tsv genome/supporting.sam \
        genome/ont_run001.probe$probe/ont_run001.probe$probe.genome_evidence.tsv \
        reads/probe$probe
done
}

step_F() {
/usr/bin/time -v -o logs/F.show_records.time \
python $S/show_records.py reads/probe50.for_review.tsv $J genome/supporting.sam > reads/probe50.for_review.records.txt
}

step_G() {
/usr/bin/time -v -o logs/G.reach_rules.time \
python $B/junction_reach_rules.py evidence/ont_run001/ont_run001.junction_evidence.tsv \
    $REP3/introns/ont_run001.junctions.tsv --out reach/run003_reach_rules.tsv
if cmp <(tail -n +4 reach/run003_reach_rules.tsv) <(tail -n +4 $B/parent_reads/run003_reach_rules.tsv); then
    echo "the reach table equals the committed one"
else
    echo "the reach table differs from the committed one" >&2
    diff <(tail -n +4 reach/run003_reach_rules.tsv) <(tail -n +4 $B/parent_reads/run003_reach_rules.tsv) \
        > reach/difference.txt || true
fi
}

for step in $STEPS; do
    set +x; echo "===== step $step starts $(date -Is) ====="; SECONDS=0; set -x
    step_$step
    set +x; echo "step $step: $SECONDS seconds" | tee -a logs/main.seconds.${SLURM_JOB_ID:-none}.txt; set -x
done
(cd $C && git status --porcelain) > logs/main.checkout-status.${SLURM_JOB_ID:-none}.txt
set +x; date -Is; echo "MAIN_DONE steps: $STEPS"
