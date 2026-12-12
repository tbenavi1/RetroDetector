#!/bin/bash
#SBATCH --job-name=rd013_main
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run013/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run013/hpc/slurm/%x-%j.err
# Run specification 013. One script, and STEPS names the steps that a job runs:
#   the job of the checks    STEPS="checks_L checks_S"
#   the job of part S        STEPS="A B C D E F G H left_S"
#   the job of part L        STEPS="need_L A I left_L"
# The commands of each step are those of the specification. A command or a check that fails ends
# the job (set -e, and the exit of must_be), and no later step of that job runs.
# Added by the HPC agent, and nothing else:
#   - common.sh before the lines of the specification, since they need C and CB, and the cd to the
#     run directory, which is new
#   - /usr/bin/time -v around every samtools command and every python command that is a step of
#     its own, as the specification asks. The one-line python of revision_of is as given, without
#     it
#   - the standard error of each command of the package and of each script is kept in a file of
#     logs/ and printed
#   - a line in logs/ after each cmp that passed, and the lines that say which step starts
#   - checks_L writes whether the files of part L are those of their reports and does not end the
#     job, so that part S runs without them. need_L ends the job of part L when they are not
#   - step F: surprise.py reads what before_and_after.py wrote and prints whether there is a
#     surprise, as the specification defines one. The control on the same files runs when it
#     prints yes, and also when it cannot say
#   - step F: the first twenty changed rows, and the genome records of the reads of the first five
#   - steps G and H: the result of the three cmp is kept in logs/G.same.txt, and both steps are
#     left out only when it is "yes". An error of cmp counts as not equal
#   - left_S and left_L: path, size, line count, and SHA-256 of each file that stays on the cluster
# Two cores were asked for, since a pipe has two processes. No command has an option for threads.
source /scratch/rranallo-benavidez/retrodetector-work/run013/hpc/scripts/common.sh
mkdir -p $R/work
cd $R/work
# ---- the lines of the specification
set -euo pipefail
S=$C/docs/dev/run-specs/013
B=$C/docs/dev/benchmarks
BEFORE="env -u RETRODETECTOR_REVISION PYTHONPATH=$CB/src python -m retrodetector"
AFTER="env -u RETRODETECTOR_REVISION PYTHONPATH=$C/src python -m retrodetector"
REVISION_BEFORE=c260bc5bf72b7ce9630b32dddfce1e7551d23cd8
REVISION_AFTER=$(git -C $C rev-parse HEAD)
revision_of() {  # the code revision, or the revision of the evidence stage, in a summary
    python -c 'import json, sys; print(json.load(open(sys.argv[1])).get(sys.argv[2]) or "none")' "$1" "$2"
}
must_be() {  # stop when a summary does not name the commit that wrote it
    if [ "$2" != "$3" ]; then
        echo "$1 names the revision $2, and it must be $3" >&2
        exit 1
    fi
}
mkdir -p control evidence genome compare short long
# ---- end of the lines of the specification
mkdir -p logs
STEPS=${STEPS:?name the steps}
JOB=${SLURM_JOB_ID:-none}
echo "threads $THREADS" > logs/main.threads.$JOB.txt
echo "STEPS=[$STEPS]"
which python samtools git; python --version; samtools --version | head -2

said() {  # the file with the standard error of a command: print it, and stop if the command failed
    local code=$1 file=$2
    cat $file >&2
    if [ $code -ne 0 ]; then
        echo "the command ended with status $code; its standard error is $file" >&2
        exit $code
    fi
}

expect() {  # manifest (path bytes lines sha256), path: the SHA-256 line for sha256sum -c
    awk -F '\t' -v path="$2" '$1 == path {print $4 "  " path}' $1
}

lines_must_be() {  # file, lines
    local found
    found=$(wc -l < $1)
    printf '%s\t%s\t%s\n' $1 "$found" $2
    if [ "$found" -ne $2 ]; then
        echo "$1 has $found lines, and the specification gives $2" >&2
        return 1
    fi
}

report_holds() {  # the files of a report in the checkout, against its files.sha256
    local n=$1 listed held
    (cd $C/docs/dev/run-reports/$n && sha256sum -c files.sha256) > logs/check.report$n.txt || true
    listed=$(wc -l < $C/docs/dev/run-reports/$n/files.sha256)
    held=$(grep -c ': OK$' logs/check.report$n.txt || true)
    echo "report $n: $listed files listed, $held hold" | tee -a logs/check.reports.txt
    [ "$listed" -eq "$held" ]
}

check_L() {  # the files of part L. Returns 1 when one is gone or differs
REP6=$C/docs/dev/run-reports/006
EL=$R6/evidence/ont_run001/ont_run001.junction_evidence.tsv
SL=$R6/evidence/ont_run001/ont_run001.junction_evidence.summary.json
report_holds 006 || return 1
report_holds 009 || return 1
{
expect $REP6/left-on-cluster.tsv $EL
expect $REP6/left-on-cluster.tsv $R6/genome/supporting.sam
awk -F '\t' -v full="$JL" '$1 == "legacy.junctions.tsv" {print $4 "  " full}' $C/docs/dev/run-reports/003/not-copied.tsv
expect $C/docs/dev/run-reports/009/left-on-cluster.tsv $ROWS9
# the summary of run 006: the digest of the specification, on scratch and in the checkout
echo "8def6e4d7cd0890cb14fcaf88a5531426450e5659b391c64a41d26d5f8898bec  $SL"
echo "8def6e4d7cd0890cb14fcaf88a5531426450e5659b391c64a41d26d5f8898bec  $REP6/evidence/ont_run001.junction_evidence.summary.json"
} > logs/inputs_L.expected.sha256
cat logs/inputs_L.expected.sha256
[ "$(wc -l < logs/inputs_L.expected.sha256)" -eq 6 ] || { echo "not all six files of part L have a line in a manifest" >&2; return 1; }
sha256sum -c logs/inputs_L.expected.sha256 | tee logs/check.inputs_L.txt || return 1
[ "$(grep -c ': OK$' logs/check.inputs_L.txt)" -eq 6 ] || return 1
cmp $SL $REP6/evidence/ont_run001.junction_evidence.summary.json || return 1
{ lines_must_be $EL 673273 && lines_must_be $R6/genome/supporting.sam 83467 && lines_must_be $ROWS9 673273; } | tee logs/check.lines_L.tsv || return 1
ls -l $EL $SL $R6/genome/supporting.sam $JL $ROWS9 > logs/inputs_L.ls.txt
}

step_checks_L() {
if check_L; then
    echo ok > logs/part_L.inputs.txt
else
    echo "a file of part L is gone or differs" > logs/part_L.inputs.txt
    echo "a file of part L is gone or differs: part L is left out" >&2
fi
cat logs/part_L.inputs.txt
}

step_need_L() {
if [ "$(cat logs/part_L.inputs.txt)" != ok ]; then
    echo "the files of part L were not all those of their reports: part L is left out" >&2
    exit 1
fi
}

step_checks_S() {
report_holds 010
report_holds 012
{
# the junction table of run 005, by the digest of the specification
echo "cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1  $J"
# the seven files of W10 and genome/read_names.txt, by left-on-cluster.tsv of run report 010
for f in bam/transcripts.bam bam/genome.bam evidence/iso1/iso1.junction_evidence.tsv evidence/iso1/iso1.junction_support.tsv \
         genome/supporting.sam genome/iso1/iso1.genome_evidence.tsv compare/distances.tsv genome/read_names.txt; do
    expect $REP10/left-on-cluster.tsv $W10/$f
done
# the summary of run 010: the digest of the specification, on scratch and in the checkout
echo "fcef652e2be0a999e911255802c5fb75f7d9c25e0573572186ca7bdeee039927  $W10/evidence/iso1/iso1.junction_evidence.summary.json"
echo "fcef652e2be0a999e911255802c5fb75f7d9c25e0573572186ca7bdeee039927  $REP10/evidence/iso1/iso1.junction_evidence.summary.json"
} > logs/inputs_S.expected.sha256
cat logs/inputs_S.expected.sha256
if [ "$(wc -l < logs/inputs_S.expected.sha256)" -ne 11 ]; then
    echo "not all eleven files of part S have a line in a manifest" >&2
    exit 1
fi
# the digests that the specification writes out for the seven files are those of the manifest
cat > logs/inputs_S.of_the_specification.sha256 <<'DIGESTS'
977144d303c5b86daa47c6ab138b50288242d2fbdaa682adfa74aca7b4b43907  bam/transcripts.bam
a6fedf046a76b4969667d9e233497585dccd5cbdedbc98f73cdb0557c0fb9e34  bam/genome.bam
7d601f234a50624413426b57feb3e6a25d16df4cdaabe8d62ab67991e07bafb4  evidence/iso1/iso1.junction_evidence.tsv
08d502f17869a859ef442b6bd13ecbf10c8470c8860d1a470a50a02b60573bf6  evidence/iso1/iso1.junction_support.tsv
c8cbfeefd0d77040014bc8e0411b03bba367a99164394975b0afd0ab2be5518f  genome/supporting.sam
4418876260605c17432bca850d2f798b01eb5f408728b05338883e0ebabba843  genome/iso1/iso1.genome_evidence.tsv
2916fa5cb1eed13e5113ed90b773bc941ae65db3b62497def96e45d49342f781  compare/distances.tsv
DIGESTS
while read -r digest name; do
    grep -q "^$digest  $W10/$name\$" logs/inputs_S.expected.sha256 || { echo "the specification and the manifest of run report 010 give another SHA-256 for $name" >&2; exit 1; }
done < logs/inputs_S.of_the_specification.sha256
echo "the seven digests of the specification are those of left-on-cluster.tsv of run report 010" | tee logs/check.digests_S.txt
sha256sum -c logs/inputs_S.expected.sha256 | tee logs/check.inputs_S.txt
if [ "$(grep -c ': OK$' logs/check.inputs_S.txt)" -ne 11 ]; then
    echo "not all eleven files of part S were checked" >&2
    exit 1
fi
cmp $W10/evidence/iso1/iso1.junction_evidence.summary.json $REP10/evidence/iso1/iso1.junction_evidence.summary.json
{
lines_must_be $W10/evidence/iso1/iso1.junction_evidence.tsv 100270 &&
lines_must_be $W10/evidence/iso1/iso1.junction_support.tsv 2403 &&
lines_must_be $W10/genome/supporting.sam 107090 &&
lines_must_be $W10/genome/iso1/iso1.genome_evidence.tsv 100270 &&
lines_must_be $W10/compare/distances.tsv 99436
} | tee logs/check.lines_S.tsv
# the tables of the reports in the checkout that part S reads
grep -h 'genome/iso1/iso1.genome_support.tsv\|genome/iso1/iso1.genome_intron_support.tsv\|genome/iso1/iso1.genome_evidence.summary.json\|compare/between_genes' logs/check.report010.txt | tee logs/check.tables_read_S.txt
grep -h 'short/aligned' logs/check.report012.txt | tee -a logs/check.tables_read_S.txt
ls -l $J $W10/bam/transcripts.bam $W10/bam/genome.bam $W10/evidence/iso1/* $W10/genome/supporting.sam $W10/genome/read_names.txt \
    $W10/genome/iso1/iso1.genome_evidence.tsv $W10/compare/distances.tsv > logs/inputs_S.ls.txt
}

step_A() {
must_be "the checkout before" "$(git -C $CB rev-parse HEAD)" $REVISION_BEFORE
echo "after: $REVISION_AFTER"
for checkout in $CB $C; do
    if [ -n "$(git -C $checkout status --porcelain --untracked-files=no)" ]; then
        echo "$checkout has tracked files that differ from its commit" >&2
        exit 1
    fi
done
must_be "the code before" "$(/usr/bin/time -v -o logs/A.before.$JOB.time env -u RETRODETECTOR_REVISION PYTHONPATH=$CB/src python -c \
    "import os, retrodetector.genome_evidence as g; print(os.path.realpath(g.__file__), hasattr(g, 'LEAST_REACH'))")" \
    "$(cd $CB && pwd -P)/src/retrodetector/genome_evidence.py False"
must_be "the code after" "$(/usr/bin/time -v -o logs/A.after.$JOB.time env -u RETRODETECTOR_REVISION PYTHONPATH=$C/src python -c \
    "import os, retrodetector.genome_evidence as g; print(os.path.realpath(g.__file__), hasattr(g, 'LEAST_REACH'))")" \
    "$(cd $C && pwd -P)/src/retrodetector/genome_evidence.py True"
{ echo "before: $(git -C $CB rev-parse HEAD)"; echo "after: $REVISION_AFTER"; echo "step A passed"; } | tee logs/A.$JOB.txt
}

step_B() {
code=0
/usr/bin/time -v -o logs/B.genome_evidence.time \
$BEFORE genome-evidence --junctions $J \
    --evidence $W10/evidence/iso1/iso1.junction_evidence.tsv \
    --sam $W10/genome/supporting.sam --outdir control --prefix iso1 --probe 10 2> logs/B.genome_evidence.txt || code=$?
said $code logs/B.genome_evidence.txt
: > logs/B.cmp.txt
cmp control/iso1/iso1.genome_evidence.tsv $W10/genome/iso1/iso1.genome_evidence.tsv
echo "the same: control/iso1/iso1.genome_evidence.tsv and the rows of run 010 on scratch" | tee -a logs/B.cmp.txt
cmp control/iso1/iso1.genome_support.tsv $REP10/genome/iso1/iso1.genome_support.tsv
echo "the same: control/iso1/iso1.genome_support.tsv and the table of run report 010" | tee -a logs/B.cmp.txt
cmp control/iso1/iso1.genome_intron_support.tsv $REP10/genome/iso1/iso1.genome_intron_support.tsv
echo "the same: control/iso1/iso1.genome_intron_support.tsv and the table of run report 010" | tee -a logs/B.cmp.txt
must_be "the summary of the control" \
    "$(revision_of control/iso1/iso1.genome_evidence.summary.json code_revision)" $REVISION_BEFORE
echo "the summary of the control names $REVISION_BEFORE" | tee -a logs/B.cmp.txt
}

step_C() {
code=0
/usr/bin/time -v -o logs/C.samtools_view.time samtools view -h $W10/bam/transcripts.bam | /usr/bin/time -v -o logs/C.junction_evidence.time $AFTER junction-evidence \
    --junctions $J --outdir evidence --prefix iso1 --sample iso1 2> logs/C.junction_evidence.txt || code=$?
said $code logs/C.junction_evidence.txt
: > logs/C.cmp.txt
cmp evidence/iso1/iso1.junction_evidence.tsv $W10/evidence/iso1/iso1.junction_evidence.tsv
echo "the same: evidence/iso1/iso1.junction_evidence.tsv and the table of run 010" | tee -a logs/C.cmp.txt
cmp evidence/iso1/iso1.junction_support.tsv $W10/evidence/iso1/iso1.junction_support.tsv
echo "the same: evidence/iso1/iso1.junction_support.tsv and the table of run 010" | tee -a logs/C.cmp.txt
must_be "the summary of the evidence" \
    "$(revision_of evidence/iso1/iso1.junction_evidence.summary.json code_revision)" $REVISION_AFTER
echo "the summary of the evidence names $REVISION_AFTER" | tee -a logs/C.cmp.txt
wc -l evidence/iso1/iso1.junction_evidence.tsv evidence/iso1/iso1.junction_support.tsv | tee logs/C.lines.txt
}

step_D() {
E=evidence/iso1/iso1.junction_evidence.tsv
: > logs/D.cmp.txt
cut -f3 $E | tail -n +2 | sort -u > genome/read_names.txt
cmp genome/read_names.txt $W10/genome/read_names.txt
echo "the same: genome/read_names.txt and the names of run 010" | tee -a logs/D.cmp.txt
/usr/bin/time -v -o logs/D.samtools_view.time samtools view -h -N genome/read_names.txt -o genome/supporting.sam $W10/bam/genome.bam
cmp <(grep -v '^@' genome/supporting.sam) $W10/genome/supporting.sam
echo "the same: the records of genome/supporting.sam and those of run 010" | tee -a logs/D.cmp.txt
grep -c '^@SQ' genome/supporting.sam | tee logs/D.sequences_in_the_header.txt
{ wc -l < genome/read_names.txt; grep -c '^@' genome/supporting.sam; grep -vc '^@' genome/supporting.sam; } | tr '\n' '\t' | tee logs/D.names_header_records.txt
}

step_E() {
E=evidence/iso1/iso1.junction_evidence.tsv
code=0
/usr/bin/time -v -o logs/E.genome_evidence.time \
$AFTER genome-evidence --junctions $J --evidence $E \
    --sam genome/supporting.sam --outdir genome --prefix iso1 --probe 10 --sample iso1 2> logs/E.genome_evidence.txt || code=$?
said $code logs/E.genome_evidence.txt
SUMMARY=genome/iso1/iso1.genome_evidence.summary.json
must_be "the summary of the genome stage" "$(revision_of $SUMMARY code_revision)" $REVISION_AFTER
must_be "the evidence that the genome stage read" \
    "$(revision_of $SUMMARY evidence_code_revision)" $REVISION_AFTER
/usr/bin/time -v -o logs/E.check.time python - <<'PY' | tee logs/E.check.txt
import json
found = json.load(open("genome/iso1/iso1.genome_evidence.summary.json"))
wanted = {
    "junction_table_check": "same_as_the_evidence",
    "evidence_table_check": "same_as_its_summary",
    "reference_check": "contigs_and_lengths_in_the_header",
    "sample": "iso1",
    "evidence_sample": "iso1",
    "junction_overhang": 10,
    "probe": 10,
}
wrong = {name: found.get(name) for name, value in wanted.items() if found.get(name) != value}
if wrong:
    raise SystemExit(f"the summary of the genome stage is not as asked: {wrong}")
print("the three checks passed, with one sample and the commit after at both stages")
PY
}

step_F() {
code=0
/usr/bin/time -v -o logs/F.before_and_after.time \
python $S/before_and_after.py \
    --before-rows control/iso1/iso1.genome_evidence.tsv \
    --after-rows genome/iso1/iso1.genome_evidence.tsv \
    --before-introns control/iso1/iso1.genome_intron_support.tsv \
    --after-introns genome/iso1/iso1.genome_intron_support.tsv \
    --out compare/rule 2> logs/F.before_and_after.txt || code=$?
said $code logs/F.before_and_after.txt
# is there a surprise, as the specification defines one? An error of the script counts as yes
python $R/hpc/scripts/surprise.py compare/rule > logs/F.surprise.txt 2> logs/F.surprise.err || echo "surprise: yes (surprise.py ended with an error)" >> logs/F.surprise.txt
cat logs/F.surprise.err >&2
cat logs/F.surprise.txt
if [ "$(tail -n 1 logs/F.surprise.txt)" != "surprise: no" ]; then
    code=0
    /usr/bin/time -v -o logs/F.control_after.genome_evidence.time \
    $AFTER genome-evidence --junctions $J \
        --evidence $W10/evidence/iso1/iso1.junction_evidence.tsv \
        --sam $W10/genome/supporting.sam --outdir control_after --prefix iso1 --probe 10 2> logs/F.control_after.genome_evidence.txt || code=$?
    said $code logs/F.control_after.genome_evidence.txt
    code=0
    /usr/bin/time -v -o logs/F.control_after.before_and_after.time \
    python $S/before_and_after.py \
        --before-rows control/iso1/iso1.genome_evidence.tsv \
        --after-rows control_after/iso1/iso1.genome_evidence.tsv \
        --before-introns control/iso1/iso1.genome_intron_support.tsv \
        --after-introns control_after/iso1/iso1.genome_intron_support.tsv \
        --out compare/rule_on_the_same_files 2> logs/F.control_after.before_and_after.txt || code=$?
    said $code logs/F.control_after.before_and_after.txt
fi
# the first twenty changed rows, and the genome records of the reads of the first five
head -n 21 compare/rule.changed_rows.tsv > logs/F.first_twenty_changed_rows.tsv
python - <<'PY' > logs/F.names_of_the_first_five.txt
import csv
with open("logs/F.first_twenty_changed_rows.tsv", newline="") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))[:5]
names = []
for row in rows:
    if row["read_name"] not in names:
        names.append(row["read_name"])
print("\n".join(names))
PY
printf 'read_name\tflag\tcontig\tposition\tcigar\n' > logs/F.genome_records_of_the_first_five.tsv
awk -F '\t' 'NR == FNR {if ($1 != "") want[$1] = 1; next} !/^@/ && ($1 in want) {print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $6}' \
    logs/F.names_of_the_first_five.txt genome/supporting.sam >> logs/F.genome_records_of_the_first_five.tsv
cat logs/F.genome_records_of_the_first_five.tsv
}

step_G() {
E=evidence/iso1/iso1.junction_evidence.tsv
same=yes
for name in genome_evidence genome_support genome_intron_support; do
    cmp genome/iso1/iso1.$name.tsv control/iso1/iso1.$name.tsv || same=no
done 2>&1 | tee logs/G.cmp.txt
# the loop ran in a pipe, so its result is taken again here, in the shell of the job
same=yes
for name in genome_evidence genome_support genome_intron_support; do
    cmp -s genome/iso1/iso1.$name.tsv control/iso1/iso1.$name.tsv || same=no
done
echo "the three tables of step E equal those of step B: $same"
echo $same > logs/G.same.txt
if [ $same = yes ]; then
    echo "step G is left out: the three tables of step E equal those of step B"
    return 0
fi
L=$C/docs/dev/run-reports/001/result-files/Summary/ncbi_dmel/ISO1/short/ncbi_dmel.ISO1.junctover10.insertthresh10.totalsupport10.1000.shortreads
code=0
/usr/bin/time -v -o logs/G.between_genes.time \
python $B/between_genes.py compare --evidence $E \
    --rows genome/iso1/iso1.genome_evidence.tsv \
    --introns genome/iso1/iso1.genome_intron_support.tsv \
    --distances $W10/compare/distances.tsv \
    --legacy all=$L.numspannedjunctions.tsv \
    --legacy no_alternate=$L.no_alternate.numspannedjunctions.tsv \
    --legacy no_non_overlapping=$L.no_non_overlapping.numspannedjunctions.tsv \
    --out compare/between_genes 2> logs/G.between_genes.txt || code=$?
said $code logs/G.between_genes.txt
}

step_H() {
E=evidence/iso1/iso1.junction_evidence.tsv
# left out under the condition of step G and no other. Without the result of step G, it runs
if [ "$(cat logs/G.same.txt 2> /dev/null || echo no)" = yes ]; then
    echo "step H is left out: the three tables of step E equal those of step B"
    return 0
fi
code=0
/usr/bin/time -v -o logs/H.samtools_view.time samtools view $W10/bam/transcripts.bam | /usr/bin/time -v -o logs/H.records.time python $B/aligned_at_junction.py records \
    --evidence $E --out short/records.tsv 2> logs/H.records.txt || code=$?
said $code logs/H.records.txt
wc -l < short/records.tsv | tee logs/H.lines.txt
code=0
/usr/bin/time -v -o logs/H.compare.time \
python $B/aligned_at_junction.py compare --records short/records.tsv \
    --rows genome/iso1/iso1.genome_evidence.tsv \
    --introns genome/iso1/iso1.genome_intron_support.tsv \
    --junction-support genome/iso1/iso1.genome_support.tsv \
    --out short/aligned 2> logs/H.compare.txt || code=$?
said $code logs/H.compare.txt
}

step_I() {
EL=$R6/evidence/ont_run001/ont_run001.junction_evidence.tsv
for rule in before after; do
    if [ $rule = before ]; then run=$BEFORE; else run=$AFTER; fi
    code=0
    /usr/bin/time -v -o logs/I.genome_evidence.$rule.time \
    $run genome-evidence --junctions $JL --evidence $EL \
        --sam $R6/genome/supporting.sam --outdir long --prefix $rule --probe 50 2> logs/I.genome_evidence.$rule.txt || code=$?
    said $code logs/I.genome_evidence.$rule.txt
done
must_be "the long reads before" \
    "$(revision_of long/before/before.genome_evidence.summary.json code_revision)" $REVISION_BEFORE
must_be "the long reads after" \
    "$(revision_of long/after/after.genome_evidence.summary.json code_revision)" $REVISION_AFTER
if cmp long/before/before.genome_evidence.tsv $ROWS9; then
    echo "the rows before the change equal those of run 009"
else
    echo "the rows before the change differ from those of run 009" >&2
fi 2>&1 | tee logs/I.cmp.txt
code=0
/usr/bin/time -v -o logs/I.before_and_after.time \
python $S/before_and_after.py \
    --before-rows long/before/before.genome_evidence.tsv \
    --after-rows long/after/after.genome_evidence.tsv \
    --before-introns long/before/before.genome_intron_support.tsv \
    --after-introns long/after/after.genome_intron_support.tsv \
    --out long/rule 2> logs/I.before_and_after.txt || code=$?
said $code logs/I.before_and_after.txt
python $R/hpc/scripts/surprise.py long/rule > logs/I.surprise.txt 2> logs/I.surprise.err || echo "surprise: yes (surprise.py ended with an error)" >> logs/I.surprise.txt
cat logs/I.surprise.err >&2
cat logs/I.surprise.txt
head -n 21 long/rule.changed_rows.tsv > logs/I.first_twenty_changed_rows.tsv
}

sizes() {  # path, size, line count, and SHA-256 of every file under the folders that are named
    local f
    for f in $(find "$@" -type f | sort); do
        printf '%s\t%s\t%s\t%s\n' "$R/work/$f" "$(stat -c %s $f)" "$(wc -l < $f)" "$(sha256sum $f | cut -d ' ' -f 1)"
    done
}

step_left_S() {
set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes control evidence genome compare short $(ls -d control_after 2> /dev/null || true); } | tee logs/sizes_and_lines.S.tsv
set -x
}

step_left_L() {
set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes long; } | tee logs/sizes_and_lines.L.tsv
set -x
}

for step in $STEPS; do
    set +x; echo "===== step $step starts $(date -Is) ====="; SECONDS=0; set -x
    step_$step
    set +x; echo "step $step: $SECONDS seconds" | tee -a logs/main.seconds.$JOB.txt; set -x
done
(cd $C && git status --porcelain) > logs/main.checkout-status.$JOB.txt
(cd $CB && git status --porcelain) > logs/main.checkout-before-status.$JOB.txt
set +x; date -Is; echo "MAIN_DONE steps: $STEPS"
