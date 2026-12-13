#!/bin/bash
#SBATCH --job-name=rd017_checks
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run017/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run017/hpc/slurm/%x-%j.err
# Run specification 017: the inputs are verified before anything else. This job reads the inputs and
# writes logs/. It runs no step and makes no table. A report that does not hold, a draw that is not
# the one of the specification, or a file of part L that is gone or differs, ends the job, and no
# other job starts. A file of part S that is gone or
# differs is written into logs/part_S.inputs.txt, the job goes on, step B is left out, and step A runs.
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
begin checks
REP=$C/docs/dev/run-reports
L_SUM=d1d3973e332725a00687663a02f9799ba6d85d533f0ac1ff485e60f21289e5d6   # long/records.tsv, as the specification gives it
S_SUM=acb0e767db54d69a2a4799e50a2cb0d23e07dbaf7967266a6db2e854b87df41e   # short/records.tsv
R13_SUM=0088b6160729092597c6b7b758f684a3b5d96bc320f2bc929db8e78ef4dc9f0b # ROWS13
DRAW_SUM=14c6f3f1d0729a8012c3c3f8bd09d9126cbb0cd57df0ae93f043ee611993b2b5 # provisional_draw.tsv

expect() {  # manifest (path bytes lines sha256), path: the SHA-256 line for sha256sum -c
    awk -F '\t' -v path="$2" '$1 == path {print $4 "  " path}' $1
}
lines_of() {  # manifest (path bytes lines sha256), path: the line count that the manifest gives
    awk -F '\t' -v path="$2" '$1 == path {print $3}' $1
}

# the reports of runs 009, 013, 015, and 016 in the checkout, each against its own files.sha256
: > logs/check.reports.txt
for n in 009 013 015 016; do
    (cd $REP/$n && sha256sum -c files.sha256) > logs/check.report$n.txt
    listed=$(wc -l < $REP/$n/files.sha256)
    held=$(grep -c ': OK$' logs/check.report$n.txt)
    echo "report $n: $listed files listed, $held hold" | tee -a logs/check.reports.txt
    if [ "$listed" -ne "$held" ]; then
        echo "the files of report $n are not those of its files.sha256" >&2
        exit 1
    fi
done
# the checkout: its commit, the number of changed files, and the scripts and lists that the steps read
{ (cd $C && git rev-parse HEAD && git status --porcelain | wc -l)
  sha256sum $B/shared_loss.py $B/aligned_at_junction.py $S/shared_adds_up.py $S/groups_of_run_016.py $S/groups.tsv $S/provisional_draw.tsv
  wc -l $S/groups.tsv $S/provisional_draw.tsv; } | tee logs/check.checkout.txt
# the draw of the review agent, against the checksum of the specification
echo "$DRAW_SUM  $S/provisional_draw.tsv" > logs/draw.expected.sha256
sha256sum -c logs/draw.expected.sha256 | tee logs/check.draw.txt
if [ "$(grep -c ': OK$' logs/check.draw.txt)" -ne 1 ]; then
    echo "provisional_draw.tsv is not the file of the specification" >&2
    exit 1
fi

# part L: the records table of run 015 and the rows of run 009
{ expect $REP/015/left-on-cluster.tsv $W15/long/records.tsv
  expect $REP/009/left-on-cluster.tsv $ROWS; } > logs/inputs_L.expected.sha256
cat logs/inputs_L.expected.sha256
if [ "$(wc -l < logs/inputs_L.expected.sha256)" -ne 2 ]; then
    echo "not both files of part L have a line in a manifest" >&2
    exit 1
fi
if [ "$(head -n 1 logs/inputs_L.expected.sha256 | cut -d ' ' -f 1)" != $L_SUM ]; then
    echo "left-on-cluster.tsv of run report 015 does not give the checksum of the specification for long/records.tsv" >&2
    exit 1
fi
sha256sum -c logs/inputs_L.expected.sha256 | tee logs/check.inputs_L.txt
if [ "$(grep -c ': OK$' logs/check.inputs_L.txt)" -ne 2 ] || [ "$(wc -l < logs/check.inputs_L.txt)" -ne 2 ]; then
    echo "not both files of part L were checked" >&2
    exit 1
fi
# the line counts: of the file, of the manifest, and of the specification
{ printf '%s\t%s\t%s\t%s\n' $W15/long/records.tsv "$(wc -l < $W15/long/records.tsv)" "$(lines_of $REP/015/left-on-cluster.tsv $W15/long/records.tsv)" 673273
  printf '%s\t%s\t%s\t%s\n' $ROWS "$(wc -l < $ROWS)" "$(lines_of $REP/009/left-on-cluster.tsv $ROWS)" 673273; } | tee logs/check.lines_L.tsv
if [ "$(awk -F '\t' '$2 != $3 || $2 != $4' logs/check.lines_L.tsv | wc -l)" -ne 0 ]; then
    echo "a file of part L does not have the lines of its manifest and of the specification" >&2
    exit 1
fi
ls -l $W15/long/records.tsv $ROWS > logs/inputs_L.ls.txt

# part S: the records table of run 015 and the rows of run 013. A failure is written down and does
# not end the job.
check_S() {
    local f
    for f in $W15/short/records.tsv $ROWS13; do
        if [ ! -f $f ]; then echo "a file of part S is gone: $f"; return 1; fi
    done
    { expect $REP/015/left-on-cluster.tsv $W15/short/records.tsv
      expect $REP/013/left-on-cluster.tsv $ROWS13; } > logs/inputs_S.expected.sha256
    cat logs/inputs_S.expected.sha256
    if [ "$(wc -l < logs/inputs_S.expected.sha256)" -ne 2 ]; then echo "not both files of part S have a line in a manifest"; return 1; fi
    if [ "$(cut -d ' ' -f 1 logs/inputs_S.expected.sha256 | tr '\n' ' ')" != "$S_SUM $R13_SUM " ]; then
        echo "the reports of runs 015 and 013 do not give the checksums of the specification for the two files of part S"; return 1
    fi
    sha256sum -c logs/inputs_S.expected.sha256 > logs/check.inputs_S.txt || true
    cat logs/check.inputs_S.txt
    if [ "$(grep -c ': OK$' logs/check.inputs_S.txt)" -ne 2 ] || [ "$(wc -l < logs/check.inputs_S.txt)" -ne 2 ]; then echo "a file of part S differs"; return 1; fi
    { printf '%s\t%s\t%s\t%s\n' $W15/short/records.tsv "$(wc -l < $W15/short/records.tsv)" "$(lines_of $REP/015/left-on-cluster.tsv $W15/short/records.tsv)" 100270
      printf '%s\t%s\t%s\t%s\n' $ROWS13 "$(wc -l < $ROWS13)" "$(lines_of $REP/013/left-on-cluster.tsv $ROWS13)" 100270; } > logs/check.lines_S.tsv
    cat logs/check.lines_S.tsv
    if [ "$(awk -F '\t' '$2 != $3 || $2 != $4' logs/check.lines_S.tsv | wc -l)" -ne 0 ]; then echo "a file of part S does not have the lines of its manifest and of the specification"; return 1; fi
    ls -l $W15/short/records.tsv $ROWS13 > logs/inputs_S.ls.txt
    return 0
}
set +e
( set +x; set -e; check_S ) > logs/check.part_S.txt 2>&1
code=$?
set -e
cat logs/check.part_S.txt
if [ $code -eq 0 ]; then echo ok; else tail -n 1 logs/check.part_S.txt; fi | tee logs/part_S.inputs.txt
finish checks
