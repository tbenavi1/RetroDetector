#!/bin/bash
#SBATCH --job-name=rd015_checks
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run015/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run015/hpc/slurm/%x-%j.err
# Run specification 015: the inputs are verified before anything else. This job reads the inputs and
# writes logs/. It runs no step. A report that does not hold, or a file of part L that is gone or
# differs, ends the job, and no other job starts. A file of part S that is gone or differs is written
# into logs/part_S.NAME.txt, the job goes on, and the steps that need that file are left out.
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
begin checks
REP=$C/docs/dev/run-reports

expect() {  # manifest (path bytes lines sha256), path: the SHA-256 line for sha256sum -c
    awk -F '\t' -v path="$2" '$1 == path {print $4 "  " path}' $1
}
lines_of() {  # manifest (path bytes lines sha256), path: the line count that the manifest gives
    awk -F '\t' -v path="$2" '$1 == path {print $3}' $1
}

# the reports in the checkout, each against its own files.sha256: those of runs 009, 010, 012, 013, and
# 014, as the specification asks, and that of run 006, whose left-on-cluster.tsv this job reads.
# The report of run 001 has no files.sha256: its merged_bams.sha256 is as git gives it in a clean checkout.
: > logs/check.reports.txt
for n in 006 009 010 012 013 014; do
    (cd $REP/$n && sha256sum -c files.sha256) > logs/check.report$n.txt
    listed=$(wc -l < $REP/$n/files.sha256)
    held=$(grep -c ': OK$' logs/check.report$n.txt)
    echo "report $n: $listed files listed, $held hold" | tee -a logs/check.reports.txt
    if [ "$listed" -ne "$held" ]; then
        echo "the files of report $n are not those of its files.sha256" >&2
        exit 1
    fi
done
(cd $C && git status --porcelain -- docs/dev/run-reports/001 && git ls-files --error-unmatch docs/dev/run-reports/001/provenance/counts/merged_bams.sha256) | tee logs/check.report001.txt
# the files of the specification and the draw are tracked files of the checkout, and the checkout has no change
{ (cd $C && git rev-parse HEAD && git status --porcelain | wc -l)
  sha256sum $S/same_as_run_012.py $S/introns_of_part_s.tsv $B/aligned_at_junction.py $DRAW
  wc -l $S/introns_of_part_s.tsv $DRAW; } | tee logs/check.checkout.txt
# the two checksums of the specification are those that the reports of runs 012 and 013 give for their records tables
{ expect $REP/012/left-on-cluster.tsv /scratch/rranallo-benavidez/retrodetector-work/run012/work/long/records.tsv
  expect $REP/012/left-on-cluster.tsv /scratch/rranallo-benavidez/retrodetector-work/run012/work/short/records.tsv
  expect $REP/013/left-on-cluster.tsv /scratch/rranallo-benavidez/retrodetector-work/run013/work/short/records.tsv; } | tee logs/check.records_sums.txt
if [ "$(cut -d ' ' -f 1 logs/check.records_sums.txt | tr '\n' ' ')" != "$RECORDS_L_SUM $RECORDS_S_SUM $RECORDS_S_SUM " ]; then
    echo "the reports of runs 012 and 013 do not give the two checksums of the specification for their records tables" >&2
    exit 1
fi

# part L: three files
{ awk -v path="${TX_BAM#$R1/}" -v full="$TX_BAM" '$2 == path {print $1 "  " full}' $REP/001/provenance/counts/merged_bams.sha256
  expect $REP/006/left-on-cluster.tsv $E
  expect $REP/009/left-on-cluster.tsv $ROWS; } > logs/inputs_L.expected.sha256
cat logs/inputs_L.expected.sha256
if [ "$(wc -l < logs/inputs_L.expected.sha256)" -ne 3 ]; then
    echo "not all three files of part L have a line in a manifest" >&2
    exit 1
fi
sha256sum -c logs/inputs_L.expected.sha256 | tee logs/check.inputs_L.txt
if [ "$(grep -c ': OK$' logs/check.inputs_L.txt)" -ne 3 ] || [ "$(wc -l < logs/check.inputs_L.txt)" -ne 3 ]; then
    echo "not all three files of part L were checked" >&2
    exit 1
fi
# the line counts: of the file, of the manifest, and of the specification
{ printf '%s\t%s\t%s\t%s\n' $E "$(wc -l < $E)" "$(lines_of $REP/006/left-on-cluster.tsv $E)" 673273
  printf '%s\t%s\t%s\t%s\n' $ROWS "$(wc -l < $ROWS)" "$(lines_of $REP/009/left-on-cluster.tsv $ROWS)" 673273; } | tee logs/check.lines_L.tsv
if [ "$(awk -F '\t' '$2 != $3 || $2 != $4' logs/check.lines_L.tsv | wc -l)" -ne 0 ]; then
    echo "a file of part L does not have the lines of its manifest and of the specification" >&2
    exit 1
fi
ls -l $TX_BAM $E $ROWS > logs/inputs_L.ls.txt

# part S: four files in three groups, by the step that needs them. A failure is written down and does
# not end the job.
#   records: bam/transcripts.bam and the evidence table of run 010 (step C, and so steps D and E)
#   rows010: the rows of the genome stage of run 010 (step D)
#   rows013: the rows of the genome stage of run 013 (step E)
check_S() {  # name, the digest that the specification gives or "", the number of files, then pairs of manifest and path
    local name=$1 given=$2 files=$3 manifest path
    shift 3
    : > logs/inputs_S.$name.expected.sha256
    : > logs/check.lines_S.$name.tsv
    : > logs/inputs_S.$name.ls.txt
    while [ $# -gt 0 ]; do
        manifest=$1 path=$2
        shift 2
        expect $manifest $path >> logs/inputs_S.$name.expected.sha256
        if [ ! -f $path ]; then echo "a file of part S ($name) is gone: $path"; return 1; fi
        if [ "${path%.tsv}" != "$path" ]; then
            printf '%s\t%s\t%s\t%s\n' $path "$(wc -l < $path)" "$(lines_of $manifest $path)" 100270 >> logs/check.lines_S.$name.tsv
        fi
        ls -l $path >> logs/inputs_S.$name.ls.txt
    done
    cat logs/inputs_S.$name.expected.sha256
    if [ "$(wc -l < logs/inputs_S.$name.expected.sha256)" -ne $files ]; then echo "a file of part S ($name) has no line in its manifest"; return 1; fi
    if [ -n "$given" ] && [ "$(cut -d ' ' -f 1 logs/inputs_S.$name.expected.sha256)" != "$given" ]; then
        echo "left-on-cluster.tsv of run report 013 does not give the digest of the specification for ROWS13"; return 1
    fi
    sha256sum -c logs/inputs_S.$name.expected.sha256 > logs/check.inputs_S.$name.txt || true
    cat logs/check.inputs_S.$name.txt
    if [ "$(grep -c ': OK$' logs/check.inputs_S.$name.txt)" -ne $files ] || [ "$(wc -l < logs/check.inputs_S.$name.txt)" -ne $files ]; then echo "a file of part S ($name) differs"; return 1; fi
    cat logs/check.lines_S.$name.tsv
    if [ "$(awk -F '\t' '$2 != $3 || $2 != $4' logs/check.lines_S.$name.tsv | wc -l)" -ne 0 ]; then echo "a file of part S ($name) does not have the lines of its manifest and of the specification"; return 1; fi
    return 0
}
one_S() {  # the arguments of check_S: its result goes into logs/part_S.NAME.txt, as "ok" or as its last line
    local name=$1 code
    set +e
    ( set +x; set -e; check_S "$@" ) > logs/check.part_S.$name.txt 2>&1
    code=$?
    set -e
    cat logs/check.part_S.$name.txt
    if [ $code -eq 0 ]; then echo ok; else tail -n 1 logs/check.part_S.$name.txt; fi | tee logs/part_S.$name.txt
}
one_S records "" 2 $REP/010/left-on-cluster.tsv $W10/bam/transcripts.bam $REP/010/left-on-cluster.tsv $W10/evidence/iso1/iso1.junction_evidence.tsv
one_S rows010 "" 1 $REP/010/left-on-cluster.tsv $W10/genome/iso1/iso1.genome_evidence.tsv
one_S rows013 0088b6160729092597c6b7b758f684a3b5d96bc320f2bc929db8e78ef4dc9f0b 1 $REP/013/left-on-cluster.tsv $ROWS13
finish checks
