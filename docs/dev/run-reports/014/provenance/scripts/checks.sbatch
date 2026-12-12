#!/bin/bash
#SBATCH --job-name=rd014_checks
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run014/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run014/hpc/slurm/%x-%j.err
# Run specification 014: every input is verified before anything else. This job reads the inputs
# and writes logs/. It runs no step. A file of part L that is gone or differs ends the job, and no
# other job starts. A file of part S that is gone or differs is written into logs/part_S.inputs.txt,
# the job goes on, and the jobs of steps C and D end at their first line.
source /scratch/rranallo-benavidez/retrodetector-work/run014/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
S=$C/docs/dev/run-specs/014
REP12=$C/docs/dev/run-reports/012
DRAW_SUM=c3820b1dcbd5b1fcc90eb2f8ca823e285c5439acc2053e0aa617d03cdaa6b384
CHANGED=$C/docs/dev/run-reports/013/compare/rule.changed_rows.tsv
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

# the reports in the checkout that this run reads, each against its own files.sha256: the manifests of
# runs 006, 009, 010, and 012, the two tables of introns of run 012, and the changed rows of run 013.
# The report of run 001 has no files.sha256: its merged_bams.sha256 is as git gives it in a clean checkout.
: > logs/check.reports.txt
for n in 006 009 010 012 013; do
    (cd $REP/$n && sha256sum -c files.sha256) > logs/check.report$n.txt
    listed=$(wc -l < $REP/$n/files.sha256)
    held=$(grep -c ': OK$' logs/check.report$n.txt)
    echo "report $n: $listed files listed, $held hold" | tee -a logs/check.reports.txt
    if [ "$listed" -ne "$held" ]; then
        echo "the files of report $n are not those of its files.sha256" >&2
        exit 1
    fi
done
{ grep -h '^left-on-cluster.tsv: \|^long/aligned.introns.tsv: \|^short/aligned.introns.tsv: ' logs/check.report012.txt
  grep -h '^left-on-cluster.tsv: ' logs/check.report006.txt logs/check.report009.txt logs/check.report010.txt
  grep -h '^compare/rule.changed_rows.tsv: ' logs/check.report013.txt; } | tee logs/check.tables_read.txt
if [ "$(grep -c ': OK$' logs/check.tables_read.txt)" -ne 7 ] || [ "$(wc -l < logs/check.tables_read.txt)" -ne 7 ]; then
    echo "not all seven files of the reports were checked" >&2
    exit 1
fi
(cd $C && git status --porcelain -- docs/dev/run-reports/001 && git ls-files --error-unmatch docs/dev/run-reports/001/provenance/counts/merged_bams.sha256) | tee logs/check.report001.txt
if [ -f $CHANGED ]; then echo "in the checkout: $CHANGED"; else echo "not in the checkout: $CHANGED"; fi | tee logs/check.changed_rows.txt

# the draw
echo "$DRAW_SUM  $S/draw.tsv" > logs/draw.expected.sha256
sha256sum -c logs/draw.expected.sha256 | tee logs/check.draw.txt
wc -l < $S/draw.tsv | tee logs/check.draw.lines.txt
if [ "$(cat logs/check.draw.lines.txt)" -ne 16 ]; then
    echo "the draw does not have 16 lines" >&2
    exit 1
fi

# part L: four files
{ expect $REP/012/left-on-cluster.tsv $RECORDS_L
  expect $REP/009/left-on-cluster.tsv $ROWS_L
  awk -v path="${TX_BAM#$R1/}" -v full="$TX_BAM" '$2 == path {print $1 "  " full}' $REP/001/provenance/counts/merged_bams.sha256
  expect $REP/006/left-on-cluster.tsv $GENOME_L; } > logs/inputs_L.expected.sha256
cat logs/inputs_L.expected.sha256
if [ "$(wc -l < logs/inputs_L.expected.sha256)" -ne 4 ]; then
    echo "not all four files of part L have a line in a manifest" >&2
    exit 1
fi
if [ "$(head -n 1 logs/inputs_L.expected.sha256 | cut -d ' ' -f 1)" != 70224057baa8a1480151d89d7f5c279937a6ff76fcfa3d039e35b2b9dd46220c ]; then
    echo "left-on-cluster.tsv of run report 012 does not give the digest of the specification for RECORDS_L" >&2
    exit 1
fi
sha256sum -c logs/inputs_L.expected.sha256 | tee logs/check.inputs_L.txt
if [ "$(grep -c ': OK$' logs/check.inputs_L.txt)" -ne 4 ] || [ "$(wc -l < logs/check.inputs_L.txt)" -ne 4 ]; then
    echo "not all four files of part L were checked" >&2
    exit 1
fi
# the line counts: of the file, of the manifest, and of the specification
{ printf '%s\t%s\t%s\t%s\n' $RECORDS_L "$(wc -l < $RECORDS_L)" "$(lines_of $REP/012/left-on-cluster.tsv $RECORDS_L)" 673273
  printf '%s\t%s\t%s\t%s\n' $ROWS_L "$(wc -l < $ROWS_L)" "$(lines_of $REP/009/left-on-cluster.tsv $ROWS_L)" 673273
  printf '%s\t%s\t%s\t%s\n' $GENOME_L "$(wc -l < $GENOME_L)" "$(lines_of $REP/006/left-on-cluster.tsv $GENOME_L)" 83467; } | tee logs/check.lines_L.tsv
if [ "$(awk -F '\t' '$2 != $3 || $2 != $4' logs/check.lines_L.tsv | wc -l)" -ne 0 ]; then
    echo "a file of part L does not have the lines of its manifest and of the specification" >&2
    exit 1
fi
ls -l $RECORDS_L $ROWS_L $TX_BAM $GENOME_L > logs/inputs_L.ls.txt

# part S: four files. A failure is written down and does not end the job.
check_S() {
    local f
    { expect $REP/012/left-on-cluster.tsv $RECORDS_S
      for f in genome/iso1/iso1.genome_evidence.tsv bam/transcripts.bam genome/supporting.sam; do expect $REP/010/left-on-cluster.tsv $W10/$f; done; } > logs/inputs_S.expected.sha256
    cat logs/inputs_S.expected.sha256
    if [ "$(wc -l < logs/inputs_S.expected.sha256)" -ne 4 ]; then echo "not all four files of part S have a line in a manifest"; return 1; fi
    if [ "$(head -n 1 logs/inputs_S.expected.sha256 | cut -d ' ' -f 1)" != c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763 ]; then
        echo "left-on-cluster.tsv of run report 012 does not give the digest of the specification for RECORDS_S"; return 1
    fi
    sha256sum -c logs/inputs_S.expected.sha256 > logs/check.inputs_S.txt || true
    cat logs/check.inputs_S.txt
    if [ "$(grep -c ': OK$' logs/check.inputs_S.txt)" -ne 4 ] || [ "$(wc -l < logs/check.inputs_S.txt)" -ne 4 ]; then echo "a file of part S is gone or differs"; return 1; fi
    { printf '%s\t%s\t%s\t%s\n' $RECORDS_S "$(wc -l < $RECORDS_S)" "$(lines_of $REP/012/left-on-cluster.tsv $RECORDS_S)" 100270
      printf '%s\t%s\t%s\t%s\n' $W10/genome/iso1/iso1.genome_evidence.tsv "$(wc -l < $W10/genome/iso1/iso1.genome_evidence.tsv)" "$(lines_of $REP/010/left-on-cluster.tsv $W10/genome/iso1/iso1.genome_evidence.tsv)" 100270
      printf '%s\t%s\t%s\t%s\n' $W10/genome/supporting.sam "$(wc -l < $W10/genome/supporting.sam)" "$(lines_of $REP/010/left-on-cluster.tsv $W10/genome/supporting.sam)" 107090; } > logs/check.lines_S.tsv
    cat logs/check.lines_S.tsv
    if [ "$(awk -F '\t' '$2 != $3 || $2 != $4' logs/check.lines_S.tsv | wc -l)" -ne 0 ]; then echo "a file of part S does not have the lines of its manifest and of the specification"; return 1; fi
    ls -l $RECORDS_S $W10/genome/iso1/iso1.genome_evidence.tsv $W10/bam/transcripts.bam $W10/genome/supporting.sam > logs/inputs_S.ls.txt
    return 0
}
set +e
( set +x; set -e; check_S ) > logs/check.part_S.txt 2>&1
code=$?
set -e
cat logs/check.part_S.txt
if [ $code -eq 0 ]; then echo ok; else tail -n 1 logs/check.part_S.txt; fi | tee logs/part_S.inputs.txt
finish checks
