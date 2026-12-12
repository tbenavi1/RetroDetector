#!/bin/bash
#SBATCH --job-name=rd012_main
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run012/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run012/hpc/slurm/%x-%j.err
# Run specification 012: the checksum checks of the inputs, then steps A to D in the order of the
# specification, in one script. The commands of each step are those of the specification. A
# command or a check that fails ends the script (set -e), and no later step runs.
# Added by the HPC agent, and nothing else:
#   - common.sh before the lines of the specification, since they need C, and the cd to the run
#     directory, which is new
#   - /usr/bin/time -v around every command, as the specification asks: around samtools view and
#     around the python command of a pipe, each with a record of its own
#   - the standard error of each python command is kept in a file of logs/ and printed
#   - the lines that say which step starts, and logs/ for the records of time and of the checks
#   - steps "known_L" and "known_S": known_beforehand.py, which reads the tables that compare wrote
#     and stops the job when one of the things that the specification says are known is not so
#   - step "left": path, size, line count, and SHA-256 of each file that stays on the cluster
#   - STEPS, which names the steps to run (all of them by default)
# Two cores were asked for, since a pipe has two processes. No command has an option for threads.
source /scratch/rranallo-benavidez/retrodetector-work/run012/hpc/scripts/common.sh
mkdir -p $R/work
cd $R/work
set -euo pipefail
B=$C/docs/dev/benchmarks
REP6=$C/docs/dev/run-reports/006
REP9=$C/docs/dev/run-reports/009
mkdir -p long short
mkdir -p logs
STEPS=${STEPS:-"checks A B known_L C D known_S left"}
echo "threads $THREADS" > logs/main.threads.${SLURM_JOB_ID:-none}.txt
echo "STEPS=[$STEPS]"
which python samtools; python --version; samtools --version | head -2

said() {  # the file with the standard error of a python command: print it, and stop if the command failed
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

step_checks() {
# TX_BAM against provenance/counts/merged_bams.sha256 of run report 001, whose paths are from the run directory of run 001
awk -v path="${TX_BAM#$R1/}" -v full="$TX_BAM" '$2 == path {print $1 "  " full}' $REP1/provenance/counts/merged_bams.sha256 > logs/inputs.expected.sha256
expect $REP6/left-on-cluster.tsv $E >> logs/inputs.expected.sha256
expect $REP9/left-on-cluster.tsv $ROWS >> logs/inputs.expected.sha256
expect $REP11/left-on-cluster.tsv $PLACES >> logs/inputs.expected.sha256
# part S: three files against left-on-cluster.tsv of run report 010, and two against its files.sha256
for f in bam/transcripts.bam evidence/iso1/iso1.junction_evidence.tsv genome/iso1/iso1.genome_evidence.tsv; do
    expect $REP10/left-on-cluster.tsv $W10/$f >> logs/inputs.expected.sha256
done
for f in genome/iso1/iso1.genome_intron_support.tsv genome/iso1/iso1.genome_support.tsv; do
    awk -v path="$f" -v full="$W10/$f" '$2 == path {print $1 "  " full}' $REP10/files.sha256 >> logs/inputs.expected.sha256
done
cat logs/inputs.expected.sha256
if [ "$(wc -l < logs/inputs.expected.sha256)" -ne 9 ]; then
    echo "not all nine files have a line in a manifest" >&2
    exit 1
fi
sha256sum -c logs/inputs.expected.sha256 | tee logs/check.inputs.txt
if [ "$(grep -c ': OK$' logs/check.inputs.txt)" -ne 9 ] || [ "$(wc -l < logs/check.inputs.txt)" -ne 9 ]; then
    echo "not all nine files were checked" >&2
    exit 1
fi
grep -c 84fcecf158153dbb962e0b316f95ffffe666a2a8fee4a0a8678c608bfeec5a9e logs/inputs.expected.sha256 > logs/check.places_digest_of_the_specification.txt
for f in $E $ROWS $PLACES; do printf '%s\t%s\t%s\n' $f "$(stat -c %s $f)" "$(wc -l < $f)"; done | tee logs/check.lines.tsv
if [ "$(cut -f3 logs/check.lines.tsv | sort -u)" != 673273 ]; then
    echo "E, ROWS, and PLACES do not all have 673,273 lines" >&2
    exit 1
fi
if [ "$(stat -c %s $PLACES)" -ne 159393199 ]; then
    echo "PLACES does not have 159,393,199 bytes" >&2
    exit 1
fi
# the tables of the reports in the checkout that this run reads, against the files.sha256 of their reports
for n in 006 009 010 011; do
    (cd $C/docs/dev/run-reports/$n && sha256sum -c files.sha256) > logs/check.report$n.txt
    listed=$(wc -l < $C/docs/dev/run-reports/$n/files.sha256)
    held=$(grep -c ': OK$' logs/check.report$n.txt)
    echo "report $n: $listed files listed, $held hold" | tee -a logs/check.reports.txt
    if [ "$listed" -ne "$held" ]; then
        echo "the files of report $n are not those of its files.sha256" >&2
        exit 1
    fi
done
grep -h 'genome/cli.w10/cli.w10.genome_intron_support.tsv\|genome/cli.w10/cli.w10.genome_support.tsv' logs/check.report009.txt | tee logs/check.tables_read.txt
grep -h 'compare/probe50.junctions.tsv' logs/check.report006.txt | tee -a logs/check.tables_read.txt
grep -h 'all/probe50.summary.json' logs/check.report011.txt | tee -a logs/check.tables_read.txt
grep -h 'genome/iso1/iso1.genome_evidence.summary.json' logs/check.report010.txt | tee -a logs/check.tables_read.txt
if [ "$(grep -c ': OK$' logs/check.tables_read.txt)" -ne 5 ]; then
    echo "not all five tables of the reports were checked" >&2
    exit 1
fi
ls -l $TX_BAM $E $ROWS $PLACES $W10/bam/transcripts.bam $W10/evidence/iso1/iso1.junction_evidence.tsv $W10/genome/iso1/iso1.genome_evidence.tsv \
    $W10/genome/iso1/iso1.genome_intron_support.tsv $W10/genome/iso1/iso1.genome_support.tsv > logs/inputs.ls.txt
}

step_A() {
code=0
/usr/bin/time -v -o logs/A.samtools_view.time samtools view $TX_BAM | /usr/bin/time -v -o logs/A.records.time python $B/aligned_at_junction.py records \
    --evidence $E --out long/records.tsv 2> logs/A.records.txt || code=$?
said $code logs/A.records.txt
wc -l < long/records.tsv | tee logs/A.lines.txt
}

step_B() {
code=0
/usr/bin/time -v -o logs/B.compare.time \
python $B/aligned_at_junction.py compare --records long/records.tsv --rows $ROWS \
    --introns $REP9/genome/cli.w10/cli.w10.genome_intron_support.tsv \
    --junction-support $REP9/genome/cli.w10/cli.w10.genome_support.tsv \
    --classes $REP6/compare/probe50.junctions.tsv \
    --class-columns majority_in_run_003 still_called \
    --row-classes $PLACES --row-class-columns pattern \
    --out long/aligned 2> logs/B.compare.txt || code=$?
said $code logs/B.compare.txt
}

step_known_L() {
code=0
python $R/hpc/scripts/known_beforehand.py long long/aligned $REP11/all/probe50.summary.json logs/B.known_beforehand.tsv 2> logs/B.known_beforehand.txt || code=$?
cat logs/B.known_beforehand.tsv
said $code logs/B.known_beforehand.txt
}

step_C() {
code=0
/usr/bin/time -v -o logs/C.samtools_view.time samtools view $W10/bam/transcripts.bam | /usr/bin/time -v -o logs/C.records.time python $B/aligned_at_junction.py records \
    --evidence $W10/evidence/iso1/iso1.junction_evidence.tsv --out short/records.tsv 2> logs/C.records.txt || code=$?
said $code logs/C.records.txt
wc -l < short/records.tsv | tee logs/C.lines.txt
}

step_D() {
code=0
/usr/bin/time -v -o logs/D.compare.time \
python $B/aligned_at_junction.py compare --records short/records.tsv \
    --rows $W10/genome/iso1/iso1.genome_evidence.tsv \
    --introns $W10/genome/iso1/iso1.genome_intron_support.tsv \
    --junction-support $W10/genome/iso1/iso1.genome_support.tsv \
    --out short/aligned 2> logs/D.compare.txt || code=$?
said $code logs/D.compare.txt
}

step_known_S() {
code=0
python $R/hpc/scripts/known_beforehand.py short short/aligned $REP10/genome/iso1/iso1.genome_evidence.summary.json logs/D.known_beforehand.tsv 2> logs/D.known_beforehand.txt || code=$?
cat logs/D.known_beforehand.tsv
said $code logs/D.known_beforehand.txt
}

step_left() {
set +x
for f in long/* short/*; do printf '%s\t%s\t%s\t%s\n' "$f" "$(stat -c %s $f)" "$(wc -l < $f)" "$(sha256sum $f | cut -d ' ' -f 1)"; done | tee logs/sizes_and_lines.tsv
{
printf 'path\tbytes\tlines\tsha256\n'
# the two records tables, and any table of part S that has 5 MB or more
awk -F '\t' -v dir="$R/work/" '$1 ~ /records\.tsv$/ || ($1 ~ /^short\// && $2 >= 5000000) {print dir $1 "\t" $2 "\t" $3 "\t" $4}' logs/sizes_and_lines.tsv
} > logs/left_on_cluster.tsv
cat logs/left_on_cluster.tsv
find . -type f -printf '%s\t%p\n' | sort -k2 > logs/files_of_the_run_directory.tsv
set -x
}

for step in $STEPS; do
    set +x; echo "===== step $step starts $(date -Is) ====="; SECONDS=0; set -x
    step_$step
    set +x; echo "step $step: $SECONDS seconds" | tee -a logs/main.seconds.${SLURM_JOB_ID:-none}.txt; set -x
done
(cd $C && git status --porcelain) > logs/main.checkout-status.${SLURM_JOB_ID:-none}.txt
set +x; date -Is; echo "MAIN_DONE steps: $STEPS"
