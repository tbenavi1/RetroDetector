#!/bin/bash
#SBATCH --job-name=rd011_main
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run011/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run011/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run011/hpc/slurm/%x-%j.err
# Run specification 011: the checksum checks of the inputs, then steps A to C in the order of the
# specification, in one script, on one core. The commands of each step are those of the
# specification. A command or a comparison that fails ends the script (set -e), and no later
# step runs.
# Added by the HPC agent, and nothing else:
#   - common.sh before the lines of the specification, since they need C
#   - /usr/bin/time -v around every python command, as the specification asks
#   - the lines that say which step starts, and logs/ for the records of time and of the checks
#   - when a cmp finds a difference, the first lines that differ are saved before the script stops
#   - step "left": path, size, line count, and SHA-256 of each file that stays on the cluster
#   - STEPS, which names the steps to run (all of them by default)
source /scratch/rranallo-benavidez/retrodetector-work/run011/hpc/scripts/common.sh
set -euo pipefail
B=$C/docs/dev/benchmarks
S=$C/docs/dev/run-specs
R3=$C/docs/dev/run-reports/003
R6=$C/docs/dev/run-reports/006
mkdir -p opposed readings all
mkdir -p logs
STEPS=${STEPS:-"checks A B C left"}
echo "threads $THREADS" > logs/main.threads.${SLURM_JOB_ID:-none}.txt
echo "STEPS=[$STEPS]"
which python; python --version

same() {  # made, published: stop with the first lines that differ
    if ! cmp $1 $2; then
        diff $1 $2 | head -40 > logs/$(basename $1).first_lines_that_differ.txt || true
        echo "$1 is not $2" >&2
        exit 1
    fi
    echo "$1 is $2, byte for byte" | tee -a logs/$3.comparison.txt
}

step_checks() {
for path in $J $T; do
    awk -F '\t' -v path="$path" '$1 == path {print $4 "  " path}' $REP5/left-on-cluster.tsv
done > logs/run005.expected.sha256
sha256sum -c logs/run005.expected.sha256 | tee logs/check.run005_work.txt
for path in $E $G $ALL; do
    awk -F '\t' -v path="$path" '$1 == path {print $4 "  " path}' $REP6/left-on-cluster.tsv
done > logs/run006.expected.sha256
sha256sum -c logs/run006.expected.sha256 | tee logs/check.run006_work.txt
if [ "$(cat logs/check.run005_work.txt logs/check.run006_work.txt | grep -c ': OK$')" -ne 5 ] \
    || [ "$(cat logs/check.run005_work.txt logs/check.run006_work.txt | wc -l)" -ne 5 ]; then
    echo "not all five files were checked" >&2
    exit 1
fi
wc -l < $ALL | tee logs/check.lines_of_ALL.txt
if [ "$(cat logs/check.lines_of_ALL.txt)" -ne 673273 ]; then
    echo "ALL does not have 673,273 lines" >&2
    exit 1
fi
# the tables of runs 003 and 006 in the checkout, against the files.sha256 of their reports
(cd $R3 && sha256sum -c files.sha256) > logs/check.report003.txt
(cd $R6 && sha256sum -c files.sha256) > logs/check.report006.txt
for n in 003 006; do
    listed=$(wc -l < $C/docs/dev/run-reports/$n/files.sha256)
    held=$(grep -c ': OK$' logs/check.report$n.txt)
    echo "report $n: $listed files listed, $held hold" | tee -a logs/check.reports.txt
    if [ "$listed" -ne "$held" ]; then
        echo "the files of report $n are not those of its files.sha256" >&2
        exit 1
    fi
done
ls -l $J $T $E $G $ALL > logs/inputs.ls.txt
}

step_A() {
/usr/bin/time -v -o logs/A.reading_places.time \
python $B/reading_places.py --rows $R6/reads/probe50.opposed.tsv \
    --junctions $J --transcripts $T --calls $R6/compare/probe50.junctions.tsv \
    --out opposed/probe50
for end in rows.tsv introns.tsv summary.json; do
    same opposed/probe50.$end $B/opposed_readings/probe50.$end A
done
}

step_B() {
/usr/bin/time -v -o logs/B.read_by_read.time \
python $S/006/read_by_read.py $R3/introns/ont_run001.junctions.tsv $E $G $ALL \
    readings/probe50 --all-readings
for end in junctions.tsv cross.tsv opposed.tsv for_review.tsv summary.json; do
    same readings/probe50.$end $R6/reads/probe50.$end B
done
/usr/bin/time -v -o logs/B.readings_check.time \
python $S/011/readings_check.py --readings readings/probe50.readings.tsv \
    --opposed $R6/reads/probe50.opposed.tsv --summary $R6/reads/probe50.summary.json \
    --out readings/check.json
/usr/bin/time -v -o logs/B.reading_places.time \
python $B/reading_places.py --rows readings/probe50.readings.tsv \
    --junctions $J --transcripts $T --calls $R6/compare/probe50.junctions.tsv \
    --group-by reading,examined,class_in_run_003 --out readings/places
}

step_C() {
/usr/bin/time -v -o logs/C.reading_places.time \
python $B/reading_places.py --rows $ALL \
    --junctions $J --transcripts $T --calls $R6/compare/probe50.junctions.tsv \
    --out all/probe50
}

step_left() {
set +x
{
printf 'path\tbytes\tlines\tsha256\n'
for f in readings/probe50.readings.tsv readings/places.rows.tsv all/probe50.rows.tsv; do
    printf '%s\t%s\t%s\t%s\n' "$R/work/$f" "$(stat -c %s $f)" "$(wc -l < $f)" "$(sha256sum $f | cut -d ' ' -f 1)"
done
} > logs/left_on_cluster.tsv
cat logs/left_on_cluster.tsv
find . -type f -printf '%s\t%p\n' | sort -k2 > logs/files_of_the_run_directory.tsv
for f in opposed/* readings/* all/*; do printf '%s\t%s\t%s\n' "$f" "$(stat -c %s $f)" "$(wc -l < $f)"; done | tee logs/sizes_and_lines.tsv
set -x
}

for step in $STEPS; do
    set +x; echo "===== step $step starts $(date -Is) ====="; SECONDS=0; set -x
    step_$step
    set +x; echo "step $step: $SECONDS seconds" | tee -a logs/main.seconds.${SLURM_JOB_ID:-none}.txt; set -x
done
(cd $C && git status --porcelain) > logs/main.checkout-status.${SLURM_JOB_ID:-none}.txt
set +x; date -Is; echo "MAIN_DONE steps: $STEPS"
