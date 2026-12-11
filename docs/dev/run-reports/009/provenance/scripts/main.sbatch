#!/bin/bash
#SBATCH --job-name=rd009_main
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run009/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run009/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run009/hpc/slurm/%x-%j.err
# Run specification 009: the checksum checks, then steps A to F in the order of the specification,
# in one script (step G is read from a table of step C). The commands of each step are those of
# the specification. A check that fails ends the script (set -e and the exit lines), and no later
# step runs.
# Added by the HPC agent, and nothing else:
#   - /usr/bin/time -v around every retrodetector, samtools, and python command, as the
#     specification asks
#   - the lines that say which step starts, and logs/ for the records of time and of the checks
#   - in steps A and D, the first lines that differ are saved before the script stops
#   - the tabulations of step C (window_tabulate.py, of the HPC agent)
#   - step "left": path, size, line count, and SHA-256 of each file that stays on the cluster
#   - STEPS, which names the steps to run (all of them by default), so that a step that has finished
#     need not run again if a later one has to be submitted again
set -euo pipefail
source /scratch/rranallo-benavidez/retrodetector-work/run009/hpc/scripts/common.sh
S=$C/docs/dev/run-specs/009
mkdir -p evidence windows genome compare panel
mkdir -p logs
STEPS=${STEPS:-"checks A B C D E F left"}
echo "threads $THREADS" > logs/main.threads.${SLURM_JOB_ID:-none}.txt
echo "STEPS=[$STEPS]"
which samtools retrodetector python; samtools --version | head -2; retrodetector --version; python --version

step_checks() {
# TX_BAM against the manifest of run report 001
(cd $R1 && grep -E '  results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/[^ ]*\.sorted\.bam$' $REP1/provenance/counts/merged_bams.sha256 \
    | sha256sum -c -) | tee logs/check.tx_bam.txt
# J and OLD_SUPPORT against not-copied.tsv of run report 003
for path in legacy.junctions.tsv replay/ont_run001/ont_run001.junction_support.tsv; do
    awk -F '\t' -v path="$path" '$1 == path {print $4 "  " path}' $REP3/not-copied.tsv
done > logs/not-copied.expected.sha256
(cd $R3 && sha256sum -c $OLDPWD/logs/not-copied.expected.sha256) | tee logs/check.run003_work.txt
# BASE, BASE_SUPPORT, and GENOME against left-on-cluster.tsv of run report 006
for path in $BASE $BASE_SUPPORT $GENOME; do
    awk -F '\t' -v path="$path" '$1 == path {print $4 "  " path}' $REP6/left-on-cluster.tsv
done > logs/left-on-cluster.expected.sha256
sha256sum -c logs/left-on-cluster.expected.sha256 | tee logs/check.run006_work.txt
if [ "$(cat logs/check.tx_bam.txt logs/check.run003_work.txt logs/check.run006_work.txt | grep -c ': OK$')" -ne 6 ] \
    || [ "$(cat logs/check.tx_bam.txt logs/check.run003_work.txt logs/check.run006_work.txt | wc -l)" -ne 6 ]; then
    echo "not all six files were checked" >&2
    exit 1
fi
# the files of the reports of runs 006 and 007 in the checkout
(cd $REP6 && sha256sum -c files.sha256) > logs/check.report006.txt
(cd $REP7 && sha256sum -c files.sha256) > logs/check.report007.txt
for n in 006 007; do
    listed=$(wc -l < $C/docs/dev/run-reports/$n/files.sha256)
    held=$(grep -c ': OK$' logs/check.report$n.txt)
    there=$(cd $C/docs/dev/run-reports/$n && find . -type f ! -name files.sha256 | wc -l)
    echo "report $n: $listed files listed, $held hold, $there files in the folder but files.sha256" | tee -a logs/check.reports.txt
    if [ "$listed" -ne "$held" ] || [ "$listed" -ne "$there" ]; then
        echo "the files of report $n are not those of its files.sha256" >&2
        exit 1
    fi
done
ls -l $TX_BAM $J $OLD_SUPPORT $BASE $BASE_SUPPORT $GENOME > logs/inputs.ls.txt
}

step_A() {
/usr/bin/time -v -o logs/A.samtools_view.time samtools view -h $TX_BAM \
    | /usr/bin/time -v -o logs/A.junction_evidence.time retrodetector junction-evidence \
    --junctions $J --outdir evidence --prefix w10
for pair in "junction_evidence $BASE" "junction_support $BASE_SUPPORT"; do
    set -- $pair
    if ! cmp evidence/w10/w10.$1.tsv $2; then
        diff evidence/w10/w10.$1.tsv $2 | head -20 > logs/A.$1.first_lines_that_differ.txt || true
        echo "evidence/w10/w10.$1.tsv is not that of run 006" >&2
        exit 1
    fi
    echo "evidence/w10/w10.$1.tsv is $2, byte for byte" | tee -a logs/A.comparison.txt
done
}

step_B() {
for W in 25 50 100; do
    /usr/bin/time -v -o logs/B.samtools_view.w$W.time samtools view -h $TX_BAM \
        | /usr/bin/time -v -o logs/B.junction_evidence.w$W.time retrodetector junction-evidence \
        --junctions $J --outdir evidence --prefix w$W --junction-overhang $W
done
wc -l evidence/w*/w*.junction_evidence.tsv evidence/w*/w*.junction_support.tsv | tee logs/B.lines.txt
}

step_C() {
/usr/bin/time -v -o logs/C.samtools_view.time samtools view -h $TX_BAM \
    | /usr/bin/time -v -o logs/C.window_records.time python $S/window_records.py \
    --evidence evidence/w10/w10.junction_evidence.tsv --out windows/records \
    --package 25=evidence/w25/w25.junction_evidence.tsv \
    --package 50=evidence/w50/w50.junction_evidence.tsv \
    --package 100=evidence/w100/w100.junction_evidence.tsv \
    --draw $REP6/review/draw.tsv
/usr/bin/time -v -o logs/C.window_tabulate.time python $R/hpc/scripts/window_tabulate.py \
    windows/records.rows.tsv windows/records.summary.tsv windows/records | tee logs/C.tabulate.txt
}

step_D() {
/usr/bin/time -v -o logs/D.genome_evidence.cli.w10.time \
retrodetector genome-evidence --junctions $J \
    --evidence evidence/w10/w10.junction_evidence.tsv \
    --sam $GENOME --outdir genome --prefix cli.w10 --probe 50
if ! cmp genome/cli.w10/cli.w10.genome_support.tsv $REP6/genome/ont_run001.probe50.genome_support.tsv; then
    diff genome/cli.w10/cli.w10.genome_support.tsv \
        $REP6/genome/ont_run001.probe50.genome_support.tsv > genome/cli.w10.differs.txt || true
    echo "the support table of the window of 10 is not that of run 006" >&2
    exit 1
fi
echo "genome/cli.w10/cli.w10.genome_support.tsv is $REP6/genome/ont_run001.probe50.genome_support.tsv, byte for byte" | tee logs/D.comparison.txt
for W in 25 50 100; do
    /usr/bin/time -v -o logs/D.genome_evidence.cli.w$W.time \
    retrodetector genome-evidence --junctions $J \
        --evidence evidence/w$W/w$W.junction_evidence.tsv \
        --sam $GENOME --outdir genome --prefix cli.w$W --probe 50
    /usr/bin/time -v -o logs/D.genome_evidence.span_only.w$W.time \
    retrodetector genome-evidence --junctions $J \
        --evidence windows/records.span_only.w$W.junction_evidence.tsv \
        --sam $GENOME --outdir genome --prefix span_only.w$W --probe 50 --max-insertions 10
done
find genome -type f | sort | xargs wc -l | tee logs/D.lines.txt
}

step_E() {
/usr/bin/time -v -o logs/E.by_window.time \
python $S/by_window.py --classes $REP6/compare/probe50.junctions.tsv --out compare/windows \
    --support cli:10=genome/cli.w10/cli.w10.genome_support.tsv \
              cli:25=genome/cli.w25/cli.w25.genome_support.tsv \
              cli:50=genome/cli.w50/cli.w50.genome_support.tsv \
              cli:100=genome/cli.w100/cli.w100.genome_support.tsv \
              span_only:25=genome/span_only.w25/span_only.w25.genome_support.tsv \
              span_only:50=genome/span_only.w50/span_only.w50.genome_support.tsv \
              span_only:100=genome/span_only.w100/span_only.w100.genome_support.tsv
}

step_F() {
/usr/bin/time -v -o logs/F.bai_panel_match.time \
python $T/bai_panel_match.py support evidence/w10/w10.junction_support.tsv $J panel/evidence.w10
/usr/bin/time -v -o logs/F.same_panel_result.time \
python $S/same_panel_result.py --published $REP7/panel/detector.run003 --made panel/evidence.w10 \
    --support-sha256 $(sha256sum evidence/w10/w10.junction_support.tsv | cut -d' ' -f1) \
    --out panel/evidence.w10.check.json
}

step_left() {
set +x
{
printf 'path\tbytes\tlines\tsha256\n'
for f in evidence/w10/w10.junction_evidence.tsv evidence/w25/w25.junction_evidence.tsv \
    evidence/w50/w50.junction_evidence.tsv evidence/w100/w100.junction_evidence.tsv \
    windows/records.rows.tsv \
    windows/records.span_only.w25.junction_evidence.tsv windows/records.span_only.w50.junction_evidence.tsv \
    windows/records.span_only.w100.junction_evidence.tsv \
    genome/cli.w10/cli.w10.genome_evidence.tsv genome/cli.w25/cli.w25.genome_evidence.tsv \
    genome/cli.w50/cli.w50.genome_evidence.tsv genome/cli.w100/cli.w100.genome_evidence.tsv \
    genome/span_only.w25/span_only.w25.genome_evidence.tsv genome/span_only.w50/span_only.w50.genome_evidence.tsv \
    genome/span_only.w100/span_only.w100.genome_evidence.tsv; do
    printf '%s\t%s\t%s\t%s\n' "$R/work/$f" "$(stat -c %s $f)" "$(wc -l < $f)" "$(sha256sum $f | cut -d ' ' -f 1)"
done
} > logs/left_on_cluster.tsv
cat logs/left_on_cluster.tsv
set -x
}

for step in $STEPS; do
    set +x; echo "===== step $step starts $(date -Is) ====="; SECONDS=0; set -x
    step_$step
    set +x; echo "step $step: $SECONDS seconds" | tee -a logs/main.seconds.${SLURM_JOB_ID:-none}.txt; set -x
done
(cd $C && git status --porcelain) > logs/main.checkout-status.${SLURM_JOB_ID:-none}.txt
set +x; date -Is; echo "MAIN_DONE steps: $STEPS"
