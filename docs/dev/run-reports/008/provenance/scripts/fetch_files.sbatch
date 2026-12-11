#!/bin/bash
#SBATCH --job-name=rd008_files
#SBATCH --array=1-12%6
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=24:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run008/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%A_%a.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%A_%a.err
# Run specification 008, step B, the files: one task for each run, six tasks at a time, and the
# files of a run at the same time. Task N fetches the files of the Nth run of runs.tsv.
# Written by the HPC agent after the first fetch job (fetch.sbatch) proved too slow on one
# connection: see the report, deviations. Step A is not run again: the twelve tables of archive/
# are those that the first job fetched.
# A file goes to NAME.part and gets its name when curl ends without an error. Each fetch writes
# one line to logs/fetch/RUN.tsv. A file that logs/fetch.first-job.tsv records as fetched
# without an error is not fetched again.
# It fetches files and nothing else: no checksum, no record is read here.
set -euo pipefail
mkdir -p archive fastq status mates logs
source /scratch/rranallo-benavidez/retrodetector-work/run008/hpc/scripts/common.sh
RUNS=$(tail -n +2 $T/runs.tsv | cut -f2)
if [ "$(echo $RUNS | wc -w)" -ne 12 ]; then
    echo "RUNS is not twelve accessions: $RUNS" >&2
    exit 1
fi
run=$(echo $RUNS | cut -d ' ' -f $SLURM_ARRAY_TASK_ID)
echo "task $SLURM_ARRAY_TASK_ID: $run"
mkdir -p logs/fetch
if [ ! -s archive/$run.tsv ]; then
    echo "$run: no table of the archive, nothing to fetch" | tee logs/fetch/$run.no_table.txt
    exit 0
fi
# which scheme this node reaches, asked of the directory above the runs and not of a file
SCHEME=none
if curl -sS --fail --max-time 120 -o /dev/null -I "https://ftp.sra.ebi.ac.uk/vol1/fastq/"; then
    SCHEME=https
elif curl -sS --fail --max-time 120 -o /dev/null -l "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/"; then
    SCHEME=ftp
fi
echo "$SCHEME" | tee logs/fetch/$run.scheme.txt

fetch_file() {  # location, pass
    local location=$1 pass=$2 name=${1##*/} started=$(date +%s) code=0 bytes=.
    curl -sS --fail --retry 3 --retry-delay 60 --connect-timeout 120 -o fastq/$name.part "$SCHEME://$location" \
        2> logs/fetch/$name.$pass.err || code=$?
    if [ $code -eq 0 ]; then
        mv fastq/$name.part fastq/$name
        bytes=$(stat -c %s fastq/$name)
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $run $name $pass "$SCHEME://$location" $code $bytes $(($(date +%s) - started)) $(date -Is) > logs/fetch/$name.$pass.line
}

python - $run > logs/fetch/$run.listed.txt <<'EOF2'
import csv, sys
rows = list(csv.DictReader(open(f"archive/{sys.argv[1]}.tsv", newline=""), delimiter="\t"))
if len(rows) == 1:
    files = [x for x in (rows[0].get("fastq_ftp") or "").split(";") if x]
    sums = [x for x in (rows[0].get("fastq_md5") or "").split(";") if x]
    if len(files) == len(sums):
        for location in files:
            print(location)
EOF2
cat logs/fetch/$run.listed.txt
while read -r location; do
    name=${location##*/}
    if [ -e logs/fetch.first-job.tsv ] && [ -e fastq/$name ] && awk -F'\t' -v n=$name '$2 == n && $5 == 0 {found = 1} END {exit !found}' logs/fetch.first-job.tsv; then
        echo "$name: fetched by the first job without an error, not fetched again"
        continue
    fi
    fetch_file "$location" first &
done < logs/fetch/$run.listed.txt
wait
cat logs/fetch/${run}_*.first.line > logs/fetch/$run.tsv 2>/dev/null || true
cat logs/fetch/$run.tsv
ls -l fastq/${run}* || true
set +x; date -Is; echo "FILES_DONE $run"
