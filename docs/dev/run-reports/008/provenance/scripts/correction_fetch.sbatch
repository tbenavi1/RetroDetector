#!/bin/bash
#SBATCH --job-name=rd008_correction
#SBATCH --array=1-12%6
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=24:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run008/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%A_%a.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%A_%a.err
# Run specification 008: a correction for runs that were not verified. It was proposed in the
# partial report (commit 61ad68f) and not submitted then, since the specification allows one
# second fetch and no more. Rhyker decided on 11 December 2026 that it is submitted, for the four
# planned runs and for SRR018591. Before it was submitted, the most attempts for a file went
# from 40 to 200 and this comment was rewritten. Nothing else was changed from the proposed script.
#
# Task N is for the Nth run of runs.tsv, and does nothing unless that run is named in CORRECT
# (given at submission, for example: sbatch --export=ALL,CORRECT="SRR835228 SRR835242" ...).
# For such a run, each file that the archive lists and that is not there whole is fetched with
# a fetch that goes on from the part that is there (curl -C -), tries HTTPS and FTP in turn,
# and tries again up to 200 times. Then the archive command of the specification is run again
# for that run. The status that was there before is kept in logs/status-before-correction/.
# It fetches files and takes checksums. It aligns nothing and searches no read.
set -euo pipefail
mkdir -p archive fastq status mates logs
source /scratch/rranallo-benavidez/retrodetector-work/run008/hpc/scripts/common.sh
RUNS=$(tail -n +2 $T/runs.tsv | cut -f2)
if [ "$(echo $RUNS | wc -w)" -ne 12 ]; then
    echo "RUNS is not twelve accessions: $RUNS" >&2
    exit 1
fi
run=$(echo $RUNS | cut -d ' ' -f $SLURM_ARRAY_TASK_ID)
case " ${CORRECT:-} " in
    *" $run "*) echo "task $SLURM_ARRAY_TASK_ID: $run is to be corrected" ;;
    *) echo "task $SLURM_ARRAY_TASK_ID: $run is not named in CORRECT, nothing is done"; exit 0 ;;
esac
state=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["status"])' status/$run.json)
if [ "$state" = verified ]; then
    echo "$run is verified, nothing is done"
    exit 0
fi
mkdir -p logs/status-before-correction logs/correction
cp -n status/$run.json logs/status-before-correction/$run.json

python - $run > logs/correction/$run.listed.txt <<'EOF2'
import csv, sys
rows = list(csv.DictReader(open(f"archive/{sys.argv[1]}.tsv", newline=""), delimiter="\t"))
files = [x for x in rows[0]["fastq_ftp"].split(";") if x]
sizes = [x for x in rows[0]["fastq_bytes"].split(";") if x]
for location, size in zip(files, sizes, strict=True):
    print(location, size, sep="\t")
EOF2

fetch_file() {  # location, bytes of the archive
    local location=$1 size=$2 name=${1##*/} started=$(date +%s) attempt=0 code=0 scheme=https have=0
    : > logs/correction/$name.attempts.tsv
    while [ $attempt -lt 200 ]; do
        attempt=$((attempt + 1))
        have=$(stat -c %s fastq/$name.part 2>/dev/null || echo 0)
        if [ "$have" = "$size" ]; then break; fi
        code=0
        curl -sS --fail -C - --connect-timeout 120 --speed-limit 1000 --speed-time 300 -o fastq/$name.part "$scheme://$location" \
            2>> logs/correction/$name.err || code=$?
        printf '%s\t%s\t%s\t%s\t%s\t%s\n' $name $attempt $scheme $code "$(stat -c %s fastq/$name.part 2>/dev/null || echo 0)" $(date -Is) >> logs/correction/$name.attempts.tsv
        if [ $code -ne 0 ]; then
            if [ $scheme = https ]; then scheme=ftp; else scheme=https; fi
            sleep 30
        fi
    done
    have=$(stat -c %s fastq/$name.part 2>/dev/null || echo 0)
    if [ "$have" = "$size" ]; then
        mv fastq/$name.part fastq/$name
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $run $name $attempt "$have" "$size" $(($(date +%s) - started)) $(date -Is) > logs/correction/$name.line
}

while IFS=$'\t' read -r location size; do
    name=${location##*/}
    if [ -e fastq/$name ]; then
        echo "$name is there, not fetched"
        continue
    fi
    fetch_file "$location" "$size" &
done < logs/correction/$run.listed.txt
wait
cat logs/correction/${run}_*.line 2>/dev/null || true
ls -l fastq/${run}* || true

python $S/fastq_mates.py archive --run $run \
    --table archive/$run.tsv --fastq fastq --out status/$run.json 2> logs/correction/$run.archive.txt
cat logs/correction/$run.archive.txt
set +x; date -Is; echo "CORRECTION_DONE $run"
