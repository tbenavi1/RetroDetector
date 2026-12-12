#!/bin/bash
#SBATCH --job-name=rd008_refetch
#SBATCH --array=1-12%6
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=24:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run008/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%A_%a.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%A_%a.err
# Run specification 008: a file whose checksum differed after the correction is fetched again,
# from its first byte. Decided by Rhyker on 11 December 2026 for SRR835242_1.fastq.gz, which the
# correction had put together from a part of the first pass and one more transfer: it had the
# bytes of the archive's table and another MD5. That file was set aside before this job, under
# set-aside/, and is kept.
#
# Task N is for the Nth run of runs.tsv and does nothing unless that run is named in CORRECT.
# A file of the run that is there is not fetched. A file that is not there is fetched from its
# first byte: the task stops if a part of it is there. Within this job a fetch goes on from its
# own part when a transfer is closed (curl -C -), tries HTTPS and FTP in turn, up to 200 times.
# This job fetches and does nothing else. The archive command is run by refetch_verify.sbatch,
# after the jobs of the correction have ended.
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
mkdir -p logs/refetch

python - $run > logs/refetch/$run.listed.txt <<'EOF2'
import csv, sys
rows = list(csv.DictReader(open(f"archive/{sys.argv[1]}.tsv", newline=""), delimiter="\t"))
files = [x for x in rows[0]["fastq_ftp"].split(";") if x]
sizes = [x for x in rows[0]["fastq_bytes"].split(";") if x]
for location, size in zip(files, sizes, strict=True):
    print(location, size, sep="\t")
EOF2

fetch_file() {  # location, bytes of the archive
    local location=$1 size=$2 name=${1##*/} started=$(date +%s) attempt=0 code=0 scheme=https have=0
    : > logs/refetch/$name.attempts.tsv
    while [ $attempt -lt 200 ]; do
        attempt=$((attempt + 1))
        have=$(stat -c %s fastq/$name.part 2>/dev/null || echo 0)
        if [ "$have" = "$size" ]; then break; fi
        code=0
        curl -sS --fail -C - --connect-timeout 120 --speed-limit 1000 --speed-time 300 -o fastq/$name.part "$scheme://$location" \
            2>> logs/refetch/$name.err || code=$?
        printf '%s\t%s\t%s\t%s\t%s\t%s\n' $name $attempt $scheme $code "$(stat -c %s fastq/$name.part 2>/dev/null || echo 0)" $(date -Is) >> logs/refetch/$name.attempts.tsv
        if [ $code -ne 0 ]; then
            if [ $scheme = https ]; then scheme=ftp; else scheme=https; fi
            sleep 30
        fi
    done
    have=$(stat -c %s fastq/$name.part 2>/dev/null || echo 0)
    if [ "$have" = "$size" ]; then
        mv fastq/$name.part fastq/$name
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $run $name $attempt "$have" "$size" $(($(date +%s) - started)) $(date -Is) > logs/refetch/$name.line
}

while IFS=$'\t' read -r location size; do
    name=${location##*/}
    if [ -e fastq/$name ]; then
        echo "$name is there, not fetched"
        continue
    fi
    if [ -e fastq/$name.part ]; then
        echo "a part of $name is there: this job fetches from the first byte only" >&2
        exit 1
    fi
    fetch_file "$location" "$size" &
done < logs/refetch/$run.listed.txt
wait
cat logs/refetch/${run}_*.line 2>/dev/null || true
ls -l fastq/${run}* || true

set +x; date -Is; echo "REFETCH_DONE $run"
