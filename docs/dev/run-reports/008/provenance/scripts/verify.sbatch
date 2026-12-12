#!/bin/bash
#SBATCH --job-name=rd008_verify
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=12:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run008/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%j.err
# Run specification 008, step B, the checksums: the loop of the archive command, as the
# specification gives it, after the twelve tasks of fetch_files.sbatch. Then the second fetch of
# the specification ("once, and no more"): a run that is not verified gets each of its files that
# is missing or whose MD5 is not the archive's fetched once more, one after the other, and the
# archive command is run once more for that run. The first status is kept in logs/first-status/.
# A table that could not be fetched is asked for once more in the same pass.
# It takes checksums and counts the records of a third file where the archive lists one (the
# archive command does that). It aligns nothing and searches no read.
set -euo pipefail
mkdir -p archive fastq status mates logs
source /scratch/rranallo-benavidez/retrodetector-work/run008/hpc/scripts/common.sh
RUNS=$(tail -n +2 $T/runs.tsv | cut -f2)
if [ "$(echo $RUNS | wc -w)" -ne 12 ]; then
    echo "RUNS is not twelve accessions: $RUNS" >&2
    exit 1
fi
FIELDS="run_accession,sample_accession,experiment_accession,library_layout,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes"
(cd $C && git status --porcelain) | tee logs/verify.checkout-status.txt
# the lines of the fetches, in the order of runs.tsv
{
printf 'run\tfile\tpass\turl\tcurl_exit\tbytes\tseconds\tended_at\n'
if [ -e logs/fetch.first-job.tsv ]; then tail -n +2 logs/fetch.first-job.tsv | awk -F'\t' '$5 == 0'; fi
for run in $RUNS; do
    if [ -e logs/fetch/$run.tsv ]; then cat logs/fetch/$run.tsv; fi
done
} > logs/fetch.tsv
cat logs/fetch.tsv
ls -l fastq | tee logs/fastq.after_the_first_fetch.txt

for run in $RUNS; do
    python $S/fastq_mates.py archive --run $run \
        --table archive/$run.tsv --fastq fastq --out status/$run.json
done 2> logs/archive.txt
cat logs/archive.txt

# ---- a run that is not verified, once more and no more ----
SCHEME=none
if curl -sS --fail --max-time 120 -o /dev/null -I "https://ftp.sra.ebi.ac.uk/vol1/fastq/"; then
    SCHEME=https
elif curl -sS --fail --max-time 120 -o /dev/null -l "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/"; then
    SCHEME=ftp
fi
echo "$SCHEME" | tee logs/verify.scheme.txt
listed() {
python - "$1" <<'EOF2'
import csv, sys
rows = list(csv.DictReader(open(f"archive/{sys.argv[1]}.tsv", newline=""), delimiter="\t"))
if len(rows) == 1:
    files = [x for x in (rows[0].get("fastq_ftp") or "").split(";") if x]
    sums = [x for x in (rows[0].get("fastq_md5") or "").split(";") if x]
    if len(files) == len(sums):
        for location, md5 in zip(files, sums):
            print(location, md5, sep="\t")
EOF2
}
fetch_file() {  # run, location, pass
    local run=$1 location=$2 pass=$3 name=${2##*/} started=$(date +%s) code=0 bytes=.
    curl -sS --fail --retry 3 --retry-delay 60 --connect-timeout 120 -o fastq/$name.part "$SCHEME://$location" \
        2> logs/fetch/$name.$pass.err || code=$?
    if [ $code -eq 0 ]; then
        mv fastq/$name.part fastq/$name
        bytes=$(stat -c %s fastq/$name)
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $run $name $pass "$SCHEME://$location" $code $bytes $(($(date +%s) - started)) $(date -Is) >> logs/fetch.tsv
}
mkdir -p logs/first-status logs/fetch
: > logs/fetched_once_more.txt
for run in $RUNS; do
    state=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["status"])' status/$run.json)
    if [ "$state" = verified ]; then continue; fi
    cp status/$run.json logs/first-status/$run.json
    if [ ! -s archive/$run.tsv ]; then
        if curl -sS --fail -o archive/$run.tsv "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run&result=read_run&fields=$FIELDS"; then
            echo "$run: the table, fetched once more" >> logs/fetched_once_more.txt
        else
            rm -f archive/$run.tsv
            echo "$run: the table, asked for once more and not fetched" >> logs/fetched_once_more.txt
        fi
    fi
    if [ -s archive/$run.tsv ]; then
        while IFS=$'\t' read -r location md5; do
            name=${location##*/}
            if [ -e fastq/$name ] && [ "$(md5sum fastq/$name | cut -d ' ' -f 1)" = "$md5" ]; then continue; fi
            echo "$run: $name, fetched once more (first status $state)" >> logs/fetched_once_more.txt
            fetch_file $run "$location" second
        done < <(listed $run)
    fi
    python $S/fastq_mates.py archive --run $run \
        --table archive/$run.tsv --fastq fastq --out status/$run.json 2>> logs/archive.second.txt
done
cat logs/fetched_once_more.txt
if [ -e logs/archive.second.txt ]; then cat logs/archive.second.txt; fi
ls -l fastq | tee logs/fastq.after_step_B.txt
(cd $C && git status --porcelain) > logs/verify.checkout-status.after.txt
set +x; date -Is | tee logs/verify.ended_at.txt; echo "VERIFY_DONE"
