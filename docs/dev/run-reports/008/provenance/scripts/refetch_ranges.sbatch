#!/bin/bash
#SBATCH --job-name=rd008_refetch_ranges
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run008/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%j.err
# Run specification 008: SRR835228_2.fastq.gz is fetched again, from its first byte. Decided by
# Rhyker on 11 December 2026, who also asked for a faster way if there is one. The correction had
# put the file together from a part of the first pass and two more transfers: it had the bytes of
# the archive's table and another MD5. That file was set aside before this job, under set-aside/,
# and is kept.
#
# The faster way: the same file of the same archive (the location of archive/RUN.tsv, and no other
# source) is asked for in SEGMENTS byte ranges at the same time, each range in a connection of its
# own, and the ranges are put together in their order. A transfer of today ran at about 0.4 MB/s
# for a connection. Within a range a transfer that is closed goes on from the next byte that is
# missing, tries HTTPS and FTP in turn, up to 100 times. Nothing of the file that was set aside
# is used.
#
# For the run named in REFETCH_RUN: a file of the run that is there is not fetched. This job
# fetches and does nothing else. Whether the file is the archive's is decided by the archive
# command of the specification alone (its MD5), which refetch_verify.sbatch runs after this job.
# The ranges are kept under fetch-ranges/, so that they can be compared if the MD5 differs.
set -euo pipefail
mkdir -p archive fastq status mates logs
source /scratch/rranallo-benavidez/retrodetector-work/run008/hpc/scripts/common.sh
RUNS=$(tail -n +2 $T/runs.tsv | cut -f2)
if [ "$(echo $RUNS | wc -w)" -ne 12 ]; then
    echo "RUNS is not twelve accessions: $RUNS" >&2
    exit 1
fi
run=$REFETCH_RUN
case " $(echo $RUNS) " in *" $run "*) ;; *) echo "$run is not a run of runs.tsv" >&2; exit 1 ;; esac
SEGMENTS=${SEGMENTS:-8}
L=logs/refetch-ranges
mkdir $L fetch-ranges

python - $run > $L/$run.listed.txt <<'EOF2'
import csv, sys
rows = list(csv.DictReader(open(f"archive/{sys.argv[1]}.tsv", newline=""), delimiter="\t"))
files = [x for x in rows[0]["fastq_ftp"].split(";") if x]
sizes = [x for x in rows[0]["fastq_bytes"].split(";") if x]
for location, size in zip(files, sizes, strict=True):
    print(location, size, sep="\t")
EOF2

size_of() { stat -c %s "$1" 2>/dev/null || echo 0; }

fetch_range() {  # location, name, number of the range, first byte, last byte, first scheme
    local location=$1 name=$2 k=$3 first=$4 last=$5 scheme=$6
    local out=fetch-ranges/$name.range.$k piece=fetch-ranges/$name.range.$k.piece want=$(($5 - $4 + 1))
    local attempt=0 code=0 http=0 have=0 got=0 from=0
    : > $out
    while [ $attempt -lt 100 ]; do
        have=$(size_of $out)
        if [ "$have" = "$want" ]; then break; fi
        attempt=$((attempt + 1))
        from=$((first + have))
        : > $piece
        code=0
        http=$(curl -sS --fail -r $from-$last --connect-timeout 120 --speed-limit 1000 --speed-time 300 -o $piece -w '%{http_code}' "$scheme://$location" \
            2>> $L/$name.range.$k.err) || code=$?
        got=$(size_of $piece)
        # a piece counts only if it is an answer to the range: 206 over HTTPS, and never more bytes than were asked for
        if [ $scheme = https ] && [ "$http" != "206" ]; then got=0; fi
        if [ "$got" -gt $((want - have)) ]; then got=0; fi
        if [ "$got" -gt 0 ]; then cat $piece >> $out; fi
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $name $k $attempt $scheme $code $http $from $got "$(size_of $out)" $(date -Is) >> $L/$name.attempts.tsv
        if [ $code -ne 0 ] || [ "$got" = "0" ]; then
            if [ $scheme = https ]; then scheme=ftp; else scheme=https; fi
            sleep 20
        fi
    done
    : > $piece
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
    started=$(date +%s)
    printf 'name\trange\tattempt\tscheme\tcurl_exit\tresponse_code\tfrom_byte\tbytes_added\tbytes_of_the_range\ttime\n' > $L/$name.attempts.tsv
    printf 'range\tfirst_byte\tlast_byte\tbytes\n' > $L/$name.ranges.tsv
    step=$(( (size + SEGMENTS - 1) / SEGMENTS ))
    for k in $(seq 0 $((SEGMENTS - 1))); do
        first=$((k * step)); last=$(( (k + 1) * step - 1 ))
        if [ $last -ge $size ]; then last=$((size - 1)); fi
        printf '%s\t%s\t%s\t%s\n' $k $first $last $((last - first + 1)) >> $L/$name.ranges.tsv
        if [ $((k % 2)) -eq 0 ]; then scheme=https; else scheme=ftp; fi
        fetch_range "$location" $name $k $first $last $scheme &
    done
    wait
    # every range must have its bytes before anything is put together
    complete=yes
    while IFS=$'\t' read -r k first last bytes; do
        if [ "$k" = range ]; then continue; fi
        if [ "$(size_of fetch-ranges/$name.range.$k)" != "$bytes" ]; then
            echo "range $k of $name has $(size_of fetch-ranges/$name.range.$k) of $bytes bytes" >&2
            complete=no
        fi
    done < $L/$name.ranges.tsv
    have=0
    if [ $complete = yes ]; then
        for k in $(seq 0 $((SEGMENTS - 1))); do cat fetch-ranges/$name.range.$k; done > fastq/$name.part
        have=$(size_of fastq/$name.part)
        if [ "$have" = "$size" ]; then mv fastq/$name.part fastq/$name; fi
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $run $name "$(($(wc -l < $L/$name.attempts.tsv) - 1))" "$have" "$size" $(($(date +%s) - started)) $(date -Is) > $L/$name.line
done < $L/$run.listed.txt
cat $L/${run}_*.line 2>/dev/null || true
ls -l fastq/${run}* fetch-ranges || true
if ! ls fastq/${run}_2.fastq.gz > /dev/null 2>&1; then
    echo "the file is not complete" >&2
    exit 1
fi
set +x; date -Is; echo "REFETCH_RANGES_DONE $run"
