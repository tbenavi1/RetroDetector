#!/bin/bash
#SBATCH --job-name=rd008_refetch_ranges_rest
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run008/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%j.err
# Run specification 008: the byte ranges of SRR835228_2.fastq.gz that job FIRST_JOB
# (refetch_ranges.sbatch) gave up on. The archive accepted six of its eight connections and
# refused the other two a hundred times each, so ranges 1 and 3 have no byte.
#
# This job touches a range only if the first job has recorded 100 attempts for it and the range
# is not complete: a range that the first job is still fetching is left alone. It waits until
# WAIT_FOR ranges of the first job are complete, so that the archive has connections free, and
# then asks for each such range in PARTS byte ranges at the same time, from the same location,
# with the same options of curl. The parts are put together into the range in their order, and
# the range gets its name in one step (mv).
#
# It then waits until the first job has ended. If that job did not put the file together, this
# job does, by the same lines: every range must have its bytes first. It fetches and puts
# together, and does nothing else: the archive command decides whether the file is the archive's.
set -euo pipefail
source /scratch/rranallo-benavidez/retrodetector-work/run008/hpc/scripts/common.sh
run=$REFETCH_RUN
FIRST_JOB=$FIRST_JOB
PARTS=${PARTS:-2}
WAIT_FOR=${WAIT_FOR:-4}
L=logs/refetch-ranges

size_of() { stat -c %s "$1" 2>/dev/null || echo 0; }

fetch_part() {  # location, file to write, label, first byte, last byte, first scheme, attempts file, error file
    local location=$1 out=$2 label=$3 first=$4 last=$5 scheme=$6 attempts=$7 errors=$8
    local piece=$2.piece want=$(($5 - $4 + 1)) attempt=0 code=0 http=0 have=0 got=0 from=0
    : > $out
    while [ $attempt -lt 300 ]; do
        have=$(size_of $out)
        if [ "$have" = "$want" ]; then break; fi
        attempt=$((attempt + 1))
        from=$((first + have))
        : > $piece
        code=0
        http=$(curl -sS --fail -r $from-$last --connect-timeout 120 --speed-limit 1000 --speed-time 300 -o $piece -w '%{http_code}' "$scheme://$location" \
            2>> $errors) || code=$?
        got=$(size_of $piece)
        # a piece counts only if it is an answer to the range: 206 over HTTPS, and never more bytes than were asked for
        if [ $scheme = https ] && [ "$http" != "206" ]; then got=0; fi
        if [ "$got" -gt $((want - have)) ]; then got=0; fi
        if [ "$got" -gt 0 ]; then cat $piece >> $out; fi
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $label $attempt $scheme $code $http $from $got "$(size_of $out)" $(date -Is) >> $attempts
        if [ $code -ne 0 ] || [ "$got" = "0" ]; then
            if [ $scheme = https ]; then scheme=ftp; else scheme=https; fi
            sleep 20
        fi
    done
    : > $piece
}

while IFS=$'\t' read -r location size; do
    name=${location##*/}
    if [ ! -s $L/$name.ranges.tsv ]; then continue; fi   # a file that the first job did not fetch
    ranges=$(tail -n +2 $L/$name.ranges.tsv | wc -l)
    # wait for free connections: WAIT_FOR ranges of the first job complete, or the first job ended
    while :; do
        complete=0
        while IFS=$'\t' read -r k first last bytes; do
            if [ "$k" != range ] && [ "$(size_of fetch-ranges/$name.range.$k)" = "$bytes" ]; then complete=$((complete + 1)); fi
        done < $L/$name.ranges.tsv
        state=$(sacct -X -n -P -j $FIRST_JOB --format=State | head -1)
        echo "$(date -Is) complete ranges: $complete of $ranges; first job: $state"
        if [ $complete -ge $WAIT_FOR ] || [ "$state" != RUNNING ]; then break; fi
        sleep 60
    done
    printf 'part\tattempt\tscheme\tcurl_exit\tresponse_code\tfrom_byte\tbytes_added\tbytes_of_the_part\ttime\n' > $L/$name.attempts.rest.tsv
    printf 'range\tpart\tfirst_byte\tlast_byte\tbytes\n' > $L/$name.parts.tsv
    todo=""
    while IFS=$'\t' read -r k first last bytes; do
        if [ "$k" = range ]; then continue; fi
        have=$(size_of fetch-ranges/$name.range.$k)
        tried=$(awk -F '\t' -v k=$k 'NR > 1 && $2 == k' $L/$name.attempts.tsv | wc -l)
        if [ "$have" = "$bytes" ] || [ "$tried" -lt 100 ]; then continue; fi
        todo="$todo $k"
        from=$((first + have)); left=$((last - from + 1)); step=$(( (left + PARTS - 1) / PARTS ))
        for j in $(seq 0 $((PARTS - 1))); do
            a=$((from + j * step)); b=$((from + (j + 1) * step - 1))
            if [ $b -gt $last ]; then b=$last; fi
            printf '%s\t%s\t%s\t%s\t%s\n' $k $j $a $b $((b - a + 1)) >> $L/$name.parts.tsv
            if [ $((j % 2)) -eq 0 ]; then scheme=https; else scheme=ftp; fi
            fetch_part "$location" fetch-ranges/$name.range.$k.part.$j $k.$j $a $b $scheme $L/$name.attempts.rest.tsv $L/$name.range.$k.rest.err &
        done
    done < $L/$name.ranges.tsv
    wait
    echo "ranges of this job:$todo"
    # a range gets its parts only if every part has its bytes
    while IFS=$'\t' read -r k j a b bytes; do
        if [ "$k" = range ]; then continue; fi
        if [ "$(size_of fetch-ranges/$name.range.$k.part.$j)" != "$bytes" ]; then
            echo "part $j of range $k of $name has $(size_of fetch-ranges/$name.range.$k.part.$j) of $bytes bytes" >&2
            exit 1
        fi
    done < $L/$name.parts.tsv
    for k in $todo; do
        { cat fetch-ranges/$name.range.$k; for j in $(seq 0 $((PARTS - 1))); do cat fetch-ranges/$name.range.$k.part.$j; done; } > fetch-ranges/$name.range.$k.joined
        mv fetch-ranges/$name.range.$k.joined fetch-ranges/$name.range.$k
    done
    # the first job puts the file together if it finds every range complete when its own ranges end
    while [ "$(sacct -X -n -P -j $FIRST_JOB --format=State | head -1)" = RUNNING ]; do sleep 30; done
    sleep 20
    if [ -e fastq/$name ]; then
        echo "the first job put $name together"
        continue
    fi
    if [ -e fastq/$name.part ]; then
        echo "a part of $name is there, which the first job left: it is not touched" >&2
        exit 1
    fi
    while IFS=$'\t' read -r k first last bytes; do
        if [ "$k" = range ]; then continue; fi
        if [ "$(size_of fetch-ranges/$name.range.$k)" != "$bytes" ]; then
            echo "range $k of $name has $(size_of fetch-ranges/$name.range.$k) of $bytes bytes" >&2
            exit 1
        fi
    done < $L/$name.ranges.tsv
    for k in $(seq 0 $((ranges - 1))); do cat fetch-ranges/$name.range.$k; done > fastq/$name.part
    have=$(size_of fastq/$name.part)
    if [ "$have" != "$size" ]; then
        echo "$name.part has $have of $size bytes" >&2
        exit 1
    fi
    mv fastq/$name.part fastq/$name
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' $run $name "$(($(wc -l < $L/$name.attempts.rest.tsv) - 1))" "$have" "$size" $(date -Is) > $L/$name.rest.line
done < $L/$run.listed.txt
ls -l fastq/${run}* fetch-ranges || true
set +x; date -Is; echo "REFETCH_RANGES_REST_DONE $run"
