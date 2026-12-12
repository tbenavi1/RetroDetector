#!/bin/bash
#SBATCH --job-name=rd008_refetch_verify
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run008/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%j.err
# Run specification 008: after refetch.sbatch and after the jobs of the correction have ended.
# For the run named in REFETCH_RUN:
#   1. the state after the correction (statuses, measurements, tables, logs) is copied to
#      after-correction/, before anything of it is changed
#   2. the archive command of the specification is run again for the run
#   3. the file that was set aside is compared with the new one, byte by byte, up to the first
#      byte that differs (cmp). Nothing is decompressed and no read is looked at.
set -euo pipefail
mkdir -p archive fastq status mates logs
source /scratch/rranallo-benavidez/retrodetector-work/run008/hpc/scripts/common.sh
RUNS=$(tail -n +2 $T/runs.tsv | cut -f2)
if [ "$(echo $RUNS | wc -w)" -ne 12 ]; then
    echo "RUNS is not twelve accessions: $RUNS" >&2
    exit 1
fi
run=$REFETCH_RUN
# RUNS holds one accession on a line, so it is put on one line before the name is looked for.
# The first submission of this script (job 41707254) looked for the name between spaces in the
# lines, did not find it, and ended here before it wrote anything.
case " $(echo $RUNS) " in *" $run "*) ;; *) echo "$run is not a run of runs.tsv" >&2; exit 1 ;; esac
# SNAPSHOT names the copy of the state before this job: after-correction for the first file that was
# fetched again (SRR835242_1), and after-first-refetch for the second (SRR835228_2).
SNAPSHOT=${SNAPSHOT:-after-correction}
mkdir $SNAPSHOT
cp -rp status mates logs preflight.runs.tsv preflight.lines.tsv $SNAPSHOT/

python $S/fastq_mates.py archive --run $run \
    --table archive/$run.tsv --fastq fastq --out status/$run.json 2> logs/refetch/$run.archive.txt
cat logs/refetch/$run.archive.txt

for old in set-aside/${run}_*.checksum_differs; do
    name=$(basename $old .checksum_differs)
    { stat -c '%s bytes: %n' fastq/$name $old; cmp fastq/$name $old || true; } > logs/refetch/$name.cmp.txt 2>&1
    cat logs/refetch/$name.cmp.txt
done
set +x; date -Is; echo "REFETCH_VERIFY_DONE $run"
