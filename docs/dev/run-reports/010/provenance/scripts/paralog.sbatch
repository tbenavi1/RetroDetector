#!/bin/bash
#SBATCH --job-name=rd010_paralog
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run010/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run010/hpc/slurm/%x-%A_%a.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run010/hpc/slurm/%x-%A_%a.err
# Run specification 010, step H: the paralog benchmark, made again. The specification says that
# each table is made on one core and that the three can run side by side: this is an array of
# three tasks, and task N runs the loop of the specification for the Nth of 150, 76, and 45.
# Added by the HPC agent: /usr/bin/time -v around the python command, and logs/.
set -euo pipefail
source /scratch/rranallo-benavidez/retrodetector-work/run010/hpc/scripts/common.sh
S=$C/docs/dev/run-specs/010
B=$C/docs/dev/benchmarks
mkdir -p index bam tags evidence genome compare benchmark
mkdir -p logs
LENGTHS=(150 76 45)
which bwa samtools python
for length in ${LENGTHS[$((SLURM_ARRAY_TASK_ID - 1))]}; do
    /usr/bin/time -v -o logs/H.paralog_places.$length.time \
    python $B/paralog_places.py --seeds 11 12 13 14 15 --read-lengths $length \
        --out benchmark/calls_$length.tsv
    if cmp <(tail -n +3 benchmark/calls_$length.tsv) <(tail -n +3 $B/paralog_places/calls_$length.tsv); then
        echo "calls_$length.tsv equals the committed table" | tee logs/H.comparison.$length.txt
    else
        echo "calls_$length.tsv differs from the committed table" >&2
        echo "calls_$length.tsv differs from the committed table" > logs/H.comparison.$length.txt
        diff <(tail -n +3 benchmark/calls_$length.tsv) <(tail -n +3 $B/paralog_places/calls_$length.tsv) \
            > benchmark/difference_$length.txt || true
    fi
    { sed -n 2p benchmark/calls_$length.tsv; sed -n 2p $B/paralog_places/calls_$length.tsv; } > logs/H.second_lines.$length.txt
done
(cd $C && git status --porcelain) > logs/paralog.checkout-status.$SLURM_ARRAY_TASK_ID.txt
set +x; date -Is; echo "PARALOG_DONE"
