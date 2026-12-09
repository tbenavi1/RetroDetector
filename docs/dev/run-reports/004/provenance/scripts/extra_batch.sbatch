#!/bin/bash
#SBATCH --job-name=rd004_extraK
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run004/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run004/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run004/hpc/slurm/%x-%j.err
# Run 004, an extra check that is NOT in the specification: does a smaller batch (-K) lower the memory of the
# k13_w5 alignment on Release 6, and does the junction table stay the same? Written by the HPC agent after the
# user asked for a setting that runs in under 8 GB. Writes under extra/ only. No option of the two scripts changes.
set -euo pipefail
mkdir -p fa ann pilot aln rows summary places flanks alleles panel logs
ASSEMBLIES="ref iso1 a4 a4old"
J=ann/fly/fly.junctions.tsv
TX=ann/fly/fly.multiexon.fa
source /scratch/rranallo-benavidez/retrodetector-work/run004/hpc/scripts/common.sh
mkdir -p extra
echo "THREADS=$THREADS" > extra/threads.txt
for batch in 20M 2M; do
    name=k13_w5_K$batch
    /usr/bin/time -v -o extra/$name.ref.minimap2.time \
        minimap2 -a -x splice -k 13 -w 5 --eqx -P -t $THREADS -K $batch fa/ref.fa $TX \
        | samtools view -b -o extra/$name.ref.bam -
    samtools view -h extra/$name.ref.bam \
        | /usr/bin/time -v -o extra/$name.ref.junctions.time \
            python $T/assembly_junctions.py $J extra/$name.ref --annotated-assembly
    if cmp -s extra/$name.ref.junctions.tsv rows/k13_w5.ref.junctions.tsv; then
        echo "$name junction table same as rows/k13_w5.ref.junctions.tsv"
    else
        echo "$name junction table DIFFERS from rows/k13_w5.ref.junctions.tsv"
    fi | tee extra/$name.ref.comparison.txt
    printf '%s\t%s\t%s\n' $name "$(samtools view -c extra/$name.ref.bam)" "$(($(wc -l < extra/$name.ref.junctions.tsv) - 1))" > extra/$name.ref.counts.tsv
done
set +x; date -Is; echo EXTRA_DONE
