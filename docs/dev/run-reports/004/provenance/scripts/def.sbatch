#!/bin/bash
#SBATCH --job-name=rd004_DEF
#SBATCH --cpus-per-task=32
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run004/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run004/hpc/slurm/%x-%A_%a.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run004/hpc/slurm/%x-%A_%a.err
# Run specification 004, steps D, E, and F (first command) for one seed setting and one assembly.
# One array task per line of hpc/run/def_tasks.tsv (k, w, assembly). The specification writes these steps as loops.
# Here each pass of the loops is one task, so that the assemblies run side by side. The commands are the same.
# Memory and time limit are given on the sbatch command line, from the pilot.
set -euo pipefail
mkdir -p fa ann pilot aln rows summary places flanks alleles panel logs
ASSEMBLIES="ref iso1 a4 a4old"
J=ann/fly/fly.junctions.tsv
TX=ann/fly/fly.multiexon.fa
source /scratch/rranallo-benavidez/retrodetector-work/run004/hpc/scripts/common.sh
set -- $(sed -n "${SLURM_ARRAY_TASK_ID}p" $R/hpc/run/def_tasks.tsv)
name=k$1_w$2
a=$3
echo "$name $a THREADS=$THREADS job=${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID} host=$(hostname)" > logs/$name.$a.threads.txt
# step D
/usr/bin/time -v -o logs/$name.$a.minimap2.time \
    minimap2 -a -x splice -k $1 -w $2 --eqx -P -t $THREADS ${MINIMAP2_BATCH:-} fa/$a.fa $TX \
    | samtools view -b -o aln/$name.$a.bam -
# step E
annotated=""
if [ $a = ref ]; then annotated="--annotated-assembly"; fi
samtools view -h aln/$name.$a.bam \
    | /usr/bin/time -v -o logs/$name.$a.junctions.time \
        python $T/assembly_junctions.py $J rows/$name.$a $annotated
python $S/junction_table_summary.py $J rows/$name.$a.junctions.tsv summary/$name.$a
# step F, first command
python $T/locus_alleles.py places rows/$name.$a.junctions.tsv fa/$a.fa \
    places/$name.$a --name $a
# measurements for the report (not part of the specification's commands)
printf '%s\t%s\t%s\t%s\t%s\n' $name $a "$(samtools view -c aln/$name.$a.bam)" "$(stat -c %s aln/$name.$a.bam)" \
    "$(($(wc -l < rows/$name.$a.junctions.tsv) - 1))" > logs/$name.$a.counts.tsv
set +x; date -Is; echo "DEF_DONE $name $a"
