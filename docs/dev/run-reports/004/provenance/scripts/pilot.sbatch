#!/bin/bash
#SBATCH --job-name=rd004_pilot
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=08:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run004/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run004/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run004/hpc/slurm/%x-%j.err
# Run specification 004, step C: a pilot of four seed settings on every hundredth transcript.
set -euo pipefail
mkdir -p fa ann pilot aln rows summary places flanks alleles panel logs
ASSEMBLIES="ref iso1 a4 a4old"
J=ann/fly/fly.junctions.tsv
TX=ann/fly/fly.multiexon.fa
source /scratch/rranallo-benavidez/retrodetector-work/run004/hpc/scripts/common.sh
echo "THREADS=$THREADS" | tee logs/pilot.threads.txt
awk '/^>/{n++} n%100==1' $TX > pilot/tx.fa
grep -c '>' pilot/tx.fa
for seeds in "15 5" "13 5" "11 3" "9 3"; do
    set -- $seeds
    name=k$1_w$2
    /usr/bin/time -v -o logs/pilot.$name.minimap2.time \
        minimap2 -a -x splice -k $1 -w $2 --eqx -P -t $THREADS fa/ref.fa pilot/tx.fa \
        | samtools view -b -o pilot/$name.bam -
    samtools view -h pilot/$name.bam \
        | /usr/bin/time -v -o logs/pilot.$name.junctions.time \
            python $T/assembly_junctions.py $J pilot/rows.$name --annotated-assembly
    python $S/junction_table_summary.py $J pilot/rows.$name.junctions.tsv pilot/summary.$name
done
# measurements for the report (not part of the specification's commands)
bases() { awk '!/^>/{n+=length($0)} END{print n+0}' "$1"; }
{
    printf 'transcripts_all\t%s\n' "$(grep -c '>' $TX)"
    printf 'bases_all\t%s\n' "$(bases $TX)"
    printf 'transcripts_pilot\t%s\n' "$(grep -c '>' pilot/tx.fa)"
    printf 'bases_pilot\t%s\n' "$(bases pilot/tx.fa)"
} | tee logs/pilot.bases.tsv
printf 'setting\tbam_records\tbam_bytes\tjunction_rows\n' > logs/pilot.counts.tsv
for name in k15_w5 k13_w5 k11_w3 k9_w3; do
    printf '%s\t%s\t%s\t%s\n' $name "$(samtools view -c pilot/$name.bam)" "$(stat -c %s pilot/$name.bam)" \
        "$(($(wc -l < pilot/rows.$name.junctions.tsv) - 1))" >> logs/pilot.counts.tsv
done
cat logs/pilot.counts.tsv
set +x; date -Is; echo PILOT_DONE
