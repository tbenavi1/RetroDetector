#!/bin/bash
#SBATCH --job-name=rd004_GH
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=1-00:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run004/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run004/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run004/hpc/slurm/%x-%j.err
# Run specification 004: step F (second command, if both settings ran), step G, and step H.
# BOTH_SETTINGS=yes or no is given on the sbatch command line.
set -euo pipefail
mkdir -p fa ann pilot aln rows summary places flanks alleles panel logs
ASSEMBLIES="ref iso1 a4 a4old"
J=ann/fly/fly.junctions.tsv
TX=ann/fly/fly.multiexon.fa
source /scratch/rranallo-benavidez/retrodetector-work/run004/hpc/scripts/common.sh
echo "THREADS=$THREADS" > logs/stepG.threads.txt
if [ "${BOTH_SETTINGS:?}" = yes ]; then
    for a in $ASSEMBLIES; do
        python $S/compare_places.py places/k11_w3.$a.places.tsv places/k9_w3.$a.places.tsv \
            places/k11_w3_vs_k9_w3.$a
    done
fi
# step G
SECONDS=0
name=k11_w3
for a in $ASSEMBLIES; do
    for b in $ASSEMBLIES; do
        minimap2 -a --eqx -x asm20 -s 100 -P -t $THREADS fa/$b.fa places/$name.$a.flanks.fa \
            > flanks/$a.on_$b.sam
    done
done
echo "step G alignments: $SECONDS seconds" | tee logs/stepG.seconds.txt
for a in $ASSEMBLIES; do
    for b in $ASSEMBLIES; do
        if [ $a = $b ]; then continue; fi
        annotation=""
        if [ $b = ref ]; then annotation="--annotation $J"; fi
        python $T/locus_alleles.py compare places/$name.$a.places.tsv alleles/$a.at_$b \
            --own-sam flanks/$a.on_$a.sam --other-sam flanks/$a.on_$b.sam \
            --source-assembly fa/$a.fa --other-assembly fa/$b.fa \
            --other-junctions rows/$name.$b.junctions.tsv \
            --other-places places/$name.$b.places.tsv $annotation
    done
done
echo "step G as a whole: $SECONDS seconds" | tee -a logs/stepG.seconds.txt
# step H
python $S/panel.py choose alleles/a4.at_ref.alleles.tsv alleles/a4.at_iso1.alleles.tsv panel/a4
sha256sum panel/a4.panel.tsv | tee logs/stepH.panel.sha256.txt
date -Is | tee logs/stepH.panel.chosen_at.txt
python $S/panel.py report panel/a4.panel.tsv alleles/a4.at_a4old.alleles.tsv panel/a4
set +x; date -Is; echo GH_DONE
