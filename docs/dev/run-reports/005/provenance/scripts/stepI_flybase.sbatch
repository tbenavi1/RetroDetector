#!/bin/bash
#SBATCH --job-name=rd005_stepI_fb
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run005/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run005/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run005/hpc/slurm/%x-%j.err
# Run specification 005, step I once more for the library only: the canonical set of transposon
# sequences that FlyBase distributes, which the user downloaded by browser after the main job.
# The two commands are those of introns_of in the specification, with TE as the FlyBase file and
# the output under introns/flybase/, so that nothing of the main job is written over. The introns
# are the files the main job wrote. Nothing else of step I is run again.
set -euo pipefail
mkdir -p ann rows summary control places flanks alleles strata diagnosis recheck introns logs
ASSEMBLIES="ref iso1 a4 a4old"
SETTINGS="k11_w3 k13_w5"
J=ann/fly/fly.junctions.tsv
TX=ann/fly/fly.multiexon.fa
TE=${TE:-}
source /scratch/rranallo-benavidez/retrodetector-work/run005/hpc/scripts/common.sh
mkdir -p introns/flybase
zcat introns/flybase-source/transposon_sequence_set.fa.gz > introns/library.flybase.fa
if ! cmp introns/library.flybase.fa introns/bergman-source/transposon_sequence_set.fa; then
    echo "the FlyBase file is not the file of the repository" >&2
    exit 1
fi
echo "FlyBase file same as current/transposon_sequence_set.fa of bergmanlab/drosophila-transposons"
/usr/bin/python3 -I $R/hpc/scripts/flybase_records.py introns/library.flybase.fa \
    introns/bergman-source/transposon_sequence_set.gff \
    introns/bergman-source/D_mel_transposon_sequence_set.fa introns/flybase/library.records.tsv
TE=$R/work/introns/library.flybase.fa
for name in $SETTINGS run004; do
    prefix=introns/$name.a4.at_ref
    out=introns/flybase/$name.a4.at_ref
    minimap2 -c --eqx -x asm20 -P --no-end-flt -t $THREADS $TE $prefix.introns.fa \
        > $out.elements.paf
    python $S/paf_coverage.py $out.elements.paf $prefix.introns.fa $out.elements.tsv
done
(cd $C && git status --porcelain) > logs/stepI_flybase.checkout-status.txt
set +x; date -Is; echo STEPI_FLYBASE_DONE
