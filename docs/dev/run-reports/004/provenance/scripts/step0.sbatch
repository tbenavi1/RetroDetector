#!/bin/bash
#SBATCH --job-name=rd004_step0
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run004/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run004/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run004/hpc/slurm/%x-%j.err
# Run specification 004, step 0: tests, the five benchmark tables, and the check of a second copy of half a flank.
set -euo pipefail
mkdir -p fa ann pilot aln rows summary places flanks alleles panel logs
ASSEMBLIES="ref iso1 a4 a4old"
J=ann/fly/fly.junctions.tsv
TX=ann/fly/fly.multiexon.fa
source /scratch/rranallo-benavidez/retrodetector-work/run004/hpc/scripts/common.sh
which minimap2 samtools bwa python; minimap2 --version; python -c 'import mappy; print("mappy", mappy.__version__)'
(cd $C && RETRODETECTOR_REQUIRE_ALIGNERS=1 python -m pytest -q) 2>&1 | tee logs/step0.pytest.txt
mkdir -p step0
SECONDS=0
python $B/truth_alignment_settings.py --seeds 11 12 13 14 15 \
    --out step0/truth_alignment_settings.junctions.tsv
python $B/truth_alignment_settings.py --chosen-only --seeds $(seq 21 70) \
    --out step0/truth_alignment_settings.later_seeds.tsv
python $B/truth_alignment_settings.py --chosen-only --seeds $(seq 71 80) \
    --out step0/truth_alignment_settings.held_out_seeds.tsv
python $B/locus_matching.py --seeds 11 12 13 14 15 $(seq 21 40) $(seq 61 100) \
    --out step0/locus_matching.places.tsv
python $B/locus_matching.py --seeds $(seq 101 110) --out step0/locus_matching.held_out_seeds.tsv
echo "five tables: $SECONDS seconds" | tee logs/step0.tables.seconds.txt
for table in truth_alignment_settings.junctions truth_alignment_settings.later_seeds \
    truth_alignment_settings.held_out_seeds locus_matching.places locus_matching.held_out_seeds; do
    if cmp -s step0/$table.tsv $B/${table%%.*}/${table#*.}.tsv; then
        echo "$table same"
    else
        echo "$table DIFFERS"
    fi
done | tee step0/table_comparison.txt
python $S/flank_rival_check.py step0/flank_rival | tee step0/flank_rival_check.out.txt
(cd $C && git status --porcelain) > logs/step0.checkout-status.txt
set +x; date -Is; echo STEP0_DONE
