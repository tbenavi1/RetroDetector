#!/bin/bash
#SBATCH --job-name=rd003_abcdf
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run003/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run003/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run003/hpc/slurm/%x-%j.err
set -euo pipefail
mkdir -p replay compare reach introns presets
# Run specification 003, steps A, B, C, D on the run 001 alignments, and step F.
source /scratch/rranallo-benavidez/retrodetector-work/run003/hpc/scripts/common.sh
# A
T A.legacy_junction_table python $S/legacy_junction_table.py $LEGACY_JUNCTIONS $LEGACY_INTRONS > legacy.junctions.tsv
# B
chain ont_run001 "$TX_BAM"
T B.ont_run001.compare_with_legacy python $S/compare_with_legacy.py $LEGACY_SPANNED \
    replay/ont_run001/ont_run001.junction_evidence.tsv compare/ont_run001
# C and D
reach_and_introns ont_run001 "$TX_BAM"
# F
T F.load_junctions python -c "
from retrodetector.junction_evidence import load_junctions
table = load_junctions('$GENCODE_JUNCTIONS')
print(len(table), sum(len(t.junctions) for t in table.values()))
"
echo ABCDF_DONE
