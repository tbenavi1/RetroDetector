#!/bin/bash
#SBATCH --job-name=rd003_presets
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run003/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run003/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run003/hpc/slurm/%x-%j.err
set -euo pipefail
mkdir -p replay compare reach introns presets
# Run specification 003, step E: compare the two presets. Then record sizes and the state of the run 001 tree.
source /scratch/rranallo-benavidez/retrodetector-work/run003/hpc/scripts/common.sh
T E.compare_presets python $S/compare_presets.py reach/ont_eqx.junctions.tsv reach/hifi_eqx.junctions.tsv \
    presets/ont_vs_hifi --names ont_eqx hifi_eqx --final $FINAL
V=$R/hpc/run/final; mkdir -p $V
find $R1/results $R1/Downloads $R1/logs -type f -printf '%s\t%T@\t%p\n' | sort -t$'\t' -k3,3 > $V/run001-tree.after.tsv
cmp $R/hpc/run/setup/run001-tree.before.tsv $V/run001-tree.after.tsv && echo "run 001 tree: same files, sizes and modification times as before" | tee $V/run001-tree.check.txt
git -C $R1 status --porcelain --untracked-files=no > $V/run001-git-status.txt; wc -c $V/run001-git-status.txt
find $R/work -type f -printf '%s\t%p\n' | sort -t$'\t' -k2,2 > $V/work-files.sizes.tsv
du -sb $R/work $R/env $R/tools > $V/dir-sizes.tsv
echo PRESETS_DONE
