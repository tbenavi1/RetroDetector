#!/bin/bash
#SBATCH --job-name=rd001_dryrun
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/hpc/slurm/%x-%j.err
# Run specification 001, step 5 diagnosis. Repeats the dry run that collect.sbatch mistyped:
# there, "--rerun-triggers mtime all" made Snakemake read the target "all" as a trigger name.
set -uo pipefail
source /scratch/rranallo-benavidez/retrodetector-work/hpc/scripts/env_setup.sh
OUT=$WORK/hpc/run/dryrun-$SLURM_JOB_ID; mkdir -p "$OUT"
cd "$REPO"
echo "start: $(date -Is) host: $(hostname)"
snakemake --snakefile workflow/Snakefile --cores 1 --dry-run all --rerun-triggers mtime > "$OUT/dryrun.post.mtime-only.txt" 2>&1
echo "dry run with --rerun-triggers mtime exit: $?"; tail -6 "$OUT/dryrun.post.mtime-only.txt"
echo "tracked changes: [$(git status --porcelain --untracked-files=no)]"
echo "end: $(date -Is)"
