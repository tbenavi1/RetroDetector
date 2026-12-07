#!/bin/bash
#SBATCH --job-name=rd002_analyze
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run002/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run002/hpc/slurm/%x-%j.err
# Run specification 002: cross-run checks (steps 3, 4, 6, 7). Read-only on run 001's introns table.
set -euo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run002
LEGACY=/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/results/Transcriptome/ncbi_dmel/ncbi_dmel.transcriptome.introns.tsv
ls "$(dirname "$LEGACY")" >/dev/null 2>&1 || true
/usr/bin/time -v "$R/env/bin/python" "$R/hpc/scripts/analyze.py" "$R/work" "$R/work/analysis" "$LEGACY"
ls -l "$R/work/analysis" | head -80
echo ANALYZE_DONE
