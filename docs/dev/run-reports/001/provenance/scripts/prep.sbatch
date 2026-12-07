#!/bin/bash
#SBATCH --job-name=rd001_prep
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/hpc/slurm/%x-%j.err
# Run specification 001, steps 2 and 3: record versions, dry run, and create the per-rule conda environments.
set -uo pipefail
source /scratch/rranallo-benavidez/retrodetector-work/hpc/scripts/env_setup.sh
OUT=$WORK/hpc/run/prep-$SLURM_JOB_ID; mkdir -p "$OUT"
cd "$REPO"
{
  echo "date: $(date -Is)"; echo "host: $(hostname)"; echo "kernel: $(uname -srm)"
  echo "os: $(. /etc/os-release; echo "$PRETTY_NAME")"
  echo "commit: $(git rev-parse HEAD)"; echo "tracked changes: [$(git status --porcelain --untracked-files=no)]"
  echo "snakemake: $(snakemake --version)"; echo "python: $(python --version 2>&1) ($(command -v python))"
  echo "conda: $(conda --version)"; echo "mamba: $(mamba --version 2>&1 | head -1)"
  echo "conda solver: $(conda config --show solver | tr -d '\n')"; echo "channel_priority: $(conda config --show channel_priority | tr -d '\n')"
  echo "slurm: $(sbatch --version)"; echo "locale: LANG=$LANG LC_ALL=${LC_ALL-unset}"; echo "PATH=$PATH"
  echo "sort: $(sort --version | head -1)"; echo "gunzip: $(gunzip --version | head -1)"; echo "bash: $BASH_VERSION"
} | tee "$OUT/versions.txt"
conda list -p "$SMK_ENV" --explicit > "$OUT/snakemake-env.explicit.txt"

echo "== dry run (step 3)"
snakemake --snakefile workflow/Snakefile --cores 1 --dry-run all > "$OUT/dryrun.pre.txt" 2>&1; echo "dry-run exit: $?"
grep -n -A70 '^Job stats' "$OUT/dryrun.pre.txt" | head -90
tail -5 "$OUT/dryrun.pre.txt"

echo "== create conda environments"
snakemake --snakefile workflow/Snakefile --use-conda --conda-create-envs-only --cores 4 all > "$OUT/conda-create.txt" 2>&1; echo "conda-create exit: $?"
tail -20 "$OUT/conda-create.txt"
for y in .snakemake/conda/*.yaml; do
  e=${y%.yaml}; echo "== $e"; cat "$y"
  ls "$e/bin" | grep -E '^(python|python3|samtools|bgzip|bwa|minimap2|needle)$' | tr '\n' ' '; echo
  conda list -p "$e" --explicit > "$OUT/$(basename "$e").explicit.txt"
  conda list -p "$e" 2>/dev/null | grep -E '^(samtools|htslib|bwa|minimap2|emboss|python) '
done 2>&1 | tee "$OUT/rule-envs.txt"
echo "tracked changes after prep: [$(git status --porcelain --untracked-files=no)]"
echo PREP_DONE
