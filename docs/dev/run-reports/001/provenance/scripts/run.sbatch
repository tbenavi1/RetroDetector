#!/bin/bash
#SBATCH --job-name=rd001_run
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=4-00:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/hpc/slurm/%x-%j.err
# Run specification 001, steps 4 and 5: full run of the legacy workflow, then the repeat dry run.
# Extra Snakemake flags can be passed through RD_EXTRA (for example --rerun-incomplete on a restart).
set -uo pipefail
source /scratch/rranallo-benavidez/retrodetector-work/hpc/scripts/env_setup.sh
OUT=$WORK/hpc/run/run-$SLURM_JOB_ID; mkdir -p "$OUT"
export TMPDIR=$WORK/tmp/$SLURM_JOB_ID; mkdir -p "$TMPDIR"
cd "$REPO"
{
  echo "start: $(date -Is)"; echo "host: $(hostname)"; echo "cpus: $SLURM_CPUS_PER_TASK"; echo "mem request: ${SLURM_MEM_PER_NODE:-?} MB"
  echo "commit: $(git rev-parse HEAD)"; echo "tracked changes: [$(git status --porcelain --untracked-files=no)]"
  echo "snakemake: $(snakemake --version)"; echo "python: $(python --version 2>&1) ($(command -v python))"
  echo "TMPDIR=$TMPDIR"; echo "LANG=$LANG"; echo "PATH=$PATH"; echo "RD_EXTRA=${RD_EXTRA:-}"
  echo "cpu model: $(lscpu | awk -F: '/Model name/{print $2}' | xargs)"
} | tee "$OUT/run-info.txt"

"$WORK/hpc/scripts/sampler.sh" "$OUT/sampler" 30 "$REPO" "$TMPDIR" &
SAMPLER=$!

echo "== full run (step 4): $(date -Is)"
set -x
/usr/bin/time -v -o "$OUT/time-v.txt" \
  snakemake --snakefile workflow/Snakefile --use-conda --cores "$SLURM_CPUS_PER_TASK" \
    --printshellcmds --show-failed-logs --keep-going ${RD_EXTRA:-} all
RC=$?
set +x
echo "== snakemake exit status: $RC at $(date -Is)" | tee -a "$OUT/run-info.txt"
kill $SAMPLER 2>/dev/null
cat "$OUT/time-v.txt"

echo "== repeat dry run (step 5): $(date -Is)"
snakemake --snakefile workflow/Snakefile --cores 1 --dry-run all > "$OUT/dryrun.post.txt" 2>&1
echo "post dry-run exit: $?"; tail -40 "$OUT/dryrun.post.txt"
echo "tracked changes after run: [$(git status --porcelain --untracked-files=no)]" | tee -a "$OUT/run-info.txt"
git status --porcelain | head -20
cgj=/sys/fs/cgroup$(awk -F: '$1==0{print $3}' /proc/self/cgroup); cgj=${cgj%%/step_*}
echo "cgroup memory.peak bytes: $(cat "$cgj/memory.peak")" | tee -a "$OUT/run-info.txt"
echo "end: $(date -Is)" | tee -a "$OUT/run-info.txt"
echo RUN_DONE rc=$RC
exit $RC
