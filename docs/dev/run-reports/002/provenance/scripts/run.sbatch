#!/bin/bash
#SBATCH --job-name=rd002_run
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --array=1-8
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run002/hpc/slurm/%x-%A_%a.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run002/hpc/slurm/%x-%A_%a.err
# Run specification 002, steps 1, 4 and 5 for one run (A to H = array tasks 1 to 8).
set -uo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run002
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
cd "$R/work"
IFS=$'\t' read -r run genome annotation < <(sed -n "${SLURM_ARRAY_TASK_ID}p" runs.tsv)
echo "run=$run genome=$genome annotation=$annotation host=$(hostname) start=$(date -Is)"
echo "retrodetector: $(retrodetector --version) at $(command -v retrodetector)"
mkdir -p out
set -x
/usr/bin/time -v retrodetector prepare-annotation \
    --genome "$genome" --annotation "$annotation" \
    --outdir "out/$run" --prefix "$run" --legacy-tables \
    2> "out/$run.stderr"
rc=$?
set +x
echo "$rc" > "out/$run.exitcode"; echo "exit code: $rc; end=$(date -Is)"
tail -30 "out/$run.stderr"
ls -l "out/$run"
if [ -s "out/$run/$run.multiexon.fa" ]; then
  samtools faidx "out/$run/$run.multiexon.fa"; echo "faidx exit: $?" | tee "out/$run.faidx.status"
  minimap2 -x map-hifi -d "out/$run/$run.mmi" "out/$run/$run.multiexon.fa" > "out/$run.minimap2.log" 2>&1; echo "minimap2 exit: $?" | tee "out/$run.minimap2.status"
  tail -3 "out/$run.minimap2.log"
fi
echo "done=$(date -Is)"
