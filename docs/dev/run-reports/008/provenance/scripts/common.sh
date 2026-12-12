# Run specification 008: settings shared by the job scripts. Sourced after the lines the specification asks for.
# Written by the HPC agent. No aligner is on this PATH, and the package retrodetector is not installed in this environment.
R=/scratch/rranallo-benavidez/retrodetector-work/run008
C=$R/RetroDetector
T=$C/docs/dev/truth-sets/tan-2016
S=$C/docs/dev/run-specs/008
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$R/tmp LC_ALL=C
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} start=$(date -Is)" >&2
PS4='+ [$(date +%T)] '
set -x
