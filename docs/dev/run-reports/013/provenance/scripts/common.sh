# Run specification 013: settings shared by the job scripts. Sourced before the lines that the specification asks
# for, since those lines need C and CB. Written by the HPC agent. Nothing here changes an option of samtools, of the
# package, or of a script of the repository, and nothing here sets RETRODETECTOR_REVISION.
R=/scratch/rranallo-benavidez/retrodetector-work/run013
C=$R/RetroDetector
CB=$R/RetroDetector-before
W10=/scratch/rranallo-benavidez/retrodetector-work/run010/work
J=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv
REP10=$C/docs/dev/run-reports/010
R6=/scratch/rranallo-benavidez/retrodetector-work/run006/work
JL=/scratch/rranallo-benavidez/retrodetector-work/run003/work/legacy.junctions.tsv
ROWS9=/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv
echo "RETRODETECTOR_REVISION in the environment of the job: ${RETRODETECTOR_REVISION-not set}" >&2
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:$R/tools/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$R/tmp LC_ALL=C
THREADS=${SLURM_CPUS_PER_TASK:-1}
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} threads=$THREADS start=$(date -Is)" >&2
PS4='+ [$(date +%T)] '
set -x
