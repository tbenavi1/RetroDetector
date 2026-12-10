# Run specification 005: settings shared by the job scripts. Sourced after the lines the specification asks for.
# Written by the HPC agent. Nothing here changes an option of minimap2, samtools, or any script of the repository.
R=/scratch/rranallo-benavidez/retrodetector-work/run005
C=$R/RetroDetector
T=$C/docs/dev/truth-sets
S4=$C/docs/dev/run-specs/004
S=$C/docs/dev/run-specs/005
B=$C/docs/dev/benchmarks
R4=/scratch/rranallo-benavidez/retrodetector-work/run004/work
REP4=$C/docs/dev/run-reports/004
L=$REP4/left-on-cluster.tsv
GTF=/scratch/rranallo-benavidez/retrodetector-work/run002/work/inputs/ncbi_fly/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gtf.gz
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:$R/tools/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$R/tmp LC_ALL=C
THREADS=${SLURM_CPUS_PER_TASK:-1}
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} threads=$THREADS start=$(date -Is)" >&2
PS4='+ [$(date +%T)] '
set -x
