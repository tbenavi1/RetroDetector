# Run specification 012: settings shared by the job scripts. Sourced before the lines the specification asks for,
# since those lines need C. Written by the HPC agent. Nothing here changes an option of samtools or of any script
# of the repository.
R=/scratch/rranallo-benavidez/retrodetector-work/run012
C=$R/RetroDetector
R1=/scratch/rranallo-benavidez/retrodetector-work/RetroDetector
TX_BAM=$R1/results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam
E=/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv
ROWS=/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv
PLACES=/scratch/rranallo-benavidez/retrodetector-work/run011/work/all/probe50.rows.tsv
W10=/scratch/rranallo-benavidez/retrodetector-work/run010/work
REP1=$C/docs/dev/run-reports/001
REP10=$C/docs/dev/run-reports/010
REP11=$C/docs/dev/run-reports/011
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:$R/tools/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$R/tmp LC_ALL=C
THREADS=${SLURM_CPUS_PER_TASK:-1}
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} threads=$THREADS start=$(date -Is)" >&2
PS4='+ [$(date +%T)] '
set -x
