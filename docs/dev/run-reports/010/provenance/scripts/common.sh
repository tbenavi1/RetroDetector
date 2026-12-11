# Run specification 010: settings shared by the job scripts. Sourced after the lines the specification asks for.
# Written by the HPC agent. Nothing here changes an option of bwa, samtools, retrodetector, or any script of the repository.
R=/scratch/rranallo-benavidez/retrodetector-work/run010
C=$R/RetroDetector
RUN1=/scratch/rranallo-benavidez/retrodetector-work/RetroDetector
R1=$RUN1/Downloads/SRR10728584_1.fastq.gz
R2=$RUN1/Downloads/SRR10728584_2.fastq.gz
TX=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.multiexon.fa
J=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv
GENOME=/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/ref.fa
OLD_TX_BAM=$RUN1/results/BAMS/ncbi_dmel/ISO1/transcriptome/short/ncbi_dmel.ISO1.transcriptome.short.sorted.bam
LEGACY=$C/docs/dev/run-reports/001/result-files/Summary/ncbi_dmel/ISO1/short
REP1=$C/docs/dev/run-reports/001
REP4=$C/docs/dev/run-reports/004
REP5=$C/docs/dev/run-reports/005
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:$R/tools/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$R/tmp LC_ALL=C
THREADS=${SLURM_CPUS_PER_TASK:-1}
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} threads=$THREADS start=$(date -Is)" >&2
PS4='+ [$(date +%T)] '
set -x
