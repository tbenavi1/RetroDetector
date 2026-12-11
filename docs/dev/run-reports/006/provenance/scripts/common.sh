# Run specification 006: settings shared by the job scripts. Sourced after the lines the specification asks for.
# Written by the HPC agent. Nothing here changes an option of samtools, retrodetector, or any script of the repository.
R=/scratch/rranallo-benavidez/retrodetector-work/run006
C=$R/RetroDetector
R1=/scratch/rranallo-benavidez/retrodetector-work/RetroDetector
R3=/scratch/rranallo-benavidez/retrodetector-work/run003/work
TX_BAM=$R1/results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam
GENOME_BAM=$R1/results/BAMS/ncbi_dmel/A4xISO1_F1/genome/long/ncbi_dmel.A4xISO1_F1.genome.long.sorted.bam
J=$R3/legacy.junctions.tsv
OLD=$R3/replay/ont_run001/ont_run001.junction_evidence.tsv
REP1=$C/docs/dev/run-reports/001
REP3=$C/docs/dev/run-reports/003
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:$R/tools/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$R/tmp LC_ALL=C
THREADS=${SLURM_CPUS_PER_TASK:-1}
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} threads=$THREADS start=$(date -Is)" >&2
PS4='+ [$(date +%T)] '
set -x
