# Sourced by the run-specification-003 job scripts, after their first two lines.
# Clean environment, tool paths, input paths (all inputs are read-only files of run 001 and run 002).
R=/scratch/rranallo-benavidez/retrodetector-work/run003
R1=/scratch/rranallo-benavidez/retrodetector-work/RetroDetector
CONDA_ROOT=/tgen_labs/barthel/software/miniforge3_new
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*' || true) PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:$R/tools/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1      # ignore ~/.local Python packages
export LANG=C.UTF-8; unset LC_ALL
S=$R/RetroDetector/docs/dev/run-specs/003
TX_BAM=$R1/results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam
GENOME_BAM=$R1/results/BAMS/ncbi_dmel/A4xISO1_F1/genome/long/ncbi_dmel.A4xISO1_F1.genome.long.sorted.bam
READS=$R1/Downloads/SRR10238607.fastq.gz
TX_FASTA=$R1/results/Transcriptome/ncbi_dmel/ncbi_dmel.multiexontranscriptome.fna.gz
LEGACY_JUNCTIONS=$R1/results/Transcriptome/ncbi_dmel/ncbi_dmel.transcriptome.junctions.tsv
LEGACY_INTRONS=$R1/results/Transcriptome/ncbi_dmel/ncbi_dmel.transcriptome.introns.tsv
LEGACY_SPANNED=$R1/results/Spanned/ncbi_dmel/A4xISO1_F1/long/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.longreads.spannedjunctions.tsv
one() { # the single file matching a pattern, or an error
  local n; n=$(ls $1 | wc -l); [ "$n" -eq 1 ] || { echo "expected one file for $1, found $n" >&2; return 1; }; ls $1; }
SAME=$(one "$R1/results/AS/ncbi_dmel/A4xISO1_F1/*.genome.best.AS.same")
DIFF=$(one "$R1/results/AS/ncbi_dmel/A4xISO1_F1/*.genome.best.AS.diff")
FINAL=$(one "$R1/results/retrogenes/ncbi_dmel/A4xISO1_F1/long/*.retrogenes.final.results.tsv")
GENCODE_JUNCTIONS=/scratch/rranallo-benavidez/retrodetector-work/run002/work/out/E/E.junctions.tsv
mkdir -p time
# T NAME COMMAND...: run COMMAND under /usr/bin/time -v, report in time/NAME.txt
T() { local name=$1; shift; /usr/bin/time -v -o "time/$name.txt" "$@"; }
# Steps B (without the comparison), C and D for one evidence run: chain PREFIX BAM
chain() {
  local prefix=$1 bam=$2
  samtools view -h "$bam" | T "B.$prefix.junction-evidence" retrodetector junction-evidence \
      --junctions legacy.junctions.tsv --outdir replay --prefix "$prefix"
}
reach_and_introns() {
  local prefix=$1 bam=$2
  samtools view "$bam" | T "C.$prefix.junction_reach" python $S/junction_reach.py \
      "replay/$prefix/$prefix.junction_evidence.tsv" \
      "replay/$prefix/$prefix.junction_support.tsv" \
      "reach/$prefix" --same "$SAME" --diff "$DIFF"
  local TABLES="legacy.junctions.tsv replay/$prefix/$prefix.junction_evidence.tsv replay/$prefix/$prefix.junction_support.tsv"
  T "D.$prefix.names" python $S/intron_in_reads.py names $TABLES "introns/$prefix"
  samtools view -N "introns/$prefix.read_names.txt" "$GENOME_BAM" | \
      T "D.$prefix.classify" python $S/intron_in_reads.py classify $TABLES "introns/$prefix" \
      --reach "reach/$prefix.junctions.tsv"
}
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} task=${SLURM_ARRAY_TASK_ID:-none} cpus=${SLURM_CPUS_PER_TASK:-?} start=$(date -Is)" >&2
PS4='+ [$(date +%T)] '
set -x
