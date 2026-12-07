#!/bin/bash
#SBATCH --job-name=rd001_collect
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/hpc/slurm/%x-%j.err
# Run specification 001, step 6: counts and checksums of the outputs of the finished run.
# Reads the run checkout; writes only under hpc/run/collect-<jobid>/ (and Snakemake's own dry-run logs).
set -uo pipefail
source /scratch/rranallo-benavidez/retrodetector-work/hpc/scripts/env_setup.sh
OUT=$WORK/hpc/run/collect-$SLURM_JOB_ID; mkdir -p "$OUT"
cd "$REPO"
SAMTOOLS=$REPO/.snakemake/conda/5bd94ebd10907c0e0abdf267a49993e1_/bin/samtools
echo "start: $(date -Is) host: $(hostname)"
echo "commit: $(git rev-parse HEAD); tracked changes: [$(git status --porcelain --untracked-files=no)]"
"$SAMTOOLS" --version | head -2

echo "== extra dry runs (diagnosis of step 5): $(date -Is)"
# 1. The specification's command plus --use-conda, which the full run used.
snakemake --snakefile workflow/Snakefile --cores 1 --dry-run --use-conda all > "$OUT/dryrun.post.use-conda.txt" 2>&1
echo "dry run with --use-conda exit: $?"; tail -5 "$OUT/dryrun.post.use-conda.txt"
# 2. The specification's command with modification times as the only rerun trigger.
snakemake --snakefile workflow/Snakefile --cores 1 --dry-run --rerun-triggers mtime all > "$OUT/dryrun.post.mtime-only.txt" 2>&1
echo "dry run with --rerun-triggers mtime exit: $?"; tail -5 "$OUT/dryrun.post.mtime-only.txt"

echo "== alignment records in the merged BAMs: $(date -Is)"
: > "$OUT/bam_counts.tsv"
for b in results/BAMS/ncbi_dmel/ISO1/genome/short/ncbi_dmel.ISO1.genome.short.sorted.bam \
         results/BAMS/ncbi_dmel/ISO1/transcriptome/short/ncbi_dmel.ISO1.transcriptome.short.sorted.bam \
         results/BAMS/ncbi_dmel/A4xISO1_F1/genome/long/ncbi_dmel.A4xISO1_F1.genome.long.sorted.bam \
         results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam; do
  n=$("$SAMTOOLS" view -@ 7 -c "$b")
  printf '%s\t%s\n' "$n" "$b" | tee -a "$OUT/bam_counts.tsv"
  "$SAMTOOLS" flagstat -@ 7 "$b" > "$OUT/flagstat.$(basename "$b").txt"
  "$SAMTOOLS" quickcheck -v "$b" && echo "quickcheck ok: $b"
done
for b in results/final_outputs/ncbi_dmel/*/*.bam results/Anchor/ncbi_dmel/*/*.bam results/retrogenes/ncbi_dmel/*/long/*.bam; do
  printf '%s\t%s\n' "$("$SAMTOOLS" view -c "$b")" "$b" | tee -a "$OUT/bam_counts.other.tsv"
done

echo "== counts from the result tables: $(date -Is)"
python -I "$WORK/hpc/scripts/collect_numbers.py" "$REPO" "$OUT" > "$OUT/collect_numbers.stdout.txt"
echo "collect_numbers exit: $?"

echo "== files kept on the cluster: $(date -Is)"
{
  find "$REPO/results/BAMS" "$REPO/results/Spanned" "$REPO/results/Anchor" "$REPO/results/AS" "$REPO/Downloads" \
       "$WORK/sra" -type f -printf '%s\t%p\n' | sort -k2
} > "$OUT/kept_files.sizes.tsv"
for d in "$REPO/results" "$REPO/results"/* "$REPO/Downloads" "$REPO/.snakemake" "$REPO/logs" "$WORK/sra"; do
  printf '%s\t%s\n' "$(du -sb "$d" | cut -f1)" "$d"
done > "$OUT/dir_sizes.tsv"
find "$REPO/results" -type f -printf '%s\t%p\n' | sort -k2 > "$OUT/results.all_files.sizes.tsv"
ls -la "$REPO" > "$OUT/repo_root.listing.txt"

echo "== SHA-256 of the merged BAMs and their indexes: $(date -Is)"
find results/BAMS -type f | sort | xargs -P 4 -n 1 sha256sum | sort -k2 > "$OUT/merged_bams.sha256"
cat "$OUT/merged_bams.sha256"
echo "tracked changes after collection: [$(git status --porcelain --untracked-files=no)]"
echo "end: $(date -Is)"
echo COLLECT_DONE
