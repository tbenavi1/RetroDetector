#!/bin/bash
# Run specification 001, step 6: copy the small result files, logs and provenance into the report directory.
# Usage: assemble_report_dir.sh COLLECT_JOBID DRYRUN_JOBID
# Copies only; changes nothing under the run checkout.
set -euo pipefail
WORK=/scratch/rranallo-benavidez/retrodetector-work
REPO=$WORK/RetroDetector
DEST=$WORK/pr001/docs/dev/run-reports/001
RUN=$WORK/hpc/run/run-41580911
PREP=$WORK/hpc/run/prep-41580861
COLLECT=$WORK/hpc/run/collect-$1
DRY=$WORK/hpc/run/dryrun-$2
LIMIT=5000000   # bytes; larger result files are reported, not copied

# The repository's .gitignore ignores any directory named results/ or logs/, so the copies go to
# result-files/ (the original path without its leading "results/") and log-archives/.
rm -rf "$DEST/results" "$DEST/logs" "$DEST/result-files" "$DEST/log-archives" "$DEST/provenance"
rm -f "$DEST/results.sha256" "$DEST/results.not-copied.tsv"
mkdir -p "$DEST/result-files" "$DEST/log-archives" "$DEST/provenance"

# ---- small result files, unmodified
cd "$REPO"
printf 'path\tbytes\tlines\tsha256\n' > "$DEST/result-files.not-copied.tsv"
L=results/retrogenes/ncbi_dmel/A4xISO1_F1/long
for f in \
  $L/*.retrogenes.final.results.tsv $L/*.retrogenes.final.mainchrom.results.tsv $L/*.retrogenes.duplicate.results.tsv \
  $L/*.retrogenes.lowconfidence.results.tsv $L/*.retrogenes.chrommovement.results.tsv $L/novel/*.novel \
  results/AS/ncbi_dmel/A4xISO1_F1/*.genome.clustered.AS results/AS/ncbi_dmel/A4xISO1_F1/*.genome.best.AS \
  results/AS/ncbi_dmel/A4xISO1_F1/*.genome.best.AS.diff results/AS/ncbi_dmel/A4xISO1_F1/*.genome.best.AS.same \
  results/final_outputs/ncbi_dmel/A4xISO1_F1/A4xISO1_F1.retrogene_consensus_sequences.fa \
  results/Summary/ncbi_dmel/ISO1/short/*.numspannedjunctions.tsv results/Summary/ncbi_dmel/ISO1/short/*.coverage.across.junctions.tsv \
  results/Transcriptome/ncbi_dmel/ncbi_dmel.transcriptome.coords.tsv results/Transcriptome/ncbi_dmel/ncbi_dmel.transcriptome.junctions.tsv \
  results/Transcriptome/ncbi_dmel/ncbi_dmel.transcriptome.introns.tsv results/Transcriptome/ncbi_dmel/ncbi_dmel.transcriptome.intronlengths.tsv
do
  size=$(stat -c %s "$f")
  if [ "$size" -gt "$LIMIT" ]; then
    printf '%s\t%s\t%s\t%s\n' "$f" "$size" "$(wc -l < "$f")" "$(sha256sum < "$f" | cut -d' ' -f1)" >> "$DEST/result-files.not-copied.tsv"
  else
    d="$DEST/result-files/${f#results/}"
    mkdir -p "$(dirname "$d")"
    cp -p "$f" "$d"
  fi
done
# manifest computed from the originals, then verified against the copies
( cd "$DEST/result-files" && find . -type f | sed 's|^\./||' | sort ) | while read -r f; do
  printf '%s  result-files/%s\n' "$(sha256sum < "results/$f" | cut -d' ' -f1)" "$f"
done > "$DEST/result-files.sha256"
( cd "$DEST" && sha256sum --quiet -c result-files.sha256 )

# ---- logs, compressed
tar -C "$REPO" -czf "$DEST/log-archives/workflow-logs-dir.tar.gz" logs
tar -C "$REPO/.snakemake" -czf "$DEST/log-archives/snakemake-logs.tar.gz" log
tar -C "$WORK/hpc" -czf "$DEST/log-archives/slurm-logs.tar.gz" slurm

# ---- provenance: scripts, versions, dry runs, measurements, counts
P=$DEST/provenance
mkdir -p "$P/scripts" "$P/inputs" "$P/environment" "$P/dry-runs" "$P/measurements" "$P/counts"
cp -p "$WORK"/hpc/scripts/*.sh "$WORK"/hpc/scripts/*.sbatch "$WORK"/hpc/scripts/*.py "$P/scripts/"
cp -p "$WORK"/hpc/staging/sources.tsv "$WORK"/hpc/staging/sra_expected.md5 "$WORK"/hpc/staging/sra.sha256 \
      "$WORK"/hpc/staging/fastq_uncompressed.sha256 "$WORK"/hpc/staging/ncbi_md5checksums.txt "$P/inputs/"
cat "$WORK"/hpc/staging/*.gz.sha256 > "$P/inputs/downloads.sha256"
cat "$WORK"/hpc/staging/*.gz.md5 > "$P/inputs/downloads.md5"
cat "$WORK"/hpc/staging/*.gz.size > "$P/inputs/downloads.sizes.txt"
cat "$WORK"/hpc/staging/*.readcount > "$P/inputs/fastq.reads-and-bases.tsv"
cat "$WORK"/hpc/staging/*.seqcount > "$P/inputs/fasta.sequence-counts.tsv"
cp -pr "$WORK"/hpc/staging/archive-records "$P/inputs/"
cp -p "$PREP"/versions.txt "$PREP"/rule-envs.txt "$PREP"/*.explicit.txt "$WORK"/hpc/staging/sra-tools-env.explicit.txt "$P/environment/"
cp -p "$PREP"/dryrun.pre.txt "$RUN"/dryrun.post.txt "$COLLECT"/dryrun.post.use-conda.txt "$P/dry-runs/"
cp -p "$COLLECT"/dryrun.post.mtime-only.txt "$P/dry-runs/dryrun.post.mtime-only.mistyped.txt"
cp -p "$DRY"/dryrun.post.mtime-only.txt "$P/dry-runs/"
cp -p "$RUN"/run-info.txt "$RUN"/time-v.txt "$RUN"/sampler.mem_disk.tsv "$RUN"/sampler.procs.tsv "$RUN"/rule-timings.tsv "$P/measurements/"
cp -p "$COLLECT"/numbers.json "$COLLECT"/consensus_needle_states.tsv "$COLLECT"/bam_counts.tsv "$COLLECT"/bam_counts.other.tsv \
      "$COLLECT"/flagstat.*.txt "$COLLECT"/kept_files.sizes.tsv "$COLLECT"/dir_sizes.tsv "$COLLECT"/results.all_files.sizes.tsv \
      "$COLLECT"/merged_bams.sha256 "$COLLECT"/repo_root.listing.txt "$P/counts/"

# ---- guard: nothing forbidden, nothing large
if find "$DEST" -type f \( -name '*.bam' -o -name '*.sam' -o -name '*.fastq*' -o -name '*.fq*' -o -name '*.bai' \) | grep -q .; then
  echo "forbidden file type in $DEST" >&2; exit 1
fi
find "$DEST" -type f -size +5000k -printf 'LARGE %s %p\n'
du -sh "$DEST"; find "$DEST" -type f | wc -l
