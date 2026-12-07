#!/bin/bash
# Run specification 003: copy the small result files and the provenance into the report directory.
# Copies only. Nothing under the run 001 checkout or the run 003 work directory is changed,
# except hpc/run/final/, where the closing checks are written.
set -euo pipefail
W=/scratch/rranallo-benavidez/retrodetector-work
R=$W/run003
R1=$W/RetroDetector
DEST=$W/pr003/docs/dev/run-reports/003
LIMIT=5000000
V=$R/hpc/run/final
rm -rf "$DEST"; mkdir -p "$DEST"

# closing checks: the run 001 tree and both checkouts
find $R1/results $R1/Downloads $R1/logs -type f -printf '%s\t%T@\t%p\n' | sort -t$'\t' -k3,3 > $V/run001-tree.end.tsv
cmp $R/hpc/run/setup/run001-tree.before.tsv $V/run001-tree.end.tsv
echo "run 001 tree at $(date -Is): $(wc -l < $V/run001-tree.end.tsv) files, same sizes and modification times as before the run" > $V/run001-tree.check.txt
{ echo "run 001 checkout, tracked changes: [$(git -C $R1 status --porcelain --untracked-files=no)]"
  echo "run 003 checkout at $(git -C $R/RetroDetector rev-parse HEAD), tracked changes: [$(git -C $R/RetroDetector status --porcelain --untracked-files=no)]"; } > $V/checkouts.txt
find $R/work -type f -printf '%s\t%p\n' | sort -t$'\t' -k2,2 > $V/work-files.sizes.tsv
du -sb $R/work $R/env $R/tools > $V/dir-sizes.tsv

cd $R/work
copy() { # copy SOURCE DEST_SUBDIR, unless over the size limit
  local size; size=$(stat -c %s "$1")
  if [ "$size" -gt "$LIMIT" ]; then
    printf '%s\t%s\t%s\t%s\n' "$1" "$size" "$(wc -l < "$1")" "$(sha256sum < "$1" | cut -d' ' -f1)" >> "$DEST/not-copied.tsv"
  else
    mkdir -p "$DEST/$2"; cp -p "$1" "$DEST/$2/"
  fi; }
printf 'path\tbytes\tlines\tsha256\n' > "$DEST/not-copied.tsv"
for p in ont_run001 ont_eqx hifi_eqx; do
  copy replay/$p/$p.junction_evidence.summary.json summaries
  copy reach/$p.summary.json reach;   copy reach/$p.junctions.tsv reach
  copy introns/$p.summary.json introns; copy introns/$p.junctions.tsv introns
done
copy compare/ont_run001.json compare; copy compare/ont_eqx.json compare
copy presets/ont_vs_hifi.json presets; copy presets/ont_vs_hifi.lost.tsv presets; copy presets/ont_vs_hifi.gained.tsv presets
copy hand/reads.md hand-reads; copy hand/reads.json hand-reads; copy hand/chosen.json hand-reads
copy extra/ont_vs_hifi.summary.json extra; copy extra/ont_vs_hifi.junction_fates.tsv extra
# files that stay on the cluster by rule 3 or by size: listed, not copied
for f in legacy.junctions.tsv replay/*/*.junction_evidence.tsv replay/*/*.junction_support.tsv extra/ont_vs_hifi.record_identity.tsv extra/ont_vs_hifi.hifi_hits.tsv introns/*.read_names.txt; do
  printf '%s\t%s\t%s\t%s\n' "$f" "$(stat -c %s "$f")" "$(wc -l < "$f")" "$(sha256sum < "$f" | cut -d' ' -f1)" >> "$DEST/not-copied.tsv"
done
for f in tx.map-ont.eqx.bam tx.map-hifi.eqx.bam tx.map-ont.mmi tx.map-hifi.mmi hand/genome.sam hand/tx.records.tsv; do
  printf '%s\t%s\t%s\t%s\n' "$f" "$(stat -c %s "$f")" "." "$(sha256sum < "$f" | cut -d' ' -f1)" >> "$DEST/not-copied.tsv"
done

P=$DEST/provenance
mkdir -p $P/scripts $P/slurm-logs $P/time $P/environment $P/inputs $P/checks
cp -p $R/hpc/scripts/* $P/scripts/
cp -p $R/hpc/slurm/* $P/slurm-logs/
cp -p $R/work/time/*.txt $P/time/
cp -p $R/hpc/run/setup/versions.txt $R/hpc/run/setup/env.list.txt $R/hpc/run/setup/tools.list.txt $R/hpc/run/setup/pip-freeze.txt $P/environment/
cp -p $R/hpc/run/setup/inputs.sha256 $R/hpc/run/setup/inputs.sizes.txt $R/hpc/run/setup/check.merged_bams.txt $R/hpc/run/setup/check.reads.txt $P/inputs/
cp -p $V/run001-tree.check.txt $V/checkouts.txt $V/work-files.sizes.tsv $V/dir-sizes.tsv $R/hpc/run/jobids.txt $P/checks/
cp -p $R/hpc/run/report-tables.md $P/
cp -p $R/work/extra/tx.map-ont.eqx.records.txt $R/work/extra/tx.map-hifi.eqx.records.txt $P/checks/

# checksum manifest of everything copied except itself, and guards
( cd "$DEST" && find . -type f ! -name 'files.sha256' ! -name '003-report.md' | sed 's|^\./||' | sort | xargs sha256sum > files.sha256 )
if find "$DEST" -type f \( -name '*.bam' -o -name '*.sam' -o -name '*.fastq*' -o -name '*.fq*' -o -name '*.bai' -o -name '*junction_evidence.tsv' \) | grep -q .; then
  echo "forbidden file type in $DEST" >&2; exit 1
fi
find "$DEST" -type f -size +5000k -printf 'LARGE %s %p\n'
du -sh "$DEST"; find "$DEST" -type f | wc -l
