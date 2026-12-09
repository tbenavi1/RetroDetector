#!/usr/bin/env bash
# ARCHIVAL. DO NOT RUN. This is the first version of assemble_report_dir.sh, the one that made
# the directory of the first commit of pull request 22. It is kept as a record only.
# Its fault, found in the review of that pull request: `rm -rf "$OUT"` below runs before any
# input is read, so a second run can erase an existing result and then fail.
# Use assemble_report_dir.sh, which refuses a destination that exists and deletes nothing.
echo "assemble_report_dir.first-version.sh is kept as a record and must not be run; use assemble_report_dir.sh" >&2
exit 1
# Run 004: put the deliverable directory together.
#     assemble_report_dir.sh OUT
# Copies the small files the specification lists, refuses FASTA, BAM, SAM and junction row
# tables and any file over 5 MB, and writes files.sha256.
set -euo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run004
W=$R/work
OUT=$1
rm -rf "$OUT"
mkdir -p "$OUT"/{step0,pilot,summary,rows,places,alleles,panel,extra} \
    "$OUT"/provenance/{scripts,slurm-logs,time,environment,ncbi-reports,tables}

# refresh the Slurm accounting, without the numeric user id that sacct prints for a cancelled job
sacct -X -n -P --format=JobID,JobName,State,Start,End,Elapsed,AllocCPUS,ReqMem,NodeList,ExitCode \
    -j 41614215,41614216,41614243,41614244,41614840,41614841,41615434,41615459,41616794,41617385,41627062 \
    | sed -E 's/CANCELLED by [0-9]+/CANCELLED by the user/' > "$OUT"/provenance/sacct.tsv
cp $R/hpc/run/sacct.maxrss.tsv $R/hpc/run/jobids.txt $R/hpc/run/def_tasks.tsv "$OUT"/provenance/

# the report
$R/env/bin/python $R/hpc/scripts/build_report.py $R/hpc/report/004-report.template.md $R/hpc/run/tables $R "$OUT"/004-report.md

# step 0
cp $W/step0/table_comparison.txt $W/step0/flank_rival_check.out.txt "$OUT"/step0/
cp $W/logs/step0.pytest.txt "$OUT"/step0/pytest.txt
# step C
cp $W/pilot/summary.*.summary.json $W/pilot/rows.*.summary.json "$OUT"/pilot/
# step E
cp $W/summary/*.summary.json $W/summary/*.ref.control.tsv "$OUT"/summary/
cp $W/rows/*.summary.json "$OUT"/rows/
# step F
cp $W/places/*.places.tsv $W/places/*_vs_*.json $W/places/*_vs_*.only_first.tsv $W/places/*_vs_*.only_second.tsv "$OUT"/places/
# step G
cp $W/alleles/*.alleles.tsv $W/alleles/*.summary.json "$OUT"/alleles/
# step H
cp $W/panel/a4.panel.tsv $W/panel/a4.panel.json $W/panel/a4.panel_report.tsv $W/panel/a4.panel_report.json "$OUT"/panel/
# outside the specification: the batch-size check
cp $W/extra/*.time $W/extra/*.counts.tsv $W/extra/*.comparison.txt $W/extra/*.summary.json $W/extra/threads.txt "$OUT"/extra/

# provenance
cp $R/hpc/scripts/* "$OUT"/provenance/scripts/
cp $R/hpc/report/004-report.template.md "$OUT"/provenance/scripts/
cp $R/hpc/slurm/* "$OUT"/provenance/slurm-logs/
for f in $W/logs/*; do
    case $(basename $f) in left_on_cluster.tsv|step0.pytest.txt) ;; *) cp $f "$OUT"/provenance/time/ ;; esac
done
cp $R/hpc/run/environment/* "$OUT"/provenance/environment/
cp $W/reports/* "$OUT"/provenance/ncbi-reports/
for a in iso1 a4 a4old; do
    cp $W/downloads/$a/*_assembly_report.txt $W/downloads/$a/*_assembly_stats.txt "$OUT"/provenance/ncbi-reports/
    cp $W/downloads/$a/md5checksums.txt "$OUT"/provenance/ncbi-reports/$a.md5checksums.txt
done
cp $R/hpc/run/tables/*.md "$OUT"/provenance/tables/
cp $W/logs/left_on_cluster.tsv "$OUT"/left-on-cluster.tsv

# guards
bad=$(find "$OUT" -type f \( -name '*.fa' -o -name '*.fasta' -o -name '*.fna' -o -name '*.fa.gz' -o -name '*.fna.gz' \
    -o -name '*.bam' -o -name '*.sam' -o -name '*.junctions.tsv' -o -name '*.per_junction.tsv' -o -name '*.pyc' \) | head)
if [ -n "$bad" ]; then echo "refused: $bad" >&2; exit 1; fi
big=$(find "$OUT" -type f -size +5000k | head)
if [ -n "$big" ]; then echo "over 5 MB: $big" >&2; exit 1; fi
empty=$(find "$OUT" -type d -empty | head)
if [ -n "$empty" ]; then echo "empty directory: $empty" >&2; exit 1; fi

(cd "$OUT" && find . -type f ! -name files.sha256 | sed 's#^\./##' | LC_ALL=C sort | xargs sha256sum > files.sha256)
echo "files: $(find "$OUT" -type f | wc -l)  size: $(du -sh "$OUT" | cut -f1)  largest: $(find "$OUT" -type f -printf '%s %p\n' | sort -n | tail -1)"
