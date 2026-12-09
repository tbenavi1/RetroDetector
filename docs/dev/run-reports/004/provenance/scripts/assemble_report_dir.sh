#!/usr/bin/env bash
# Run 004: put the deliverable directory together.
#
#     assemble_report_dir.sh OUT
#
# OUT must not exist. The script deletes nothing: it checks that its inputs are there before it
# writes anything, builds the directory as OUT.partial.PID beside the destination, and renames
# it to OUT as its last step. If a step fails, the partial directory stays for inspection and
# OUT is not created.
#
# It copies the small files the specification lists, refuses FASTA, BAM, SAM and junction row
# tables and any file over 5 MB, and writes files.sha256.
set -euo pipefail

R=${RUN_DIR:-/scratch/rranallo-benavidez/retrodetector-work/run004}
W=$R/work
JOBS=41614215,41614216,41614243,41614244,41614840,41614841,41615434,41615459,41616794,41617385,41627062

if [ $# -ne 1 ] || [ -z "$1" ]; then
    echo "usage: assemble_report_dir.sh OUT   (OUT must not exist)" >&2
    exit 2
fi
OUT=$1
if [ -e "$OUT" ] || [ -L "$OUT" ]; then
    echo "refused: $OUT exists. Give a destination that does not exist; this script deletes nothing." >&2
    exit 1
fi
if [ ! -d "$(dirname "$OUT")" ]; then
    echo "refused: the parent directory of $OUT does not exist" >&2
    exit 1
fi
TMP=$OUT.partial.$$
if [ -e "$TMP" ]; then
    echo "refused: $TMP exists" >&2
    exit 1
fi

# ---- inputs: every pattern must match at least one file, before anything is written ----
INPUTS=(
    "$R/env/bin/python" "$R/hpc/scripts/build_report.py" "$R/hpc/report/004-report.template.md"
    "$R/hpc/run/sacct.maxrss.tsv" "$R/hpc/run/jobids.txt" "$R/hpc/run/def_tasks.tsv"
    "$R/hpc/run/tables/*.md" "$R/hpc/run/environment/*" "$R/hpc/scripts/*" "$R/hpc/slurm/*"
    "$W/step0/table_comparison.txt" "$W/step0/flank_rival_check.out.txt" "$W/logs/step0.pytest.txt"
    "$W/pilot/summary.*.summary.json" "$W/pilot/rows.*.summary.json"
    "$W/summary/*.summary.json" "$W/summary/*.ref.control.tsv" "$W/rows/*.summary.json"
    "$W/places/*.places.tsv" "$W/places/*_vs_*.json" "$W/places/*_vs_*.only_first.tsv" "$W/places/*_vs_*.only_second.tsv"
    "$W/alleles/*.alleles.tsv" "$W/alleles/*.summary.json"
    "$W/panel/a4.panel.tsv" "$W/panel/a4.panel.json" "$W/panel/a4.panel_report.tsv" "$W/panel/a4.panel_report.json"
    "$W/extra/*.time" "$W/extra/*.counts.tsv" "$W/extra/*.comparison.txt" "$W/extra/*.summary.json" "$W/extra/threads.txt"
    "$W/logs/*" "$W/logs/left_on_cluster.tsv" "$W/reports/*"
    "$W/downloads/iso1/*_assembly_report.txt" "$W/downloads/a4/*_assembly_report.txt" "$W/downloads/a4old/*_assembly_report.txt"
    "$W/downloads/iso1/*_assembly_stats.txt" "$W/downloads/a4/*_assembly_stats.txt" "$W/downloads/a4old/*_assembly_stats.txt"
    "$W/downloads/iso1/md5checksums.txt" "$W/downloads/a4/md5checksums.txt" "$W/downloads/a4old/md5checksums.txt"
)
missing=0
for pattern in "${INPUTS[@]}"; do
    if ! compgen -G "$pattern" > /dev/null; then
        echo "missing input: $pattern" >&2
        missing=1
    fi
done
if [ "$missing" -ne 0 ]; then
    echo "nothing was written" >&2
    exit 1
fi
# the Slurm accounting, without the numeric user id that sacct prints for a cancelled job
SACCT=$(sacct -X -n -P --format=JobID,JobName,State,Start,End,Elapsed,AllocCPUS,ReqMem,NodeList,ExitCode -j "$JOBS" \
    | sed -E 's/CANCELLED by [0-9]+/CANCELLED by the user/')
if [ -z "$SACCT" ]; then
    echo "sacct gave nothing; nothing was written" >&2
    exit 1
fi

# ---- build, in a new directory beside the destination ----
trap 'status=$?; if [ $status -ne 0 ]; then echo "failed with status $status; the partial directory is left at $TMP, and $OUT was not created" >&2; fi' EXIT
mkdir "$TMP"
mkdir "$TMP"/{step0,pilot,summary,rows,places,alleles,panel,extra,provenance}
mkdir "$TMP"/provenance/{scripts,slurm-logs,time,environment,ncbi-reports,tables}

printf '%s\n' "$SACCT" > "$TMP"/provenance/sacct.tsv
cp $R/hpc/run/sacct.maxrss.tsv $R/hpc/run/jobids.txt $R/hpc/run/def_tasks.tsv "$TMP"/provenance/

# the report
$R/env/bin/python $R/hpc/scripts/build_report.py $R/hpc/report/004-report.template.md $R/hpc/run/tables $R "$TMP"/004-report.md

# step 0
cp $W/step0/table_comparison.txt $W/step0/flank_rival_check.out.txt "$TMP"/step0/
cp $W/logs/step0.pytest.txt "$TMP"/step0/pytest.txt
# step C
cp $W/pilot/summary.*.summary.json $W/pilot/rows.*.summary.json "$TMP"/pilot/
# step E
cp $W/summary/*.summary.json $W/summary/*.ref.control.tsv "$TMP"/summary/
cp $W/rows/*.summary.json "$TMP"/rows/
# step F
cp $W/places/*.places.tsv $W/places/*_vs_*.json $W/places/*_vs_*.only_first.tsv $W/places/*_vs_*.only_second.tsv "$TMP"/places/
# step G
cp $W/alleles/*.alleles.tsv $W/alleles/*.summary.json "$TMP"/alleles/
# step H
cp $W/panel/a4.panel.tsv $W/panel/a4.panel.json $W/panel/a4.panel_report.tsv $W/panel/a4.panel_report.json "$TMP"/panel/
# outside the specification: the batch-size check
cp $W/extra/*.time $W/extra/*.counts.tsv $W/extra/*.comparison.txt $W/extra/*.summary.json $W/extra/threads.txt "$TMP"/extra/

# provenance
cp $R/hpc/scripts/* "$TMP"/provenance/scripts/
cp $R/hpc/report/004-report.template.md "$TMP"/provenance/scripts/
cp $R/hpc/slurm/* "$TMP"/provenance/slurm-logs/
for f in $W/logs/*; do
    case $(basename $f) in left_on_cluster.tsv | step0.pytest.txt) ;; *) cp $f "$TMP"/provenance/time/ ;; esac
done
cp $R/hpc/run/environment/* "$TMP"/provenance/environment/
cp $W/reports/* "$TMP"/provenance/ncbi-reports/
for a in iso1 a4 a4old; do
    cp $W/downloads/$a/*_assembly_report.txt $W/downloads/$a/*_assembly_stats.txt "$TMP"/provenance/ncbi-reports/
    cp $W/downloads/$a/md5checksums.txt "$TMP"/provenance/ncbi-reports/$a.md5checksums.txt
done
cp $R/hpc/run/tables/*.md "$TMP"/provenance/tables/
cp $W/logs/left_on_cluster.tsv "$TMP"/left-on-cluster.tsv

# ---- guards ----
bad=$(find "$TMP" -type f \( -name '*.fa' -o -name '*.fasta' -o -name '*.fna' -o -name '*.fa.gz' -o -name '*.fna.gz' \
    -o -name '*.bam' -o -name '*.sam' -o -name '*.junctions.tsv' -o -name '*.per_junction.tsv' -o -name '*.pyc' \) | head)
if [ -n "$bad" ]; then echo "refused: $bad" >&2; exit 1; fi
big=$(find "$TMP" -type f -size +5000k | head)
if [ -n "$big" ]; then echo "over 5 MB: $big" >&2; exit 1; fi
empty=$(find "$TMP" -type d -empty | head)
if [ -n "$empty" ]; then echo "empty directory: $empty" >&2; exit 1; fi

(cd "$TMP" && find . -type f ! -name files.sha256 | sed 's#^\./##' | LC_ALL=C sort | xargs sha256sum > files.sha256)

# ---- the last step: give the directory its name ----
if [ -e "$OUT" ] || [ -L "$OUT" ]; then
    echo "refused: $OUT appeared while this script ran; the result is left at $TMP" >&2
    exit 1
fi
mv -T "$TMP" "$OUT"
echo "files: $(find "$OUT" -type f | wc -l)  size: $(du -sh "$OUT" | cut -f1)  largest: $(find "$OUT" -type f -printf '%s %p\n' | sort -n | tail -1)"
