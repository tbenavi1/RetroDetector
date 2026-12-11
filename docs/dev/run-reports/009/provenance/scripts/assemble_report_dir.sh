#!/usr/bin/env bash
# Run 009: put the deliverable directory together.
#
#     assemble_report_dir.sh OUT
#
# OUT must not exist. The script deletes nothing: it checks that its inputs are there before it
# writes anything, builds the directory as OUT.partial.PID beside the destination, and renames
# it to OUT as its last step. If a step fails, the partial directory stays for inspection and
# OUT is not created.
#
# It makes the tables and the report again from the files of the run, copies the files that the
# specification lists, refuses BAM and SAM files, the evidence tables and row tables, and any file over 5 MB,
# and writes files.sha256.
set -euo pipefail

R=${RUN_DIR:-/scratch/rranallo-benavidez/retrodetector-work/run009}
W=$R/work
C=$R/RetroDetector
JOBS=41707323,41707324,41708067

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
    "$R/env/bin/python" "$R/hpc/scripts/report_tables.py" "$R/hpc/scripts/build_report.py" "$R/hpc/report/009-report.template.md"
    "$R/hpc/run/jobids.txt" "$R/hpc/run/environment/*" "$R/hpc/scripts/*.sbatch" "$R/hpc/scripts/*.py" "$R/hpc/scripts/*.sh" "$R/hpc/slurm/*"
    "$W/logs/*.time" "$W/logs/*.txt" "$W/logs/left_on_cluster.tsv" "$W/logs/not-copied.expected.sha256" "$W/logs/left-on-cluster.expected.sha256"
    "$W/evidence/w10/w10.junction_evidence.summary.json" "$W/evidence/w25/w25.junction_evidence.summary.json"
    "$W/evidence/w50/w50.junction_evidence.summary.json" "$W/evidence/w100/w100.junction_evidence.summary.json"
    "$W/evidence/w10/w10.junction_support.tsv" "$W/evidence/w25/w25.junction_support.tsv"
    "$W/evidence/w50/w50.junction_support.tsv" "$W/evidence/w100/w100.junction_support.tsv"
    "$W/windows/records.summary.tsv" "$W/windows/records.summary.json" "$W/windows/records.draw.tsv"
    "$W/windows/records.tabulation.tsv" "$W/windows/records.distance_of_the_largest_insertion.tsv" "$W/windows/records.aligned_bases.tsv"
    "$W/compare/windows.by_class.tsv" "$W/compare/windows.junctions.tsv"
    "$W/panel/evidence.w10.summary.json" "$W/panel/evidence.w10.entries.tsv" "$W/panel/evidence.w10.junctions.tsv" "$W/panel/evidence.w10.check.json"
)
NAMES="cli.w10 cli.w25 cli.w50 cli.w100 span_only.w25 span_only.w50 span_only.w100"
for name in $NAMES; do
    INPUTS+=("$W/genome/$name/$name.genome_support.tsv" "$W/genome/$name/$name.genome_intron_support.tsv" "$W/genome/$name/$name.genome_evidence.summary.json")
done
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
if [ -e $W/genome/cli.w10.differs.txt ]; then
    echo "genome/cli.w10.differs.txt exists: the run stopped in step D, and this script is not for that" >&2
    exit 1
fi
SACCT=$(sacct -X -n -P --format=JobID,JobName,State,Start,End,Elapsed,AllocCPUS,ReqMem,NodeList,ExitCode -j "$JOBS")
MAXRSS=$(sacct -n -P --format=JobID,MaxRSS,TotalCPU -j "$JOBS" | grep batch)
if [ -z "$SACCT" ] || [ -z "$MAXRSS" ]; then
    echo "sacct gave nothing; nothing was written" >&2
    exit 1
fi

# ---- build, in a new directory beside the destination ----
trap 'status=$?; if [ $status -ne 0 ]; then echo "failed with status $status; the partial directory is left at $TMP, and $OUT was not created" >&2; fi' EXIT
mkdir "$TMP"
mkdir "$TMP"/{evidence,windows,genome,compare,panel,provenance}
mkdir "$TMP"/provenance/{scripts,slurm,run-logs,time,environment,report,report/tables}

export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
printf '%s\n' "$SACCT" > "$TMP"/provenance/sacct.tsv
printf '%s\n' "$MAXRSS" > "$TMP"/provenance/sacct.maxrss.tsv
# the tables and the report, made again from the files of the run
$R/env/bin/python -I $R/hpc/scripts/report_tables.py $W $C "$TMP"/provenance/report/tables
$R/env/bin/python -I - "$TMP"/provenance/sacct.tsv "$TMP"/provenance/sacct.maxrss.tsv "$TMP"/provenance/report/tables/jobs.md <<'PY'
import sys
what = {"rd009_setup": "`provenance/scripts/setup.sbatch`: the two environments and the versions",
        "rd009_main": "`provenance/scripts/main.sbatch`: the checksum checks, steps A to F, and the files that stay",
        "rd009_aligned": "`provenance/scripts/aligned.sbatch`: the addition to step C"}
rss = {}
for line in open(sys.argv[2]):
    job, kb, _cpu = line.rstrip("\n").split("|")
    rss[job.split(".")[0]] = kb
lines = ["| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |", "|---|---|---|---:|---:|---|---:|---|---:|---|"]
for line in open(sys.argv[1]):
    job, name, state, start, _end, elapsed, cpus, mem, node, code = line.rstrip("\n").split("|")
    lines.append(f"| {job} | `{name}` | {what[name]} | {cpus} | {mem} | {start} | {elapsed} | {state}, {code} | {rss.get(job, '.')} | `{node}` |")
open(sys.argv[3], "w").write("From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). The memory of each command by `/usr/bin/time` is in section 11: **[ran]**\n\n" + "\n".join(lines) + "\n")
PY
$R/env/bin/python -I $R/hpc/scripts/build_report.py $R/hpc/report/009-report.template.md "$TMP"/provenance/report/tables $R "$TMP"/009-report.md
cp $R/hpc/report/009-report.template.md "$TMP"/provenance/report/

# steps A and B: the summaries and the support tables, not the evidence tables
for w in 10 25 50 100; do
    mkdir "$TMP"/evidence/w$w
    cp $W/evidence/w$w/w$w.junction_evidence.summary.json $W/evidence/w$w/w$w.junction_support.tsv "$TMP"/evidence/w$w/
done
# step C
cp $W/windows/records.summary.tsv $W/windows/records.summary.json $W/windows/records.draw.tsv $W/windows/records.tabulation.tsv \
    $W/windows/records.distance_of_the_largest_insertion.tsv $W/windows/records.aligned_bases.tsv "$TMP"/windows/
# step D: the support tables, the tables of introns, and the summaries, not the row tables
for name in $NAMES; do
    mkdir "$TMP"/genome/$name
    cp $W/genome/$name/$name.genome_support.tsv $W/genome/$name/$name.genome_intron_support.tsv $W/genome/$name/$name.genome_evidence.summary.json "$TMP"/genome/$name/
done
# steps E and F
cp $W/compare/windows.by_class.tsv $W/compare/windows.junctions.tsv "$TMP"/compare/
cp $W/panel/evidence.w10.summary.json $W/panel/evidence.w10.entries.tsv $W/panel/evidence.w10.junctions.tsv $W/panel/evidence.w10.check.json "$TMP"/panel/

# provenance. The .gitignore of the repository leaves out folders named "logs", so the logs of the run
# go under run-logs and time here.
cp $R/hpc/scripts/*.sbatch $R/hpc/scripts/*.py $R/hpc/scripts/*.sh "$TMP"/provenance/scripts/
cp $R/hpc/slurm/* "$TMP"/provenance/slurm/
cp $W/logs/*.time "$TMP"/provenance/time/
for f in $W/logs/*; do
    case $(basename $f) in left_on_cluster.tsv | *.time) ;; *) cp $f "$TMP"/provenance/run-logs/ ;; esac
done
cp $R/hpc/run/environment/* "$TMP"/provenance/environment/
cp $R/hpc/run/jobids.txt "$TMP"/provenance/
cp $W/logs/left_on_cluster.tsv "$TMP"/left-on-cluster.tsv

# ---- guards ----
bad=$(find "$TMP" -type f \( -name '*.bam' -o -name '*.bai' -o -name '*.sam' -o -name '*.fa' -o -name '*.fasta' -o -name '*.fastq' -o -name '*.gz' \
    -o -name '*.pyc' -o -name '*junction_evidence.tsv' -o -name '*genome_evidence.tsv' -o -name 'records.rows.tsv' \) -print -quit)
if [ -n "$bad" ]; then echo "refused: $bad" >&2; exit 1; fi
big=$(find "$TMP" -type f -size +5000k -print -quit)
if [ -n "$big" ]; then echo "over 5 MB: $big" >&2; exit 1; fi
ignored=$(find "$TMP" -type d \( -name logs -o -name results \) -print -quit)
if [ -n "$ignored" ]; then echo "a folder that the repository ignores: $ignored" >&2; exit 1; fi
empty=$(find "$TMP" -type d -empty -print -quit)
if [ -n "$empty" ]; then echo "empty directory: $empty" >&2; exit 1; fi
# an evidence table or a row table has the column record_number first; none may be here but the draw's
# twelve lines, which start with the column reading
rows=$(grep -l -m1 -P '^record_number\t' -r "$TMP" --include='*.tsv' || true)
if [ -n "$rows" ]; then echo "an evidence table or a row table: $rows" >&2; exit 1; fi
# the files of step F that are in the folder are those that run 007 published
cmp "$TMP"/panel/evidence.w10.entries.tsv $C/docs/dev/run-reports/007/panel/detector.run003.entries.tsv
cmp "$TMP"/panel/evidence.w10.junctions.tsv $C/docs/dev/run-reports/007/panel/detector.run003.junctions.tsv

(cd "$TMP" && find . -type f ! -name files.sha256 | sed 's#^\./##' | LC_ALL=C sort | xargs sha256sum > files.sha256)

# ---- the last step: give the directory its name ----
if [ -e "$OUT" ] || [ -L "$OUT" ]; then
    echo "refused: $OUT appeared while this script ran; the result is left at $TMP" >&2
    exit 1
fi
mv -T "$TMP" "$OUT"
echo "files: $(find "$OUT" -type f | wc -l)  size: $(du -sh "$OUT" | cut -f1)  largest: $(find "$OUT" -type f -printf '%s %p\n' | sort -n | tail -1)"
