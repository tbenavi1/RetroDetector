#!/usr/bin/env bash
# Run 011: put the deliverable directory together.
#
#     assemble_report_dir.sh OUT
#
# OUT must not exist. The script deletes nothing: it checks that its inputs are there before it
# writes anything, builds the directory as OUT.partial.PID beside the destination, and renames
# it to OUT as its last step. If a step fails, the partial directory stays for inspection and
# OUT is not created.
#
# It makes the tables and the report again from the files of the run, copies the files that the
# specification lists, refuses the tables of rows and any file over 5 MB, and writes files.sha256.
set -euo pipefail

R=${RUN_DIR:-/scratch/rranallo-benavidez/retrodetector-work/run011}
W=$R/work
C=$R/RetroDetector
JOBS=41708681,41708682,41708725,41708742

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
    "$R/env/bin/python" "$R/hpc/scripts/report_tables.py" "$R/hpc/scripts/build_report.py" "$R/hpc/report/011-report.template.md"
    "$R/hpc/run/jobids.txt" "$R/hpc/run/environment/*" "$R/hpc/scripts/*.sbatch" "$R/hpc/scripts/*.py" "$R/hpc/scripts/*.sh" "$R/hpc/slurm/*"
    "$W/logs/*.time" "$W/logs/*.txt" "$W/logs/*.tsv" "$W/logs/*.sha256" "$W/logs/left_on_cluster.tsv"
    "$W/logs/A.comparison.txt" "$W/logs/B.comparison.txt"
    "$W/readings/check.json" "$W/readings/places.summary.json" "$W/readings/places.introns.tsv"
    "$W/all/probe50.summary.json" "$W/all/probe50.introns.tsv" "$W/opposed/probe50.summary.json"
    "$W/addition/rows_and_readings.tsv" "$W/addition/rows_and_readings.read_names_at_junctions.tsv"
    "$W/addition/readings_and_their_rows.tsv" "$W/addition/readings_and_their_rows.patterns.tsv"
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
if compgen -G "$W/logs/*.first_lines_that_differ.txt" > /dev/null; then
    echo "a comparison found a difference: the run stopped there, and this script is not for that" >&2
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
mkdir "$TMP"/{readings,all,addition,provenance}
mkdir "$TMP"/provenance/{scripts,slurm,run-logs,time,environment,report,report/tables}

export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
printf '%s\n' "$SACCT" > "$TMP"/provenance/sacct.tsv
printf '%s\n' "$MAXRSS" > "$TMP"/provenance/sacct.maxrss.tsv
# the tables and the report, made again from the files of the run
$R/env/bin/python -I $R/hpc/scripts/report_tables.py $W $C "$TMP"/provenance/report/tables
$R/env/bin/python -I - "$TMP"/provenance/sacct.tsv "$TMP"/provenance/sacct.maxrss.tsv "$TMP"/provenance/report/tables/jobs.md <<'PY'
import sys
what = {"rd011_setup": "`provenance/scripts/setup.sbatch`: the environment and the versions",
        "rd011_main": "`provenance/scripts/main.sbatch`: the checksum checks, steps A to C, and the files that stay",
        "rd011_addition": "`provenance/scripts/addition.sbatch`: the first added tabulation",
        "rd011_addition2": "`provenance/scripts/addition2.sbatch`: the second added tabulation"}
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
$R/env/bin/python -I $R/hpc/scripts/build_report.py $R/hpc/report/011-report.template.md "$TMP"/provenance/report/tables $R "$TMP"/011-report.md
cp $R/hpc/report/011-report.template.md "$TMP"/provenance/report/

# steps B and C: the check, the summaries, and the tables of introns, not the tables of rows
cp $W/readings/check.json $W/readings/places.summary.json $W/readings/places.introns.tsv "$TMP"/readings/
cp $W/all/probe50.summary.json $W/all/probe50.introns.tsv "$TMP"/all/
# the additions of the HPC agent
cp $W/addition/rows_and_readings.tsv $W/addition/rows_and_readings.read_names_at_junctions.tsv \
    $W/addition/readings_and_their_rows.tsv $W/addition/readings_and_their_rows.patterns.tsv "$TMP"/addition/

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
    -o -name '*.pyc' -o -name '*junction_evidence.tsv' -o -name '*genome_evidence.tsv' -o -name '*.rows.tsv' -o -name '*.readings.tsv' \) -print -quit)
if [ -n "$bad" ]; then echo "refused: $bad" >&2; exit 1; fi
big=$(find "$TMP" -type f -size +5000k -print -quit)
if [ -n "$big" ]; then echo "over 5 MB: $big" >&2; exit 1; fi
ignored=$(find "$TMP" -type d \( -name logs -o -name results \) -print -quit)
if [ -n "$ignored" ]; then echo "a folder that the repository ignores: $ignored" >&2; exit 1; fi
empty=$(find "$TMP" -type d -empty -print -quit)
if [ -n "$empty" ]; then echo "empty directory: $empty" >&2; exit 1; fi
# a table of rows has the column read_name; none may be here
rows=$(grep -l -m1 -P '(^|\t)read_name(\t|$)' -r "$TMP" --include='*.tsv' || true)
if [ -n "$rows" ]; then echo "a table of rows: $rows" >&2; exit 1; fi
# the summary of step A that the run made is the committed one
cmp $W/opposed/probe50.summary.json $C/docs/dev/benchmarks/opposed_readings/probe50.summary.json

(cd "$TMP" && find . -type f ! -name files.sha256 | sed 's#^\./##' | LC_ALL=C sort | xargs sha256sum > files.sha256)

# ---- the last step: give the directory its name ----
if [ -e "$OUT" ] || [ -L "$OUT" ]; then
    echo "refused: $OUT appeared while this script ran; the result is left at $TMP" >&2
    exit 1
fi
mv -T "$TMP" "$OUT"
echo "files: $(find "$OUT" -type f | wc -l)  size: $(du -sh "$OUT" | cut -f1)  largest: $(find "$OUT" -type f -printf '%s %p\n' | sort -n | tail -1)"
