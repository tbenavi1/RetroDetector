#!/usr/bin/env bash
# Run 008: put the deliverable directory together.
#
#     assemble_report_dir.sh OUT
#
# OUT must not exist. The script deletes nothing: it checks that its inputs are there before it
# writes anything, builds the directory as OUT.partial.PID beside the destination, and renames
# it to OUT as its last step. If a step fails, the partial directory stays for inspection and
# OUT is not created.
#
# It makes the tables and the report again from the files of the run, copies the files that the
# specification lists, refuses any FASTQ or compressed file and any file over 5 MB, and writes
# files.sha256. It opens no FASTQ file: it reads the tables, statuses, measurements, and logs
# that the jobs wrote.
set -euo pipefail

R=${RUN_DIR:-/scratch/rranallo-benavidez/retrodetector-work/run008}
W=$R/work
C=$R/RetroDetector
JOBS=$(grep -o '=[0-9]*' $R/hpc/run/jobids.txt | tr -d '=' | paste -sd,)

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
    "$R/env/bin/python" "$R/hpc/scripts/report_tables.py" "$R/hpc/scripts/build_report.py" "$R/hpc/report/008-report.template.md"
    "$R/hpc/run/jobids.txt" "$R/hpc/run/environment/*" "$R/hpc/scripts/*" "$R/hpc/slurm/*"
    "$W/archive/*.tsv" "$W/status/*.json" "$W/mates/*.json" "$W/preflight.runs.tsv" "$W/preflight.lines.tsv"
    "$W/logs/archive.txt" "$W/logs/measure.txt" "$W/logs/summarize.txt" "$W/logs/fetch.tsv" "$W/logs/commit.txt"
    "$W/logs/left_on_cluster.tsv" "$W/logs/bytes_on_scratch.txt" "$W/logs/measure.*.time"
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
SACCT=$(sacct -X -n -P --format=JobID,JobName,State,Start,End,Elapsed,AllocCPUS,ReqMem,NodeList,ExitCode -j "$JOBS" | sed -E 's/CANCELLED by [0-9]+/CANCELLED by the user/')
MAXRSS=$(sacct -n -P --format=JobID,MaxRSS,TotalCPU -j "$JOBS" | grep batch)
if [ -z "$SACCT" ] || [ -z "$MAXRSS" ]; then
    echo "sacct gave nothing; nothing was written" >&2
    exit 1
fi

# ---- build, in a new directory beside the destination ----
trap 'status=$?; if [ $status -ne 0 ]; then echo "failed with status $status; the partial directory is left at $TMP, and $OUT was not created" >&2; fi' EXIT
mkdir "$TMP"
mkdir "$TMP"/{archive,status,mates,run-logs,provenance}
mkdir "$TMP"/provenance/{scripts,slurm,environment,report,report/tables}

export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
printf '%s\n' "$SACCT" > "$TMP"/provenance/sacct.tsv
printf '%s\n' "$MAXRSS" > "$TMP"/provenance/sacct.maxrss.tsv
# the tables and the report, made again from the files of the run
$R/env/bin/python -I $R/hpc/scripts/report_tables.py $W $C "$TMP"/provenance/report/tables
$R/env/bin/python -I - "$TMP"/provenance/sacct.tsv "$TMP"/provenance/sacct.maxrss.tsv "$TMP"/provenance/report/tables/jobs.md <<'PY'
import sys
what = {"rd008_setup": "`provenance/scripts/setup.sbatch`: the environment and the versions",
        "rd008_fetch": "`provenance/scripts/fetch.sbatch`: step A, and the start of step B on one connection (section 4, deviation 1)",
        "rd008_files": "`provenance/scripts/fetch_files.sbatch`: step B, the files of one run",
        "rd008_verify": "`provenance/scripts/verify.sbatch`: step B, the checksums and the one second fetch",
        "rd008_measure": "`provenance/scripts/measure.sbatch`: step C, one task for each run",
        "rd008_summary": "`provenance/scripts/summary.sbatch`: step D, and the checksums of the files that stay"}
rss = {}
for line in open(sys.argv[2]):
    job, kb, _cpu = line.rstrip("\n").split("|")
    rss[job.split(".")[0]] = kb
lines = ["| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |", "|---|---|---|---:|---:|---|---:|---|---:|---|"]
for line in open(sys.argv[1]):
    job, name, state, start, _end, elapsed, cpus, mem, node, code = line.rstrip("\n").split("|")
    lines.append(f"| {job} | `{name}` | {what[name]} | {cpus} | {mem} | {start} | {elapsed} | {state}, {code} | {rss.get(job, '.')} | `{node}` |")
open(sys.argv[3], "w").write("From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`): **[ran]**\n\n" + "\n".join(lines) + "\n")
PY
$R/env/bin/python -I $R/hpc/scripts/build_report.py $R/hpc/report/008-report.template.md "$TMP"/provenance/report/tables $R "$TMP"/008-report.md
cp $R/hpc/report/008-report.template.md "$TMP"/provenance/report/

# deliverables 2 to 4. The .gitignore of the repository leaves out folders named "logs", so the
# logs/ of the specification is run-logs/ here.
cp $W/archive/*.tsv "$TMP"/archive/
cp $W/status/*.json "$TMP"/status/
cp $W/mates/*.json "$TMP"/mates/
cp $W/preflight.runs.tsv $W/preflight.lines.tsv "$TMP"/
cp -r $W/logs/. "$TMP"/run-logs/
cp $W/logs/left_on_cluster.tsv "$TMP"/left-on-cluster.tsv

# provenance
cp $R/hpc/scripts/* "$TMP"/provenance/scripts/
cp $R/hpc/slurm/* "$TMP"/provenance/slurm/
cp $R/hpc/run/environment/* "$TMP"/provenance/environment/
cp $R/hpc/run/jobids.txt "$TMP"/provenance/

# ---- guards ----
# by the end of the name: the logs of the fetches are named after the files (NAME.fastq.gz.first.err)
bad=$(find "$TMP" -type f \( -name '*.fastq' -o -name '*.fq' -o -name '*.gz' -o -name '*.part' -o -name '*.bam' -o -name '*.sam' -o -name '*.fa' -o -name '*.fasta' -o -name '*.pyc' \) -print -quit)
if [ -n "$bad" ]; then echo "refused: $bad" >&2; exit 1; fi
big=$(find "$TMP" -type f -size +5000k -print -quit)
if [ -n "$big" ]; then echo "over 5 MB: $big" >&2; exit 1; fi
ignored=$(find "$TMP" -type d \( -name logs -o -name results \) -print -quit)
if [ -n "$ignored" ]; then echo "a folder that the repository ignores: $ignored" >&2; exit 1; fi
find "$TMP" -type f -empty > "$TMP.empty-files" || true
empty=$(find "$TMP" -type d -empty -print -quit)
if [ -n "$empty" ]; then echo "empty directory: $empty" >&2; exit 1; fi
# no file here holds a record of a read: a FASTQ record has a line that is only "+"
reads=$(grep -l -m1 -x -e '+' -r "$TMP" || true)
if [ -n "$reads" ]; then echo "a file with a line that is only '+': $reads" >&2; exit 1; fi
# twelve tables and twelve statuses, and the statuses and measurements are those of the jobs, byte for byte
[ "$(ls "$TMP"/archive | wc -l)" -eq "$(ls $W/archive | wc -l)" ]
[ "$(ls "$TMP"/status | wc -l)" -eq 12 ]
for f in $W/status/*.json $W/mates/*.json $W/archive/*.tsv; do cmp "$f" "$TMP"/$(basename $(dirname $f))/$(basename $f); done
cmp $W/preflight.runs.tsv "$TMP"/preflight.runs.tsv
cmp $W/preflight.lines.tsv "$TMP"/preflight.lines.tsv
if [ -n "$(git -C $C status --porcelain)" ]; then echo "the checkout has a change" >&2; exit 1; fi

(cd "$TMP" && find . -type f ! -name files.sha256 | sed 's#^\./##' | LC_ALL=C sort | xargs sha256sum > files.sha256)

# ---- the last step: give the directory its name ----
if [ -e "$OUT" ] || [ -L "$OUT" ]; then
    echo "refused: $OUT appeared while this script ran; the result is left at $TMP" >&2
    exit 1
fi
mv -T "$TMP" "$OUT"
echo "files: $(find "$OUT" -type f | wc -l)  size: $(du -sh "$OUT" | cut -f1)  largest: $(find "$OUT" -type f -printf '%s %p\n' | sort -n | tail -1)"
echo "empty files (listed beside the directory in $(basename "$OUT").partial.$$.empty-files): $(wc -l < "$TMP.empty-files")"
