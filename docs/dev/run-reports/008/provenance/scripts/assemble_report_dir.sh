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
#
# The run had five parts. The state after the first pass, which the partial report gave (commit
# 61ad68f, built by provenance/report/assemble_report_dir.partial-report.sh into deliver/008-final),
# is in WORK/first-pass and goes to first-pass/ of the folder, with the partial report itself.
# This script stops if those files are not the files of the partial report. The states after the
# correction and after each of the two files that were fetched again are in WORK/after-correction,
# WORK/after-first-refetch, and WORK/after-second-refetch: their statuses, measurements, tables, and the logs of the summary go
# to folders of the same names.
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
    "$W/first-pass/status/*.json" "$W/first-pass/mates/*.json" "$W/first-pass/preflight.runs.tsv" "$W/first-pass/preflight.lines.tsv" "$W/first-pass/logs/left_on_cluster.tsv"
    "$W/logs/correction/*.line" "$W/logs/correction/*.archive.txt" "$W/logs/status-before-correction/*.json"
    "$R/deliver/008-final/008-report.md" "$R/hpc/report/correction_fetch.as-proposed.sbatch" "$R/hpc/report/report_tables.partial-report.py" "$R/hpc/report/assemble_report_dir.partial-report.sh"
    "$R/hpc/report/refetch_verify.as-first-submitted.sbatch" "$R/hpc/report/008-report.template.partial-report.md"
    "$W/after-correction/status/*.json" "$W/after-correction/mates/*.json" "$W/after-correction/preflight.runs.tsv" "$W/after-correction/preflight.lines.tsv" "$W/after-correction/logs/summarize.txt"
    "$W/after-first-refetch/status/*.json" "$W/after-first-refetch/mates/*.json" "$W/after-first-refetch/preflight.runs.tsv" "$W/after-first-refetch/preflight.lines.tsv" "$W/after-first-refetch/logs/summarize.txt"
    "$W/after-second-refetch/status/*.json" "$W/after-second-refetch/mates/*.json" "$W/after-second-refetch/preflight.runs.tsv" "$W/after-second-refetch/preflight.lines.tsv" "$W/after-second-refetch/logs/summarize.txt"
    "$W/after-second-refetch/logs/refetch/*.archive.txt" "$W/after-second-refetch/logs/refetch/*.cmp.txt"
    "$W/logs/compare-bytes/*.stretches.tsv" "$W/logs/compare-bytes/*.message.tsv" "$W/logs/compare-bytes/*.ranges.md5.tsv" "$W/logs/repair/*.patched.tsv" "$W/logs/repair/*.compare.after.txt"
    "$W/logs/refetch/*.archive.txt" "$W/logs/refetch/*.cmp.txt" "$W/logs/refetch-ranges/*.ranges.tsv" "$W/logs/refetch-ranges/*.attempts.tsv" "$W/logs/set_aside.tsv"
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
mkdir "$TMP"/{archive,status,mates,run-logs,provenance,first-pass,after-correction,after-first-refetch,after-second-refetch}
mkdir "$TMP"/first-pass/{status,mates,run-logs}
mkdir "$TMP"/{after-correction,after-first-refetch,after-second-refetch}/{status,mates,run-logs}
mkdir "$TMP"/provenance/{scripts,slurm,environment,report,report/tables}

export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
printf '%s\n' "$SACCT" > "$TMP"/provenance/sacct.tsv
printf '%s\n' "$MAXRSS" > "$TMP"/provenance/sacct.maxrss.tsv
# the tables and the report, made again from the files of the run
$R/env/bin/python -I $R/hpc/scripts/report_tables.py $W $C "$TMP"/provenance/report/tables
$R/env/bin/python -I - "$TMP"/provenance/sacct.tsv "$TMP"/provenance/sacct.maxrss.tsv "$TMP"/provenance/report/tables/jobs.md <<'PY'
import sys
what = {"rd008_setup": "`provenance/scripts/setup.sbatch`: the environment and the versions",
        "rd008_fetch": "`provenance/scripts/fetch.sbatch`: step A, and the start of step B on one connection (section 4, point 11)",
        "rd008_files": "`provenance/scripts/fetch_files.sbatch`: step B, the files of one run",
        "rd008_verify": "`provenance/scripts/verify.sbatch`: step B, the checksums and the one second fetch",
        "rd008_correction": "`provenance/scripts/correction_fetch.sbatch`: the correction, the files of one run and the `archive` command for it",
        "rd008_refetch": "`provenance/scripts/refetch.sbatch`: one file again from its first byte, on one connection",
        "rd008_refetch_verify": "`provenance/scripts/refetch_verify.sbatch`: the state before is copied, then the `archive` command for the run and `cmp` with the file that was set aside",
        "rd008_refetch_ranges": "`provenance/scripts/refetch_ranges.sbatch`: one file again from its first byte, in eight byte ranges at the same time",
        "rd008_refetch_ranges_rest": "`provenance/scripts/refetch_ranges_rest.sbatch`: the two ranges that the job before gave up on, and the file put together",
        "rd008_compare_bytes": "`provenance/scripts/compare_bytes.sbatch`: every stretch of bytes in which the copies of the two files differ",
        "rd008_repair": "`provenance/scripts/repair_from_copies.sbatch`: `SRR835228_2.fastq.gz` put together from its two copies",
        "rd008_set_aside": "`provenance/scripts/set_aside_sums.sbatch`: sizes and checksums of the files of `set-aside/` and `fetch-ranges/`",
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
cp $R/hpc/report/008-report.template.md $R/hpc/report/correction_fetch.as-proposed.sbatch $R/hpc/report/report_tables.partial-report.py $R/hpc/report/assemble_report_dir.partial-report.sh \
    $R/hpc/report/refetch_verify.as-first-submitted.sbatch $R/hpc/report/008-report.template.partial-report.md "$TMP"/provenance/report/

# the first pass: the files of the partial report
cp $W/first-pass/status/*.json "$TMP"/first-pass/status/
cp $W/first-pass/mates/*.json "$TMP"/first-pass/mates/
cp $W/first-pass/preflight.runs.tsv $W/first-pass/preflight.lines.tsv "$TMP"/first-pass/
cp -r $W/first-pass/logs/. "$TMP"/first-pass/run-logs/
cp $W/first-pass/logs/left_on_cluster.tsv "$TMP"/first-pass/left-on-cluster.tsv
cp $R/deliver/008-final/008-report.md "$TMP"/first-pass/008-report.md
for f in status mates run-logs; do diff -r -q $R/deliver/008-final/$f "$TMP"/first-pass/$f; done
for f in preflight.runs.tsv preflight.lines.tsv left-on-cluster.tsv; do cmp $R/deliver/008-final/$f "$TMP"/first-pass/$f; done

# the states after the correction and after the first file that was fetched again
for state in after-correction after-first-refetch after-second-refetch; do
    cp $W/$state/status/*.json "$TMP"/$state/status/
    cp $W/$state/mates/*.json "$TMP"/$state/mates/
    cp $W/$state/preflight.runs.tsv $W/$state/preflight.lines.tsv "$TMP"/$state/
    cp $W/$state/logs/summarize.txt $W/$state/logs/measure.txt $W/$state/logs/left_on_cluster.tsv $W/$state/logs/bytes_on_scratch.txt "$TMP"/$state/run-logs/
done

# what the archive command and cmp said of the copy that was fetched in ranges, before the file was put together
mkdir "$TMP"/after-second-refetch/run-logs/refetch
cp $W/after-second-refetch/logs/refetch/SRR835228.archive.txt $W/after-second-refetch/logs/refetch/SRR835228_2.fastq.gz.cmp.txt "$TMP"/after-second-refetch/run-logs/refetch/

# deliverables 2 to 4. The .gitignore of the repository leaves out folders named "logs", so the
# logs/ of the specification is run-logs/ here.
cp $W/archive/*.tsv "$TMP"/archive/
cp $W/status/*.json "$TMP"/status/
cp $W/mates/*.json "$TMP"/mates/
cp $W/preflight.runs.tsv $W/preflight.lines.tsv "$TMP"/
cp -r $W/logs/. "$TMP"/run-logs/
cp $W/logs/left_on_cluster.tsv "$TMP"/left-on-cluster.tsv
cp $W/logs/set_aside.tsv "$TMP"/left-on-cluster.set-aside.tsv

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
