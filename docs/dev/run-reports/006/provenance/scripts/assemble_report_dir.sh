#!/usr/bin/env bash
# Run 006: put the deliverable directory together.
#
#     assemble_report_dir.sh OUT
#
# OUT must not exist. The script deletes nothing: it checks that its inputs are there before it
# writes anything, builds the directory as OUT.partial.PID beside the destination, and renames
# it to OUT as its last step. If a step fails, the partial directory stays for inspection and
# OUT is not created.
#
# It makes the tables and the report again from the files of the run, copies the files that the
# specification lists, refuses BAM and SAM files, the evidence tables, and any file over 5 MB,
# and writes files.sha256.
set -euo pipefail

R=${RUN_DIR:-/scratch/rranallo-benavidez/retrodetector-work/run006}
W=$R/work
C=$R/RetroDetector
JOBS=41688246,41688297,41688908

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
    "$R/env/bin/python" "$R/hpc/scripts/report_tables.py" "$R/hpc/scripts/build_report.py" "$R/hpc/report/006-report.template.md"
    "$R/hpc/run/jobids.txt" "$R/hpc/run/environment/*" "$R/hpc/scripts/*" "$R/hpc/slurm/*"
    "$W/logs/*.time" "$W/logs/*.txt" "$W/logs/left_on_cluster.tsv" "$W/logs/inputs.sha256.tsv" "$W/logs/not-copied.expected.sha256"
    "$W/evidence/ont_run001/ont_run001.junction_evidence.summary.json"
    "$W/genome/ont_run001.probe50/ont_run001.probe50.genome_evidence.summary.json" "$W/genome/ont_run001.probe50/ont_run001.probe50.genome_support.tsv"
    "$W/genome/ont_run001.probe25/ont_run001.probe25.genome_evidence.summary.json" "$W/genome/ont_run001.probe25/ont_run001.probe25.genome_support.tsv"
    "$W/genome/ont_run001.probe100/ont_run001.probe100.genome_evidence.summary.json" "$W/genome/ont_run001.probe100/ont_run001.probe100.genome_support.tsv"
    "$W/compare/probe*.by_class.tsv" "$W/compare/probe*.junctions.tsv"
    "$W/reads/probe*.cross.tsv" "$W/reads/probe*.junctions.tsv" "$W/reads/probe*.summary.json" "$W/reads/probe*.for_review.tsv"
    "$W/reads/probe*.opposed.tsv" "$W/reads/probe50.for_review.records.txt" "$W/reach/run003_reach_rules.tsv"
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
SACCT=$(sacct -X -n -P --format=JobID,JobName,State,Start,End,Elapsed,AllocCPUS,ReqMem,NodeList,ExitCode -j "$JOBS")
MAXRSS=$(sacct -n -P --format=JobID,MaxRSS,TotalCPU -j "$JOBS" | grep batch)
if [ -z "$SACCT" ] || [ -z "$MAXRSS" ]; then
    echo "sacct gave nothing; nothing was written" >&2
    exit 1
fi

# ---- build, in a new directory beside the destination ----
trap 'status=$?; if [ $status -ne 0 ]; then echo "failed with status $status; the partial directory is left at $TMP, and $OUT was not created" >&2; fi' EXIT
mkdir "$TMP"
mkdir "$TMP"/{evidence,genome,compare,reads,reach,provenance}
mkdir "$TMP"/provenance/{scripts,slurm,run-logs,time,environment,report,report/tables}

export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
printf '%s\n' "$SACCT" > "$TMP"/provenance/sacct.tsv
printf '%s\n' "$MAXRSS" > "$TMP"/provenance/sacct.maxrss.tsv
# the tables and the report, made again from the files of the run
$R/env/bin/python $R/hpc/scripts/report_tables.py $W $C "$TMP"/provenance/report/tables
$R/env/bin/python - "$TMP"/provenance/sacct.tsv "$TMP"/provenance/sacct.maxrss.tsv "$TMP"/provenance/report/tables/jobs.md <<'PY'
import sys
what = {"rd006_setup": "`provenance/scripts/setup.sbatch`: the two environments and the versions",
        "rd006_main": "`provenance/scripts/main.sbatch`: the checksum checks and steps A to G",
        "rd006_sha": "`provenance/scripts/checksums.sbatch`: the files that stay on the cluster"}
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
$R/env/bin/python $R/hpc/scripts/build_report.py $R/hpc/report/006-report.template.md "$TMP"/provenance/report/tables $R "$TMP"/006-report.md
cp $R/hpc/report/006-report.template.md "$TMP"/provenance/report/

# step A: the summary, not the evidence table
cp $W/evidence/ont_run001/ont_run001.junction_evidence.summary.json "$TMP"/evidence/
# step C: the summaries and the support tables, not the genome evidence tables
for probe in 50 25 100; do
    cp $W/genome/ont_run001.probe$probe/ont_run001.probe$probe.genome_evidence.summary.json \
        $W/genome/ont_run001.probe$probe/ont_run001.probe$probe.genome_support.tsv "$TMP"/genome/
done
# steps D to G
cp $W/compare/probe*.by_class.tsv $W/compare/probe*.junctions.tsv "$TMP"/compare/
cp $W/reads/probe*.cross.tsv $W/reads/probe*.junctions.tsv $W/reads/probe*.summary.json $W/reads/probe*.for_review.tsv \
    $W/reads/probe*.opposed.tsv $W/reads/probe50.for_review.records.txt "$TMP"/reads/
cp $W/reach/run003_reach_rules.tsv "$TMP"/reach/
if [ -e $W/reach/difference.txt ]; then cp $W/reach/difference.txt "$TMP"/reach/; fi

# provenance. The .gitignore of the repository leaves out folders named "logs", so the logs of the run
# go under run-logs and time here.
cp $R/hpc/scripts/* "$TMP"/provenance/scripts/
cp $R/hpc/slurm/* "$TMP"/provenance/slurm/
cp $W/logs/*.time "$TMP"/provenance/time/
for f in $W/logs/*; do
    case $(basename $f) in left_on_cluster.tsv | *.time) ;; *) cp $f "$TMP"/provenance/run-logs/ ;; esac
done
cp $R/hpc/run/environment/* "$TMP"/provenance/environment/
cp $R/hpc/run/jobids.txt "$TMP"/provenance/
cp $W/logs/left_on_cluster.tsv "$TMP"/left-on-cluster.tsv

# ---- guards ----
bad=$(find "$TMP" -type f \( -name '*.bam' -o -name '*.bai' -o -name '*.sam' -o -name '*.fa' -o -name '*.fasta' -o -name '*.fastq*' -o -name '*.gz' \
    -o -name '*.pyc' -o -name '*junction_evidence.tsv' -o -name '*genome_evidence.tsv' -o -name 'read_names.txt' \) | head)
if [ -n "$bad" ]; then echo "refused: $bad" >&2; exit 1; fi
big=$(find "$TMP" -type f -size +5000k | head)
if [ -n "$big" ]; then echo "over 5 MB: $big" >&2; exit 1; fi
ignored=$(find "$TMP" -type d \( -name logs -o -name results \) | head)
if [ -n "$ignored" ]; then echo "a folder that the repository ignores: $ignored" >&2; exit 1; fi
empty=$(find "$TMP" -type d -empty | head)
if [ -n "$empty" ]; then echo "empty directory: $empty" >&2; exit 1; fi
# an evidence table has the column record_number first; none may be here under another name
rows=$(grep -l -m1 -P '^record_number\tread_group\tread_name\t' -r "$TMP" --include='*.tsv' | head || true)
if [ -n "$rows" ]; then echo "an evidence table: $rows" >&2; exit 1; fi

(cd "$TMP" && find . -type f ! -name files.sha256 | sed 's#^\./##' | LC_ALL=C sort | xargs sha256sum > files.sha256)

# ---- the last step: give the directory its name ----
if [ -e "$OUT" ] || [ -L "$OUT" ]; then
    echo "refused: $OUT appeared while this script ran; the result is left at $TMP" >&2
    exit 1
fi
mv -T "$TMP" "$OUT"
echo "files: $(find "$OUT" -type f | wc -l)  size: $(du -sh "$OUT" | cut -f1)  largest: $(find "$OUT" -type f -printf '%s %p\n' | sort -n | tail -1)"
