#!/usr/bin/env bash
# Run 007: put the deliverable directory together.
#
#     assemble_report_dir.sh OUT
#
# OUT must not exist. The script deletes nothing: it checks that its inputs are there before it
# writes anything, builds the directory as OUT.partial.PID beside the destination, and renames
# it to OUT as its last step. If a step fails, the partial directory stays for inspection and
# OUT is not created.
#
# It makes the tables and the report again from the files of the run, copies the files that the
# specification lists, refuses FASTA, BAM, and SAM files, the junction row tables, and any file
# over 5 MB, and writes files.sha256. It runs no comparison with the panel: it reads the files of
# panel/ that the one job of steps F to H wrote. It stops if the freeze record is not the file
# whose digest that job recorded before its first comparison.
set -euo pipefail

R=${RUN_DIR:-/scratch/rranallo-benavidez/retrodetector-work/run007}
W=$R/work
C=$R/RetroDetector
JOBS=41688247,41688357,41689442,41690233,41690282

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
    "$R/env/bin/python" "$R/hpc/scripts/report_tables.py" "$R/hpc/scripts/build_report.py" "$R/hpc/report/007-report.template.md"
    "$R/hpc/report/freeze-record.md" "$R/hpc/report/freeze-record.sha256.before-panel.txt"
    "$R/hpc/run/jobids.txt" "$R/hpc/run/environment/*" "$R/hpc/run/left_on_cluster.tsv" "$R/hpc/run/inputs.sha256.tsv" "$R/hpc/scripts/*" "$R/hpc/slurm/*"
    "$W/logs/*.time" "$W/logs/*.txt" "$W/logs/commit.txt" "$W/logs/rule.sha256" "$W/logs/compared.sha256" "$W/logs/panel.freeze-record.sha256"
    "$W/rows/*.summary.json" "$W/summary/*.summary.json" "$W/summary/*.ref.control.tsv" "$W/control/*.ref.tsv"
    "$W/places/*.places.tsv" "$W/places/k11_w3_vs_k13_w5.*.not_set_aside.json" "$W/places/k11_w3_vs_k13_w5.*.not_set_aside.only_*.tsv"
    "$W/alleles/k11_w3/*.alleles.tsv" "$W/alleles/k11_w3/*.summary.json" "$W/alleles/k13_w5/*.alleles.tsv" "$W/alleles/k13_w5/*.summary.json"
    "$W/panel/truth.k11_w3.summary.json" "$W/panel/truth.k13_w5.summary.json" "$W/panel/detector.run003.summary.json" "$W/panel/legacy.run001.summary.json"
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
# the freeze record must be the file that the job of steps F to H found before its first comparison
recorded=$(head -n 1 $W/logs/panel.freeze-record.sha256 | cut -d ' ' -f 1)
now=$(sha256sum $R/hpc/report/freeze-record.md | cut -d ' ' -f 1)
if [ "$recorded" != "$now" ]; then
    echo "refused: the freeze record is not the file that the job of steps F to H recorded ($recorded)" >&2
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
mkdir "$TMP"/{rows,summary,control,places,alleles,alleles/k11_w3,alleles/k13_w5,panel,provenance}
mkdir "$TMP"/provenance/{scripts,slurm,run-logs,environment,report,report/tables}

export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
printf '%s\n' "$SACCT" > "$TMP"/provenance/sacct.tsv
printf '%s\n' "$MAXRSS" > "$TMP"/provenance/sacct.maxrss.tsv
# the tables and the report, made again from the files of the run
$R/env/bin/python -I $R/hpc/scripts/report_tables.py $W $C "$TMP"/provenance/report/tables
$R/env/bin/python -I - "$TMP"/provenance/sacct.tsv "$TMP"/provenance/sacct.maxrss.tsv "$TMP"/provenance/report/tables/jobs.md <<'PY'
import sys
what = {"41688247": "`provenance/scripts/setup.sbatch`: the two environments and the versions",
        "41688357": "`provenance/scripts/main.sbatch`: never started (section 5.3, deviation 2)",
        "41689442": "`provenance/scripts/main.sbatch`: steps 0 to E",
        "41690233": "`provenance/scripts/panel.sbatch`: steps F, G, and H",
        "41690282": "`provenance/scripts/checksums.sbatch`: the files that stay on the cluster"}
rss = {}
for line in open(sys.argv[2]):
    job, kb, _cpu = line.rstrip("\n").split("|")
    rss[job.split(".")[0]] = kb
lines = ["| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |", "|---|---|---|---:|---:|---|---:|---|---:|---|"]
for line in open(sys.argv[1]):
    job, name, state, start, _end, elapsed, cpus, mem, node, code = line.rstrip("\n").split("|")
    lines.append(f"| {job} | `{name}` | {what[job]} | {cpus} | {mem} | {start} | {elapsed} | {state}, {code} | {rss.get(job, '.')} | `{node}` |")
open(sys.argv[3], "w").write("From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`): **[ran]**\n\n" + "\n".join(lines) + "\n")
PY
$R/env/bin/python -I $R/hpc/scripts/build_report.py $R/hpc/report/007-report.template.md "$TMP"/provenance/report/tables $R "$TMP"/007-report.md
cp $R/hpc/report/007-report.template.md $R/hpc/report/freeze-record.md $R/hpc/report/freeze-record.sha256.before-panel.txt "$TMP"/provenance/report/

# deliverables 2 to 4
cp $W/rows/*.summary.json "$TMP"/rows/
cp $W/summary/*.summary.json $W/summary/*.ref.control.tsv "$TMP"/summary/
cp $W/control/*.ref.tsv "$TMP"/control/
cp $W/places/*.places.tsv $W/places/k11_w3_vs_k13_w5.*.not_set_aside.json $W/places/k11_w3_vs_k13_w5.*.not_set_aside.only_*.tsv "$TMP"/places/
for setting in k11_w3 k13_w5; do
    cp $W/alleles/$setting/*.alleles.tsv $W/alleles/$setting/*.summary.json "$TMP"/alleles/$setting/
done
cp $W/panel/* "$TMP"/panel/

# provenance. The .gitignore of the repository leaves out folders named "logs", so the logs of the run
# go under run-logs here.
cp $R/hpc/scripts/* "$TMP"/provenance/scripts/
cp $R/hpc/slurm/* "$TMP"/provenance/slurm/
cp $W/logs/* "$TMP"/provenance/run-logs/
cp $R/hpc/run/inputs.sha256.tsv "$TMP"/provenance/run-logs/
cp $R/hpc/run/environment/* "$TMP"/provenance/environment/
cp $R/hpc/run/jobids.txt "$TMP"/provenance/
cp $R/hpc/run/left_on_cluster.tsv "$TMP"/left-on-cluster.tsv

# ---- guards ----
bad=$(find "$TMP" -type f \( -name '*.bam' -o -name '*.bai' -o -name '*.sam' -o -name '*.fa' -o -name '*.fasta' -o -name '*.fastq*' -o -name '*.gz' \
    -o -name '*.pyc' -o -name '*.junctions.tsv' -o -name '*.per_junction.tsv' \) ! -path "$TMP/panel/*" | head)
if [ -n "$bad" ]; then echo "refused: $bad" >&2; exit 1; fi
big=$(find "$TMP" -type f -size +5000k | head)
if [ -n "$big" ]; then echo "over 5 MB: $big" >&2; exit 1; fi
ignored=$(find "$TMP" -type d \( -name logs -o -name results \) | head)
if [ -n "$ignored" ]; then echo "a folder that the repository ignores: $ignored" >&2; exit 1; fi
empty=$(find "$TMP" -type d -empty | head)
if [ -n "$empty" ]; then echo "empty directory: $empty" >&2; exit 1; fi
# a table of junction rows starts with the columns of assembly_junctions.py; none may be here under another name
first=$(head -n 1 $W/rows/k11_w3.ref.junctions.tsv)
first2=$(head -n 1 $W/rows/k11_w3.ref.per_junction.tsv)
rows=$(grep -l -m1 -x -F -e "$first" -e "$first2" -r "$TMP" --include='*.tsv' | head || true)
if [ -n "$rows" ]; then echo "a table of junction rows: $rows" >&2; exit 1; fi
# the files of panel/ are those that the job of steps F to H wrote, byte for byte
for f in $W/panel/*; do cmp "$f" "$TMP"/panel/$(basename $f); done
# the panel itself is not copied, and nothing of it is changed in the checkout
if [ -n "$(git -C $C status --porcelain)" ]; then echo "the checkout has a change" >&2; exit 1; fi

(cd "$TMP" && find . -type f ! -name files.sha256 | sed 's#^\./##' | LC_ALL=C sort | xargs sha256sum > files.sha256)

# ---- the last step: give the directory its name ----
if [ -e "$OUT" ] || [ -L "$OUT" ]; then
    echo "refused: $OUT appeared while this script ran; the result is left at $TMP" >&2
    exit 1
fi
mv -T "$TMP" "$OUT"
echo "files: $(find "$OUT" -type f | wc -l)  size: $(du -sh "$OUT" | cut -f1)  largest: $(find "$OUT" -type f -printf '%s %p\n' | sort -n | tail -1)"
