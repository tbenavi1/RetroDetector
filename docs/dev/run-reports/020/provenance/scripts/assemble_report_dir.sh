#!/usr/bin/env bash
# Run 020: put the deliverable directory together.
#
#     assemble_report_dir.sh OUT
#
# OUT must not exist. The script deletes nothing: it builds the directory as OUT.partial.PID beside
# the destination and renames it to OUT as its last step. It copies the files that the specification
# lists, makes the tables and the report from the files of out/, and writes left-on-cluster.tsv and
# files.sha256. It does not open the two tables of records: it takes their size, line count, and
# checksum as bytes. It refuses SAM and BAM files, the two tables of records, any table with a
# column read_name, any word of the form of a read name of an archive run, and any stretch of twenty
# or more letters of ACGTN outside locus/t09.locus.json.
set -euo pipefail
R=${RUN_DIR:-/scratch/rranallo-benavidez/retrodetector-work/run020}
W=$R/work
C=$R/RetroDetector
PY="/scratch/rranallo-benavidez/retrodetector-work/run019/env/bin/python -I"
JOB=$(grep -o '=[0-9]*' $R/hpc/run/jobid.txt | tr -d '=')
if [ $# -ne 1 ] || [ -z "$1" ]; then echo "usage: assemble_report_dir.sh OUT   (OUT must not exist)" >&2; exit 2; fi
OUT=$1
if [ -e "$OUT" ] || [ -L "$OUT" ]; then echo "refused: $OUT exists. This script deletes nothing." >&2; exit 1; fi
if [ ! -d "$(dirname "$OUT")" ]; then echo "refused: the parent directory of $OUT does not exist" >&2; exit 1; fi
TMP=$OUT.partial.$$
TABLES=$OUT.tables.$$
if [ -e "$TMP" ] || [ -e "$TABLES" ]; then echo "refused: $TMP or $TABLES exists" >&2; exit 1; fi

LIST="provenance/inputs.sha256 provenance/versions.txt locus/t09.locus.json out/t09.reading.tsv out/t09.points.tsv out/t09.screen.tsv out/t09.summary.json out/t09.run019_introns.tsv out/t09.run019_introns.tsv.summary.json records/transcripts.records.tsv.summary.json records/genome.records.tsv.summary.json"
LEFT="records/transcripts.records.tsv records/genome.records.tsv"
# work/ holds the files of the specification and no other
if [ "$(cd $W && find . -type f | sed 's#^\./##' | LC_ALL=C sort | tr '\n' ' ')" != "$(printf '%s\n' $LIST $LEFT | LC_ALL=C sort | tr '\n' ' ')" ]; then echo "work/ does not hold exactly the files of the specification; nothing was written" >&2; exit 1; fi
for f in $R/hpc/slurm/rd020-$JOB.out $R/hpc/slurm/rd020-$JOB.err $R/hpc/scripts/run020.sbatch $R/hpc/run/scripts.before-submission.sha256; do
    if [ ! -f $f ]; then echo "missing input: $f; nothing was written" >&2; exit 1; fi
done
SACCT=$(sacct -X -n -P --format=JobID,JobName,State,Start,End,Elapsed,AllocCPUS,ReqMem,NodeList,ExitCode -j "$JOB")
MAXRSS=$(sacct -n -P --format=JobID,MaxRSS,TotalCPU -j "$JOB" | grep batch)
if [ -z "$SACCT" ] || [ -z "$MAXRSS" ]; then echo "sacct gave nothing; nothing was written" >&2; exit 1; fi
if [ "$(printf '%s\n' "$SACCT" | cut -d'|' -f3,10)" != "COMPLETED|0:0" ]; then echo "the job did not end without an error; nothing was written" >&2; exit 1; fi
(cd $R && sha256sum --quiet -c hpc/run/scripts.before-submission.sha256)   # the job script is the one that was submitted

trap 'status=$?; if [ $status -ne 0 ]; then echo "failed with status $status; the partial directory is left at $TMP, and $OUT was not created" >&2; fi' EXIT
mkdir "$TMP" "$TABLES"
mkdir -p "$TMP"/provenance/{scripts,slurm,report}
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
for f in $LIST; do mkdir -p "$TMP/$(dirname $f)"; cp $W/$f "$TMP/$f"; done
cp $R/hpc/scripts/*.sbatch $R/hpc/scripts/*.py $R/hpc/scripts/*.sh "$TMP"/provenance/scripts/
cp $R/hpc/slurm/rd020-$JOB.out $R/hpc/slurm/rd020-$JOB.err "$TMP"/provenance/slurm/
cp $R/hpc/run/jobid.txt $R/hpc/run/scripts.before-submission.sha256 "$TMP"/provenance/
cp $R/hpc/report/020-report.template.md "$TMP"/provenance/report/
printf '%s\n' "$SACCT" > "$TMP"/provenance/sacct.tsv
printf '%s\n' "$MAXRSS" > "$TMP"/provenance/sacct.maxrss.tsv
# what the report says of the tools is what the job wrote
test "$(sed -n 1p $W/provenance/versions.txt)" = "samtools 1.16.1"
test "$(sed -n 2p $W/provenance/versions.txt)" = "Using htslib 1.21"
grep -q '^Python 3.12.16$' $W/provenance/versions.txt
grep -q '^git version 2.47.3$' $W/provenance/versions.txt

# left-on-cluster.tsv: the two tables of records, as bytes. Their checksums are those of the summary of step D.
{
    printf 'path\tbytes\tlines\tsha256\n'
    for f in $LEFT; do
        sha=$(sha256sum $W/$f | cut -d ' ' -f 1)
        if ! grep -q "\"$f\": \"$sha\"" $W/out/t09.summary.json; then echo "$f has another checksum than step D wrote" >&2; exit 1; fi
        printf '%s\t%s\t%s\t%s\n' "$W/$f" "$(stat -c %s $W/$f)" "$(wc -l < $W/$f)" "$sha"
    done
} > "$TMP"/left-on-cluster.tsv

$PY $R/hpc/scripts/report_tables.py $W $C "$TABLES"
$PY - "$TMP"/provenance/sacct.tsv "$TMP"/provenance/sacct.maxrss.tsv "$TABLES"/job.md <<'PY'
import sys
job, name, state, start, end, elapsed, cpus, mem, node, code = open(sys.argv[1]).read().strip().split("|")
_step, kb, cpu = open(sys.argv[2]).read().strip().split("|")
gib = int(kb[:-1]) / 1048576
open(sys.argv[3], "w").write(
    "The job, from `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`): **[ran]**\n\n"
    "| Job | Name | Cores | Memory asked | Start | End | Wall time | State, exit code | `MaxRSS` of the batch step | CPU time | Node |\n|---|---|---:|---:|---|---|---:|---|---:|---:|---|\n"
    f"| {job} | `{name}` | {cpus} | {mem} | {start} | {end} | {elapsed} | {state}, {code} | {gib:.2f} GiB | {cpu} | `{node}` |\n")
PY
$PY $R/hpc/scripts/build_report.py $R/hpc/report/020-report.template.md "$TABLES" $R "$TMP"/left-on-cluster.tsv $R/hpc/slurm/rd020-$JOB.out "$TMP"/020-report.md

# ---- guards
$PY - "$TMP"/020-report.md <<'PY'
import re, sys
fence, bad = False, []
for number, line in enumerate(open(sys.argv[1]), 1):
    line = line.rstrip("\n")
    if line.startswith("```"):
        fence = not fence
        continue
    if fence or not line.strip() or line.startswith(("|", "#")) or number < 6:
        continue
    if not re.search(r"\*\*\[(ran|read|inferred|proposed)\]\*\*", line):
        bad.append(f"{number}: {line[:100]}")
if bad:
    sys.exit("a statement of the report without a label:\n" + "\n".join(bad))
PY
bad=$(find "$TMP" -type f \( -name '*.bam' -o -name '*.bai' -o -name '*.sam' -o -name '*.fa' -o -name '*.fastq' -o -name '*.gz' -o -name '*.pyc' -o -name '*.records.tsv' \) -print -quit)
if [ -n "$bad" ]; then echo "refused: $bad" >&2; exit 1; fi
ignored=$(find "$TMP" -type d \( -name logs -o -name results -o -name build -o -name dist -o -name Downloads \) -print -quit)
if [ -n "$ignored" ]; then echo "a folder that the repository ignores: $ignored" >&2; exit 1; fi
for f in $LIST; do cmp "$TMP/$f" $W/$f; done
$PY - "$TMP" <<'PY'
import csv, re, sys
from pathlib import Path
folder = Path(sys.argv[1])
tables = sorted(folder.rglob("*.tsv"))
for path in tables:
    with open(path, newline="") as handle:
        header = next(csv.reader(handle, delimiter="\t"), [])
    if "read_name" in header:
        sys.exit(f"a table with read names: {path}")
allowed = {"t09.reading.tsv", "t09.points.tsv", "t09.screen.tsv", "t09.run019_introns.tsv", "left-on-cluster.tsv", "sacct.tsv", "sacct.maxrss.tsv"}
if {p.name for p in tables} != allowed:
    sys.exit(f"other tables than the specification lists: {sorted({p.name for p in tables} ^ allowed)}")
name = re.compile(r"\b[A-Z]RR[0-9]+[./][0-9]+")
words = 0
for path in sorted(folder.rglob("*")):
    if not path.is_file():
        continue
    text = path.read_text(errors="replace")
    words += len(text.split())
    if name.search(text):
        sys.exit(f"a word of the form of a read name in {path}")
    if path.name != "t09.locus.json" and re.search(r"[ACGTN]{20,}", text):
        sys.exit(f"a stretch of twenty or more letters of ACGTN in {path}")
print(f"no word of the {words:,} of the folder has the form of a read name, no table has a column read_name, and no file but the locus has a stretch of twenty letters of ACGTN", file=sys.stderr)
PY
if [ -n "$(git -C $C status --porcelain --ignored)" ]; then echo "$C has a change or an ignored file" >&2; exit 1; fi
if [ "$(git -C $C rev-parse HEAD)" != 58da2bb9fc9361034bc12d4e85f3a9e4039329e5 ]; then echo "$C is at another commit" >&2; exit 1; fi
(cd "$TMP" && find . -type f ! -name files.sha256 | sed 's#^\./##' | LC_ALL=C sort | xargs sha256sum > files.sha256)
if [ -e "$OUT" ] || [ -L "$OUT" ]; then echo "refused: $OUT appeared while this script ran; the result is left at $TMP" >&2; exit 1; fi
mv -T "$TMP" "$OUT"
echo "files: $(find "$OUT" -type f | wc -l)  size: $(du -sh "$OUT" | cut -f1)"
