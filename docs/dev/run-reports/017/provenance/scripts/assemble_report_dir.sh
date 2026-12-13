#!/usr/bin/env bash
# Run 017: put the deliverable directory together.
#
#     assemble_report_dir.sh OUT
#
# OUT must not exist. The script deletes nothing: it checks that its inputs are there before it
# writes anything, builds the directory as OUT.partial.PID beside the destination, and renames
# it to OUT as its last step. If a step fails, the partial directory stays for inspection and
# OUT is not created.
#
# It makes the tables and the report again from the files of the run, copies the tables that the
# specification lists, and writes left-on-cluster.tsv and files.sha256. It refuses BAM and SAM
# files, the records tables, any table with a column of read names, and any read name of the two
# records tables anywhere in the folder. The tables of this run named shared_molecules hold counts
# and no name of a molecule, and the check for read names reads them like every other file.
set -euo pipefail

R=${RUN_DIR:-/scratch/rranallo-benavidez/retrodetector-work/run017}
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

# deliverable 2: the ten tables of long/shared and the six of short/shared.run013, whole. The one exception of
# the specification: long/shared.shared_pairs.tsv stays on scratch if it is over 5 MB (5,000,000 bytes).
LONG="shared shared_introns shared_pairs shared_components shared_molecules shared_genes shared_groups shared_group_pairs draw draw_pairs"
SHORT="shared shared_introns shared_pairs shared_components shared_molecules shared_genes"
LIMIT=5000000
COPIED=""
LEFT=""
for t in $LONG; do
    f=long/shared.$t.tsv
    if [ $t = shared_pairs ] && [ -f $W/$f ] && [ "$(stat -c %s $W/$f)" -gt $LIMIT ]; then LEFT="$LEFT $f"; else COPIED="$COPIED $f"; fi
done
for t in $SHORT; do COPIED="$COPIED short/shared.run013.$t.tsv"; done
SIZES="$W/logs/sizes_and_lines.A.tsv $W/logs/sizes_and_lines.B.tsv"
W15=/scratch/rranallo-benavidez/retrodetector-work/run015/work

# ---- inputs: every pattern must match at least one file, before anything is written ----
INPUTS=(
    "$R/env/bin/python" "$R/hpc/scripts/report_tables.py" "$R/hpc/scripts/build_report.py" "$R/hpc/report/017-report.template.md"
    "$R/hpc/run/jobids.txt" "$R/hpc/run/environment/*" "$R/hpc/scripts/*.sbatch" "$R/hpc/scripts/*.py" "$R/hpc/scripts/*.sh" "$R/hpc/slurm/*"
    "$W/logs/*.time" "$W/logs/*.txt" "$W/logs/*.tsv" "$W/logs/*.sha256" "$W/logs/sizes_and_lines.A.tsv" "$W/logs/sizes_and_lines.B.tsv" "$W15/long/records.tsv" "$W15/short/records.tsv"
)
for f in $COPIED $LEFT; do INPUTS+=("$W/$f"); done
if [ "$(cd $W && ls long/shared.* short/shared.run013.* | LC_ALL=C sort | tr '\n' ' ')" != "$(printf '%s\n' $COPIED $LEFT | LC_ALL=C sort | tr '\n' ' ')" ]; then
    echo "the tables of the two steps are not the ten and the six of the specification; nothing was written" >&2
    exit 1
fi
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
mkdir -p "$TMP"/provenance/{scripts,slurm,run-logs,time,environment,report/tables}

export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
printf '%s\n' "$SACCT" > "$TMP"/provenance/sacct.tsv
printf '%s\n' "$MAXRSS" > "$TMP"/provenance/sacct.maxrss.tsv

# left-on-cluster.tsv, from the sizes, line counts, and checksums that the jobs took
{
    printf 'path\tbytes\tlines\tsha256\n'
    for f in $LEFT; do
        awk -F '\t' -v path="$W/$f" '$1 == path' $SIZES
    done
} > "$TMP"/left-on-cluster.tsv
if [ "$(wc -l < "$TMP"/left-on-cluster.tsv)" -ne $(( $(echo $LEFT | wc -w) + 1 )) ]; then echo "left-on-cluster.tsv does not have every file that stays on scratch" >&2; exit 1; fi
# the files are still as the jobs left them
tail -n +2 "$TMP"/left-on-cluster.tsv | while IFS=$'\t' read -r path bytes _lines sha; do
    [ "$(stat -c %s "$path")" = "$bytes" ] || { echo "$path has another size than the job wrote" >&2; exit 1; }
    [ "$(sha256sum "$path" | cut -d ' ' -f 1)" = "$sha" ] || { echo "$path has another checksum than the job wrote" >&2; exit 1; }
done

# the tables and the report, made again from the files of the run. The scripts of this report read tables
# and import nothing from the checkout.
$R/env/bin/python -I $R/hpc/scripts/report_tables.py $W $C "$TMP"/provenance/report/tables
$R/env/bin/python -I - "$TMP"/provenance/sacct.tsv "$TMP"/provenance/sacct.maxrss.tsv "$TMP"/provenance/report/tables/jobs.md <<'PY'
import sys
what = {"rd017_setup": "`provenance/scripts/setup.sbatch`: the environment and the versions",
        "rd017_checks": "`provenance/scripts/checks.sbatch`: the inputs are verified",
        "rd017_step_A": "`provenance/scripts/step_A.sbatch`: step A, part L",
        "rd017_step_B": "`provenance/scripts/step_B.sbatch`: step B, part S"}
rss = {}
for line in open(sys.argv[2]):
    job, kb, _cpu = line.rstrip("\n").split("|")
    rss[job.split(".")[0]] = kb
lines = ["| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |", "|---|---|---|---:|---:|---|---:|---|---:|---|"]
for line in open(sys.argv[1]):
    job, name, state, start, _end, elapsed, cpus, mem, node, code = line.rstrip("\n").split("|")
    lines.append(f"| {job} | `{name}` | {what[name]} | {cpus} | {mem} | {start} | {elapsed} | {state}, {code} | {rss.get(job, '.')} | `{node}` |")
open(sys.argv[3], "w").write("From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). One core for each job, as the specification says is enough: **[ran]**\n\n" + "\n".join(lines) + "\n")
PY
$R/env/bin/python -I $R/hpc/scripts/build_report.py $R/hpc/report/017-report.template.md "$TMP"/provenance/report/tables $R "$TMP"/left-on-cluster.tsv "$TMP"/017-report.md
cp $R/hpc/report/017-report.template.md "$TMP"/provenance/report/
# every statement of the report has a label: a line that is no table, no heading, and no code has one
$R/env/bin/python -I - "$TMP"/017-report.md <<'PY'
import re, sys
fence, bad = False, []
for number, line in enumerate(open(sys.argv[1]), 1):
    line = line.rstrip("\n")
    if line.startswith("```"):
        fence = not fence
        continue
    if fence or not line.strip() or line.startswith(("|", "#")) or number < 7:
        continue
    if not re.search(r"\*\*\[(ran|read|inferred|proposed)\]\*\*", line):
        bad.append(f"{number}: {line[:100]}")
if bad:
    sys.exit("a statement of the report without a label:\n" + "\n".join(bad))
PY

# deliverable 2
for f in $COPIED; do
    mkdir -p "$TMP"/$(dirname $f)
    cp $W/$f "$TMP"/$f
done

# provenance. The .gitignore of the repository leaves out folders named "logs", so the logs of the run
# go under run-logs and time here.
cp $R/hpc/scripts/*.sbatch $R/hpc/scripts/*.py $R/hpc/scripts/*.sh "$TMP"/provenance/scripts/
cp $R/hpc/slurm/* "$TMP"/provenance/slurm/
cp $W/logs/*.time "$TMP"/provenance/time/
for f in $W/logs/*; do
    case $(basename $f) in *.time) ;; *) cp $f "$TMP"/provenance/run-logs/ ;; esac
done
cp $R/hpc/run/environment/* "$TMP"/provenance/environment/
cp $R/hpc/run/jobids.txt "$TMP"/provenance/

# ---- guards ----
bad=$(find "$TMP" -type f \( -name '*.bam' -o -name '*.bai' -o -name '*.sam' -o -name '*.fa' -o -name '*.fasta' -o -name '*.fastq' -o -name '*.gz' \
    -o -name '*.pyc' -o -name '*junction_evidence.tsv' -o -name '*genome_evidence.tsv' -o -name 'records.tsv' -o \( -name '*molecules.tsv' ! -name 'shared.shared_molecules.tsv' ! -name 'shared.run013.shared_molecules.tsv' \) -o -name '*.by_row_class.tsv' \) -print -quit)
if [ -n "$bad" ]; then echo "refused: $bad" >&2; exit 1; fi
ignored=$(find "$TMP" -type d \( -name logs -o -name results \) -print -quit)
if [ -n "$ignored" ]; then echo "a folder that the repository ignores: $ignored" >&2; exit 1; fi
empty=$(find "$TMP" -type d -empty -print -quit)
if [ -n "$empty" ]; then echo "empty directory: $empty" >&2; exit 1; fi
# the tables in the folder are those of the run, byte for byte
for f in $COPIED; do cmp "$TMP"/$f $W/$f; done
$R/env/bin/python -I - "$TMP" $W15/long/records.tsv $W15/short/records.tsv <<'PY'
import csv, re, sys
from pathlib import Path
folder, records = Path(sys.argv[1]), sys.argv[2:]
# no table of the folder has a column of read names
for path in sorted(folder.rglob("*.tsv")):
    with open(path, newline="") as handle:
        header = next(csv.reader(handle, delimiter="\t"), [])
    if "read_name" in header:
        sys.exit(f"a table with read names: {path}")
# no read name of the two records tables is anywhere in the folder
names = set()
for path in records:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        if "read_name" not in (reader.fieldnames or []):
            sys.exit(f"{path} has no column read_name")
        names |= {row["read_name"] for row in reader}
if not names:
    sys.exit("no read name was read from the records tables")
shapes = sorted({re.sub(r"[0-9a-f]", "0", name) for name in names})
token = re.compile(r"[A-Za-z0-9_.:\-/]+")
words = 0
for path in sorted(folder.rglob("*")):
    if not path.is_file():
        continue
    text = path.read_text(errors="replace")
    if re.search(r"[ACGTN]{20,}", text):
        sys.exit(f"a stretch of twenty or more letters of ACGTN in {path}")
    for word in token.findall(text):
        words += 1
        if word in names or word.strip(".:,/") in names:
            sys.exit(f"a read name of the records tables: in {path}")
print(f"read names of the two records tables: {len(names):,} ({len(shapes)} shapes, such as {shapes[0]}); none of them is among the {words:,} words of the folder, and no table has a column read_name", file=sys.stderr)
PY
if [ -n "$(git -C $C status --porcelain --ignored)" ]; then echo "$C has a change or an ignored file" >&2; exit 1; fi

(cd "$TMP" && find . -type f ! -name files.sha256 | sed 's#^\./##' | LC_ALL=C sort | xargs sha256sum > files.sha256)

# ---- the last step: give the directory its name ----
if [ -e "$OUT" ] || [ -L "$OUT" ]; then
    echo "refused: $OUT appeared while this script ran; the result is left at $TMP" >&2
    exit 1
fi
mv -T "$TMP" "$OUT"
echo "files: $(find "$OUT" -type f | wc -l)  size: $(du -sh "$OUT" | cut -f1)  largest: $(find "$OUT" -type f -printf '%s %p\n' | sort -n | tail -1)"
