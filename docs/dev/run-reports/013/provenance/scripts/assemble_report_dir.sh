#!/usr/bin/env bash
# Run 013: put the deliverable directory together.
#
#     assemble_report_dir.sh OUT
#
# OUT must not exist. The script deletes nothing: it checks that its inputs are there before it
# writes anything, builds the directory as OUT.partial.PID beside the destination, and renames
# it to OUT as its last step. If a step fails, the partial directory stays for inspection and
# OUT is not created.
#
# It makes the tables and the report again from the files of the run, copies the files that the
# specification lists, refuses FASTQ, BAM, and SAM files, the evidence and row tables, and any
# file of 5 MB or more, and writes left-on-cluster.tsv and files.sha256.
set -euo pipefail

R=${RUN_DIR:-/scratch/rranallo-benavidez/retrodetector-work/run013}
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

# the files of the specification: deliverables 2 to 5
COPIED="control/iso1/iso1.genome_evidence.summary.json evidence/iso1/iso1.junction_evidence.summary.json genome/iso1/iso1.genome_evidence.summary.json
long/before/before.genome_evidence.summary.json long/after/after.genome_evidence.summary.json
genome/iso1/iso1.genome_support.tsv genome/iso1/iso1.genome_intron_support.tsv
compare/rule.summary.json compare/rule.categories.tsv compare/rule.columns.tsv compare/rule.introns.tsv compare/rule.changed_rows.tsv
long/rule.summary.json long/rule.categories.tsv long/rule.columns.tsv long/rule.introns.tsv long/rule.changed_rows.tsv
compare/between_genes.summary.json compare/between_genes.introns.tsv compare/between_genes.gene_pairs.tsv compare/between_genes.legacy.tsv
short/aligned.conditions.tsv short/aligned.kinds.tsv short/aligned.summary.json"
# the files that stay on the cluster: the two tables of step C, genome/supporting.sam, the row tables of steps B, E, and I, and short/records.tsv
LEFT="evidence/iso1/iso1.junction_evidence.tsv evidence/iso1/iso1.junction_support.tsv genome/supporting.sam control/iso1/iso1.genome_evidence.tsv genome/iso1/iso1.genome_evidence.tsv
long/before/before.genome_evidence.tsv long/after/after.genome_evidence.tsv short/records.tsv"

# ---- inputs: every pattern must match at least one file, before anything is written ----
INPUTS=(
    "$R/env/bin/python" "$R/hpc/scripts/report_tables.py" "$R/hpc/scripts/build_report.py" "$R/hpc/report/013-report.template.md"
    "$R/hpc/run/jobids.txt" "$R/hpc/run/environment/*" "$R/hpc/scripts/*.sbatch" "$R/hpc/scripts/*.py" "$R/hpc/scripts/*.sh" "$R/hpc/slurm/*"
    "$W/logs/*.time" "$W/logs/*.txt" "$W/logs/*.tsv" "$W/logs/*.sha256" "$W/logs/sizes_and_lines.S.tsv" "$W/logs/sizes_and_lines.L.tsv"
    "$W/logs/F.intron_bases_of_the_changed_rows.tsv"
)
for f in $COPIED $LEFT; do INPUTS+=("$W/$f"); done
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
if [ -e "$W/control_after" ] || compgen -G "$W/compare/rule_on_the_same_files*" > /dev/null; then
    echo "the control on the same files ran, and this script does not copy it: nothing was written" >&2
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

# left-on-cluster.tsv, from the sizes, line counts, and checksums that the two jobs took
{
    printf 'path\tbytes\tlines\tsha256\n'
    for f in $LEFT; do
        awk -F '\t' -v path="$W/$f" '$1 == path' $W/logs/sizes_and_lines.S.tsv $W/logs/sizes_and_lines.L.tsv
    done
} > "$TMP"/left-on-cluster.tsv
if [ "$(wc -l < "$TMP"/left-on-cluster.tsv)" -ne 9 ]; then echo "left-on-cluster.tsv does not have eight files" >&2; exit 1; fi
# the files are still as the jobs left them: the same sizes
tail -n +2 "$TMP"/left-on-cluster.tsv | while IFS=$'\t' read -r path bytes _lines _sha; do
    [ "$(stat -c %s "$path")" = "$bytes" ] || { echo "$path has another size than the job wrote" >&2; exit 1; }
done

# the tables and the report, made again from the files of the run
$R/env/bin/python -I $R/hpc/scripts/report_tables.py $W $C "$TMP"/provenance/report/tables
$R/env/bin/python -I - "$TMP"/provenance/sacct.tsv "$TMP"/provenance/sacct.maxrss.tsv "$TMP"/provenance/report/tables/jobs.md <<'PY'
import sys
what = {"rd013_setup": "`provenance/scripts/setup.sbatch`: the two environments, the second checkout, and the versions",
        "rd013_checks": "`provenance/scripts/main.sbatch` with `STEPS=\"checks_L checks_S\"`: the checksum checks of the inputs of both parts",
        "rd013_part_S": "`provenance/scripts/main.sbatch` with `STEPS=\"A B C D E F G H left_S\"`: part S",
        "rd013_part_L": "`provenance/scripts/main.sbatch` with `STEPS=\"need_L A I left_L\"`: part L"}
rss = {}
for line in open(sys.argv[2]):
    job, kb, _cpu = line.rstrip("\n").split("|")
    rss[job.split(".")[0]] = kb
lines = ["| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |", "|---|---|---|---:|---:|---|---:|---|---:|---|"]
for line in open(sys.argv[1]):
    job, name, state, start, _end, elapsed, cpus, mem, node, code = line.rstrip("\n").split("|")
    lines.append(f"| {job} | `{name}` | {what[name]} | {cpus} | {mem} | {start} | {elapsed} | {state}, {code} | {rss.get(job, '.')} | `{node}` |")
open(sys.argv[3], "w").write("From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). The memory of each command by `/usr/bin/time` is in section 15: **[ran]**\n\n" + "\n".join(lines) + "\n")
PY
$R/env/bin/python -I $R/hpc/scripts/build_report.py $R/hpc/report/013-report.template.md "$TMP"/provenance/report/tables $R "$TMP"/left-on-cluster.tsv "$TMP"/013-report.md
cp $R/hpc/report/013-report.template.md "$TMP"/provenance/report/

# deliverables 2 to 5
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
    -o -name '*.pyc' -o -name '*junction_evidence.tsv' -o -name '*genome_evidence.tsv' -o -name '*junction_support.tsv' -o -name 'records.tsv' -o -name '*.rows.tsv' \) -print -quit)
if [ -n "$bad" ]; then echo "refused: $bad" >&2; exit 1; fi
big=$(find "$TMP" -type f -size +4999999c -print -quit)
if [ -n "$big" ]; then echo "5 MB or more: $big" >&2; exit 1; fi
ignored=$(find "$TMP" -type d \( -name logs -o -name results \) -print -quit)
if [ -n "$ignored" ]; then echo "a folder that the repository ignores: $ignored" >&2; exit 1; fi
empty=$(find "$TMP" -type d -empty -print -quit)
if [ -n "$empty" ]; then echo "empty directory: $empty" >&2; exit 1; fi
# tables with read names: the changed rows of the two parts, which the specification asks for, and the
# three small tables of step F in the logs. No other may be here, and none may have more than 40 lines.
# (a table has read names if its header has a column read_name; rule.columns.tsv names that column in a row, and has none)
for f in $(find "$TMP" -type f -name '*.tsv' | LC_ALL=C sort); do
    head -n 1 "$f" | grep -q -P '(^|\t)read_name(\t|$)' || continue
    case ${f#$TMP/} in
        compare/rule.changed_rows.tsv | long/rule.changed_rows.tsv | provenance/run-logs/F.first_twenty_changed_rows.tsv | provenance/run-logs/I.first_twenty_changed_rows.tsv | \
        provenance/run-logs/F.genome_records_of_the_first_five.tsv | provenance/run-logs/F.intron_bases_of_the_changed_rows.tsv) ;;
        *) echo "a table with read names: $f" >&2; exit 1 ;;
    esac
    if [ "$(wc -l < $f)" -gt 40 ]; then echo "a table with read names and more than 40 lines: $f" >&2; exit 1; fi
done
# the tables in the folder are those of the run, byte for byte
for f in $COPIED; do cmp "$TMP"/$f $W/$f; done
for checkout in $C $R/RetroDetector-before; do
    if [ -n "$(git -C $checkout status --porcelain)" ]; then echo "$checkout has a change" >&2; exit 1; fi
done

(cd "$TMP" && find . -type f ! -name files.sha256 | sed 's#^\./##' | LC_ALL=C sort | xargs sha256sum > files.sha256)

# ---- the last step: give the directory its name ----
if [ -e "$OUT" ] || [ -L "$OUT" ]; then
    echo "refused: $OUT appeared while this script ran; the result is left at $TMP" >&2
    exit 1
fi
mv -T "$TMP" "$OUT"
echo "files: $(find "$OUT" -type f | wc -l)  size: $(du -sh "$OUT" | cut -f1)  largest: $(find "$OUT" -type f -printf '%s %p\n' | sort -n | tail -1)"
