#!/usr/bin/env bash
# Run 019: put the deliverable directory together.
#
#     assemble_report_dir.sh OUT
#
# OUT must not exist. The script deletes nothing: it checks that its inputs are there before it
# writes anything, builds the directory as OUT.partial.PID beside the destination, and renames it
# to OUT as its last step. If a step fails, the partial directory stays for inspection.
#
# It copies the files that the specification lists, makes the tables and the report from the files
# of the run, writes left-on-cluster.tsv, copy-manifest.tsv, and files.sha256, and runs the search
# for gene names. It refuses FASTQ, BAM, and SAM files, the evidence, records, and distances tables,
# the lists of read names, any table with a column for a read name, a gene, an intron, a junction,
# or a transcript outside score/, any read name of the evidence of the lines anywhere in the folder,
# and an identifier of a gene that is not one of the ten events or stands outside score/ and the report.
set -euo pipefail

R=${RUN_DIR:-/scratch/rranallo-benavidez/retrodetector-work/run019}
W=$R/work
C=$R/RetroDetector
PY="$R/env/bin/python -I"
LINES="303 306 335 380 399 427 437 714 859"
JOBS=$(cat $R/hpc/run/jobids.txt $R/hpc/run/jobids.second-submission.txt $R/hpc/run/jobids.copy.txt | grep -o '=[0-9]*' | tr -d '=' | paste -sd,)

if [ $# -ne 1 ] || [ -z "$1" ]; then echo "usage: assemble_report_dir.sh OUT   (OUT must not exist)" >&2; exit 2; fi
OUT=$1
if [ -e "$OUT" ] || [ -L "$OUT" ]; then echo "refused: $OUT exists. This script deletes nothing." >&2; exit 1; fi
if [ ! -d "$(dirname "$OUT")" ]; then echo "refused: the parent directory of $OUT does not exist" >&2; exit 1; fi
TMP=$OUT.partial.$$
TABLES=$OUT.tables.$$          # the fragments of the report name genes of the ten events, so they stay outside the folder
if [ -e "$TMP" ] || [ -e "$TABLES" ]; then echo "refused: $TMP or $TABLES exists" >&2; exit 1; fi

# ---- the files of the lines that the specification lists (deliverable 4), and the rest
LIST=""
for line in $LINES; do
    LIST="$LIST bam/$line/reads_in.tsv"
    for f in $(cd $W && ls bam/$line/*.flagstat.json); do LIST="$LIST $f"; done
    LIST="$LIST evidence/$line/$line.junction_evidence.summary.json genome/$line/$line.genome_evidence.summary.json"
    LIST="$LIST junction/$line/$line.aligned.conditions.tsv junction/$line/$line.aligned.kinds.tsv junction/$line/$line.aligned.summary.json junction/$line/$line.records.summary.json"
    LIST="$LIST compare/$line/$line.between_genes.summary.json compare/$line/$line.distances.summary.json"
done
LIST="$LIST rehearsal/check.json rehearsal/tables/preflight.lines.tsv rehearsal/tables/preflight.runs.tsv bam/rehearsal/reads_in.tsv"
for f in events genes introns shared; do LIST="$LIST score/tan-2016.$f.tsv"; done
LIST="$LIST score/tan-2016.summary.json"

INPUTS=("$R/env/bin/python" "$R/hpc/scripts/report_tables.py" "$R/hpc/scripts/build_report.py" "$R/hpc/report/019-report.template.md"
    "$R/hpc/run/jobids.txt" "$R/hpc/run/jobids.second-submission.txt" "$R/hpc/run/jobids.copy.txt" "$R/hpc/run/copy.manifest.tsv" "$R/hpc/run/scripts.before-submission.sha256"
    "$R/hpc/run/environment/*" "$R/hpc/scripts/*.sbatch" "$R/hpc/scripts/*.py" "$R/hpc/scripts/*.sh" "$R/hpc/slurm/*" "$W/slurm/*" "$W/provenance/*.txt" "$W/provenance/*.sha256"
    "$W/provenance/versions/*.txt" "$W/provenance/jobs/*.txt")
for f in $LIST; do INPUTS+=("$W/$f"); done
missing=0
for pattern in "${INPUTS[@]}"; do
    if ! compgen -G "$pattern" > /dev/null; then echo "missing input: $pattern" >&2; missing=1; fi
done
if [ "$(ls $W/score | wc -l)" -ne 5 ]; then echo "score/ does not have five files" >&2; missing=1; fi
if [ "$missing" -ne 0 ]; then echo "nothing was written" >&2; exit 1; fi
SACCT=$(sacct -X -n -P --format=JobID,JobName,State,Start,End,Elapsed,AllocCPUS,ReqMem,NodeList,ExitCode -j "$JOBS")
MAXRSS=$(sacct -n -P --format=JobID,MaxRSS,TotalCPU -j "$JOBS" | grep batch)
if [ -z "$SACCT" ] || [ -z "$MAXRSS" ]; then echo "sacct gave nothing; nothing was written" >&2; exit 1; fi
if ! printf '%s\n' "$SACCT" | grep -q '|rd019_copy|COMPLETED|'; then echo "the copy to project storage has not ended without an error; nothing was written" >&2; exit 1; fi

trap 'status=$?; if [ $status -ne 0 ]; then echo "failed with status $status; the partial directory is left at $TMP, and $OUT was not created" >&2; fi' EXIT
mkdir "$TMP" "$TABLES"
mkdir -p "$TMP"/provenance/{scripts,slurm,environment,report,versions,jobs}
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 LC_ALL=C

for f in $LIST; do mkdir -p "$TMP/$(dirname $f)"; cp $W/$f "$TMP/$f"; done
cp $W/provenance/*.txt $W/provenance/*.sha256 "$TMP"/provenance/
cp $W/provenance/versions/*.txt "$TMP"/provenance/versions/
cp $W/provenance/jobs/*.txt "$TMP"/provenance/jobs/
cp $R/hpc/scripts/*.sbatch $R/hpc/scripts/*.py $R/hpc/scripts/*.sh "$TMP"/provenance/scripts/
cp $W/slurm/* $R/hpc/slurm/* "$TMP"/provenance/slurm/
cp $R/hpc/run/environment/* "$TMP"/provenance/environment/
cp $R/hpc/run/jobids.txt "$TMP"/provenance/jobids.first-submission.txt
cp $R/hpc/run/jobids.second-submission.txt $R/hpc/run/jobids.copy.txt $R/hpc/run/scripts.before-submission.sha256 "$TMP"/provenance/
cp $R/hpc/report/019-report.template.md "$TMP"/provenance/report/
cp $R/hpc/run/copy.manifest.tsv "$TMP"/copy-manifest.tsv
printf '%s\n' "$SACCT" > "$TMP"/provenance/sacct.tsv
printf '%s\n' "$MAXRSS" > "$TMP"/provenance/sacct.maxrss.tsv

# ---- left-on-cluster.tsv: every file of work/ whose content is not in the folder
$PY - "$TMP" $W "$TMP"/copy-manifest.tsv "$TMP"/left-on-cluster.tsv "$TABLES"/copy.md <<'PY'
import csv, hashlib, os, sys
from pathlib import Path
folder, work, manifest_path, left_path, fragment = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()
def lines_of(path):
    if path.suffix == ".bam":
        return "."
    with open(path, "rb") as handle:
        return str(sum(block.count(b"\n") for block in iter(lambda: handle.read(1 << 22), b"")))
manifest = {r["path_under_work"]: r for r in csv.DictReader(open(manifest_path), delimiter="\t")}
assert all(r["copy_is_the_source"] == "yes" and r["sha256"] == r["copy_sha256"] and r["bytes"] == r["copy_bytes"] for r in manifest.values())
in_folder = {sha(p) for p in folder.rglob("*") if p.is_file()}
rows, uncopied = [], 0
for path in sorted(p for p in work.rglob("*") if p.is_file()):
    rel = str(path.relative_to(work))
    size = path.stat().st_size
    if rel in manifest:
        m = manifest[rel]
        if int(m["bytes"]) != size:
            sys.exit(f"{rel} has another size than when it was copied")
        if not os.path.isfile(m["copy"]) or os.path.getsize(m["copy"]) != size:
            sys.exit(f"the copy of {rel} is not there with its size")
        digest, count, copy = m["sha256"], m["lines"], m["copy"]
    else:
        top = rel.split("/")
        if not (top[0] in ("index", "rehearsal") or "rehearsal" in top[:-1]):
            sys.exit(f"{rel} is in work/ and was not copied")
        digest, count, copy = sha(path), lines_of(path), "."
        uncopied += 1
    if digest not in in_folder:
        rows.append((str(path), rel, str(size), count, digest, copy))
missing = sorted(set(manifest) - {str(p.relative_to(work)) for p in work.rglob("*") if p.is_file()})
if missing:
    sys.exit(f"copied and gone from work/: {missing[:3]}")
with open(left_path, "w") as out:
    out.write("path\tpath_under_work\tbytes\tlines\tsha256\tcopy_on_project_storage\n")
    for row in rows:
        out.write("\t".join(row) + "\n")
total = sum(int(r["bytes"]) for r in manifest.values())
tops = sorted({k.split("/")[0] for k in manifest})
open(fragment, "w").write(
    f"`copy-manifest.tsv`: {len(manifest):,} files, {total:,} bytes, and `copy_is_the_source` is `yes` on every line. The folders that were copied are {', '.join('`' + t + '/`' for t in tops)}. "
    f"{uncopied:,} files of `work/` were not copied: those of `index/`, of `rehearsal/`, and of the folders named `rehearsal`. When this report was put together, every source still had the size that it had when it was copied, and every copy was there with that size. **[ran]**\n")
print(f"left-on-cluster.tsv: {len(rows):,} files; copied {len(manifest):,}; not copied {uncopied:,}", file=sys.stderr)
PY

# ---- the tables and the report
$PY $R/hpc/scripts/report_tables.py $W $C "$TABLES"
$PY - "$TMP"/provenance/sacct.tsv "$TMP"/provenance/sacct.maxrss.tsv "$TABLES"/jobs.md <<'PY'
import sys
what = {"rd019_env": "the two environments (no step); first submission", "rd019_setup": "steps A and B", "rd019_rehearsal": "step C, steps D to H, step I",
        "rd019_score": "step J", "rd019_copy": "the copy to project storage (no step)"}
rss = {}
for line in open(sys.argv[2]):
    job, kb, cpu = line.rstrip("\n").split("|")
    rss[job.split(".")[0]] = (kb, cpu)
lines = ["| Job | Name | What | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | CPU time | Node |", "|---|---|---|---:|---:|---|---:|---|---:|---:|---|"]
for line in open(sys.argv[1]):
    job, name, state, start, _end, elapsed, cpus, mem, node, code = line.rstrip("\n").split("|")
    did = what.get(name) or f"steps D to H, line {name.removeprefix('rd019_line')}"
    kb, cpu = rss.get(job, (".", "."))
    if kb.endswith("K"):
        kb = f"{int(kb[:-1]) / 1048576:.2f} GiB"
    lines.append(f"| {job} | `{name}` | {did} | {cpus} | {mem} | {start} | {elapsed} | {state}, {code} | {kb} | {cpu} | `{node}` |")
open(sys.argv[3], "w").write("Wall time and peak memory of every job, from `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). The first thirteen lines are the first submission, of which only the job of the environments started (section 11, point 1). `MaxRSS` is of the batch step, as Slurm sampled it: **[ran]**\n\n" + "\n".join(lines) + "\n")
PY
search() {  # the search of the specification, in the folder as it will be committed
    (cd "$TMP" && grep -rc 'Dmel[_]' . | grep -v ':0$' | sed 's#^\./#docs/dev/run-reports/019/#' | sort) || true
}
echo "(the search has not run yet)" > "$TABLES"/search.txt
$PY $R/hpc/scripts/build_report.py $R/hpc/report/019-report.template.md "$TABLES" $R "$TMP"/left-on-cluster.tsv "$TABLES"/search.txt "$TMP"/019-report.md > /dev/null
search > "$TABLES"/search.txt
$PY $R/hpc/scripts/build_report.py $R/hpc/report/019-report.template.md "$TABLES" $R "$TMP"/left-on-cluster.tsv "$TABLES"/search.txt "$TMP"/019-report.md
search > "$TABLES"/search.again.txt
cmp "$TABLES"/search.txt "$TABLES"/search.again.txt
# the sentence of the report after the search: four files of score/ and the report, and nowhere else
if [ "$(cut -d: -f1 "$TABLES"/search.txt | tr '\n' ' ')" != "docs/dev/run-reports/019/019-report.md docs/dev/run-reports/019/score/tan-2016.events.tsv docs/dev/run-reports/019/score/tan-2016.genes.tsv docs/dev/run-reports/019/score/tan-2016.introns.tsv docs/dev/run-reports/019/score/tan-2016.shared.tsv " ]; then
    echo "the search found the pattern in other files than the report says:" >&2; cat "$TABLES"/search.txt >&2; exit 1
fi

# ---- guards
$PY - "$TMP"/019-report.md <<'PY'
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
bad=$(find "$TMP" -type f \( -name '*.bam' -o -name '*.bai' -o -name '*.sam' -o -name '*.fa' -o -name '*.fasta' -o -name '*.fastq' -o -name '*.gz' -o -name '*.pyc' \
    -o -name '*junction_evidence.tsv' -o -name '*genome_evidence.tsv' -o -name '*records.tsv' -o -name '*distances.tsv' -o -name '*read_names.txt' \
    -o -name '*_support.tsv' -o -name '*.aligned.introns.tsv' -o -name '*.aligned.genes.tsv' -o -name '*.between_genes.introns.tsv' -o -name '*.gene_pairs.tsv' \) -print -quit)
if [ -n "$bad" ]; then echo "refused: $bad" >&2; exit 1; fi
ignored=$(find "$TMP" -type d \( -name logs -o -name results -o -name build -o -name dist -o -name Downloads \) -print -quit)
if [ -n "$ignored" ]; then echo "a folder that the repository ignores: $ignored" >&2; exit 1; fi
empty=$(find "$TMP" -type d -empty -print -quit)
if [ -n "$empty" ]; then echo "empty directory: $empty" >&2; exit 1; fi
for f in $LIST; do cmp "$TMP/$f" $W/$f; done
$PY - "$TMP" $W <<'PY'
import csv, re, sys
from pathlib import Path
folder, work = Path(sys.argv[1]), Path(sys.argv[2])
# no table outside score/ has a column for a read name, a gene, an intron, a junction, or a transcript
NAMED = {"read_name", "gene_id", "gene_ids", "gene", "gene_a", "gene_b", "intron", "that_intron", "transcript_id", "junction_index", "junction_position", "intron_start", "contig"}
for path in sorted(folder.rglob("*.tsv")):
    with open(path, newline="") as handle:
        header = set(next(csv.reader(handle, delimiter="\t"), []))
    if "read_name" in header or (header & NAMED and path.parent.name != "score"):
        sys.exit(f"a table with a column {sorted(header & NAMED)}: {path}")
# the identifiers of genes in the folder are those of the ten events, and stand in score/ and in the report
events = set()
for name in ("events", "genes", "introns", "shared"):
    with open(folder / f"score/tan-2016.{name}.tsv", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            events |= set((row.get("gene_ids") or row.get("gene_id")).split(";"))
with open(folder / "score/tan-2016.events.tsv", newline="") as handle:
    of_events = {g for row in csv.DictReader(handle, delimiter="\t") for g in row["gene_ids"].split(";")}
if events != of_events or len(of_events) != 11:
    sys.exit(f"the genes of score/ are not the eleven of the ten events: {len(events)}, {len(of_events)}")
gene = re.compile("Dmel" + "_" + r"[A-Za-z0-9]+")
# no read name of the evidence of the lines or of the rehearsal is anywhere in the folder
names = set()
for path in sorted((work / "genome").glob("*.read_names.txt")):
    names |= set(path.read_text().split("\n")) - {""}
if len(names) < 100000:
    sys.exit("too few read names were read")
token = re.compile(r"[A-Za-z0-9_.:\-/]+")
odd = [n for n in names if not token.fullmatch(n)]
if odd:
    sys.exit(f"{len(odd):,} read names have a character that the check does not read as part of a word")
shapes = sorted({re.sub(r"[A-Za-z]", "a", re.sub(r"[0-9]+", "0", name)) for name in names})
words = 0
for path in sorted(folder.rglob("*")):
    if not path.is_file():
        continue
    text = path.read_text(errors="replace")
    if re.search(r"[ACGTN]{20,}", text):
        sys.exit(f"a stretch of twenty or more letters of ACGTN in {path}")
    found = set(gene.findall(text))
    if found and not (path.parent.name == "score" or path.name == "019-report.md"):
        sys.exit(f"an identifier of a gene in {path}")
    if found - of_events:
        sys.exit(f"an identifier of a gene that is not of the ten events, in {path}")
    for word in token.findall(text):
        words += 1
        if word in names or word.strip(".:,/") in names:
            sys.exit(f"a read name of the evidence: in {path}")
print(f"read names of the evidence of the nine lines and of the rehearsal: {len(names):,} ({len(shapes)} shapes); none of them is among the {words:,} words of the folder; no table outside score/ has a column for a gene, an intron, or a read name; the identifiers of genes are those of the ten events", file=sys.stderr)
PY
if [ -n "$(git -C $C status --porcelain --ignored)" ]; then echo "$C has a change or an ignored file" >&2; exit 1; fi
if [ "$(git -C $C rev-parse HEAD)" != 467e0c30d86348699a39f6e1f24b6660c0370e37 ]; then echo "$C is at another commit" >&2; exit 1; fi

(cd "$TMP" && find . -type f ! -name files.sha256 | sed 's#^\./##' | LC_ALL=C sort | xargs sha256sum > files.sha256)
if [ -e "$OUT" ] || [ -L "$OUT" ]; then echo "refused: $OUT appeared while this script ran; the result is left at $TMP" >&2; exit 1; fi
mv -T "$TMP" "$OUT"
echo "files: $(find "$OUT" -type f | wc -l)  size: $(du -sh "$OUT" | cut -f1)  largest: $(find "$OUT" -type f -printf '%s %p\n' | sort -n | tail -1)"
echo "the fragments of the report are at $TABLES"
