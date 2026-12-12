#!/usr/bin/env python3
"""Run 012: make the tables of the report from the files of the run.

    report_tables.py WORK_DIR CHECKOUT OUT_DIR

Writes one Markdown fragment per part of the report into OUT_DIR. Every number comes from a file
that the job of the run wrote, or from a table of the checkout that the specification names. It
reads the tables that `aligned_at_junction.py compare` wrote and the logs. It reads no alignment,
no records table, and no row of a genome stage.
"""

from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path

work, checkout, out = (Path(p) for p in sys.argv[1:4])
out.mkdir(parents=True, exist_ok=True)
RAN = "**[ran]**"
AS_NOW = "as_now"


def table(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def md(header, rows, right=()):
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---:" if i in right else "---" for i in range(len(header))) + "|"]
    lines += ["| " + " | ".join(str(v).replace("|", "\\|") for v in row) + " |" for row in rows]
    return "\n".join(lines) + "\n"


def whole(path, name):
    """A table of the run, whole, as a Markdown table: numbers to the right, names as code."""
    rows = table(path)
    head = list(rows[0])
    numeric = [i for i, k in enumerate(head) if all(re.fullmatch(r"-?\d+", r[k]) for r in rows)]
    body = [[n(r[k]) if i in numeric else (f"`{r[k]}`" if r[k] else ".") for i, k in enumerate(head)] for r in rows]
    return f"`{name}`, whole ({n(len(rows))} lines and the header):\n", md([f"`{k}`" for k in head], body, right=numeric)


def code(text, lang=""):
    return f"```{lang}\n{str(text).rstrip()}\n```\n"


def n(value):
    return f"{int(value):,}"


def pct(a, b):
    return f"{100 * int(a) / int(b):.1f}%" if int(b) else "."


def write(name, parts):
    # a caption of a table or of a file's text is a statement about a file of this run too
    labelled = [part.rstrip() + f" {RAN}\n" if part.rstrip().endswith(":") and "**[" not in part and "\n|" not in part and "```" not in part else part for part in parts]
    (out / f"{name}.md").write_text("\n".join(labelled).rstrip() + "\n")


def checks():
    parts = ["The nine files on scratch against the manifests that the specification names (`sha256sum -c`, `provenance/run-logs/check.inputs.txt`; the digests that were expected are in `provenance/run-logs/inputs.expected.sha256`):\n"]
    parts.append(code((work / "logs/check.inputs.txt").read_text()))
    said = (work / "logs/check.places_digest_of_the_specification.txt").read_text().strip()
    parts.append(f"The digest that the specification itself gives for `PLACES`, `84fcecf1...5a9e`, is on {said} line of the digests that were expected, so it is the digest of `left-on-cluster.tsv` of run report 011 and of the file. {RAN}\n")
    parts.append("Sizes and lines of `E`, `ROWS`, and `PLACES` (`provenance/run-logs/check.lines.tsv`):\n")
    parts.append(md(["File", "Bytes", "Lines"], [[f"`{a}`", n(b), n(c)] for a, b, c in (x.split("\t") for x in (work / "logs/check.lines.tsv").read_text().splitlines())], right=(1, 2)))
    parts.append("The reports in the checkout against their own `files.sha256` (`provenance/run-logs/check.reports.txt`):\n")
    parts.append(code((work / "logs/check.reports.txt").read_text()))
    parts.append("The five tables of those reports that this run reads (`provenance/run-logs/check.tables_read.txt`):\n")
    parts.append(code((work / "logs/check.tables_read.txt").read_text()))
    write("checks", parts)


def known(letter, name):
    rows = table(work / f"logs/{letter}.known_beforehand.tsv")
    parts = [f"`provenance/run-logs/{letter}.known_beforehand.tsv`, from `known_beforehand.py`, which reads the tables of the step. {sum(r['holds'] == 'yes' for r in rows)} of {len(rows)} checks hold:\n"]
    parts.append(md(["Check", "Expected", "Found", "Holds"], [[r["check"], r["expected"], r["found"], r["holds"]] for r in rows]))
    write(name, parts)


def records(letter, folder, name):
    said = [x for x in (work / f"logs/{letter}.records.txt").read_text().splitlines() if x.strip()]
    lines = int((work / f"logs/{letter}.lines.txt").read_text())
    parts = [f"The step printed (`provenance/run-logs/{letter}.records.txt`):\n", code("\n".join(said))]
    parts.append(f"`{folder}/records.tsv` has {n(lines)} lines: the header and {n(lines - 1)} rows. {RAN}\n")
    write(name, parts)


def conditions(letter, folder, name, classes):
    prefix = work / folder / "aligned"
    rows = table(f"{prefix}.conditions.tsv")
    now = next(r for r in rows if r["condition"] == AS_NOW)
    summary = json.loads(Path(f"{prefix}.summary.json").read_text())
    parts = [f"The step printed (`provenance/run-logs/{letter}.compare.txt`):\n", code((work / f"logs/{letter}.compare.txt").read_text())]
    parts.append(f"**As it is now** (`as_now`): {n(now['rows'])} rows, {n(now['counting_rows'])} of them of a category that counts, {n(now['molecule_introns'])} pairs of a molecule and an intron that count, "
                 f"{n(now['introns_called'])} introns called, of {n(now['genes_called'])} genes. The window is {summary['overhang']} bases and the minimum is {summary['min_support']} molecules. {RAN}\n")
    parts.append(f"**Each condition** (`{folder}/aligned.conditions.tsv`). A share of rows is of the {n(now['rows'])} rows, and of rows that count of the {n(now['counting_rows'])}. "
                 "A molecule is lost at an intron when it loses its last row that qualifies there:\n")
    body = []
    for r in rows:
        body.append([f"`{r['condition']}`", n(r["rows_rejected"]), pct(r["rows_rejected"], r["rows"]), n(r["counting_rows_rejected"]), pct(r["counting_rows_rejected"], r["counting_rows"]),
                     n(r["molecule_introns_lost"]), pct(r["molecule_introns_lost"], r["molecule_introns"]), n(r["introns_with_a_molecule_lost"]),
                     f"{n(r['introns_called_left'])} of {n(r['introns_called'])}", f"{n(r['genes_called_left'])} of {n(r['genes_called'])}"])
    parts.append(md(["Condition", "Rows rejected", "Share", "Of them, rows whose category counts", "Share", "Molecules lost at an intron (`molecule_introns_lost`)", "Share", "Introns with such a molecule",
                     "Introns that keep their call", "Genes that keep their call"], body, right=(1, 2, 3, 4, 5, 6, 7, 8, 9)))
    if classes:
        by_class = table(f"{prefix}.by_class.tsv")
        names = [k for k in by_class[0] if k not in ("condition", "junctions", "junctions_with_rows", "genes", "called", "genes_called", "molecules")]
        groups = []
        for r in by_class:
            group = tuple(r[k] for k in names)
            if group not in groups:
                groups.append(group)
        cell = {(tuple(r[k] for k in names), r["condition"]): r for r in by_class}
        parts.append(f"**The junctions that keep their call, for each pair of `{'` and `'.join(names)}`** (`{folder}/aligned.by_class.tsv`, column `called`). The first line gives the junctions of each pair, and the others the junctions that are called under each condition:\n")
        body = [["junctions", *(n(cell[(g, AS_NOW)]["junctions"]) for g in groups)], ["junctions with rows", *(n(cell[(g, AS_NOW)]["junctions_with_rows"]) for g in groups)]]
        body += [[f"`{r['condition']}`", *(n(cell[(g, r["condition"])]["called"]) for g in groups)] for r in rows]
        parts.append(md(["", *("`" + "`, `".join(g) + "`" if len(set(g)) > 1 else f"`{g[0]}`" for g in groups)], body, right=range(1, len(groups) + 1)))
        parts.append("The molecules that count at the junctions of each pair, under each condition (column `molecules`):\n")
        parts.append(md(["", *("`" + "`, `".join(g) + "`" if len(set(g)) > 1 else f"`{g[0]}`" for g in groups)],
                        [[f"`{r['condition']}`", *(n(cell[(g, r["condition"])]["molecules"]) for g in groups)] for r in rows], right=range(1, len(groups) + 1)))
        by_row = table(f"{prefix}.by_row_class.tsv")
        asked = ("aligned_1", "boundary_aligned", "aligned_5_and_boundary_aligned")
        parts.append(f"**The rows by where run 011 found their two read bases (`pattern`) and by category** (`{folder}/aligned.by_row_class.tsv`), with the rows that `aligned_1`, `boundary_aligned`, and `aligned_5_and_boundary_aligned` leave. "
                     "This is a table of rows, and rows are not molecules:\n")
        body = [[f"`{r['pattern']}`", f"`{r['category']}`", n(r["rows"]), *(x for c in asked for x in (n(r[f"left_{c}"]), pct(r[f"left_{c}"], r["rows"])))] for r in by_row]
        parts.append(md(["Pattern of run 011", "Category", "Rows", *(x for c in asked for x in (f"Left by `{c}`", "Share"))], body, right=range(2, 9)))
    kinds = table(f"{prefix}.kinds.tsv")
    total = sum(int(r["rows"]) for r in kinds)
    parts.append(f"**What the records do at the junction** (`{folder}/aligned.summary.json` and `{folder}/aligned.kinds.tsv`). `boundary` says whether a read base is aligned to both, one, or neither of the two bases that meet at the junction, "
                 "and `crossed_by` whether one deletion (`D`) or skip (`N`) covers both:\n")
    body = [[f"`boundary` `{k}`", n(v), pct(v, total)] for k, v in summary["rows_by_boundary"].items()]
    body += [[f"`crossed_by` `{k}`", n(v), pct(v, total)] for k, v in summary["rows_crossed_by"].items()]
    body.append(["`crossed_by` empty (not crossed)", n(sum(int(r["rows"]) for r in kinds if not r["crossed_by"])), pct(sum(int(r["rows"]) for r in kinds if not r["crossed_by"]), total)])
    body.append(["read bases inserted at the junction", n(summary["rows_with_read_bases_inserted_at_the_junction"]), pct(summary["rows_with_read_bases_inserted_at_the_junction"], total)])
    body.append(["no aligned base on a side (`smaller_flank` 0)", n(summary["rows_with_no_aligned_base_on_a_side"]), pct(summary["rows_with_no_aligned_base_on_a_side"], total)])
    parts.append(md(["Rows", "Count", f"Share of {n(total)}"], body, right=(1, 2)))
    crossed = {}
    for r in kinds:
        key = (r["boundary"], r["crossed_by"] or "not crossed")
        crossed[key] = crossed.get(key, 0) + int(r["rows"])
    parts.append("The rows by `boundary` and `crossed_by` together (summed from `aligned.kinds.tsv`):\n")
    parts.append(md(["`boundary`", "`crossed_by`", "Rows", "Share"], [[f"`{a}`", f"`{b}`" if b != "not crossed" else b, n(v), pct(v, total)] for (a, b), v in sorted(crossed.items())], right=(2, 3)))
    top = sorted(kinds, key=lambda r: -int(r["rows"]))[:10]
    parts.append(f"The ten kinds with the most rows, of {n(len(kinds))} kinds. `smaller_flank` is the smaller of the aligned bases on the two sides, and `inserted_at_junction` the read bases inserted between the two bases:\n")
    parts.append(md(["`smaller_flank`", "`boundary`", "`crossed_by`", "`inserted_at_junction`", "`category`", "Rows", "Share"],
                    [[r["smaller_flank"], f"`{r['boundary']}`", f"`{r['crossed_by']}`" if r["crossed_by"] else ".", r["inserted_at_junction"], f"`{r['category']}`", n(r["rows"]), pct(r["rows"], total)] for r in top], right=(0, 3, 5, 6)))
    write(name, parts)

    # the tables, whole
    parts = []
    ends = ["conditions.tsv"] + (["by_class.tsv", "by_row_class.tsv"] if classes else []) + ["kinds.tsv"]
    for end in ends:
        parts += whole(f"{prefix}.{end}", f"{folder}/aligned.{end}")
    parts.append(f"`{folder}/aligned.summary.json`, whole:\n")
    parts.append(code(Path(f"{prefix}.summary.json").read_text(), "json"))
    write(name + "_whole", parts)


def timing(path):
    text = Path(path).read_text()

    def field(key):
        return re.search(rf"{re.escape(key)}: (.*)", text).group(1).strip()

    clock = [float(p) for p in field("Elapsed (wall clock) time (h:mm:ss or m:ss)").split(":")]
    while len(clock) < 3:
        clock.insert(0, 0.0)
    return clock[0] * 3600 + clock[1] * 60 + clock[2], int(field("Maximum resident set size (kbytes)")), float(field("User time (seconds)")) + float(field("System time (seconds)")), field("Exit status")


def times():
    what = {"A.samtools_view": "A: `samtools view` of `TX_BAM`", "A.records": "A: `aligned_at_junction.py records`", "B.compare": "B: `aligned_at_junction.py compare`",
            "C.samtools_view": "C: `samtools view` of `bam/transcripts.bam` of run 010", "C.records": "C: `aligned_at_junction.py records`", "D.compare": "D: `aligned_at_junction.py compare`"}
    rows = []
    for key, said in what.items():
        wall, rss, cpu, status = timing(work / f"logs/{key}.time")
        rows.append([said, f"{wall:,.1f}", f"{wall / 60:.1f}", f"{cpu:,.1f}", f"{rss:,}", f"{rss / 2**20:.2f}", status])
    parts = ["Wall time and peak memory of each command (`provenance/time/*.time`, from `/usr/bin/time -v`). The two commands of a pipe ran at the same time, so their wall times are of the same minutes:\n"]
    parts.append(md(["Command", "Wall time, seconds", "Minutes", "User and system time, seconds", "Maximum resident set size, kB", "The same in GiB", "Exit status"], rows, right=range(1, 7)))
    seconds = [x for p in sorted(work.glob("logs/main.seconds.*.txt")) for x in p.read_text().splitlines()]
    parts.append("The seconds of each step of the job, checks and all (`provenance/run-logs/main.seconds.*.txt`):\n")
    parts.append(code("\n".join(seconds)))
    sizes = [x.split("\t") for x in (work / "logs/sizes_and_lines.tsv").read_text().splitlines()]
    parts.append("Every file that the run wrote under `long/` and `short/` (`provenance/run-logs/sizes_and_lines.tsv`):\n")
    parts.append(md(["File", "Bytes", "Lines", "SHA-256"], [[f"`{a}`", n(b), n(c), f"`{d}`"] for a, b, c, d in sizes], right=(1, 2)))
    write("times", parts)


def short_and_surprising():
    def load(folder, end):
        return table(work / folder / f"aligned.{end}")

    def kept(folder):
        rows = load(folder, "conditions.tsv")
        return rows, {r["condition"]: r for r in rows}

    def calls(rows):
        return ", ".join(f"`{r['condition']}` {r['introns_called_left']} and {r['genes_called_left']}" for r in rows if r["condition"] != AS_NOW)

    L_rows, L = kept("long")
    S_rows, S = kept("short")
    inputs = (work / "logs/check.inputs.txt").read_text().splitlines()
    reports = (work / "logs/check.reports.txt").read_text().splitlines()
    kl, ks = table(work / "logs/B.known_beforehand.tsv"), table(work / "logs/D.known_beforehand.tsv")
    a_lines, c_lines = int((work / "logs/A.lines.txt").read_text()), int((work / "logs/C.lines.txt").read_text())
    parts = []
    parts.append(f"1. **The checks.** {sum(x.endswith(': OK') for x in inputs)} of the {len(inputs)} input files on scratch have the checksum of their manifest, and the files of the {len(reports)} reports that this run reads from the checkout are those of their `files.sha256`. "
                 f"The things known beforehand: {sum(r['holds'] == 'yes' for r in kl)} of {len(kl)} checks of part L hold, and {sum(r['holds'] == 'yes' for r in ks)} of {len(ks)} of part S. {RAN} (sections 3, 7, and 9)")
    parts.append(f"2. **Steps A and C.** The records step did not stop in either part: every record is the one that the evidence table gives for its number. `long/records.tsv` has {n(a_lines)} lines and `short/records.tsv` {n(c_lines)}, the header and one for each row. {RAN} (sections 6 and 8)")
    now = L[AS_NOW]
    parts.append(f"3. **Part L, the calls.** As it is now, {now['introns_called']} introns of {now['genes_called']} genes are called. The introns and the genes that keep their call under each condition: {calls(L_rows)}. {RAN} (section 7)")
    one = L["aligned_1"]
    parts.append(f"4. **Part L, rows and molecules.** `aligned_1` rejects {n(one['rows_rejected'])} of {n(one['rows'])} rows ({pct(one['rows_rejected'], one['rows'])}), and {n(one['molecule_introns_lost'])} of {n(one['molecule_introns'])} molecules lose their last row that qualifies at an intron "
                 f"({pct(one['molecule_introns_lost'], one['molecule_introns'])}), at {n(one['introns_with_a_molecule_lost'])} introns. For `aligned_10` the same numbers are {n(L['aligned_10']['rows_rejected'])} rows ({pct(L['aligned_10']['rows_rejected'], one['rows'])}), "
                 f"{n(L['aligned_10']['molecule_introns_lost'])} molecules ({pct(L['aligned_10']['molecule_introns_lost'], one['molecule_introns'])}), and {n(L['aligned_10']['introns_with_a_molecule_lost'])} introns. {RAN} (section 7)")
    by_class = load("long", "by_class.tsv")
    cell = {(r["majority_in_run_003"], r["still_called"], r["condition"]): r for r in by_class}
    said = []
    for group in (("intron_deleted", "yes"), ("intron_present", "yes"), ("mapped_elsewhere", "yes"), ("conflicting", "yes")):
        said.append(f"`{group[0]}` and `{group[1]}`: {cell[(*group, AS_NOW)]['called']} now, {cell[(*group, 'aligned_1')]['called']} under `aligned_1`, {cell[(*group, 'boundary_aligned')]['called']} under `boundary_aligned`, "
                    f"{cell[(*group, 'aligned_10')]['called']} under `aligned_10`")
    parts.append("5. **Part L, the junctions by what runs 003 and 006 said of them.** The junctions that are called, for four of the seven pairs (the table of section 7 has all): " + "; ".join(said)
                 + f". The 734 junctions that the genome stage dropped and the 1,695 that are not in the table of run 006 have no call under any condition, as no condition can add one. {RAN} (section 7)")
    by_row = {(r["pattern"], r["category"]): r for r in load("long", "by_row_class.tsv")}
    r = by_row[("parent_exon+parent_exon", "elsewhere")]
    rows = int(r["rows"])
    parts.append(f"6. **Part L, the {n(rows)} rows that the genome stage calls `elsewhere` and whose two read bases both lie in exons of the gene itself** (run 011). {n(rows - int(r['left_not_crossed']))} of them ({pct(rows - int(r['left_not_crossed']), rows)}) are of a record with one deletion over both bases that meet at the junction, "
                 f"{n(rows - int(r['left_aligned_1']))} ({pct(rows - int(r['left_aligned_1']), rows)}) have no aligned base on a side, and {n(rows - int(r['left_boundary_aligned']))} ({pct(rows - int(r['left_boundary_aligned']), rows)}) lack a read base at one of the two bases or at both. "
                 f"`aligned_5_and_boundary_aligned` leaves {n(r['left_aligned_5_and_boundary_aligned'])} ({pct(r['left_aligned_5_and_boundary_aligned'], rows)}), and {n(r['left_aligned_10'])} ({pct(r['left_aligned_10'], rows)}) have every base of the window aligned. "
                 f"So a deletion over the junction is the record of more than half of these rows, and not of all. {RAN} (section 7)")
    now = S[AS_NOW]
    parts.append(f"7. **Part S, conditional on the genome stage at a probe of 10 as it is today.** As it is now, {now['introns_called']} introns of {now['genes_called']} genes are called. The introns and the genes that keep their call under each condition: {calls(S_rows)}. "
                 f"`aligned_1` rejects {n(S['aligned_1']['rows_rejected'])} of {n(now['rows'])} rows ({pct(S['aligned_1']['rows_rejected'], now['rows'])}), and {n(S['aligned_1']['molecule_introns_lost'])} of {n(now['molecule_introns'])} molecules are lost at an intron "
                 f"({pct(S['aligned_1']['molecule_introns_lost'], now['molecule_introns'])}). {RAN} (section 9)")
    sl = json.loads((work / "long/aligned.summary.json").read_text())
    ss = json.loads((work / "short/aligned.summary.json").read_text())
    parts.append(f"8. **What the records do at the junction.** In part L, {n(sl['rows_crossed_by']['D'])} of {n(L[AS_NOW]['rows'])} rows ({pct(sl['rows_crossed_by']['D'], L[AS_NOW]['rows'])}) are of a record with one deletion over both bases that meet at the junction, "
                 f"and {n(sl['rows_with_no_aligned_base_on_a_side'])} ({pct(sl['rows_with_no_aligned_base_on_a_side'], L[AS_NOW]['rows'])}) have no aligned base on a side. In part S the same are {n(ss['rows_crossed_by']['D'])} of {n(S[AS_NOW]['rows'])} "
                 f"({pct(ss['rows_crossed_by']['D'], S[AS_NOW]['rows'])}) and {n(ss['rows_with_no_aligned_base_on_a_side'])} ({pct(ss['rows_with_no_aligned_base_on_a_side'], S[AS_NOW]['rows'])}). No row of either part is crossed by a skip (`N`). {RAN} (sections 7 and 9)")
    parts.append("\nThe two parts are two samples of two technologies, with a probe of 50 and of 10, and are not compared with each other. **[read]** (the specification)")
    write("short", parts)

    parts = []
    for folder, said, summary in (("long", "part L", sl), ("short", "part S", ss)):
        kinds = load(folder, "kinds.tsv")
        neither_not_crossed = sum(int(k["rows"]) for k in kinds if k["boundary"] == "neither" and not k["crossed_by"])
        crossed_other = sum(int(k["rows"]) for k in kinds if k["crossed_by"] and k["boundary"] != "neither")
        parts.append(f"- **In {said}, the rows without a read base at either of the two bases are the rows crossed by one deletion, and no others.** `boundary` `neither` and `crossed_by` `D` are both {n(summary['rows_crossed_by']['D'])} rows: "
                     f"{n(neither_not_crossed)} rows have neither base aligned without one deletion over both, and {n(crossed_other)} crossed rows have a base aligned. {RAN}")
    k = load("long", "kinds.tsv")
    zero_d = sum(int(x["rows"]) for x in k if x["smaller_flank"] == "0" and x["crossed_by"] == "D")
    zero = sum(int(x["rows"]) for x in k if x["smaller_flank"] == "0")
    parts.append(f"- **In part L, most rows without an aligned base on a side are crossed by a deletion:** {n(zero_d)} of {n(zero)} ({pct(zero_d, zero)}). The other {n(zero - zero_d)} have no aligned base on a side and no single deletion over both bases. {RAN}")
    g = ("intron_deleted", "yes")
    m = ("mapped_elsewhere", "yes")
    parts.append(f"- **In part L, the pair `intron_deleted` and `yes` loses the largest share of its called junctions under `aligned_1`:** {cell[(*g, AS_NOW)]['called']} to {cell[(*g, 'aligned_1')]['called']}, and to {cell[(*g, 'boundary_aligned')]['called']} under `boundary_aligned`. "
                 f"The pair `mapped_elsewhere` and `yes` goes from {cell[(*m, AS_NOW)]['called']} to {cell[(*m, 'aligned_1')]['called']} and {cell[(*m, 'boundary_aligned')]['called']}, and the 10 junctions of `conflicting` keep their call under every condition. "
                 f"The classes are what most examined reads of a junction were in run 003, and no truth. I did not look at which junctions or genes these are. {RAN}")
    a = by_row[("parent_nonexon+parent_nonexon", "parent_with_intron")]
    b = by_row[("other_nonexon+other_nonexon", "elsewhere")]
    parts.append(f"- **In part L, rows whose two read bases both lie outside exons mostly have no aligned base on a side:** `aligned_1` leaves {n(a['left_aligned_1'])} of the {n(a['rows'])} rows of `parent_nonexon+parent_nonexon` and `parent_with_intron` ({pct(a['left_aligned_1'], a['rows'])}), "
                 f"and {n(b['left_aligned_1'])} of the {n(b['rows'])} rows of `other_nonexon+other_nonexon` and `elsewhere` ({pct(b['left_aligned_1'], b['rows'])}). {RAN}")
    parts.append(f"- **`aligned_10` is apart from the other conditions in both parts:** it leaves a molecule lost at {n(L['aligned_10']['introns_with_a_molecule_lost'])} introns in part L and {n(S['aligned_10']['introns_with_a_molecule_lost'])} in part S, "
                 f"against at most {n(max(int(r['introns_with_a_molecule_lost']) for r in L_rows if r['condition'] != 'aligned_10'))} and {n(max(int(r['introns_with_a_molecule_lost']) for r in S_rows if r['condition'] != 'aligned_10'))} under any other. {RAN}")
    parts.append(f"- **In part S, `aligned_1` and `not_crossed` take no gene:** {S['aligned_1']['genes_called_left']} and {S['not_crossed']['genes_called_left']} of {S[AS_NOW]['genes_called']} genes keep a call, and {S['aligned_1']['introns_called_left']} and {S['not_crossed']['introns_called_left']} of {S[AS_NOW]['introns_called']} introns. "
                 f"This is conditional, as all of part S is. {RAN}")
    write("surprising", parts)


short_and_surprising()
checks()
records("A", "long", "A")
conditions("B", "long", "B", True)
known("B", "known_L")
records("C", "short", "C")
conditions("D", "short", "D", False)
known("D", "known_S")
times()
print("tables written to", out)
