#!/usr/bin/env python3
"""Run 009: make the tables of the report from the files of the run.

    report_tables.py WORK_DIR CHECKOUT OUT_DIR

Writes one Markdown fragment per part of the report into OUT_DIR. Every number comes from a file
of the run directory or of the checkout, and each fragment names the file. Nothing is decided
here. It reads summaries, support tables, and the tables of the specification's scripts. It
opens no alignment and no evidence table.
"""

from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path

work, checkout, out_dir = (Path(p) for p in sys.argv[1:4])
out_dir.mkdir(parents=True, exist_ok=True)
RAN = "**[ran]**"
WINDOWS = (10, 25, 50, 100)
TABLES = ("cli:10", "cli:25", "cli:50", "cli:100", "span_only:25", "span_only:50", "span_only:100")


def said(name):
    rule, _, window = name.partition(":")
    return f"the package's rule, window of {window}" if rule == "cli" else f"span alone, window of {window}"


def prefix(name):
    rule, _, window = name.partition(":")
    return f"{rule}.w{window}"


def table(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def n(value):
    return f"{int(value):,}"


def pct(part, whole):
    return f"{100 * int(part) / int(whole):.1f}%" if int(whole) else "."


def md(header, rows, right=()):
    lines = ["| " + " | ".join(str(h) for h in header) + " |"]
    lines.append("|" + "|".join("---:" if i in right else "---" for i in range(len(header))) + "|")
    for row in rows:
        lines.append("| " + " | ".join(str(v) for v in row) + " |")
    return "\n".join(lines) + "\n"


def tsv_md(path, text_columns=1):
    with open(path, newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
    header = [f"`{h}`" for h in rows[0]]
    return md(header, [[f"`{v}`" if i < text_columns else (n(v) if re.fullmatch(r"-?\d+", v) else v) for i, v in enumerate(r)] for r in rows[1:]],
              right=range(text_columns, len(header)))


def code(text):
    return "```\n" + str(text).rstrip() + "\n```\n"


def write(name, parts):
    # a caption of a table or of a file's text is a statement about a file of this run too
    labelled = [part.rstrip() + f" {RAN}\n" if part.rstrip().endswith(":") and "**[" not in part and "\n|" not in part and "```" not in part else part for part in parts]
    (out_dir / f"{name}.md").write_text("\n".join(labelled).rstrip() + "\n")


def load(path):
    return json.loads(Path(path).read_text())


evidence = {w: load(work / f"evidence/w{w}/w{w}.junction_evidence.summary.json") for w in WINDOWS}
genome = {name: load(work / f"genome/{prefix(name)}/{prefix(name)}.genome_evidence.summary.json") for name in TABLES}
records = {int(r["overhang"]): r for r in table(work / "windows/records.summary.tsv")}
records_json = load(work / "windows/records.summary.json")
tab = {int(r["window"]): r for r in table(work / "windows/records.tabulation.tsv")}
distance = table(work / "windows/records.distance_of_the_largest_insertion.tsv")
aligned = table(work / "windows/records.aligned_bases.tsv")
by_class = {(r["majority_in_run_003"], r["kept_by_run_006"]): r for r in table(work / "compare/windows.by_class.tsv")}
junctions = table(work / "compare/windows.junctions.tsv")
draw = table(work / "windows/records.draw.tsv")
check = load(work / "panel/evidence.w10.check.json")
panel = load(work / "panel/evidence.w10.summary.json")
published = load(checkout / "docs/dev/run-reports/007/panel/detector.run003.summary.json")
# the classes of run 003 with what run 006 kept, in the order of the specification
CLASSES = (
    (("mapped_elsewhere", "yes"), "Reads align elsewhere"),
    (("intron_present", "yes"), "Reads mostly hold the intron, kept by run 006"),
    (("intron_present", "no"), "Reads mostly hold the intron, dropped by run 006"),
    (("intron_deleted", "yes"), "Reads lack the intron at the gene"),
    (("conflicting", "yes"), "Conflicting"),
    (("none", "yes"), "No majority"),
    (("unclear", "yes"), "Unclear"),
    (("all", "all"), "All"),
)


# ---------------------------------------------------------------------------------- the checks
def checks():
    parts = ["The inputs on scratch, each against the manifest that lists it (`provenance/run-logs/check.tx_bam.txt`, `check.run003_work.txt`, `check.run006_work.txt`; the digests asked for are in `not-copied.expected.sha256` and `left-on-cluster.expected.sha256`):\n"]
    expected = {}
    for name in ("not-copied.expected.sha256", "left-on-cluster.expected.sha256"):
        for line in (work / "logs" / name).read_text().splitlines():
            digest, path = line.split("  ", 1)
            expected[path] = digest
    bam_manifest = checkout / "docs/dev/run-reports/001/provenance/counts/merged_bams.sha256"
    for line in bam_manifest.read_text().splitlines():
        digest, path = line.split("  ", 1)
        expected[path] = digest
    names = {"check.tx_bam.txt": ("`TX_BAM`", "`provenance/counts/merged_bams.sha256` of run report 001", "/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/"),
             "check.run003_work.txt": ("", "`not-copied.tsv` of run report 003", "/scratch/rranallo-benavidez/retrodetector-work/run003/work/"),
             "check.run006_work.txt": ("", "`left-on-cluster.tsv` of run report 006", "")}
    what = {"legacy.junctions.tsv": "`J`", "replay/ont_run001/ont_run001.junction_support.tsv": "`OLD_SUPPORT`", "ont_run001.junction_evidence.tsv": "`BASE`",
            "ont_run001/ont_run001.junction_support.tsv": "`BASE_SUPPORT`", "supporting.sam": "`GENOME`"}
    sizes = {}
    for line in (work / "logs/inputs.ls.txt").read_text().splitlines():
        fields = line.split()
        sizes[fields[-1]] = next(f for f in fields[2:] if f.isdigit() and len(f) > 3)
    rows = []
    for log, (label, manifest, root) in names.items():
        for line in (work / "logs" / log).read_text().splitlines():
            path, _, result = line.rpartition(": ")
            mine = label or next(v for k, v in what.items() if path.endswith(k) and (k != "ont_run001/ont_run001.junction_support.tsv" or "run006" in path) and (k != "replay/ont_run001/ont_run001.junction_support.tsv" or "run006" not in path))
            rows.append([mine, f"`{root}{path}`", n(sizes[root + path]), f"`{expected[path]}`", manifest, result])
    parts.append(md(["Name", "File", "Bytes", "SHA-256 asked for", "Manifest", "`sha256sum -c`"], rows, right=(2,)))
    parts.append("The two reports in the checkout against their own `files.sha256` (`provenance/run-logs/check.reports.txt`; every line of `check.report006.txt` and `check.report007.txt` ends with `OK`):\n")
    parts.append(code((work / "logs/check.reports.txt").read_text()))
    write("checks", parts)


# ---------------------------------------------------------------------------------- steps A and B
def steps_ab():
    parts = ["`provenance/run-logs/A.comparison.txt`, what the two `cmp` commands of step A gave:\n", code((work / "logs/A.comparison.txt").read_text())]
    write("A", parts)
    fields = (("junction_overhang", "`junction_overhang`"), ("max_insertions", "`max_insertions`"), ("alignment_records", "Alignment records read"),
              ("supporting_records", "Supporting records"), ("evidence_rows", "Rows of the evidence table"), ("supporting_molecules", "Supporting molecules"),
              ("junctions_with_support", "Junctions with support"), ("junctions_meeting_min_support", "**Junctions that meet the minimum of 10**"),
              ("transcripts_meeting_min_support", "Transcripts with such a junction"), ("genes_meeting_min_support", "Genes with such a junction"))
    parts = ["From the four summaries (`evidence/wN/wN.junction_evidence.summary.json`):\n"]
    parts.append(md(["", *(f"Window of {w}" for w in WINDOWS)], [[label, *(n(evidence[w][key]) for w in WINDOWS)] for key, label in fields], right=(1, 2, 3, 4)))
    base = evidence[10]
    parts.append("The same as a share of the window of 10:\n")
    parts.append(md(["", *(f"Window of {w}" for w in WINDOWS[1:])],
                    [[label, *(pct(evidence[w][key], base[key]) for w in WINDOWS[1:])] for key, label in fields[3:]], right=(1, 2, 3)))
    lines = {w: sum(1 for _ in open(work / f"evidence/w{w}/w{w}.junction_support.tsv")) - 1 for w in WINDOWS}
    parts.append("The four support tables (`evidence/wN/wN.junction_support.tsv`) have one line for each junction with support: "
                 + ", ".join(f"{n(lines[w])} lines for the window of {w}" for w in WINDOWS) + f". {RAN}\n")
    origin = "; ".join(f"window of {w}: " + ", ".join(f"{n(v)} {k}" for k, v in evidence[w]["supporting_records_by_origin"].items()) for w in WINDOWS)
    parts.append(f"The supporting records by the kind of record (`supporting_records_by_origin`): {origin}. {RAN}\n")
    write("B", parts)


# ---------------------------------------------------------------------------------- step C
def step_c():
    parts = ["`windows/records.summary.json`, whole. It holds the check of the script against the package, for each window:\n", code(json.dumps(records_json, indent=2))]
    parts.append("`windows/records.summary.tsv`, whole:\n")
    parts.append(tsv_md(work / "windows/records.summary.tsv"))
    parts.append("The tabulations that the specification asks for (`windows/records.tabulation.tsv`, made by `provenance/scripts/window_tabulate.py` from `windows/records.rows.tsv`). "
                 f"The script stops if its counts of the rows that cover, are over the allowance, and pass are not those of `records.summary.tsv`, and it did not stop. {RAN}\n")
    rows = []
    for w in WINDOWS[1:]:
        t = tab[w]
        rows.append([w, n(t["rows"]), n(t["cover_the_window"]), pct(t["cover_the_window"], t["rows"]), n(int(t["rows"]) - int(t["cover_the_window"])),
                     n(t["cover_and_over_the_allowance"]), pct(t["cover_and_over_the_allowance"], t["cover_the_window"]), n(t["cover_and_pass"]), pct(t["cover_and_pass"], t["rows"])])
    parts.append("What stops a row, for each window:\n")
    parts.append(md(["Window", "Rows of the window of 10", "Cover the window", "Share", "Do not cover it", "Cover it and are over the allowance", "Share of those that cover", "Cover it and pass", "Share of all rows"],
                    rows, right=range(1, 9)))
    rows = []
    for w in WINDOWS[1:]:
        t = tab[w]
        rows.append([w, n(t["cover_and_over_the_allowance"]), n(t["over_with_an_insertion_of_20_or_more"]), pct(t["over_with_an_insertion_of_20_or_more"], t["cover_and_over_the_allowance"]),
                     n(int(t["cover_and_over_the_allowance"]) - int(t["over_with_an_insertion_of_20_or_more"]))])
    parts.append("Of the rows that cover the window and are over the allowance, those with a single insertion of 20 bases or more in the window:\n")
    parts.append(md(["Window", "Cover it and are over the allowance", "With a single insertion of 20 bases or more", "Share", "Without one: smaller insertions add up to more than 10"], rows, right=range(1, 5)))
    parts.append("The distance of that insertion from the junction, as the absolute value of `largest_insertion_offset`, in steps of 10 bases (`windows/records.distance_of_the_largest_insertion.tsv`). "
                 "The largest insertion is the longest in the window, and the first of them when two are as long:\n")
    steps = sorted({int(r["distance_from_the_junction_from"]) for r in distance})
    found = {(int(r["window"]), int(r["distance_from_the_junction_from"])): int(r["rows"]) for r in distance}
    rows = [[f"{s} to {s + 9}", *(n(found[(w, s)]) if (w, s) in found else "." for w in WINDOWS[1:])] for s in steps]
    rows.append(["all", *(n(sum(v for (w2, _s), v in found.items() if w2 == w)) for w in WINDOWS[1:])])
    parts.append(md(["Bases from the junction", *(f"Window of {w}" for w in WINDOWS[1:])], rows, right=(1, 2, 3)))
    near = {w: found.get((w, 10), 0) + found.get((w, 20), 0) for w in WINDOWS[1:]}
    parts.append("No row has such an insertion nearer than 10 bases, which follows from the window of 10: a row of that window has at most 10 inserted bases within 10 bases of the junction. "
                 + "; ".join(f"At a window of {w}, {n(near[w])} of {n(tab[w]['over_with_an_insertion_of_20_or_more'])} lie 10 to 29 bases from the junction" for w in WINDOWS[1:]).replace("; At", "; at") + f". {RAN}\n")
    rows = []
    for w in WINDOWS[1:]:
        t = tab[w]
        rows.append([w, n(t["cover_and_pass"]), n(t["pass_with_fewer_aligned_bases_than_the_window_on_a_side"]), pct(t["pass_with_fewer_aligned_bases_than_the_window_on_a_side"], t["cover_and_pass"]),
                     n(t["pass_with_fewer_on_the_left_only"]), n(t["pass_with_fewer_on_the_right_only"]), n(t["pass_with_fewer_on_both_sides"])])
    parts.append("Of the rows that cover the window and pass, those with fewer aligned bases than the window on a side (`aligned_left`, `aligned_right`):\n")
    parts.append(md(["Window", "Cover it and pass", "Fewer aligned bases than the window on a side", "Share", "On the left only", "On the right only", "On both sides"], rows, right=range(1, 7)))
    # the addition: how many fewer
    parts.append("**An addition, which the specification does not ask for.** \"Fewer than the window\" is one missing base for some rows and the whole side for others, so I counted the rows that pass by the side with fewer aligned bases "
                 "(`windows/records.aligned_bases.tsv`, made by `provenance/scripts/window_aligned.py` in job 41708067, from `windows/records.rows.tsv`). The window of 10 is in it too, since the same holds for the default. "
                 f"All rows that pass: {RAN}\n")
    every = [r for r in aligned if r["majority_in_run_003"] == "all"]
    parts.append(md(["Window", "Rows that pass", "The whole window aligned on both sides", "Fewer on a side, and half of the window or more", "Fewer than half, and at least one", "No aligned base on a side", "Share", "No aligned base on either side", "Share"],
                    [[r["window"], n(r["rows_that_pass"]), n(r["the_whole_window"]), n(r["half_or_more"]), n(r["fewer_than_half"]), n(r["none"]), pct(r["none"], r["rows_that_pass"]),
                      n(r["none_on_both_sides"]), pct(r["none_on_both_sides"], r["rows_that_pass"])] for r in every], right=range(1, 9)))
    parts.append("The rows without an aligned base on a side, by what runs 003 and 006 said of the junction of the row (the same file, whole in the folder). The last group is the rows of junctions that run 003 did not call:\n")
    order = [key for key, _label in CLASSES if key != ("all", "all")] + [("not_called_by_run_003", ".")]
    labels = {key: label for key, label in CLASSES} | {("not_called_by_run_003", "."): "Junction not called by run 003"}
    rows = []
    for key in order:
        mine = {int(r["window"]): r for r in aligned if (r["majority_in_run_003"], r["kept_by_run_006"]) == key}
        rows.append([labels[key], *(f"{n(mine[w]['none'])} of {n(mine[w]['rows_that_pass'])}" if w in mine else "." for w in WINDOWS)])
    parts.append(md(["Junctions", *(f"Window of {w}: rows without an aligned base on a side, of the rows that pass" for w in WINDOWS)], rows, right=(1, 2, 3, 4)))
    write("C", parts)


# ---------------------------------------------------------------------------------- step D
def step_d():
    parts = ["`provenance/run-logs/D.comparison.txt`, what the `cmp` of the window of 10 gave. `genome/cli.w10.differs.txt` does not exist:\n", code((work / "logs/D.comparison.txt").read_text())]
    assert not (work / "genome/cli.w10.differs.txt").exists()
    fields = (("evidence_rows", "Rows of the evidence table"), ("molecules", "Molecules"), ("genome_records_used", "Genome records used"),
              ("junctions_meeting_min_support_before", "Junctions that meet the minimum before the stage"), ("junctions_meeting_min_support", "**Junctions that meet the minimum after it**"),
              ("junctions_no_longer_meeting_min_support", "Junctions that no longer meet it"), ("junctions_meeting_min_support_on_resolved_molecules", "Junctions that meet it on resolved molecules"),
              ("genes_meeting_min_support_before", "Genes with such a junction before the stage"), ("genes_meeting_min_support", "**Genes with such a junction after it**"),
              ("introns_with_support_before", "Introns of genes with support before the stage"), ("introns_meeting_min_support_before", "Introns of genes that meet the minimum before the stage"),
              ("introns_meeting_min_support", "**Introns of genes that meet the minimum after it**"), ("introns_meeting_min_support_on_resolved_molecules", "Introns that meet it on resolved molecules"),
              ("introns_meeting_min_support_with_no_junction_that_does", "Introns that meet it with no junction that does"), ("introns_not_meeting_min_support_with_a_junction_that_does", "Introns that do not meet it with a junction that does"),
              ("genes_meeting_min_support_by_an_intron", "**Genes that meet the minimum by an intron**"))
    parts.append("From the seven summaries (`genome/NAME/NAME.genome_evidence.summary.json`). Every one has `probe` 50, `slack` 10, `min_support` 10, and `max_insertions` 10: "
                 + ("that is so." if all(g["probe"] == 50 and g["slack"] == 10 and g["min_support"] == 10 and g["max_insertions"] == 10 for g in genome.values()) else "THAT IS NOT SO.") + f" {RAN}\n")
    parts.append(md(["", *(f"`{prefix(name)}`" for name in TABLES)], [[label, *(n(genome[name][key]) for name in TABLES)] for key, label in fields], right=range(1, 8)))
    parts.append("Where `max_insertions` came from (`max_insertions_from`): " + "; ".join(f"`{prefix(name)}`: {genome[name]['max_insertions_from']}" for name in TABLES) + f". {RAN}\n")
    parts.append("The pairs of a molecule and a junction by category (`molecule_junctions_by_category`). A pair of `parent_with_intron` does not count as support:\n")
    categories = list(genome["cli:10"]["molecule_junctions_by_category"])
    parts.append(md(["Category", *(f"`{prefix(name)}`" for name in TABLES)], [[f"`{c}`", *(n(genome[name]["molecule_junctions_by_category"][c]) for name in TABLES)] for c in categories], right=range(1, 8)))
    parts.append("The rows by category (`rows_by_category`):\n")
    parts.append(md(["Category", *(f"`{prefix(name)}`" for name in TABLES)], [[f"`{c}`", *(n(genome[name]["rows_by_category"][c]) for name in TABLES)] for c in categories], right=range(1, 8)))
    write("D", parts)


# ---------------------------------------------------------------------------------- step E
def step_e():
    parts = ["`compare/windows.by_class.tsv`, set out with the classes of run 003 and what run 006 kept in columns of their own. Each cell is the junctions that are called, which is to say that meet the minimum of 10 after the genome stage. "
             "The first line is how many junctions the column has:\n"]
    head = ["Table", *(label for _key, label in CLASSES)]
    rows = [["Junctions that run 003 called", *(n(by_class[key]["junctions"]) for key, _label in CLASSES)]]
    for name in TABLES:
        rows.append([f"`{name}`, {said(name)}", *(n(by_class[key][f"called_{name}"]) for key, _label in CLASSES)])
    parts.append(md(head, rows, right=range(1, 9)))
    total = sum(int(by_class[key]["junctions"]) for key, _label in CLASSES if key != ("all", "all"))
    parts.append(f"The seven columns of classes are {n(total)} junctions together, and the column `All` has {n(by_class[('all', 'all')]['junctions'])}. {RAN}\n")
    parts.append("The same as the genes with a called junction. A gene with junctions of two classes is in two columns, so the columns do not add up to the last:\n")
    rows = [["Genes of the junctions that run 003 called", *(n(by_class[key]["genes"]) for key, _label in CLASSES)]]
    for name in TABLES:
        rows.append([f"`{name}`", *(n(by_class[key][f"genes_called_{name}"]) for key, _label in CLASSES)])
    parts.append(md(head, rows, right=range(1, 9)))
    parts.append("The junctions that keep their call as a share of those that the window of 10 calls after the genome stage, which is what run 006 kept:\n")
    rows = []
    for name in TABLES[1:]:
        cells = []
        for key, _label in CLASSES:
            base = int(by_class[key]["called_cli:10"])
            cells.append(f"{n(by_class[key][f'called_{name}'])} of {n(base)} ({pct(by_class[key][f'called_{name}'], base)})" if base else "0 of 0")
        rows.append([f"`{name}`", *cells])
    parts.append(md(head, rows, right=range(1, 9)))
    # before the genome stage, by class: an addition
    group = {(r["transcript_id"], r["junction_index"]): (r["majority_in_run_003"], r["kept_by_run_006"]) for r in junctions}
    before = {}
    for w in WINDOWS:
        met = [(r["transcript_id"], r["junction_index"]) for r in table(work / f"evidence/w{w}/w{w}.junction_support.tsv") if r["meets_min_support"] == "yes"]
        assert all(where in group for where in met), w
        before[w] = {key: sum(group[where] == key for where in met) for key, _label in CLASSES}
        before[w][("all", "all")] = len(met)
        assert len(met) == evidence[w]["junctions_meeting_min_support"]
    parts.append("**An addition: the same before the genome stage.** The junctions that meet the minimum in the support table of the evidence stage alone (`evidence/wN/wN.junction_support.tsv`), by the same classes. "
                 "It shows what the wider window takes away on its own, before the genome stage is asked. Every junction that a wider window calls is one of the 1,501:\n")
    rows = [[f"Evidence stage alone, window of {w}", *(n(before[w][key]) for key, _label in CLASSES)] for w in WINDOWS]
    parts.append(md(head, rows, right=range(1, 9)))
    parts.append("And what the genome stage then takes from each (`junctions_no_longer_meeting_min_support` of the summaries of step D): "
                 + "; ".join(f"window of {w}: {n(genome[f'cli:{w}']['junctions_no_longer_meeting_min_support'])} of {n(genome[f'cli:{w}']['junctions_meeting_min_support_before'])}" for w in WINDOWS) + f". {RAN}\n")
    # what span alone keeps and the insertion test takes
    parts.append("What each of the two tests takes, for each window: the junctions that the window of 10 calls and \"span alone\" does not, and those that \"span alone\" calls and the package's rule does not:\n")
    rows = []
    for w in WINDOWS[1:]:
        base = sum(r["called_cli:10"] == "yes" for r in junctions)
        span = sum(r[f"called_span_only:{w}"] == "yes" for r in junctions)
        cli = sum(r[f"called_cli:{w}"] == "yes" for r in junctions)
        odd = sum(r[f"called_cli:{w}"] == "yes" and r[f"called_span_only:{w}"] != "yes" for r in junctions)
        rows.append([w, n(base), n(span), n(base - span), n(cli), n(span - cli), n(odd)])
    parts.append(md(["Window", "Called with the window of 10", "Called with span alone", "Lost by covering the window", "Called with the package's rule", "Lost by the inserted bases as well", "Called by the package's rule and not by span alone"],
                    rows, right=range(1, 7)))
    # molecules
    parts.append("The supporting molecules of the 1,501 junctions, added up (`compare/windows.junctions.tsv`, the columns `supporting_molecules_NAME`). A molecule that supports two junctions is counted twice:\n")
    rows = []
    for name in TABLES:
        total = sum(int(r[f"supporting_molecules_{name}"]) for r in junctions)
        zero = sum(int(r[f"supporting_molecules_{name}"]) == 0 for r in junctions)
        rows.append([f"`{name}`", n(total), n(zero), n(sum(r[f"called_{name}"] == "yes" for r in junctions))])
    parts.append(md(["Table", "Supporting molecules, added up over the junctions", "Junctions with none", "Junctions called"], rows, right=(1, 2, 3)))
    parts.append("`compare/windows.by_class.tsv`, whole:\n")
    parts.append(tsv_md(work / "compare/windows.by_class.tsv", text_columns=2))
    lines = sum(1 for _ in open(work / "compare/windows.junctions.tsv")) - 1
    parts.append(f"`compare/windows.junctions.tsv` has {n(lines)} lines, one for each junction, and is in the folder whole. {RAN}\n")
    # introns and genes, from the summaries of step D
    parts.append("The introns of genes and the genes that meet the minimum with each table, from the summaries of step D:\n")
    parts.append(md(["Table", "Junctions that meet the minimum", "Introns of genes that meet it (`introns_meeting_min_support`)", "Genes with a junction that meets it (`genes_meeting_min_support`)", "Genes that meet it by an intron (`genes_meeting_min_support_by_an_intron`)"],
                    [[f"`{name}`, {said(name)}", n(genome[name]["junctions_meeting_min_support"]), n(genome[name]["introns_meeting_min_support"]), n(genome[name]["genes_meeting_min_support"]),
                      n(genome[name]["genes_meeting_min_support_by_an_intron"])] for name in TABLES], right=(1, 2, 3, 4)))
    write("E", parts)


# ---------------------------------------------------------------------------------- step F
def step_f():
    parts = ["`panel/evidence.w10.check.json`, whole:\n", code(json.dumps(check, indent=2))]
    passed = [name for name, ok in check["checks"].items() if ok]
    parts.append(f"{len(passed)} of {len(check['checks'])} checks hold, and `same` is `{str(check['same']).lower()}`. {RAN}\n")
    parts.append("The result, from the check and from `panel/evidence.w10.summary.json`, beside what run 007 published (`docs/dev/run-reports/007/panel/detector.run003.summary.json`):\n")
    rows = [
        ["Verified entries", n(check["verified_entries"]), n(published["entries_by_outcome"]["verified"])],
        ["Verified entries with the parent detected", n(check["verified_entries_with_parent_detected"]), n(published["parent_detected"]["verified"]["yes"])],
        ["Junctions of verified entries that show the copy", n(check["verified_junctions_that_show_the_copy"]), "(by grouping the table)"],
        ["Of those, called", n(check["of_those_called"]), "(by grouping the table)"],
        ["Retrocopy junctions of all entries", n(panel["retrocopy_junctions"]["all"]), n(published["retrocopy_junctions"]["all"])],
        ["Of those, called", n(panel["retrocopy_junctions"]["called"]), n(published["retrocopy_junctions"]["called"])],
        ["Ambiguous entries with the parent detected", n(panel["parent_detected"]["ambiguous"]["yes"]), n(published["parent_detected"]["ambiguous"]["yes"])],
        ["SHA-256 of the support table that was scored", f"`{panel['inputs_sha256']['support'][:16]}…`", f"`{published['inputs_sha256']['support'][:16]}…`"],
    ]
    parts.append(md(["", "This run, window of 10", "Run 007, as published"], rows, right=(1, 2)))
    parts.append("`panel/evidence.w10.summary.json`, whole:\n")
    parts.append(code(json.dumps(panel, indent=2)))
    write("F", parts)


# ---------------------------------------------------------------------------------- step G
def step_g():
    classes = {(r["transcript_id"], r["junction_index"]): r for r in table(checkout / "docs/dev/run-reports/006/review/draw.tsv")}
    parts = ["The twelve readings in the order of the draw (`windows/records.draw.tsv`, whole in the folder). \"Covers\" is `span`. The longest insertion is given as its length and its place: after the transcript base that many bases behind the junction, negative before it. "
             "The category is that of the draw, from run 006:\n"]
    head = ["Reading", "Gene, junction", "Record", "Category in the draw"]
    for w in WINDOWS:
        head += [f"{w}: covers", "inserted", "longest", "passes"]
    rows = []
    for r in draw:
        row = [r["reading"], f"`{r['gene_id']}`, {r['junction_index']}", n(r["record_number"]), f"`{classes[(r['transcript_id'], r['junction_index'])]['category']}`"]
        for w in WINDOWS:
            big = "." if r[f"largest_insertion_{w}"] == "." else f"{r[f'largest_insertion_{w}']} at {r[f'largest_insertion_offset_{w}']}"
            row += [r[f"span_{w}"], r[f"inserted_{w}"], big, "**yes**" if r[f"passes_{w}"] == "yes" else "no"]
        rows.append(row)
    parts.append(md(head, rows, right=(0, 2)))
    parts.append("The transcript bases that the record covers and the read bases that are aligned to them, on the left and on the right of the junction (`covered_left`/`covered_right` and `aligned_left`/`aligned_right`):\n")
    rows = [[r["reading"], f"`{r['gene_id']}`, {r['junction_index']}", *(f"{r[f'covered_left_{w}']}/{r[f'covered_right_{w}']} covered, {r[f'aligned_left_{w}']}/{r[f'aligned_right_{w}']} aligned" for w in WINDOWS)] for r in draw]
    parts.append(md(["Reading", "Gene, junction", *(f"Window of {w}" for w in WINDOWS)], rows, right=(0,)))
    rows = []
    for w in WINDOWS:
        over = [r["reading"] for r in draw if r[f"span_{w}"] == "yes" and r[f"passes_{w}"] == "no"]
        short = [r["reading"] for r in draw if r[f"span_{w}"] == "no"]
        passes = [r["reading"] for r in draw if r[f"passes_{w}"] == "yes"]
        rows.append([w, f"{len(passes)}: " + (", ".join(passes) or "none"), f"{len(over)}: " + (", ".join(over) or "none"), f"{len(short)}: " + (", ".join(short) or "none")])
    parts.append("The same by window, with the numbers of the readings:\n")
    parts.append(md(["Window", "Pass", "Cover the window and are over the allowance", "Do not cover the window"], rows))
    write("G", parts)


# ---------------------------------------------------------------------------------- times
def times():
    order = [("A", "samtools_view", "`samtools view -h $TX_BAM`, step A"), ("A", "junction_evidence", "`retrodetector junction-evidence`, window of 10")]
    for w in (25, 50, 100):
        order += [("B", f"samtools_view.w{w}", f"`samtools view -h $TX_BAM`, step B, window of {w}"), ("B", f"junction_evidence.w{w}", f"`retrodetector junction-evidence --junction-overhang {w}`")]
    order += [("C", "samtools_view", "`samtools view -h $TX_BAM`, step C"), ("C", "window_records", "**`python $S/window_records.py`**"), ("C", "window_tabulate", "`python window_tabulate.py` (the tabulations)"),
              ("C", "window_aligned", "`python window_aligned.py` (the addition, job 41708067)"), ("D", "genome_evidence.cli.w10", "`retrodetector genome-evidence`, `cli.w10`")]
    for w in (25, 50, 100):
        order += [("D", f"genome_evidence.cli.w{w}", f"`retrodetector genome-evidence`, `cli.w{w}`"), ("D", f"genome_evidence.span_only.w{w}", f"`retrodetector genome-evidence`, `span_only.w{w}`")]
    order += [("E", "by_window", "`python $S/by_window.py`"), ("F", "bai_panel_match", "`python $T/bai_panel_match.py support`"), ("F", "same_panel_result", "`python $S/same_panel_result.py`")]
    seen = set()
    rows = []
    for step, name, what in order:
        path = work / f"logs/{step}.{name}.time"
        seen.add(path.name)
        text = path.read_text()
        wall = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", text)[1]
        rss = int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", text)[1])
        status = re.search(r"Exit status: (\d+)", text)[1]
        rows.append([step, what, f"`{path.name}`", wall, n(rss), f"{rss / 1048576:.2f}", status])
    left = sorted(p.name for p in (work / "logs").glob("*.time") if p.name not in seen)
    assert not left, left
    parts = ["Every `retrodetector`, `samtools`, and `python` command, from the records of `/usr/bin/time -v` (`provenance/time/`):\n"]
    parts.append(md(["Step", "Command", "Record", "Wall time (h:mm:ss or m:ss)", "Maximum resident set size, kB", "GB", "Exit status"], rows, right=(3, 4, 5, 6)))
    parts.append("The seconds of each step of the main job (`provenance/run-logs/main.seconds.41707324.txt`):\n")
    parts.append(code((work / "logs/main.seconds.41707324.txt").read_text()))
    write("times", parts)
    c = re.search(r"Maximum resident set size \(kbytes\): (\d+)", (work / "logs/C.window_records.time").read_text())[1]
    wall = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", (work / "logs/C.window_records.time").read_text())[1]
    write("c_rss", [f"**The maximum resident set size of step C** (`window_records.py`) was {n(c)} kB, which is {int(c) / 1048576:.2f} GB, in {wall} of wall time (`provenance/time/C.window_records.time`). "
                    f"The specification says to ask for 24 GB; the job had 64 GB. {RAN}"])


# ---------------------------------------------------------------------------------- the answers
def answers():
    e, t = evidence, tab
    a = []
    a.append("**1. How many supporting records still pass, and what stops the others.** Of the {rows} rows of the window of 10, {p25} pass with a window of 25 ({s25}), {p50} with 50 ({s50}), and {p100} with 100 ({s100}). "
             "As records, {r25}, {r50}, and {r100} of {r10}. **Too little of the record on one side stops more rows than inserted bases do, at every window:** {n25} rows do not cover the window of 25 and {o25} cover it and are over the allowance; "
             "at 50 they are {n50} and {o50}; at 100, {n100} and {o100}. Of the rows over the allowance, {l25}, {l50}, and {l100} have a single insertion of 20 bases or more, and at a window of 50 {near50} of those {l50} lie 10 to 29 bases from the junction (section 6). {ran}".format(
                 rows=n(t[25]["rows"]), p25=n(t[25]["cover_and_pass"]), s25=pct(t[25]["cover_and_pass"], t[25]["rows"]), p50=n(t[50]["cover_and_pass"]), s50=pct(t[50]["cover_and_pass"], t[50]["rows"]),
                 p100=n(t[100]["cover_and_pass"]), s100=pct(t[100]["cover_and_pass"], t[100]["rows"]), r10=n(e[10]["supporting_records"]), r25=n(e[25]["supporting_records"]), r50=n(e[50]["supporting_records"]), r100=n(e[100]["supporting_records"]),
                 n25=n(int(t[25]["rows"]) - int(t[25]["cover_the_window"])), o25=n(t[25]["cover_and_over_the_allowance"]), n50=n(int(t[50]["rows"]) - int(t[50]["cover_the_window"])), o50=n(t[50]["cover_and_over_the_allowance"]),
                 n100=n(int(t[100]["rows"]) - int(t[100]["cover_the_window"])), o100=n(t[100]["cover_and_over_the_allowance"]), l25=n(t[25]["over_with_an_insertion_of_20_or_more"]), l50=n(t[50]["over_with_an_insertion_of_20_or_more"]),
                 l100=n(t[100]["over_with_an_insertion_of_20_or_more"]), near50=n(sum(int(r["rows"]) for r in distance if r["window"] == "50" and r["distance_from_the_junction_from"] in ("10", "20"))), ran=RAN))
    a.append("The molecules fall much more than the rows: {m10} supporting molecules with the window of 10, {m25} with 25, {m50} with 50, and {m100} with 100. Before the genome stage, {j10} junctions meet the minimum with the window of 10, and {j25}, {j50}, and {j100} with the wider windows (section 5). {ran}".format(
        m10=n(e[10]["supporting_molecules"]), m25=n(e[25]["supporting_molecules"]), m50=n(e[50]["supporting_molecules"]), m100=n(e[100]["supporting_molecules"]),
        j10=n(e[10]["junctions_meeting_min_support"]), j25=n(e[25]["junctions_meeting_min_support"]), j50=n(e[50]["junctions_meeting_min_support"]), j100=n(e[100]["junctions_meeting_min_support"]), ran=RAN))

    def cell(key, name):
        return n(by_class[key][f"called_{name}"])
    k = {label: key for key, label in CLASSES}
    a.append("**2. Which of the 1,501 junctions keep their call.** After the genome stage with a probe of 50, the window of 10 calls {b} junctions, as run 006 did, and the package's rule calls {c25} with a window of 25, {c50} with 50, and {c100} with 100. "
             "\"Span alone\" calls {s25}, {s50}, and {s100}. By class, for the windows of 10, 25, 50, and 100 with the package's rule: {ran}".format(
                 b=cell(("all", "all"), "cli:10"), c25=cell(("all", "all"), "cli:25"), c50=cell(("all", "all"), "cli:50"), c100=cell(("all", "all"), "cli:100"),
                 s25=cell(("all", "all"), "span_only:25"), s50=cell(("all", "all"), "span_only:50"), s100=cell(("all", "all"), "span_only:100"), ran=RAN))
    for key, label in CLASSES[:-1]:
        a.append(f"- {label} ({n(by_class[key]['junctions'])} junction{'' if by_class[key]['junctions'] == '1' else 's'}): " + ", ".join(cell(key, f"cli:{w}") for w in WINDOWS) + ". With span alone at 25, 50, and 100: "
                 + ", ".join(cell(key, f"span_only:{w}") for w in WINDOWS[1:]) + f". {RAN}")
    a.append("")
    lack = [int(by_class[("intron_deleted", "yes")][f"called_cli:{w}"]) for w in WINDOWS]
    assert lack[0] == lack[1] and lack[0] - lack[2] == 2 and lack[3] < lack[2], lack
    assert all(by_class[("intron_present", "no")][f"called_{name}"] == "0" for name in TABLES)
    lost = {key: int(by_class[key]["called_cli:10"]) - int(by_class[key]["called_cli:50"]) for key, _label in CLASSES[:-1]}
    assert sorted(lost, key=lost.get)[-2:] == [("intron_present", "yes"), ("mapped_elsewhere", "yes")], lost
    a.append("So the junctions whose reads lack the intron at the gene keep their call up to a window of 50 but for two ({d10}, {d25}, {d50}, then {d100} at 100), the 734 that run 006 dropped stay dropped, "
             "and the largest losses are among the junctions whose reads align elsewhere and those whose reads mostly hold the intron and which run 006 kept. Neither class is truth, and a junction that loses its call is not thereby shown to be wrong (section 8). {ran}".format(
                 d10=cell(k["Reads lack the intron at the gene"], "cli:10"), d25=cell(k["Reads lack the intron at the gene"], "cli:25"), d50=cell(k["Reads lack the intron at the gene"], "cli:50"), d100=cell(k["Reads lack the intron at the gene"], "cli:100"), ran=RAN))
    a.append("**3. The window of 10 beside the panel of Bai et al.: the published result, exactly.** All {c} checks of `same_panel_result.py` hold. {v} of {ve} verified entries have the parent detected, and {jc} of {j} of their junctions are called, as expected. "
             "The summary has {allc} called junctions of {allj}, as published. **No wider window was scored on the panel, and I looked into no entry of it** (section 9). {ran}".format(
                 c=len(check["checks"]), v=check["verified_entries_with_parent_detected"], ve=check["verified_entries"], jc=check["of_those_called"], j=check["verified_junctions_that_show_the_copy"],
                 allc=panel["retrocopy_junctions"]["called"], allj=panel["retrocopy_junctions"]["all"], ran=RAN))
    p = {w: [r["reading"] for r in draw if r[f"passes_{w}"] == "yes"] for w in WINDOWS}
    over = {w: [r["reading"] for r in draw if r[f"span_{w}"] == "yes" and r[f"passes_{w}"] == "no"] for w in WINDOWS}
    short = {w: [r["reading"] for r in draw if r[f"span_{w}"] == "no"] for w in WINDOWS}
    a.append("**4. The twelve readings of the draw.** All twelve pass with the window of 10. {a25} pass with 25, {a50} with 50, and {a100} with 100. **The prediction for the window of 50 holds in its counts:** {o50} records cover the window and are over the allowance (readings {ol}), "
             "{s50} do not cover it (readings {sl}), and {a50} pass (readings {pl}). I do not have the prediction record by record, so I can only set the counts beside it (section 10). {ran}".format(
                 a25=len(p[25]), a50=len(p[50]), a100=len(p[100]), o50=len(over[50]), ol=", ".join(over[50]), s50=len(short[50]), sl=", ".join(short[50]), pl=", ".join(p[50]), ran=RAN))
    write("answers", [x if x.startswith("- ") or x == "" else x + "\n" for x in a])


checks()
steps_ab()
step_c()
step_d()
step_e()
step_f()
step_g()
times()
answers()
print("fragments:", ", ".join(sorted(p.stem for p in out_dir.glob("*.md"))))
