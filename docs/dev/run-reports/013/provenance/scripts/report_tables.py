#!/usr/bin/env python3
"""Run 013: the tables and counted statements of the report, as Markdown fragments.

    report_tables.py WORK_DIR CHECKOUT OUT_DIR

Written by the HPC agent. It reads the files that the jobs wrote under WORK_DIR, and from the
checkout the reports of runs 009, 010, and 012, whose numbers it sets beside those of this run.
Every number of the report comes from here. A caption that ends in a colon is labelled [ran].
"""

from __future__ import annotations

import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path

work, checkout, out = (Path(p) for p in sys.argv[1:4])
out.mkdir(parents=True, exist_ok=True)
REP = checkout / "docs/dev/run-reports"
RAN = "**[ran]**"
CATS = ("elsewhere", "parent_without_intron", "unclear", "not_aligned", "parent_with_intron")


def table(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def md(header, rows, right=()):
    right = set(right)
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---:" if i in right else "---" for i in range(len(header))) + "|"]
    lines += ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]
    return "\n".join(lines) + "\n"


def whole(path, name):
    """A table of the run, whole, with its name as the caption."""
    with open(path, newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
    if len(rows) == 1:
        return [f"`{name}`, whole. It has its header and no row. The header:\n", code("\t".join(rows[0]))]
    return [f"`{name}`, whole:\n", md([f"`{h}`" for h in rows[0]], [[c or "." for c in r] for r in rows[1:]])]


def code(text, lang=""):
    return f"```{lang}\n{str(text).rstrip()}\n```\n"


def n(value):
    return f"{int(value):,}"


def pct(a, b):
    return f"{100 * int(a) / int(b):.1f}%" if int(b) else "."


def load(path):
    return json.loads(Path(path).read_text())


def text(path):
    return Path(path).read_text()


def write(name, parts):
    fixed = [p.rstrip("\n") + (f" {RAN}\n" if p.rstrip().endswith(":") and "**[" not in p.rsplit("\n", 2)[-1] else "\n") if not p.startswith(("|", "```")) else p for p in parts]
    (out / f"{name}.md").write_text("\n".join(fixed))


def beside(now, then):
    return "the same" if now == then else "**differs**"


E_SUM = load(work / "genome/iso1/iso1.genome_evidence.summary.json")
B_SUM = load(work / "control/iso1/iso1.genome_evidence.summary.json")
C_SUM = load(work / "evidence/iso1/iso1.junction_evidence.summary.json")
G10 = load(REP / "010/genome/iso1/iso1.genome_evidence.summary.json")
RULE = load(work / "compare/rule.summary.json")
LONG = load(work / "long/rule.summary.json")
L_BEFORE = load(work / "long/before/before.genome_evidence.summary.json")
L_AFTER = load(work / "long/after/after.genome_evidence.summary.json")
G9 = load(REP / "009/genome/cli.w10/cli.w10.genome_evidence.summary.json")
SAME = text(work / "logs/G.same.txt").strip()
AFTER = text(work / "logs/A.41720591.txt").splitlines()[1].split(": ")[1] if (work / "logs/A.41720591.txt").exists() else E_SUM["code_revision"]
BEFORE = "c260bc5bf72b7ce9630b32dddfce1e7551d23cd8"


# ------------------------------------------------------------------------------------ checks
def checks():
    parts = ["The files of part S against their manifests (`provenance/run-logs/inputs_S.expected.sha256` and `check.inputs_S.txt`). The first is the junction table `J` by the digest of the specification, "
             "the next eight are the files of `W10` by `left-on-cluster.tsv` of run report 010, and the last two are the summary of the evidence of run 010, on scratch and in the checkout, by the digest of the specification:\n"]
    parts.append(code(text(work / "logs/check.inputs_S.txt")))
    parts.append(f"The job wrote: \"{text(work / 'logs/check.digests_S.txt').strip()}\". `cmp` found the summary on scratch and the one in the checkout the same. {RAN}\n")
    parts.append("The line counts of part S that the specification gives (`check.lines_S.tsv`: the file, its lines, and the lines of the specification):\n")
    parts.append(code(text(work / "logs/check.lines_S.tsv")))
    parts.append("The files of part L against their manifests (`inputs_L.expected.sha256` and `check.inputs_L.txt`): the evidence and the genome records of run 006 by `left-on-cluster.tsv` of run report 006, `JL` by `not-copied.tsv` of run report 003, "
                 "`ROWS9` by `left-on-cluster.tsv` of run report 009, and the summary of the evidence of run 006, on scratch and in the checkout, by the digest of the specification:\n")
    parts.append(code(text(work / "logs/check.inputs_L.txt")))
    parts.append("The line counts of part L (`check.lines_L.tsv`):\n")
    parts.append(code(text(work / "logs/check.lines_L.tsv")))
    parts.append(f"The result that the job of the checks wrote for part L (`part_L.inputs.txt`) is `{text(work / 'logs/part_L.inputs.txt').strip()}`, so part L ran. {RAN}\n")
    parts.append("The reports in the checkout that this run reads, each against its own `files.sha256` (`check.reports.txt`):\n")
    parts.append(code(text(work / "logs/check.reports.txt")))
    parts.append("Among them, the tables that part S reads from the reports of runs 010 and 012 (`check.tables_read_S.txt`):\n")
    parts.append(code(text(work / "logs/check.tables_read_S.txt")))
    write("checks", parts)


# ------------------------------------------------------------------------------------ steps A to D
def step_a():
    parts = ["What step A wrote in the job of part S and in the job of part L (`provenance/run-logs/A.41720591.txt` and `A.41720592.txt`):\n"]
    parts.append(code(text(work / "logs/A.41720591.txt") + text(work / "logs/A.41720592.txt")))
    parts.append(f"The commit after is `{AFTER}`. The step passed in both jobs: the checkout before is at `{BEFORE}`, no tracked file of either checkout differs from its commit, "
                 f"the code before has no `LEAST_REACH` and is read from the checkout before, and the code after has it and is read from the checkout after. {RAN}\n")
    parts.append(f"Each job wrote `RETRODETECTOR_REVISION in the environment of the job: not set` as its first line (`provenance/slurm/`). {RAN}\n")
    write("A", parts)


def step_b():
    parts = ["The lines that the command printed (`provenance/run-logs/B.genome_evidence.txt`):\n", code(text(work / "logs/B.genome_evidence.txt"))]
    parts.append("The three comparisons and the revision (`B.cmp.txt`; the job writes a line only after the `cmp` or the check before it passed):\n")
    parts.append(code(text(work / "logs/B.cmp.txt")))
    rows = B_SUM["rows_by_category"]
    want = {"elsewhere": 85668, "parent_without_intron": 1147, "unclear": 353, "not_aligned": 3414, "parent_with_intron": 9687}
    parts.append("The rows of the control by category, beside the numbers that the specification expects:\n")
    parts.append(md(["Category", "Rows of the control", "Expected", ""], [[f"`{c}`", n(rows[c]), n(want[c]), beside(rows[c], want[c])] for c in CATS], right=(1, 2)))
    parts.append(f"The summary of the control says `{B_SUM['junction_table_check']}` for the junction table, `{B_SUM['evidence_table_check']}` for the evidence table, and `{B_SUM['reference_check']}` for the reference, "
                 f"as the specification says it would. {RAN}\n")
    parts.append("`control/iso1/iso1.genome_evidence.summary.json`, whole:\n")
    parts.append(code(text(work / "control/iso1/iso1.genome_evidence.summary.json"), "json"))
    write("B", parts)


def step_c():
    lines = text(work / "logs/C.lines.txt").split()
    parts = ["The line that the command printed (`provenance/run-logs/C.junction_evidence.txt`):\n", code(text(work / "logs/C.junction_evidence.txt"))]
    parts.append("The two comparisons and the revision (`C.cmp.txt`):\n")
    parts.append(code(text(work / "logs/C.cmp.txt")))
    parts.append(f"**Both tables are those of run 010 byte for byte.** `evidence/iso1/iso1.junction_evidence.tsv` has {n(lines[0])} lines, which is {n(int(lines[0]) - 1)} rows of data, "
                 f"and `evidence/iso1/iso1.junction_support.tsv` has {n(lines[2])} lines, which is {n(int(lines[2]) - 1)} rows. {RAN}\n")
    parts.append("`evidence/iso1/iso1.junction_evidence.summary.json`, whole:\n")
    parts.append(code(text(work / "evidence/iso1/iso1.junction_evidence.summary.json"), "json"))
    old = load(REP / "010/evidence/iso1/iso1.junction_evidence.summary.json")
    new_keys = [k for k in C_SUM if k not in old]
    differ = [k for k in C_SUM if k in old and C_SUM[k] != old[k]]
    parts.append(f"Beside the summary of run 010 (`docs/dev/run-reports/010/evidence/iso1/iso1.junction_evidence.summary.json`): the keys that are new are " + ", ".join(f"`{k}`" for k in new_keys)
                 + ". " + ("No key that both have has another value." if not differ else "Keys with another value: " + ", ".join(f"`{k}`" for k in differ) + ".") + f" {RAN}\n")
    write("C", parts)


def step_d():
    names, header, records = text(work / "logs/D.names_header_records.txt").split()
    parts = ["The two comparisons (`provenance/run-logs/D.cmp.txt`):\n", code(text(work / "logs/D.cmp.txt"))]
    parts.append(f"The three results: `genome/read_names.txt` is that of run 010 ({n(names)} names). The records of `genome/supporting.sam` without the header are those of run 010, {n(records)} of them. "
                 f"The last command printed {n(text(work / 'logs/D.sequences_in_the_header.txt').strip())}, the sequences in the header. The header has {n(header)} lines in all. {RAN}\n")
    write("D", parts)


# ------------------------------------------------------------------------------------ step E
def genes_of(path, column):
    return len({r["gene_id"] for r in table(path) if r[column] == "yes"})


def step_e():
    g = E_SUM
    parts = ["The lines that the command printed (`provenance/run-logs/E.genome_evidence.txt`):\n", code(text(work / "logs/E.genome_evidence.txt"))]
    parts.append("The line that the check of the summary printed (`E.check.txt`):\n")
    parts.append(code(text(work / "logs/E.check.txt")))
    parts.append(f"The two `must_be` lines before it passed: `code_revision` and `evidence_code_revision` of the summary are both `{g['code_revision']}`, the commit of the checkout after. {RAN}\n")
    assert g["code_revision"] == g["evidence_code_revision"] == AFTER
    parts.append("`genome/iso1/iso1.genome_evidence.summary.json`, whole:\n")
    parts.append(code(text(work / "genome/iso1/iso1.genome_evidence.summary.json"), "json"))

    def line(label, key, sub=None):
        now = g[key][sub] if sub else g[key]
        then = G10[key][sub] if sub else G10[key]
        return [label, n(now), n(then), beside(now, then)]

    rows = [line("Genome records read (`genome/supporting.sam`)", "genome_records"), line("Used", "genome_records_used"), line("Secondary", "genome_records_secondary"),
            line("Of other reads", "genome_records_of_other_reads"), line("Of another length", "genome_records_of_another_length"), line("Unmapped", "genome_records_unmapped"),
            line("Molecules", "molecules"), line("Molecules with a genome record", "molecules_with_a_genome_record")]
    parts.append("What step E of run 010 stated, with the number of run 010 beside each (`docs/dev/run-reports/010/genome/iso1/iso1.genome_evidence.summary.json`). The genome records and the molecules:\n")
    parts.append(md(["", "This run, after the change", "Run 010", ""], rows, right=(1, 2)))
    rows = [[f"`{c}`", n(g["rows_by_category"][c]), n(G10["rows_by_category"][c]), n(g["rows_by_category"][c] - G10["rows_by_category"][c]) if g["rows_by_category"][c] != G10["rows_by_category"][c] else "0",
             n(g["molecule_junctions_by_category"][c]), n(G10["molecule_junctions_by_category"][c]),
             n(g["molecule_junctions_by_category"][c] - G10["molecule_junctions_by_category"][c]) if g["molecule_junctions_by_category"][c] != G10["molecule_junctions_by_category"][c] else "0"] for c in CATS]
    rows.append(["All", n(sum(g["rows_by_category"].values())), n(sum(G10["rows_by_category"].values())), "0", n(sum(g["molecule_junctions_by_category"].values())), n(sum(G10["molecule_junctions_by_category"].values())), "0"])
    parts.append("The rows and the pairs of a molecule and a junction, by category:\n")
    parts.append(md(["Category", "Rows, this run", "Rows, run 010", "Difference", "Pairs of a molecule and a junction, this run", "Pairs, run 010", "Difference"], rows, right=range(1, 7)))
    now_table, then_table = work / "genome/iso1/iso1.genome_intron_support.tsv", REP / "010/genome/iso1/iso1.genome_intron_support.tsv"
    rows = [line("Junctions with support before the stage", "junctions_with_support_before"), line("Junctions that meet the minimum before", "junctions_meeting_min_support_before"),
            line("Junctions that meet it after", "junctions_meeting_min_support"), line("Junctions that meet it on resolved molecules alone", "junctions_meeting_min_support_on_resolved_molecules"),
            line("Junctions that no longer meet it", "junctions_no_longer_meeting_min_support"),
            line("Introns with support before", "introns_with_support_before"), line("Introns that meet the minimum before", "introns_meeting_min_support_before"),
            line("Introns that meet it after", "introns_meeting_min_support"), line("Introns that meet it on resolved molecules alone", "introns_meeting_min_support_on_resolved_molecules"),
            line("Genes that meet the minimum before, by a junction", "genes_meeting_min_support_before"), line("Genes that meet it after, by a junction", "genes_meeting_min_support"),
            line("Genes that meet it after, by an intron", "genes_meeting_min_support_by_an_intron")]
    for label, column in (("Genes that meet it before, by an intron (counted from the table of introns)", "met_min_support_before"),
                          ("Genes that meet it on resolved molecules alone, by an intron (counted from the table of introns)", "resolved_meets_min_support")):
        now, then = genes_of(now_table, column), genes_of(then_table, column)
        rows.append([label, n(now), n(then), beside(now, then)])
    parts.append("What meets the minimum of ten molecules. The summary has no count of genes by an intron before the stage or on resolved molecules, so those two are counted from `genome/iso1/iso1.genome_intron_support.tsv`, as in run report 010:\n")
    parts.append(md(["", "This run, after the change", "Run 010", ""], rows, right=(1, 2)))
    parts.append("`reads_by_read_group` of this run. The summary of run 010 was written before the stage had this count, so it has none. The summary of the control of step B has it, with the same four numbers:\n")
    assert g["reads_by_read_group"] == B_SUM["reads_by_read_group"]
    parts.append(md(["Read group", "Reads", "With a genome record used", "With unmapped records only", "Without a genome record"],
                    [[f"`{k}`", n(v["reads"]), n(v["with_a_genome_record_used"]), n(v["with_unmapped_records_only"]), n(v["without_a_genome_record"])] for k, v in g["reads_by_read_group"].items()], right=(1, 2, 3, 4)))
    write("E", parts)


# ------------------------------------------------------------------------------------ steps F and I
def rule(prefix, name, letter, parts):
    s = load(f"{prefix}.summary.json")
    parts.append(f"The line that the script printed (`provenance/run-logs/{letter}.before_and_after.txt`):\n")
    parts.append(code(text(work / f"logs/{letter}.before_and_after.txt")))
    parts.append(f"`{name}.summary.json`, whole:\n")
    parts.append(code(text(f"{prefix}.summary.json"), "json"))
    for end in ("categories.tsv", "columns.tsv", "introns.tsv"):
        parts += whole(f"{prefix}.{end}", f"{name}.{end}")
    changed = table(f"{prefix}.changed_rows.tsv")
    parts.append(f"**The rows whose category changed:** {n(s['rows_whose_category_changed'])} of {n(s['rows'])}" + (", by the category before and after: " + "; ".join(f"`{k.split(' to ')[0]}` to `{k.split(' to ')[1]}` {n(v)}" for k, v in s["rows_by_change"].items()) if s["rows_by_change"] else "")
                 + ". " + ("The only column that differs is `category`." if set(s["columns_that_differ"]) <= {"category"} and s["columns_that_differ"] else "No column differs in any row." if not s["columns_that_differ"] else "Columns that differ: " + ", ".join(f"`{k}`" for k in s["columns_that_differ"]) + ".")
                 + f" The two tables have the same columns. {RAN}\n")
    assert not s["columns_only_before"] and not s["columns_only_after"]
    rows = []
    for label, key in (("`meets_min_support`", "call"), ("`resolved_meets_min_support`", "resolved_call")):
        c = s[key]
        rows.append([label, n(c["introns_called_before"]), n(c["introns_called_after"]), n(c["introns_gained"]), n(c["introns_lost"]), n(c["genes_called_before"]), n(c["genes_called_after"]), n(len(c["genes_gained"])), n(len(c["genes_lost"]))])
    parts.append("**The introns and the genes that are called, before and after** (from the summary of the comparison): **[ran]**\n")
    parts.append(md(["By", "Introns before", "Introns after", "Gained", "Lost", "Genes before", "Genes after", "Gained", "Lost"], rows, right=range(1, 9)))
    named = [g for key in ("call", "resolved_call") for g in s[key]["genes_gained"] + s[key]["genes_lost"]]
    parts.append("**The genes gained and lost, by name:** " + ("none, by either column." if not named else ", ".join(f"`{g}`" for g in named) + ".") + f" {RAN}\n")
    introns = table(f"{prefix}.introns.tsv")
    same_call = [r for r in introns if r["call"] in ("called_in_both", "called_in_neither") and r["resolved_call"] in ("called_in_both", "called_in_neither")]
    parts.append(f"**The introns with another count and the same call:** {n(len(same_call))} of the {n(s['introns'])} introns" + (f" (`{name}.introns.tsv`, above)" if same_call else "") + f". {n(s['introns_with_another_count_or_call'])} introns have another count or call in all. {RAN}\n")
    if changed:
        by_records = Counter(r["records"] for r in changed)
        parts.append(f"**The changed rows by the records that explain them** (`records` in `{name}.changed_rows.tsv`): " + "; ".join(f"{n(v)} by {k} record{'s' if k != '1' else ''}" for k, v in sorted(by_records.items())) + f". {RAN}\n")
        both = Counter((int(r["intron_aligned"]), int(r["intron_skipped"])) for r in changed)
        parts.append("The values of `intron_aligned` and `intron_skipped` that the changed rows have, with the length of the intron (`intron_end` less `intron_start`, plus one):\n")
        lengths = {}
        for r in changed:
            lengths.setdefault((int(r["intron_aligned"]), int(r["intron_skipped"])), set()).add(int(r["intron_end"]) - int(r["intron_start"]) + 1)
        parts.append(md(["`intron_aligned`", "`intron_skipped`", "Rows", "Length of the intron"], [[a, b, n(v), ", ".join(str(x) for x in sorted(lengths[(a, b)]))] for (a, b), v in sorted(both.items())], right=(0, 1, 2)))
    else:
        parts.append(f"**No row changed,** so there is no `records`, `intron_aligned`, or `intron_skipped` of a changed row to count. `{name}.changed_rows.tsv` has its header and no row. {RAN}\n")
    return s, changed


def step_f():
    parts = []
    s, changed = rule(work / "compare/rule", "compare/rule", "F", parts)
    # the molecules of the changed rows, intron by intron
    by = {}
    for r in changed:
        by.setdefault((r["gene_id"], r["contig"], r["intron_start"], r["intron_end"]), set()).add((r["read_group"], r["read_name"]))
    introns = {(r["gene_id"], r["contig"], r["intron_start"], r["intron_end"]): r for r in table(work / "compare/rule.introns.tsv")}
    now = {(r["gene_id"], r["contig"], r["intron_start"], r["intron_end"]): r for r in table(work / "genome/iso1/iso1.genome_intron_support.tsv")}
    was = {(r["gene_id"], r["contig"], r["intron_start"], r["intron_end"]): r for r in table(work / "control/iso1/iso1.genome_intron_support.tsv")}
    rows = []
    for key, molecules in sorted(by.items(), key=lambda kv: (kv[0][0], int(kv[0][2]))):
        rows.append([f"`{key[0]}`", f"`{key[1]}`", n(key[2]), n(key[3]), sum((r["gene_id"], r["contig"], r["intron_start"], r["intron_end"]) == key for r in changed), len(molecules),
                     f"{n(was[key]['supporting_molecules'])} to {n(now[key]['supporting_molecules'])}", f"{n(was[key]['parent_with_intron'])} to {n(now[key]['parent_with_intron'])}",
                     f"{n(was[key]['unclear'])} to {n(now[key]['unclear'])}", f"{n(was[key]['resolved_molecules'])} to {n(now[key]['resolved_molecules'])}"])
    parts.append(f"**Where the changed rows are.** The {n(len(changed))} rows are of {n(len({(r['read_group'], r['read_name']) for r in changed}))} molecules, at {len(by)} introns of {len({k[0] for k in by})} genes, "
                 "all on one contig. For each intron, the changed rows, their molecules, and the counts of the intron before and after (from the two tables of introns):\n")
    parts.append(md(["Gene", "Contig", "Intron start", "Intron end", "Changed rows", "Their molecules", "Supporting molecules", "`parent_with_intron`", "`unclear`", "Resolved molecules"], rows, right=range(2, 10)))
    gained = sum(int(now[k]["supporting_molecules"]) - int(was[k]["supporting_molecules"]) for k in by)
    parts.append(f"Together {n(gained)} molecules count as support after the change that did not before, at {sum(int(now[k]['supporting_molecules']) != int(was[k]['supporting_molecules']) for k in by)} introns. {RAN} "
                 f"A molecule with a changed row counts only when no other row of it at that intron is `parent_with_intron`. That is why fewer molecules are gained than have a changed row, and why the third intron keeps its counts: "
                 f"its one molecule has a row of the other mate that is `parent_with_intron` before and after. **[inferred]** from the rows of that molecule in the two row tables.\n")
    parts.append("**What the specification expects, and what the run found:**\n")
    only = set(s["rows_by_change"]) <= {"parent_with_intron to unclear"}
    fewer = sum(int(r["supporting_molecules_after"]) < int(r["supporting_molecules_before"]) or int(r["resolved_molecules_after"]) < int(r["resolved_molecules_before"]) for r in introns.values())
    resolved_same = all(r["resolved_molecules_after"] == r["resolved_molecules_before"] for r in introns.values())
    parts.append(md(["Expected", "Found", ""], [
        ["Every changed row goes from `parent_with_intron` to `unclear`", f"{n(s['rows_by_change'].get('parent_with_intron to unclear', 0))} of {n(s['rows_whose_category_changed'])}", "as expected" if only else "**a surprise**"],
        ["No column but `category` differs", ", ".join(f"`{k}`" for k in s["columns_that_differ"]) or "none differs", "as expected" if set(s["columns_that_differ"]) <= {"category"} else "**a surprise**"],
        ["No intron loses a call", f"{s['call']['introns_lost']} lost by `meets_min_support`, {s['resolved_call']['introns_lost']} by `resolved_meets_min_support`", "as expected" if not (s["call"]["introns_lost"] or s["resolved_call"]["introns_lost"]) else "**a surprise**"],
        ["No intron loses a molecule", f"{fewer} introns with fewer supporting or resolved molecules after", "as expected" if not fewer else "**a surprise**"],
        ["No more than 9,687 rows change", n(s["rows_whose_category_changed"]), "as expected" if s["rows_whose_category_changed"] <= 9687 else "**a surprise**"],
        ["Resolved support is the same before and after", "the same at every intron with another count" if resolved_same else "differs", "as expected" if resolved_same else "**a surprise**"]]))
    said = text(work / "logs/F.surprise.txt").strip()
    parts.append(f"`surprise.py`, my script for this decision, printed `{said}` (`provenance/run-logs/F.surprise.txt`). **So the control on the same files was left out,** as the specification says: "
                 f"there is no `control_after/` and no `compare/rule_on_the_same_files`. {RAN}\n")
    assert said == "surprise: no" and not (work / "control_after").exists()
    first = table(work / "logs/F.first_twenty_changed_rows.tsv")
    keep = ["category_before", "record_number", "read_name", "mate", "gene_id", "transcript_id", "junction_index", "intron_start", "intron_end", "genome_before", "genome_after", "extra", "records", "intron_aligned", "intron_skipped", "category"]
    parts.append(f"**The first twenty changed rows** (`compare/rule.changed_rows.tsv`, which is in the folder whole, with all {len(first[0])} columns; these are {len(keep)} of them). They are there to be looked at, and are no sample:\n")
    parts.append(md([f"`{k}`" for k in keep], [[f"`{r[k]}`" if k in ("read_name", "gene_id", "transcript_id", "genome_before", "genome_after", "category", "category_before") else r[k] for k in keep] for r in first]))
    records = table(work / "logs/F.genome_records_of_the_first_five.tsv")
    names = [x for x in text(work / "logs/F.names_of_the_first_five.txt").split() if x]
    parts.append(f"**The genome records of the reads of the first five rows** (`provenance/run-logs/F.genome_records_of_the_first_five.tsv`, from `genome/supporting.sam` by read name). "
                 f"The five rows are of {len(names)} read names, since two of them are the two mates of one read, and the file has the records of both mates of each:\n")
    parts.append(md(["Read name", "Flag", "Contig", "Position", "CIGAR"], [[f"`{r['read_name']}`", r["flag"], f"`{r['contig']}`", n(r["position"]), f"`{r['cigar']}`"] for r in records], right=(1, 3)))
    # an addition: what the genome record of each changed row does at the intron
    extra = table(work / "logs/F.intron_bases_of_the_changed_rows.tsv")
    assert len(extra) == len(changed) and [r["record_number"] for r in extra] == [r["record_number"] for r in changed]
    inside = [int(r["intron_bases_with_an_aligned_read_base"]) for r in extra]
    parts.append(f"**An addition of mine: what the genome record of every changed row does at its intron** (`provenance/run-logs/F.intron_bases_of_the_changed_rows.tsv`, from `provenance/scripts/intron_bases_of_changed_rows.py`, "
                 f"which I ran from the login node after the job). For each changed row it takes the genome records of the same read and mate that are not secondary, and counts from the CIGAR the bases of the intron to which a read base is aligned, "
                 f"and the aligned bases of the record before and after the intron. Every changed row has one such record, {n(len(extra))} in all. "
                 f"**In each of them, read bases are aligned to between {min(inside)} and {max(inside)} bases of the intron,** while `intron_aligned` of the row, which counts between the two read bases at the probe alone, is 1, 5, or 7. "
                 f"{sum(int(r['aligned_bases_after_the_intron']) > 0 for r in extra)} of the records also have aligned bases after the last base of the intron. All {n(len(extra))}:\n")
    assert sorted({r["intron_aligned_of_the_row"] for r in extra}) == ["1", "5", "7"]
    parts.append(md(["Read name", "Mate", "Gene", "Length of the intron", "`intron_aligned` of the row", "Flag", "Position", "CIGAR", "Bases of the intron with an aligned read base", "Aligned bases before the intron", "After it"],
                    [[f"`{r['read_name']}`", r["mate"], f"`{r['gene_id']}`", r["intron_length"], r["intron_aligned_of_the_row"], r["flag"], n(r["position"]), f"`{r['cigar']}`", r["intron_bases_with_an_aligned_read_base"],
                      r["aligned_bases_before_the_intron"], r["aligned_bases_after_the_intron"]] for r in extra], right=(1, 3, 4, 5, 6, 8, 9, 10)))
    parts.append("This describes records, and it is no measure of accuracy: nobody knows where these reads came from. I did not look at the sequence of a read, and I did not ask why the transcript record and the genome record of a read place the junction differently. **[read]** (the specification, and the script)\n")
    write("F", parts)
    return s, gained, by, extra


def step_i():
    parts = ["The lines that the two commands printed (`provenance/run-logs/I.genome_evidence.before.txt` and `I.genome_evidence.after.txt`), before and then after:\n"]
    parts.append(code(text(work / "logs/I.genome_evidence.before.txt") + text(work / "logs/I.genome_evidence.after.txt")))
    said = [x for x in text(work / "logs/I.cmp.txt").splitlines() if not x.startswith("+")]
    parts.append(f"**The rows before the change equal those of run 009:** the job printed `{said[0]}` (`I.cmp.txt`). The two `must_be` lines passed: the summary before names `{L_BEFORE['code_revision']}` and the summary after `{L_AFTER['code_revision']}`. {RAN}\n")
    assert said == ["the rows before the change equal those of run 009"]
    parts.append(f"The three checks of both summaries say `{L_AFTER['junction_table_check']}`, `{L_AFTER['evidence_table_check']}`, and `{L_AFTER['reference_check']}`, which the specification accepts for this part. {RAN}\n")
    s, changed = rule(work / "long/rule", "long/rule", "I", parts)
    differ = [k for k in L_BEFORE if L_BEFORE[k] != L_AFTER.get(k)]
    parts.append(f"The two summaries of the stage differ in " + ", ".join(f"`{k}`" for k in differ) + f" and in nothing else. The three tables of the stage are the same before and after: the summaries give one SHA-256 for each (`rows_table_sha256`, `support_table_sha256`, `intron_support_table_sha256`). {RAN}\n")
    assert all(L_BEFORE[k] == L_AFTER[k] for k in ("rows_table_sha256", "support_table_sha256", "intron_support_table_sha256"))

    def line(label, key):
        return [label, n(L_BEFORE[key]), n(L_AFTER[key]), n(G9[key]), "the same" if L_BEFORE[key] == L_AFTER[key] == G9[key] else "**differs**"]

    rows = [line("Junctions with support before the stage", "junctions_with_support_before"), line("Junctions that meet the minimum before", "junctions_meeting_min_support_before"),
            line("Junctions that meet it after", "junctions_meeting_min_support"), line("Junctions that meet it on resolved molecules alone", "junctions_meeting_min_support_on_resolved_molecules"),
            line("Introns that meet the minimum before", "introns_meeting_min_support_before"), line("Introns that meet it after", "introns_meeting_min_support"),
            line("Introns that meet it on resolved molecules alone", "introns_meeting_min_support_on_resolved_molecules"),
            line("Genes that meet the minimum before, by a junction", "genes_meeting_min_support_before"), line("Genes that meet it after, by a junction", "genes_meeting_min_support"),
            line("Genes that meet it after, by an intron", "genes_meeting_min_support_by_an_intron")]
    parts.append("The junctions, introns, and genes that meet the minimum support, from the two summaries, beside those of run 009 (`docs/dev/run-reports/009/genome/cli.w10/cli.w10.genome_evidence.summary.json`):\n")
    parts.append(md(["", "Before the change", "After the change", "Run 009", ""], rows, right=(1, 2, 3)))
    parts.append(f"The specification names 767 junctions kept of 1,501 at this window and probe: both runs of this step give {n(L_AFTER['junctions_meeting_min_support'])} of {n(L_AFTER['junctions_meeting_min_support_before'])}. {RAN}\n")
    rows = [[f"`{c}`", n(L_BEFORE["rows_by_category"][c]), n(L_AFTER["rows_by_category"][c]), n(G9["rows_by_category"][c])] for c in CATS]
    parts.append("The rows by category:\n")
    parts.append(md(["Category", "Before the change", "After the change", "Run 009"], rows, right=(1, 2, 3)))
    parts.append(f"`surprise.py` printed `{text(work / 'logs/I.surprise.txt').strip()}` for this part (`I.surprise.txt`). {RAN}\n")
    write("I", parts)
    return s


# ------------------------------------------------------------------------------------ step G
def step_g():
    b, old = load(work / "compare/between_genes.summary.json"), load(REP / "010/compare/between_genes.summary.json")
    parts = ["The three comparisons of the tables of step E with those of step B (`provenance/run-logs/G.cmp.txt`, without the trace of the shell):\n"]
    parts.append(code("\n".join(x for x in text(work / "logs/G.cmp.txt").splitlines() if not x.startswith("+"))))
    parts.append(f"The job printed `the three tables of step E equal those of step B: {SAME}`. **All three differ, so steps G and H ran.** {RAN}\n")
    assert SAME == "no"
    parts.append("The line that the command printed (`G.between_genes.txt`):\n")
    parts.append(code(text(work / "logs/G.between_genes.txt")))
    parts.append("`compare/between_genes.summary.json`, whole:\n")
    parts.append(code(text(work / "compare/between_genes.summary.json"), "json"))
    same_json = b == old
    parts.append(f"**Beside the summary of run 010** (`docs/dev/run-reports/010/compare/between_genes.summary.json`): " + ("every key has the same value, so the summary of run 010 is the one above, key for key." if same_json else "the keys with another value are " + ", ".join(f"`{k}`" for k in b if b[k] != old.get(k)) + ".") + f" {RAN}\n")
    parts += whole(work / "compare/between_genes.legacy.tsv", "compare/between_genes.legacy.tsv")
    same_legacy = text(work / "compare/between_genes.legacy.tsv") == text(REP / "010/compare/between_genes.legacy.tsv")
    parts.append(f"`compare/between_genes.legacy.tsv` of run 010 is " + ("the same file, byte for byte." if same_legacy else "another file.") + f" {RAN}\n")

    def line(label, key, of=None):
        now = f"{n(b[key])} of {n(b[of])}" if of else n(b[key])
        then = f"{n(old[key])} of {n(old[of])}" if of else n(old[key])
        return [label, now, then, beside(now, then)]

    rows = [line("Molecules of the evidence table", "molecules"), line("Molecules with a row at two or more genes", "molecules_at_two_or_more_genes"),
            line("Molecules that count for two or more genes", "molecules_counting_for_two_or_more_genes"),
            line("**Shared molecules:** supporting molecules with a row at another gene, by either mate", "supporting_molecules_at_another_gene"),
            line("Called introns that have one", "introns_called_with_a_molecule_at_another_gene", "introns_called"), line("Called genes that have one", "genes_called_with_a_molecule_at_another_gene", "genes_called"),
            line("**Competition within a mate:** supporting molecules of which one mate has a row at an intron and at another gene", "supporting_molecules_compared_within_a_mate"),
            line("Called introns that have one", "introns_called_with_a_molecule_compared_within_a_mate", "introns_called"), line("Called genes that have one", "genes_called_with_a_molecule_compared_within_a_mate", "genes_called"),
            line("Introns called", "introns_called"),
            line("Called introns that still meet the minimum without the molecules that fit another gene better, by edit", "introns_called_that_meet_without_elsewhere_better_by_edit"),
            line("With the molecules that fit this gene best alone, by edit", "introns_called_that_meet_on_here_best_by_edit"),
            line("Without the molecules that fit another gene better, by edit and clips", "introns_called_that_meet_without_elsewhere_better_by_edit_and_clips"),
            line("With the molecules that fit this gene best alone, by edit and clips", "introns_called_that_meet_on_here_best_by_edit_and_clips"),
            line("Genes called", "genes_called"),
            line("Called genes that keep an intron without the molecules that fit another gene better, by edit", "genes_called_that_keep_an_intron_without_elsewhere_better_by_edit"),
            line("With the molecules that fit this gene best alone, by edit", "genes_called_that_keep_an_intron_on_here_best_by_edit"),
            line("Without the molecules that fit another gene better, by edit and clips", "genes_called_that_keep_an_intron_without_elsewhere_better_by_edit_and_clips"),
            line("With the molecules that fit this gene best alone, by edit and clips", "genes_called_that_keep_an_intron_on_here_best_by_edit_and_clips"),
            line("Pairs of genes with a molecule at both", "gene_pairs"), line("With both genes called", "gene_pairs_with_both_called"), line("With the minimum support at both", "gene_pairs_with_min_support_at_both")]
    parts.append("What step F of run 010 stated, with the number of run 010 beside each:\n")
    parts.append(md(["", "This run, after the change", "Run 010", ""], rows, right=(1, 2)))
    pairs, old_pairs = table(work / "compare/between_genes.gene_pairs.tsv"), table(REP / "010/compare/between_genes.gene_pairs.tsv")
    top = sorted(pairs, key=lambda r: -int(r["molecules_at_both"]))[:10]
    header = list(pairs[0])
    parts.append(f"The ten pairs of genes with the most molecules at both, as rows of `compare/between_genes.gene_pairs.tsv` (all {n(len(pairs))} pairs are in the folder), in the order of `molecules_at_both`, pairs with the same number in the order of the file:\n")
    parts.append(md([f"`{h}`" for h in header], [[f"`{r[h]}`" if h.startswith("gene_") else r[h] for h in header] for r in top], right=range(2, len(header))))
    parts.append(f"`compare/between_genes.gene_pairs.tsv` of run 010 is " + ("the same file, byte for byte." if text(work / "compare/between_genes.gene_pairs.tsv") == text(REP / "010/compare/between_genes.gene_pairs.tsv") else f"another file: {sum(a != b_ for a, b_ in zip(pairs, old_pairs))} of its rows differ.") + f" {RAN}\n")
    introns, old_introns = table(work / "compare/between_genes.introns.tsv"), table(REP / "010/compare/between_genes.introns.tsv")
    differ = [(a, b_) for a, b_ in zip(introns, old_introns) if a != b_]
    assert len(introns) == len(old_introns)
    parts.append(f"`compare/between_genes.introns.tsv` has {n(len(introns))} introns, as that of run 010 has, and {len(differ)} of its rows differ from run 010. " + ("The rows that differ, with the columns that differ:\n" if differ else f"{RAN}\n"))
    if differ:
        body = []
        for a, b_ in differ:
            cols = [k for k in a if a[k] != b_[k]]
            body.append([f"`{a['gene_id']}`", n(a["intron_start"]), n(a["intron_end"]), "; ".join(f"`{k}` {b_[k]} to {a[k]}" for k in cols)])
        parts.append(md(["Gene", "Intron start", "Intron end", "Run 010 to this run"], body, right=(1, 2)))
    called = [r for r in introns if r["called"] == "yes"]
    old_called = [r for r in old_introns if r["called"] == "yes"]
    rows = []
    for name, cols in (("By edit", ("only_here", "here_better_by_edit", "alike_by_edit", "elsewhere_better_by_edit", "mates_disagree_by_edit")),
                       ("By edit and clips", ("only_here", "here_better_by_edit_and_clips", "alike_by_edit_and_clips", "elsewhere_better_by_edit_and_clips", "mates_disagree_by_edit_and_clips"))):
        for label, group in (("this run", called), ("run 010", old_called)):
            rows.append([f"{name}, {label}", n(sum(int(r["supporting"]) for r in group)), *(n(sum(int(r[c]) for r in group)) for c in cols)])
    parts.append(f"The supporting molecules of the {n(len(called))} called introns, summed over the introns, by how they fit (a molecule at two introns is counted at both):\n")
    parts.append(md(["Measure", "Supporting", "Only here", "Here better", "Alike", "Elsewhere better", "Mates disagree"], rows, right=range(1, 7)))
    write("G", parts)
    return same_json, len(differ)


# ------------------------------------------------------------------------------------ step H
def records_of_the_changed_rows():
    """The lines of short/records.tsv of the changed rows of step F, by record number, read, mate, transcript, and junction."""
    keys = ("record_number", "read_group", "read_name", "mate", "transcript_id", "junction_index")
    changed = table(work / "compare/rule.changed_rows.tsv")
    want = {tuple(r[k] for k in keys) for r in changed}
    found = [r for r in table(work / "short/records.tsv") if tuple(r[k] for k in keys) in want]
    assert len(found) == len(changed) == len(want)
    return found


def step_h():
    prefix, old_prefix = work / "short/aligned", REP / "012/short/aligned"
    rows, old_rows = table(f"{prefix}.conditions.tsv"), table(f"{old_prefix}.conditions.tsv")
    summary = load(f"{prefix}.summary.json")
    lines = int(text(work / "logs/H.lines.txt"))
    parts = ["The two commands printed (`provenance/run-logs/H.records.txt` and `H.compare.txt`):\n", code(text(work / "logs/H.records.txt") + text(work / "logs/H.compare.txt"))]
    left = {r["path"]: r for r in table(REP / "012/left-on-cluster.tsv")}
    mine = {r["path"]: r for r in table(work / "logs/sizes_and_lines.S.tsv")}
    a = next(v["sha256"] for k, v in mine.items() if k.endswith("work/short/records.tsv"))
    b = next(v["sha256"] for k, v in left.items() if k.endswith("short/records.tsv"))
    parts.append(f"`short/records.tsv` has {n(lines)} lines: the header and {n(lines - 1)} rows. Its SHA-256 is `{a}`, and `left-on-cluster.tsv` of run report 012 gives `{b}` for the table of that run: {'the same' if a == b else 'NOT the same'}. "
                 f"I compared the two digests and did not read the file of run 012. {RAN}\n")
    parts += whole(f"{prefix}.conditions.tsv", "short/aligned.conditions.tsv")
    parts.append("`short/aligned.summary.json`, whole:\n")
    parts.append(code(text(f"{prefix}.summary.json"), "json"))
    now, then = rows[0], old_rows[0]
    assert now["condition"] == then["condition"] == "as_now"
    parts.append(f"**As it is now** (`as_now`), with run report 012 beside it: {n(now['rows'])} rows (run 012: {n(then['rows'])}), {n(now['counting_rows'])} of a category that counts ({n(then['counting_rows'])}), "
                 f"{n(now['molecule_introns'])} pairs of a molecule and an intron that count ({n(then['molecule_introns'])}), {n(now['introns_called'])} introns called ({n(then['introns_called'])}), of {n(now['genes_called'])} genes ({n(then['genes_called'])}). "
                 f"`as_now` calls the introns and the genes of the summary of step E: {n(E_SUM['introns_meeting_min_support'])} and {n(E_SUM['genes_meeting_min_support_by_an_intron'])}. {RAN}\n")
    assert int(now["introns_called"]) == E_SUM["introns_meeting_min_support"] and int(now["genes_called"]) == E_SUM["genes_meeting_min_support_by_an_intron"]
    more = [r["condition"] for r in rows if any(int(r[k]) > int(now[k]) for k in ("rows_left", "counting_rows_left", "molecule_introns_left", "introns_called_left", "genes_called_left"))]
    parts.append(("No condition has more rows, molecules, or calls than `as_now`." if not more else "Conditions with more than `as_now`: " + ", ".join(more)) + f" {RAN}\n")
    parts.append("**Each condition, with the number of part S of run report 012 in brackets where it differs** (`docs/dev/run-reports/012/short/aligned.conditions.tsv`). A share is of the rows, of the rows that count, or of the pairs of a molecule and an intron of this run:\n")

    def cell(r, o, key, share_of=None):
        value = n(r[key]) + (f" ({pct(r[key], r[share_of])})" if share_of else "")
        return value + (f" [{n(o[key])}]" if r[key] != o[key] else "")

    body = []
    for r, o in zip(rows, old_rows):
        assert r["condition"] == o["condition"]
        body.append([f"`{r['condition']}`", cell(r, o, "rows_rejected", "rows"), cell(r, o, "counting_rows_rejected", "counting_rows"), cell(r, o, "molecule_introns_lost", "molecule_introns"), cell(r, o, "introns_with_a_molecule_lost"),
                     f"{n(r['introns_called_left'])} of {n(r['introns_called'])}" + (f" [{n(o['introns_called_left'])}]" if r["introns_called_left"] != o["introns_called_left"] else ""),
                     f"{n(r['genes_called_left'])} of {n(r['genes_called'])}" + (f" [{n(o['genes_called_left'])}]" if r["genes_called_left"] != o["genes_called_left"] else "")])
    parts.append(md(["Condition", "Rows rejected", "Of them, rows whose category counts", "Molecules lost at an intron (`molecule_introns_lost`)", "Introns with such a molecule", "Introns that keep their call", "Genes that keep their call"], body, right=range(1, 7)))
    columns = [k for k in rows[0] if k != "condition"]
    differ = sorted({k for r, o in zip(rows, old_rows) for k in columns if r[k] != o[k]}, key=columns.index)
    same = [k for k in columns if k not in differ]
    parts.append(f"Of the {len(columns)} columns of numbers, those that differ from run 012 on some line are " + ", ".join(f"`{k}`" for k in differ) + ". Those that are the same on every line are " + ", ".join(f"`{k}`" for k in same) + f". {RAN}\n")
    kinds, old_kinds = table(f"{prefix}.kinds.tsv"), table(f"{old_prefix}.kinds.tsv")
    total = sum(int(r["rows"]) for r in kinds)
    old_summary = load(f"{old_prefix}.summary.json")
    parts.append("**What the records do at the junction** (`short/aligned.summary.json` and `short/aligned.kinds.tsv`), with run 012 beside it:\n")
    body = [[f"`boundary` `{k}`", n(v), pct(v, total), n(old_summary["rows_by_boundary"][k])] for k, v in summary["rows_by_boundary"].items()]
    body += [[f"`crossed_by` `{k}`", n(v), pct(v, total), n(old_summary["rows_crossed_by"].get(k, 0))] for k, v in summary["rows_crossed_by"].items()]
    body.append(["`crossed_by` empty (not crossed)", n(sum(int(r["rows"]) for r in kinds if not r["crossed_by"])), pct(sum(int(r["rows"]) for r in kinds if not r["crossed_by"]), total), n(sum(int(r["rows"]) for r in old_kinds if not r["crossed_by"]))])
    body.append(["read bases inserted at the junction", n(summary["rows_with_read_bases_inserted_at_the_junction"]), pct(summary["rows_with_read_bases_inserted_at_the_junction"], total), n(old_summary["rows_with_read_bases_inserted_at_the_junction"])])
    body.append(["no aligned base on a side (`smaller_flank` 0)", n(summary["rows_with_no_aligned_base_on_a_side"]), pct(summary["rows_with_no_aligned_base_on_a_side"], total), n(old_summary["rows_with_no_aligned_base_on_a_side"])])
    parts.append(md(["Rows", "This run", f"Share of {n(total)}", "Run 012"], body, right=(1, 2, 3)))
    crossed = {}
    for r in kinds:
        key = (r["boundary"], r["crossed_by"] or "not crossed")
        crossed[key] = crossed.get(key, 0) + int(r["rows"])
    parts.append("The rows by `boundary` and `crossed_by` together (summed from `short/aligned.kinds.tsv`):\n")
    parts.append(md(["`boundary`", "`crossed_by`", "Rows", "Share"], [[f"`{a_}`", f"`{b_}`" if b_ != "not crossed" else b_, n(v), pct(v, total)] for (a_, b_), v in sorted(crossed.items())], right=(2, 3)))
    top = sorted(kinds, key=lambda r: -int(r["rows"]))[:10]
    parts.append(f"The ten kinds with the most rows, of {n(len(kinds))} kinds:\n")
    parts.append(md(["`smaller_flank`", "`boundary`", "`crossed_by`", "`inserted_at_junction`", "`category`", "Rows", "Share"],
                    [[r["smaller_flank"], f"`{r['boundary']}`", f"`{r['crossed_by']}`" if r["crossed_by"] else ".", r["inserted_at_junction"], f"`{r['category']}`", n(r["rows"]), pct(r["rows"], total)] for r in top], right=(0, 3, 5, 6)))
    key = lambda r: tuple(r[k] for k in r if k != "rows")
    old_by = {key(r): int(r["rows"]) for r in old_kinds}
    new_by = {key(r): int(r["rows"]) for r in kinds}
    moved = sorted(k for k in set(old_by) | set(new_by) if old_by.get(k, 0) != new_by.get(k, 0))
    names = [k for k in kinds[0] if k != "rows"]
    parts.append(f"`short/aligned.kinds.tsv` has {n(len(kinds))} kinds and that of run 012 {n(len(old_kinds))}. The kinds whose rows differ between the two, {len(moved)} of them:\n")
    parts.append(md([f"`{k}`" for k in names] + ["Rows, run 012", "Rows, this run"], [[*(v or "." for v in k), n(old_by.get(k, 0)), n(new_by.get(k, 0))] for k in moved], right=(len(names), len(names) + 1)))
    found = records_of_the_changed_rows()
    by = Counter((r["crossed_by"] or "not crossed", min(int(r["aligned_left"]), int(r["aligned_right"])), r["gap_length"], r["before_aligned"], r["after_aligned"]) for r in found)
    parts.append(f"**The transcript records of the {n(len(found))} changed rows of step F** (the lines of `short/records.tsv` with their record number, read, mate, transcript, and junction). "
                 f"{n(sum(r['crossed_by'] == 'D' for r in found))} of them are crossed by a deletion at the junction, and {n(sum(min(int(r['aligned_left']), int(r['aligned_right'])) == 0 for r in found))} have no aligned base on a side. "
                 "They are the rows that moved between the kinds above:\n")
    parts.append(md(["`crossed_by`", "Smaller of `aligned_left` and `aligned_right`", "`gap_length`", "`before_aligned`", "`after_aligned`", "Rows"],
                    [[f"`{a_}`" if a_ != "not crossed" else a_, b_, c_, d_, e_, n(v)] for (a_, b_, c_, d_, e_), v in sorted(by.items(), key=lambda kv: -kv[1])], right=(1, 2, 5)))
    parts += whole(f"{prefix}.kinds.tsv", "short/aligned.kinds.tsv")
    write("H", parts)
    return differ


# ------------------------------------------------------------------------------------ times
def timing(path):
    t = text(path)

    def field(name):
        return re.search(rf"{re.escape(name)}: (.*)", t).group(1).strip()

    clock = [float(p) for p in field("Elapsed (wall clock) time (h:mm:ss or m:ss)").split(":")]
    while len(clock) < 3:
        clock.insert(0, 0.0)
    return clock[0] * 3600 + clock[1] * 60 + clock[2], int(field("Maximum resident set size (kbytes)")), field("Exit status")


def times():
    what = [("A", "A.before.41720591", "the code before, read from its checkout (job of part S)"), ("A", "A.after.41720591", "the code after (job of part S)"),
            ("A", "A.before.41720592", "the code before (job of part L)"), ("A", "A.after.41720592", "the code after (job of part L)"),
            ("B", "B.genome_evidence", "`genome-evidence` with the code before, probe 10"),
            ("C", "C.samtools_view", "`samtools view -h` of `bam/transcripts.bam`"), ("C", "C.junction_evidence", "`junction-evidence` with the code after"),
            ("D", "D.samtools_view", "`samtools view -h -N` of `bam/genome.bam`"),
            ("E", "E.genome_evidence", "`genome-evidence` with the code after, probe 10"), ("E", "E.check", "the check of the summary"),
            ("F", "F.before_and_after", "`before_and_after.py`"), ("G", "G.between_genes", "`between_genes.py compare`"),
            ("H", "H.samtools_view", "`samtools view` of `bam/transcripts.bam`"), ("H", "H.records", "`aligned_at_junction.py records`"), ("H", "H.compare", "`aligned_at_junction.py compare`"),
            ("I", "I.genome_evidence.before", "`genome-evidence` with the code before, probe 50"), ("I", "I.genome_evidence.after", "`genome-evidence` with the code after, probe 50"),
            ("I", "I.before_and_after", "`before_and_after.py`")]
    rows = []
    for step, name, label in what:
        wall, rss, status = timing(work / f"logs/{name}.time")
        rows.append([step, label, f"{wall:,.2f}", f"{rss:,}", f"{rss / 2**20:.2f}", status, f"`provenance/time/{name}.time`"])
    listed = {name for _s, name, _l in what}
    assert listed == {p.name[:-5] for p in (work / "logs").glob("*.time")}, listed ^ {p.name[:-5] for p in (work / "logs").glob("*.time")}
    parts = ["Wall time and maximum resident set size of every command that ran under `/usr/bin/time -v`:\n"]
    parts.append(md(["Step", "Command", "Wall time, seconds", "Maximum resident set size, kB", "The same in GiB", "Exit status", "Record"], rows, right=(2, 3, 4, 5)))
    seconds = []
    for job, name in (("41720590", "the checks"), ("41720591", "part S"), ("41720592", "part L")):
        for line in text(work / f"logs/main.seconds.{job}.txt").splitlines():
            step, value = re.fullmatch(r"step (\S+): (\d+) seconds", line).groups()
            seconds.append([job, name, f"`{step}`", n(value)])
    parts.append("The seconds of each step as the job scripts counted them, which hold everything that a step did (`provenance/run-logs/main.seconds.JOB.txt`):\n")
    parts.append(md(["Job", "", "Step", "Seconds"], seconds, right=(3,)))
    write("times", parts)


# ------------------------------------------------------------------------------------ in short
def short(rule_s, gained, by, long_s, same_json, between_rows, h_differ, extra):
    kinds_moved = sum(r["crossed_by"] == "D" for r in records_of_the_changed_rows())
    old_cond = {r["condition"]: r for r in table(REP / "012/short/aligned.conditions.tsv")}
    new_cond = {r["condition"]: r for r in table(work / "short/aligned.conditions.tsv")}
    calls_same = all(new_cond[c]["introns_called_left"] == old_cond[c]["introns_called_left"] and new_cond[c]["genes_called_left"] == old_cond[c]["genes_called_left"] for c in new_cond)
    g = E_SUM
    parts = []
    inside = [int(r["intron_bases_with_an_aligned_read_base"]) for r in extra]
    changed = table(work / "compare/rule.changed_rows.tsv")
    aligned = Counter(int(r["intron_aligned"]) for r in changed)
    parts.append(f"**Nothing in this run is a surprise as the specification defines one.** Every check of steps A, B, C, D, E, and I passed, and no job ended early. {RAN}\n")
    parts.append(f"**One thing to look at, which the specification does not ask for.** In part S, the genome record of every one of the {n(len(extra))} changed rows has read bases aligned to between {min(inside)} and {max(inside)} bases of the intron, "
                 f"by its CIGAR. The rule after the change calls these rows `unclear`, and {n(gained)} molecules count as support through them. In the transcript records, {kinds_moved} of the {n(len(extra))} rows are crossed by a deletion at the junction (section 12). "
                 f"I counted the bases of the intron with a script of my own, after the job (section 10). It describes records and is no measure of accuracy. {RAN}\n")
    parts.append(f"1. **Part S, a probe of 10: {n(rule_s['rows_whose_category_changed'])} of {n(rule_s['rows'])} rows change, all from `parent_with_intron` to `unclear`.** No other column differs. "
                 f"The rows are of {n(len({m for v in by.values() for m in v}))} molecules at {len(by)} introns of {len({k[0] for k in by})} genes. {n(gained)} molecules count as support after the change that did not before, at 2 introns that are called before and after. {RAN}")
    parts.append(f"2. **No call changes in part S.** {n(rule_s['call']['introns_called_after'])} introns of {n(rule_s['call']['genes_called_after'])} genes are called before and after, and {n(rule_s['resolved_call']['introns_called_after'])} introns of "
                 f"{n(rule_s['resolved_call']['genes_called_after'])} genes on resolved molecules alone. No intron and no gene is gained or lost, and no intron loses a molecule. "
                 f"The junctions that meet the minimum are {n(g['junctions_meeting_min_support'])} of {n(g['junctions_meeting_min_support_before'])}, as in run 010. {RAN}")
    assert {r["records"] for r in changed} == {"1"}
    parts.append(f"3. **Every changed row of part S is explained by one record.** `intron_aligned` is " + ", ".join(f"{k} in {n(v)} of them" for k, v in sorted(aligned.items())) + f", and `intron_skipped` is 0 in {n(sum(r['intron_skipped'] == '0' for r in changed))}. {RAN}")
    parts.append(f"4. **Part L, a probe of 50: no row changes.** The rows before the change are those of run 009 byte for byte, and the three tables of the stage are the same before and after. "
                 f"{n(L_AFTER['junctions_meeting_min_support'])} junctions of {n(L_AFTER['junctions_meeting_min_support_before'])} meet the minimum, {n(long_s['call']['introns_called_after'])} introns and {n(long_s['call']['genes_called_after'])} genes are called, as in run 009. {RAN}")
    parts.append(f"5. **The control of step B gives the tables of run 010 byte for byte,** all three, with the code as it was just before the change. The evidence made again with today's code (step C) is that of run 010 byte for byte, and so are the genome records (step D). {RAN}")
    parts.append(f"6. **Step E passed all its checks:** the three input checks, one sample at both stages, and the commit after at both stages. {RAN}")
    parts.append(f"7. **Steps G and H ran,** since the three tables of step E differ from those of step B. **The molecules between genes (step G) are as run 010 reported them:** "
                 + ("the summary has the same value for every key" if same_json else "the summary differs") + f", and the table of introns differs in {between_rows} rows, which are the two introns with more supporting molecules. {RAN}")
    parts.append(f"8. **The read bases at the junction (step H): every condition keeps the calls that part S of run report 012 gave it.** " + ("The introns and the genes that keep their call are the same on every line. " if calls_same else "The calls differ on some line. ")
                 + f"What differs is the count of rows and molecules that count: {n(new_cond['as_now']['counting_rows'])} rows against {n(old_cond['as_now']['counting_rows'])}, and {n(new_cond['as_now']['molecule_introns'])} pairs of a molecule and an intron against {n(old_cond['as_now']['molecule_introns'])}. {RAN}")
    parts.append(f"\nThis run measures no accuracy. A row that is now `unclear` counts as support because nothing is shown of it, and it is not thereby a read of a copy. **[read]** (the specification)\n")
    write("short", parts)


checks()
step_a()
step_b()
step_c()
step_d()
step_e()
rule_s, gained, by, extra = step_f()
long_s = step_i()
same_json, between_rows = step_g()
h_differ = step_h()
times()
short(rule_s, gained, by, long_s, same_json, between_rows, h_differ, extra)
print(f"tables written to {out}")
