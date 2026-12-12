#!/usr/bin/env python3
"""Run 015: the tables and counted statements of the report, as Markdown fragments.

    report_tables.py WORK_DIR CHECKOUT OUT_DIR

Written by the HPC agent. It reads the tables that the jobs wrote under WORK_DIR, their logs, the
draw, the list of introns of part S, and the sites of run report 014 from the checkout, and nothing
else. It reads no records table, so it sees no read name. It looks no gene up: a gene is the name
that the tables give it. Every number of the report comes from here. A caption that ends in a
colon is labelled [ran].

The numbers that the specification says are known beforehand are written here as the specification
gives them (KNOWN), to be set beside what the run found.
"""

from __future__ import annotations

import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

work, checkout, out = (Path(p) for p in sys.argv[1:4])
work, checkout = work.resolve(), checkout.resolve()
out.mkdir(parents=True, exist_ok=True)
REP = checkout / "docs/dev/run-reports"
RAN = "**[ran]**"
READ = "**[read]**"
INFERRED = "**[inferred]**"
KS = (1, 3, 4, 5, 6, 8, 10)
BOUNDARY, HELD = "aligned_5_and_boundary_aligned", "aligned_5_and_junction_held"
RULES = ("as_now", BOUNDARY, HELD, *(f"gapless_{k}" for k in KS))
CLASSES = ("gapless", "crossed", "one_boundary_base", "no_boundary_base", "inserted_at_boundary", "inadequate_flank", "gap_beside", "mixed", "left_out")
GAP_CLASSES = ("inadequate_flank", "gap_beside")
WHERE = ("gene_id", "contig", "intron_start", "intron_end")
PREFIX = "Dmel_"  # the default of --gene-prefix: a gene is found with or without it, as the comparison finds it
MOST_LINES = 30  # the lines of aligned.intron_gaps.tsv of an intron are shown whole up to this many, and the ones with the most rows above it
GROUPS = (("draw", "the twelve of the draw"), ("singleton", "the one joint failure"), ("targeted", "the two targeted introns"))
FIRST = ("648", "693")  # the two of the flank stratum that the review asked for, first

# what the specification says is known beforehand: rule -> (introns called, genes called, molecules at an intron)
KNOWN = {
    "L": {"rows": 673272, "now": 62217, "as_now": (351, 219, 62217), BOUNDARY: (308, 200, 52144), HELD: (299, 194, 50633), "gapless_1": (307, 200, 52783), "listed": 15},
    "D": {"rows": 100269, "now": 54425, "as_now": (184, 134, 54425), BOUNDARY: (173, 131, 49856), HELD: (168, 128, 49001), "gapless_1": (173, 130, 50127), "listed": 4},
    "E": {"rows": 100269, "now": 54447, "as_now": (184, 134, 54447), BOUNDARY: (173, 131, 49856), HELD: (168, 128, 49001), "listed": 4},
}


def table(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def md(header, rows, right=()):
    right = set(right)
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---:" if i in right else "---" for i in range(len(header))) + "|"]
    lines += ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]
    return "\n".join(lines) + "\n"


def code(text, lang=""):
    return f"```{lang}\n{str(text).rstrip()}\n```\n"


def n(value):
    return f"{int(value):,}"


def pct(a, b):
    return f"{100 * int(a) / int(b):.1f}%" if int(b) else "."


def text(path):
    return Path(path).read_text()


def write(name, parts):
    fixed = [p.rstrip("\n") + (f" {RAN}\n" if p.rstrip().endswith(":") and "**[" not in p.rsplit("\n", 2)[-1] else "\n") if not p.startswith(("|", "```")) else p for p in parts]
    (out / f"{name}.md").write_text("\n".join(fixed))


def holds(found, known):
    return "holds" if found == known else "**does not hold**"


def plural(count, word, many=None):
    return f"{n(count)} {word if int(count) == 1 else (many or word + 's')}"


def right_from(first, header):
    return range(first, len(header))


def plain(row):
    """An intron with its gene as a list names it, without the prefix that the tables of part S have."""
    gene = row["gene_id"]
    return (gene[len(PREFIX):] if gene.startswith(PREFIX) else gene, *(row[c] for c in WHERE[1:]))


class Step:
    """The tables of one comparison: long/aligned, short/aligned, or short/aligned.run013."""

    def __init__(self, key, prefix, sample, listed):
        self.key, self.prefix, self.sample = key, prefix, sample
        path = str(work / prefix)
        self.conditions = {r["condition"]: r for r in table(path + ".conditions.tsv")}
        self.order = [r["condition"] for r in table(path + ".conditions.tsv")]
        self.introns = table(path + ".introns.tsv")
        self.genes = table(path + ".genes.tsv")
        self.breakdown = {r["class"]: r for r in table(path + ".breakdown.tsv")}
        self.gaps = table(path + ".gaps.tsv")
        self.intron_breakdown = table(path + ".intron_breakdown.tsv")
        self.intron_gaps = table(path + ".intron_gaps.tsv")
        self.summary = json.loads(text(path + ".summary.json"))
        self.by_intron = {plain(r): r for r in self.introns}
        assert len(self.by_intron) == len(self.introns)
        self.listed = table(listed)
        assert self.summary["breakdown_flank"] == 5 and tuple(self.summary["gapless"]) == KS
        assert list(self.breakdown) == list(CLASSES)

    def left(self, row, rule):
        """The molecules that a rule leaves at a row of the table of introns."""
        return int(row["supporting" if rule == "as_now" else f"supporting_{rule}"])

    def is_called(self, row, rule):
        return row["called" if rule == "as_now" else f"called_{rule}"] == "yes"

    def genes_called(self, rule):
        column = "called" if rule == "as_now" else f"called_{rule}"
        return {g["gene_id"] for g in self.genes if int(g[column]) > 0}

    def last_call_lost(self, rule):
        """The genes with a call now and none under the rule."""
        return self.genes_called("as_now") - self.genes_called(rule)

    def intron_of(self, line):
        """The row of the table of introns for a line of a list of introns."""
        return self.by_intron[plain(line)]


# ------------------------------------------------------------------ fragments of one step


def rules(step):
    header = ["Rule", "Rows left", "Of them, rows whose category counts", "Pairs of a molecule and an intron left", "Lost", "Introns called", "Lost", "Genes called", "Genes that lose their last call"]
    rows = []
    for rule in RULES:
        c = step.conditions[rule]
        lost = step.last_call_lost(rule)
        assert len(lost) == int(c["genes_called"]) - int(c["genes_called_left"])
        assert len(step.genes_called(rule)) == int(c["genes_called_left"])
        rows.append([f"`{rule}`", n(c["rows_left"]), n(c["counting_rows_left"]), n(c["molecule_introns_left"]), n(c["molecule_introns_lost"]),
                     n(c["introns_called_left"]), n(c["introns_called_lost"]), n(c["genes_called_left"]), n(len(lost))])
    now = step.conditions["as_now"]
    parts = [f"**The ten rules** (`{step.prefix}.conditions.tsv`, and for the last column `{step.prefix}.genes.tsv`). The table has {n(now['rows'])} rows, {n(now['counting_rows'])} of them with a category that counts, "
             f"{n(now['molecule_introns'])} pairs of a molecule and an intron that count now, and {n(now['introns_called'])} introns of {n(now['genes_called'])} genes that are called now. "
             "\"Left\" is a count that the rule leaves, and \"lost\" is the difference from `as_now` of this same step. A gene loses its last call when it has a called intron now and none under the rule:"]
    parts.append(md(header, rows, right_from(1, header)))
    return parts


def beyond(step):
    """What gapless_5 takes beyond aligned_5_and_junction_held."""
    lost = [r for r in step.introns if step.is_called(r, HELD) and not step.is_called(r, "gapless_5")]
    other = [r for r in step.introns if step.is_called(r, "gapless_5") and not step.is_called(r, HELD)]
    assert not other
    genes = step.genes_called(HELD) - step.genes_called("gapless_5")
    h, g = step.conditions[HELD], step.conditions["gapless_5"]
    parts = [f"**What `gapless_5` takes beyond `{HELD}`** (`{step.prefix}.introns.tsv` and `{step.prefix}.genes.tsv`): {plural(len(lost), 'intron')} that the second keeps called and the first does not, "
             f"and {plural(len(genes), 'gene')} that {'has' if len(genes) == 1 else 'have'} a call under the second and none under the first. In pairs of a molecule and an intron, `{HELD}` leaves {n(h['molecule_introns_left'])} "
             f"and `gapless_5` leaves {n(g['molecule_introns_left'])}, which is {n(int(h['molecule_introns_left']) - int(g['molecule_introns_left']))} fewer. In rows that count, {n(h['counting_rows_left'])} and {n(g['counting_rows_left'])}. {RAN}\n"]
    taken = sorted(step.introns, key=lambda r: -(step.left(r, HELD) - step.left(r, "gapless_5")))
    total = int(h["molecule_introns_left"]) - int(g["molecule_introns_left"])
    assert total == sum(step.left(r, HELD) - step.left(r, "gapless_5") for r in step.introns)
    with_some = sum(1 for r in step.introns if step.left(r, HELD) > step.left(r, "gapless_5"))
    header = ["Gene", "Contig", "Intron start", "Intron end", "Molecules that count now", f"Under `{HELD}`", "Under `gapless_5`", "Fewer", f"Of the {n(total)}", "Called now", f"Called under `{HELD}`", "Called under `gapless_5`"]
    rows = [[f"`{r['gene_id']}`", f"`{r['contig']}`", n(r["intron_start"]), n(r["intron_end"]), n(step.left(r, "as_now")), n(step.left(r, HELD)), n(step.left(r, "gapless_5")), n(step.left(r, HELD) - step.left(r, "gapless_5")),
             pct(step.left(r, HELD) - step.left(r, "gapless_5"), total), r["called"], r[f"called_{HELD}"], r["called_gapless_5"]] for r in taken[:5]]
    parts.append(f"Where those {n(total)} fewer pairs are: {plural(with_some, 'intron')} of the {n(len(step.introns))} of the table {'has' if with_some == 1 else 'have'} fewer molecules under `gapless_5` than under `{HELD}`. The five with the largest difference, called or not:")
    parts.append(md(header, rows, right_from(2, header)))
    if lost:
        header = ["Gene", "Contig", "Intron start", "Intron end", "Molecules that count now", f"Under `{HELD}`", "Under `gapless_3`", "Under `gapless_4`", "Under `gapless_5`", "The gene keeps another call under `gapless_5`"]
        still = step.genes_called("gapless_5")
        rows = [[f"`{r['gene_id']}`", f"`{r['contig']}`", n(r["intron_start"]), n(r["intron_end"]), n(step.left(r, "as_now")), n(step.left(r, HELD)), n(step.left(r, "gapless_3")), n(step.left(r, "gapless_4")),
                 n(step.left(r, "gapless_5")), "yes" if r["gene_id"] in still else "no"] for r in lost]
        parts.append("Each such intron, with its molecules under both. An intron is called with ten molecules or more:")
        parts.append(md(header, rows, right_from(2, header)))
    step.most_taken = (taken[0], step.left(taken[0], HELD) - step.left(taken[0], "gapless_5"), total)
    return parts


def breakdown(step):
    b = step.breakdown
    now = step.conditions["as_now"]
    header = ["Class", "Rows", "Rows whose category counts", "Pairs of a molecule and an intron"]
    rows = [[f"`{name}`", n(b[name]["rows"]), n(b[name]["counting_rows"]), n(b[name]["molecule_introns"])] for name in CLASSES]
    total = [sum(int(b[name][c]) for name in CLASSES) for c in ("rows", "counting_rows", "molecule_introns")]
    rows.append(["all", *(n(v) for v in total)])
    parts = [f"**The breakdown, for a K of 5** (`{step.prefix}.breakdown.tsv`). A row has one class. A molecule at an intron is `gapless` when one of its rows that count is, `mixed` when its rows that count are of more than one failing class, "
             "and `left_out` when none of its rows counts:"]
    parts.append(md(header, rows, right_from(1, header)))
    left_out = int(b["left_out"]["molecule_introns"])
    counting = total[2] - left_out
    assert counting == int(now["molecule_introns"])
    failing = {name: int(b[name]["molecule_introns"]) for name in CLASSES if name not in ("gapless", "left_out")}
    not_gapless = sum(failing.values())
    top = max(failing, key=failing.get)
    share = failing[top] / not_gapless if not_gapless else 0
    parts.append(f"**Apart: {n(left_out)} pairs of a molecule and an intron are `left_out`.** Such a molecule did not lose support under a rule: it has none now. They are in no count of a rule. {RAN}\n")
    parts.append(f"Of the {n(counting)} pairs that count now, {n(b['gapless']['molecule_introns'])} are `gapless` ({pct(b['gapless']['molecule_introns'], counting)}) and {n(not_gapless)} are not. "
                 f"Of those {n(not_gapless)}, **the class `{top}` holds the most: {n(failing[top])} ({pct(failing[top], not_gapless)})**, which is {'more than half' if share > 0.5 else 'not more than half'} of them. "
                 + "The others: " + ", ".join(f"`{name}` {n(count)} ({pct(count, not_gapless)})" for name, count in sorted(failing.items(), key=lambda kv: -kv[1]) if name != top and count) + f". {RAN}\n")
    return parts


def length_key(value):
    return 11 if value == "11+" else int(value)


def gaps(step):
    """The rows that count of the classes inadequate_flank and gap_beside, by what ends the shorter run."""
    g = step.gaps
    parts = []
    totals = {name: sum(int(r["counting_rows"]) for r in g if r["class"] == name) for name in GAP_CLASSES}
    for name in GAP_CLASSES:
        assert totals[name] == int(step.breakdown[name]["counting_rows"])
    one = [r for r in g if r["side"] != "tie"]
    ties = [r for r in g if r["side"] == "tie"]
    assert all(r["ends_with"] in ("I", "D", "N") for r in one), "a run ends with something else"
    parts.append(f"**The gaps** (`{step.prefix}.gaps.tsv`, {plural(len(g), 'line')}): the rows that count of the classes `inadequate_flank` ({n(totals['inadequate_flank'])} rows) and `gap_beside` ({n(totals['gap_beside'])} rows), each row once, "
                 f"by the side with the shorter run. `left` and `right` are on the transcript. A row whose two runs are the same is a `tie`, and is given apart below. No run ends at clipped bases or at the end of an alignment. {RAN}\n")
    # side
    header = ["Class", "Rows that count", "Shorter run on the `left`", "On the `right`", "`tie`"]
    rows = []
    for name in GAP_CLASSES:
        by = Counter()
        for r in g:
            if r["class"] == name:
                by[r["side"]] += int(r["counting_rows"])
        rows.append([f"`{name}`", n(totals[name]), n(by["left"]), n(by["right"]), n(by["tie"])])
    parts.append("By side:")
    parts.append(md(header, rows, right_from(1, header)))
    # what ends the shorter run
    header = ["Class", "Rows with one shorter run", "Ended by an insertion (`I`)", "By a deletion (`D`)", "By a skip (`N`)"]
    rows = []
    for name in GAP_CLASSES:
        by = Counter()
        for r in one:
            if r["class"] == name:
                by[r["ends_with"]] += int(r["counting_rows"])
        rows.append([f"`{name}`", n(sum(by.values())), *(f"{n(by[k])} ({pct(by[k], sum(by.values()))})" for k in "IDN")])
    parts.append("What ends the shorter run, for the rows that are no tie:")
    parts.append(md(header, rows, right_from(1, header)))
    # its length
    lengths = sorted({r["length"] for r in one}, key=length_key)
    header = ["Class", "Ends with", *(f"Length {v}" for v in lengths)]
    rows = []
    for name in GAP_CLASSES:
        for kind in "IDN":
            by = Counter()
            for r in one:
                if r["class"] == name and r["ends_with"] == kind:
                    by[r["length"]] += int(r["counting_rows"])
            if by:
                rows.append([f"`{name}`", f"`{kind}`", *(n(by[v]) for v in lengths)])
    parts.append("Its length, in reference bases for a deletion or a skip and in read bases for an insertion. Lengths above 10 are `11+`:")
    parts.append(md(header, rows, right_from(2, header)))
    # the distance from the junction: the run on that side
    runs = sorted({int(r["run"]) for r in one})
    shown = [v for v in runs if v <= 10]
    header = ["Class", "Ends with", *(f"Run {v}" for v in shown)] + (["Run above 10"] if any(v > 10 for v in runs) else [])
    rows = []
    for name in GAP_CLASSES:
        for kind in "IDN":
            by = Counter()
            for r in one:
                if r["class"] == name and r["ends_with"] == kind:
                    by[min(int(r["run"]), 11)] += int(r["counting_rows"])
            if by:
                rows.append([f"`{name}`", f"`{kind}`", *(n(by[v]) for v in shown)] + ([n(by[11])] if len(header) > 2 + len(shown) else []))
    parts.append("Its distance from the junction (`run`: the transcript bases next to the junction on that side that the record aligns in one stretch, so a run of 0 means that the gap lies at the base at the junction itself, "
                 "which a row of these two classes cannot have, and a run of 2 that two bases are aligned before the gap):")
    parts.append(md(header, rows, right_from(2, header)))
    # the short side
    header = ["Class", "Short side `left`", "`right`", "`both`", "neither (`.`)"]
    rows = []
    for name in GAP_CLASSES:
        by = Counter()
        for r in g:
            if r["class"] == name:
                by[r["short_side"]] += int(r["counting_rows"])
        assert set(by) <= {"left", "right", "both", "."}
        rows.append([f"`{name}`", *(n(by[k]) for k in ("left", "right", "both", "."))])
    parts.append("`short_side`, the side with fewer than five aligned bases in the window, which need not be the side with the shorter run. All rows of the two classes, ties too:")
    parts.append(md(header, rows, right_from(1, header)))
    # ties
    if ties:
        by = Counter()
        for r in ties:
            by[(r["class"], r["ends_with"], int(r["run"]))] += int(r["counting_rows"])
        header = ["Class", "What ends the left run / the right run", "Both runs", "Rows that count"]
        rows = [[f"`{k[0]}`", f"`{k[1]}`", k[2], n(v)] for k, v in sorted(by.items(), key=lambda kv: (kv[0][0], -kv[1], kv[0][1], kv[0][2]))]
        parts.append(f"**The ties:** {n(sum(by.values()))} rows have two runs of the same length. What ends each, the left one first, over all lengths of the gaps:")
        parts.append(md(header, rows, right_from(2, header)))
    else:
        parts.append(f"No row is a tie. {RAN}\n")
    return parts


def nearest(row):
    """The run on the side with the shorter run, as aligned.intron_gaps.tsv gives it (to 5, then '5+')."""
    return row["run_right"] if row["side"] == "right" else row["run_left"]


def listed_groups(step):
    """The listed introns of a step in the three groups of the draw, the two of the flank stratum first."""
    result = []
    for selection, name in GROUPS:
        lines = [r for r in step.listed if r["selection"] == selection]
        lines.sort(key=lambda r: (r["long_table_line"] not in FIRST, FIRST.index(r["long_table_line"]) if r["long_table_line"] in FIRST else 0))
        if lines:
            if selection == "draw" and len(lines) < 12:
                name = f"of the twelve of the draw, the {'one' if len(lines) == 1 else len(lines)} with rows here"
            result.append((selection, name, lines))
    assert sum(len(lines) for _s, _n, lines in result) == len(step.listed)
    return result


def of_listed(step, line, rows):
    return [r for r in rows if plain(r) == plain(line)]


def listed_overview(step, lines):
    """One table for the introns of a group: the molecules under the rules, and by class."""
    parts = []
    header = ["Line", "Gene", "Stratum", "Molecules", "Count now", f"`{BOUNDARY}`", f"`{HELD}`", *(f"`gapless_{k}`" for k in KS)]
    rows = []
    for line in lines:
        r = step.intron_of(line)
        rows.append([line["long_table_line"], f"`{line['gene_id']}`", f"`{line['stratum']}`", n(r["molecules"]), *(n(step.left(r, rule)) for rule in RULES)])
    parts.append(f"The molecules that each rule leaves at the intron (`{step.prefix}.introns.tsv`). The specification asks for `gapless_3`, `gapless_4`, and `gapless_5`, and the others are beside them. An intron is called with ten molecules or more:")
    parts.append(md(header, rows, right_from(3, header)))
    header = ["Line", "Gene", *(f"`{name}`" for name in CLASSES), "All", "Without `left_out`"]
    rows = []
    for line in lines:
        by = {r["class"]: int(r["molecules"]) for r in of_listed(step, line, step.intron_breakdown)}
        assert list(by) == list(CLASSES)
        r = step.intron_of(line)
        assert sum(by.values()) == int(r["molecules"]) and sum(by.values()) - by["left_out"] == step.left(r, "as_now") and by["gapless"] == step.left(r, "gapless_5")
        rows.append([line["long_table_line"], f"`{line['gene_id']}`", *(n(by[name]) for name in CLASSES), n(sum(by.values())), n(sum(by.values()) - by["left_out"])])
    parts.append(f"The molecules by class, one class for a molecule at an intron (`{step.prefix}.intron_breakdown.tsv`). A molecule that is `left_out` has no support now and lost none:")
    parts.append(md(header, rows, right_from(2, header)))
    return parts


def listed_intron(step, line):
    """The rows of one listed intron by class and by gap."""
    r = step.intron_of(line)
    rows_of = of_listed(step, line, step.intron_gaps)
    parts = [f"#### Line {line['long_table_line']}: `{line['gene_id']}`, `{line['selection']}`, stratum `{line['stratum']}`\n"]
    by = {x["class"]: int(x["molecules"]) for x in of_listed(step, line, step.intron_breakdown)}
    counting = step.left(r, "as_now")
    failing = {name: by[name] for name in CLASSES if name not in ("gapless", "left_out") and by[name]}
    said = ", ".join(f"{n(count)} `{name}`" for name, count in sorted(failing.items(), key=lambda kv: -kv[1])) or "none"
    parts.append(f"`{line['contig']}`, {n(line['intron_start'])} to {n(line['intron_end'])}. {plural(r['molecules'], 'molecule')}, of which {n(counting)} count now and {n(by['left_out'])} are `left_out`. "
                 f"Of the {n(counting)}: {n(by['gapless'])} `gapless`, and of the others {said}. Under `gapless_3` {n(step.left(r, 'gapless_3'))}, under `gapless_4` {n(step.left(r, 'gapless_4'))}, "
                 f"and under `gapless_5` {n(step.left(r, 'gapless_5'))} molecules are left. {RAN}\n")
    # rows by class and by whether the category counts
    by_class = defaultdict(Counter)
    for x in rows_of:
        by_class[x["class"]][x["counts"]] += int(x["rows"])
    header = ["Class", "Rows whose category counts", "Rows whose category does not count"]
    rows = [[f"`{name}`", n(by_class[name]["yes"]), n(by_class[name]["no"])] for name in CLASSES if name in by_class]
    rows.append(["all", n(sum(c["yes"] for c in by_class.values())), n(sum(c["no"] for c in by_class.values()))])
    parts.append(f"The rows by class (`{step.prefix}.intron_gaps.tsv`, {plural(len(rows_of), 'line')} for this intron). **A row whose category does not count supplies nothing,** and is in the last column only:")
    parts.append(md(header, rows, right_from(1, header)))
    # the rows that count of the two classes, by gap
    two = [x for x in rows_of if x["class"] in GAP_CLASSES and x["counts"] == "yes"]
    if not two:
        parts.append(f"No row that counts is of the class `inadequate_flank` or `gap_beside` at this intron, so there is no gap to place. {RAN}\n")
    else:
        where = Counter()
        for x in two:
            where[(x["class"], x["side"], x["ends_with"], nearest(x))] += int(x["rows"])
        total = sum(where.values())
        header = ["Class", "Side with the shorter run", "What ends it", "Run on that side", "Rows that count", "Of the rows of the two classes"]
        rows = [[f"`{k[0]}`", f"`{k[1]}`", f"`{k[2]}`", k[3], n(v), pct(v, total)] for k, v in sorted(where.items(), key=lambda kv: (-kv[1], kv[0]))]
        parts.append(f"**Where the nearest gap lies,** for the {n(total)} rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, "
                     "in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first:")
        parts.append(md(header, rows[:MOST_LINES], right_from(4, header)))
        if len(rows) > MOST_LINES:
            parts.append(f"The table shows the {MOST_LINES} lines with the most rows, of {len(rows)}. The other {len(rows) - MOST_LINES} have {n(sum(v for _k, v in sorted(where.items(), key=lambda kv: (-kv[1], kv[0]))[MOST_LINES:]))} rows together. {RAN}\n")
        header = ["Class", "Side", "Ends with", "Length", "`run_left`", "`run_right`", "`short_side`", "Rows", "`molecules_with_such_a_row`"]
        ordered = sorted(two, key=lambda x: (-int(x["rows"]), x["class"], x["side"], x["ends_with"], x["length"], x["run_left"], x["run_right"], x["short_side"]))
        rows = [[f"`{x['class']}`", f"`{x['side']}`", f"`{x['ends_with']}`", x["length"], x["run_left"], x["run_right"], f"`{x['short_side']}`", n(x["rows"]), n(x["molecules_with_such_a_row"])] for x in ordered]
        parts.append("The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above:")
        parts.append(md(header, rows[:MOST_LINES], right_from(3, header)))
        if len(rows) > MOST_LINES:
            parts.append(f"The table shows the {MOST_LINES} lines with the most rows, of {len(rows)}. The other {len(rows) - MOST_LINES} have {n(sum(int(x['rows']) for x in ordered[MOST_LINES:]))} rows together. "
                         f"All lines are in `{step.prefix}.intron_gaps.tsv`. {RAN}\n")
    # apart: the rows of the two classes whose category does not count
    apart = [x for x in rows_of if x["class"] in GAP_CLASSES and x["counts"] == "no"]
    if apart:
        by_apart = Counter()
        for x in apart:
            by_apart[(x["class"], x["side"], x["ends_with"], nearest(x))] += int(x["rows"])
        header = ["Class", "Side with the shorter run", "What ends it", "Run on that side", "Rows whose category does not count"]
        rows = [[f"`{k[0]}`", f"`{k[1]}`", f"`{k[2]}`", k[3], n(v)] for k, v in sorted(by_apart.items(), key=lambda kv: (-kv[1], kv[0]))]
        parts.append(f"**Apart: the {n(sum(by_apart.values()))} rows of the two classes whose category does not count.** They supply nothing, and their molecules are added to those of no rule:")
        parts.append(md(header, rows[:MOST_LINES], right_from(4, header)))
        if len(rows) > MOST_LINES:
            parts.append(f"The table shows the {MOST_LINES} lines with the most rows, of {len(rows)}. {RAN}\n")
    else:
        parts.append(f"No row of the two classes has a category that does not count at this intron. {RAN}\n")
    return parts


def listed(step):
    parts = []
    for _selection, name, lines in listed_groups(step):
        parts.append(f"### {name[0].upper() + name[1:]}, {step.sample}\n")
        if any(line["long_table_line"] in FIRST for line in lines):
            parts.append(f"Lines 648 and 693, the two of the stratum `flank` that the review asked this for, are first. {RAN}\n")
        parts += listed_overview(step, lines)
        for line in lines:
            parts += listed_intron(step, line)
    return parts


def sites(step, tables, wanted_lines):
    """The molecules under each of the ten rules at the sites of run report 014."""
    parts = []
    header = ["Line", "Gene", "Relation in run 014", "Site start", "Site end", "Start offset", "End offset", "Molecules", "Called now", *(f"`{rule}`" for rule in RULES)]
    rows = []
    absent = []
    for name in tables:
        for s in table(REP / "014" / name):
            if s["long_table_line"] not in wanted_lines:
                continue
            key = (s["gene_id"], s["contig"], s["site_start"], s["site_end"])
            r = step.by_intron.get(key)  # run 014 names a gene without the prefix
            if r is None:
                absent.append(key)
                rows.append([s["long_table_line"], f"`{s['gene_id']}`", f"`{s['relation']}`", n(s["site_start"]), n(s["site_end"]), s["start_offset"], s["end_offset"], "no line in the table of introns", *[""] * (1 + len(RULES))])
                continue
            assert int(r["molecules"]) == int(s["molecules"]), (key, r["molecules"], s["molecules"])
            rows.append([s["long_table_line"], f"`{s['gene_id']}`", f"`{s['relation']}`", n(s["site_start"]), n(s["site_end"]), s["start_offset"], s["end_offset"], n(r["molecules"]), r["called"],
                         *(f"{n(step.left(r, rule))}{'' if step.is_called(r, rule) else ' (not called)'}" for rule in RULES)])
    said = " and ".join(f"`docs/dev/run-reports/014/{name}`" for name in tables)
    parts.append(f"**The sites of run report 014** ({said}), each with the molecules that every one of the ten rules leaves there (`{step.prefix}.introns.tsv`). A site is `drawn`, `candidate`, or `context` as run 014 named it, "
                 "and the offsets are its start and its end less those of the drawn intron. The molecules of every site here are as many as run 014 counted there. \"(not called)\" marks a count under ten, or a site that is not informative. "
                 "The column of molecules has every molecule with a row at the site, whether it counts or not. **No form is named as the copied one.** The table:")
    parts.append(md(header, rows, right_from(3, header)))
    return parts, absent


def known(step):
    k = KNOWN[step.key]
    rows = []
    c = step.conditions
    rows.append([f"The breakdown has all {n(k['rows'])} rows", f"{n(sum(int(step.breakdown[x]['rows']) for x in CLASSES))} rows in `{step.prefix}.breakdown.tsv`, and {n(c['as_now']['rows'])} in the table of conditions",
                 holds((sum(int(step.breakdown[x]["rows"]) for x in CLASSES), int(c["as_now"]["rows"])), (k["rows"], k["rows"]))])
    for rule in ("as_now", BOUNDARY, HELD, "gapless_1"):
        if rule not in k:
            continue
        introns, genes, molecules = k[rule]
        found = (int(c[rule]["introns_called_left"]), int(c[rule]["genes_called_left"]), int(c[rule]["molecule_introns_left"]))
        rows.append([f"`{rule}` leaves {n(introns)} introns of {n(genes)} genes, and {n(molecules)} of {n(k['now'])} molecules at an intron", f"{n(found[0])} introns of {n(found[1])} genes, and {n(found[2])} of {n(c[rule]['molecule_introns'])}",
                     holds((*found, int(c[rule]["molecule_introns"])), (introns, genes, molecules, k["now"]))])
    if "gapless_1" in k:
        same = all(c["gapless_1"][name] == c["junction_held"][name] for name in c["gapless_1"] if name != "condition")
        rows.append(["The line of `gapless_1` is that of `junction_held`", "the same in every column" if same else "not the same", holds(same, True)])
    listed_found = sorted({plain(r) for r in step.intron_breakdown})
    in_gaps = sorted({plain(r) for r in step.intron_gaps})
    assert listed_found == sorted(plain(r) for r in step.listed)
    rows.append([f"The breakdown by intron has the {k['listed']} listed introns and no other, each with the nine classes once, on {k['listed'] * 9} lines, and the table of gaps by intron has the same introns",
                 f"{len(listed_found)} introns on {len(step.intron_breakdown)} lines, and {len(in_gaps)} introns in the table of gaps by intron", holds((len(listed_found), len(step.intron_breakdown), in_gaps), (k["listed"], k["listed"] * 9, listed_found))])
    return md(["The specification says", "The run found", ""], rows)


# ------------------------------------------------------------------ the fragments

DRAW = checkout / "docs/dev/run-specs/014/draw.tsv"
PART_S = checkout / "docs/dev/run-specs/015/introns_of_part_s.tsv"
L = Step("L", "long/aligned", "on the long reads", DRAW)
D = Step("D", "short/aligned", "on the pairs of ISO1, rows of run 010", PART_S)
E = Step("E", "short/aligned.run013", "on the pairs of ISO1, rows of run 013", PART_S)
logs = work / "logs"

# ---- the checks of the inputs
parts = ["Each report against its own `files.sha256` (`provenance/run-logs/check.reports.txt`, and one file for each report beside it):", code(text(logs / "check.reports.txt"))]
parts.append("The report of run 001 has no `files.sha256`. Its `merged_bams.sha256` is a tracked file of the clean checkout, without a change (`provenance/run-logs/check.report001.txt`; an empty status, then the path):")
parts.append(code(text(logs / "check.report001.txt")))
parts.append("The checkout: its commit, the number of changed files, and the checksums and line counts of the two scripts, the list of introns of part S, and the draw (`provenance/run-logs/check.checkout.txt`):")
parts.append(code(text(logs / "check.checkout.txt").replace(str(checkout), "$C")))
parts.append("The two checksums that the job scripts carry are those that `left-on-cluster.tsv` of run report 012 gives for its two records tables, and that of run report 013 for its own (`provenance/run-logs/check.records_sums.txt`):")
parts.append(code(text(logs / "check.records_sums.txt")))
parts.append("**Part L,** three files against the manifests that the specification names (`provenance/run-logs/check.inputs_L.txt`):")
parts.append(code(text(logs / "check.inputs_L.txt")))
rows = [[f"`{r[0]}`", n(r[1]), n(r[2]), n(r[3])] for r in (line.split("\t") for line in text(logs / "check.lines_L.tsv").splitlines())]
parts.append("Their lines, of the file, of the manifest, and of the specification:")
parts.append(md(["File", "Lines of the file", "Of the manifest", "Of the specification"], rows, (1, 2, 3)))
names = {"records": "`bam/transcripts.bam` and the evidence table of run 010, which step C reads", "rows010": "the rows of the genome stage of run 010, which step D reads", "rows013": "the rows of the genome stage of run 013 (`ROWS13`), which step E reads"}
for name, what in names.items():
    result = text(logs / f"part_S.{name}.txt").strip()
    parts.append(f"**Part S, {what}:** the result of the check is `{result}` (`provenance/run-logs/part_S.{name}.txt`):")
    parts.append(code(text(logs / f"check.inputs_S.{name}.txt")))
    lines = [line.split("\t") for line in text(logs / f"check.lines_S.{name}.tsv").splitlines()]
    if lines:
        parts.append("Lines of the file, of the manifest, and of the specification:")
        parts.append(md(["File", "Lines of the file", "Of the manifest", "Of the specification"], [[f"`{r[0]}`", n(r[1]), n(r[2]), n(r[3])] for r in lines], (1, 2, 3)))
S_OK = {name: text(logs / f"part_S.{name}.txt").strip() == "ok" for name in names}
write("checks", parts)

def timed_status(name):
    """The exit status that /usr/bin/time recorded for a command."""
    for line in text(logs / f"{name}.time").splitlines():
        if line.strip().startswith("Exit status: "):
            return line.strip().split(": ")[1]
    return "none"


# ---- what the commands printed


def printed(name, title, files):
    parts = []
    for label, file in files:
        body = text(logs / file) if (logs / file).exists() else ""
        parts.append(f"{label} (`provenance/run-logs/{file}`{'' if body.strip() else ', which is empty'}):")
        if body.strip():
            parts.append(code(body.replace(str(checkout), "$C")))
    write(name, parts)


printed("A_printed", "A", [("The records step printed, on standard error", "A.records.txt"), ("The checksum of the first fourteen columns of `long/records.tsv`", "A.first_fourteen.sha256"), ("After the test of that checksum the job wrote", "A.first_fourteen.txt")])
printed("B_printed", "B", [("The comparison printed, on standard error", "B.compare.txt"), ("**Every line that `same_as_run_012.py` printed,** on standard output", "B.same.out.txt"), ("and on standard error", "B.same.txt")])
printed("C_printed", "C", [("The records step printed, on standard error", "C.records.txt"), ("The checksum of the first fourteen columns of `short/records.tsv`", "C.first_fourteen.sha256"), ("After the test of that checksum the job wrote", "C.first_fourteen.txt")])
printed("D_printed", "D", [("The comparison printed, on standard error", "D.compare.txt"), ("**Every line that `same_as_run_012.py` printed,** on standard output", "D.same.out.txt"), ("and on standard error", "D.same.txt")])
printed("E_printed", "E", [("The comparison printed, on standard error", "E.compare.txt"), ("**Every line that the second command, `same_as_run_012.py --before`, printed,** on standard output", "E.same.out.txt"), ("and on standard error", "E.same.txt")])
printed("E_third_printed", "E", [("**Every line that the third command, `same_as_run_012.py --gapless-as`, printed,** on standard output", "E.gapless_as.out.txt"), ("and on standard error", "E.gapless_as.txt")])

# ---- the third command of step E
third_out = text(logs / "E.gapless_as.out.txt") if (logs / "E.gapless_as.out.txt").exists() else ""
third_err = text(logs / "E.gapless_as.txt") if (logs / "E.gapless_as.txt").exists() else ""
unavailable = logs / "E.gapless_as.unavailable.txt"
if unavailable.exists():
    THIRD = "unavailable"
    parts = [f"**D/E comparison unavailable.** {text(unavailable).strip()} {RAN}\n"]
elif third_out.startswith("holds: ") and not third_err.strip() and timed_status("E.gapless_as") == "0":
    THIRD = "holds"
    parts = [f"**The prediction holds.** The specification gives it as inferred and not known: each `gapless_K` leaves the same rows that count, molecules, introns, and genes in steps D and E, and loses in step E as many more molecules as count now more. "
             f"The command ended with status 0 and printed the one line above. The table of step E beside step D, at the end of this section, has the numbers. {RAN}\n"]
else:
    THIRD = "stopped"
    parts = [f"**The third command stopped.** Its message is above. The tables of step E stand, and what the second command printed is apart from this, above. **The difference between steps D and E is unresolved,** and this report does not explain it. {RAN}\n"]
write("third", parts)

# ---- known beforehand
write("L_known", ["**Known beforehand, part L.** The script of the specification checks these and more, and its lines are above. The numbers that the specification gives, set beside the tables:", known(L)])
write("D_known", ["**Known beforehand, step D.** The numbers that the specification gives, set beside the tables:", known(D)])
parts = ["**Known beforehand, step E.** The numbers that the specification gives, set beside the tables:", known(E)]
more = int(E.conditions["as_now"]["molecule_introns"]) - int(D.conditions["as_now"]["molecule_introns"])
parts.append(f"`as_now` has {n(more)} more molecules at an intron in step E than in step D; the specification says 22: {holds(more, 22)}. {RAN}\n")
write("E_known", parts)

# ---- the results of each step
write("L_rules", rules(L))
write("D_rules", rules(D))
write("E_rules", rules(E))
write("L_beyond", beyond(L))
write("E_beyond", beyond(E))
write("L_breakdown", breakdown(L))
write("E_breakdown", breakdown(E))
write("L_gaps", gaps(L))
write("E_gaps", gaps(E))
write("L_listed", listed(L))
write("E_listed", listed(E))
targeted = {r["long_table_line"] for r in L.listed if r["selection"] == "targeted"}
parts, absent_L = sites(L, ["long/inspect.sites.tsv"], targeted)
write("L_sites", parts)
parts, absent_E = sites(E, ["short/inspect.sites.tsv", "short/joint.sites.tsv"], {r["long_table_line"] for r in E.listed})
write("E_sites", parts)
assert not absent_L and not absent_E, (absent_L, absent_E)

# ---- step E beside step D
header = ["Rule", "Rows that count, left: D", "E", "E less D", "Molecules at an intron, left: D", "E", "E less D", "Molecules lost from `as_now` of the step: D", "E", "E less D",
          "Introns called, left: D", "E", "E less D", "Introns lost: D", "E", "E less D", "Genes called, left: D", "E", "E less D"]
rows = []
for rule in RULES:
    d, e = D.conditions[rule], E.conditions[rule]
    row = [f"`{rule}`"]
    for column in ("counting_rows_left", "molecule_introns_left", "molecule_introns_lost", "introns_called_left", "introns_called_lost", "genes_called_left"):
        row += [n(d[column]), n(e[column]), f"{int(e[column]) - int(d[column]):+,}"]
    rows.append(row)
parts = ["**Step E less step D, for each of the ten rules.** The two steps have two baselines: `as_now` of step D is the rows of run 010, and `as_now` of step E is the rows of run 013. "
         "**\"Left\" is a count that the rule leaves, and it is set beside the same count of the other step. \"Lost\" is a loss from the `as_now` of the same step,** so a difference in what is lost can come from the baseline alone:"]
parts.append(md(header, rows, right_from(1, header)))
changed = [r for r in RULES if any(D.conditions[r][c] != E.conditions[r][c] for c in ("counting_rows_left", "molecule_introns_left", "introns_called_left", "genes_called_left"))]
lost_more = {r: int(E.conditions[r]["molecule_introns_lost"]) - int(D.conditions[r]["molecule_introns_lost"]) for r in RULES}
parts.append("In what is left, the two steps differ under " + (", ".join(f"`{r}`" for r in changed) if changed else "no rule") + ", and under no other of the ten. "
             "In molecules lost, step E less step D is " + ", ".join(f"{v:+,} under `{r}`" for r, v in lost_more.items()) + f". {RAN}\n")
same_calls = all(D.is_called(d, rule) == E.is_called(e, rule) for d, e in zip(D.introns, E.introns) for rule in RULES)
same_order = [plain(r) for r in D.introns] == [plain(r) for r in E.introns]
differ = [(d, e) for d, e in zip(D.introns, E.introns) if any(D.left(d, rule) != E.left(e, rule) for rule in RULES)]
parts.append(f"The two tables of introns have the same {n(len(D.introns))} introns in the same order: {'yes' if same_order else 'no'}. Every intron has the same call under each of the ten rules in both steps: {'yes' if same_calls else '**no**'}. "
             f"{plural(len(differ), 'intron')} {'has' if len(differ) == 1 else 'have'} another count of molecules under one of the ten rules: {RAN}\n")
if differ:
    header = ["Gene", "Contig", "Intron start", "Intron end", "Rule", "Molecules left in step D", "In step E"]
    rows = [[f"`{d['gene_id']}`", f"`{d['contig']}`", n(d["intron_start"]), n(d["intron_end"]), f"`{rule}`", n(D.left(d, rule)), n(E.left(e, rule))] for d, e in differ for rule in RULES if D.left(d, rule) != E.left(e, rule)]
    parts.append(md(header, rows, (2, 3, 5, 6)))
write("E_less_D", parts)

# ---- resources
STEPS = [("A", "A.samtools_view", "`samtools view` of `TX_BAM`"), ("A", "A.records", "`aligned_at_junction.py records`, part L"), ("B", "B.compare", "`aligned_at_junction.py compare`, part L"), ("B", "B.same", "`same_as_run_012.py`, part L"),
         ("C", "C.samtools_view", "`samtools view` of `bam/transcripts.bam` of run 010"), ("C", "C.records", "`aligned_at_junction.py records`, part S"),
         ("D", "D.compare", "`aligned_at_junction.py compare`, rows of run 010"), ("D", "D.same", "`same_as_run_012.py`, step D"),
         ("E", "E.compare", "`aligned_at_junction.py compare`, rows of run 013"), ("E", "E.same", "`same_as_run_012.py --before`, step E"), ("E", "E.gapless_as", "`same_as_run_012.py --gapless-as`, step E")]


def timed(name):
    values = {}
    for line in text(logs / f"{name}.time").splitlines():
        key, _, value = line.strip().rpartition(": ")
        values[key] = value
    clock = values["Elapsed (wall clock) time (h:mm:ss or m:ss)"].split(":")
    seconds = sum(float(v) * 60 ** i for i, v in enumerate(reversed(clock)))
    return seconds, int(values["Maximum resident set size (kbytes)"]), values["Exit status"]


rows = []
for step, name, what in STEPS:
    if not (logs / f"{name}.time").exists():
        rows.append([step, what, "not run", "", "", "", ""])
        continue
    seconds, kb, status = timed(name)
    rows.append([step, what, f"{seconds:.2f}", n(kb), f"{kb / 1024 / 1024:.2f}", status, f"`provenance/time/{name}.time`"])
parts = ["Wall time and maximum resident set size of every `samtools` and `python` command, each under `/usr/bin/time -v`:"]
parts.append(md(["Step", "Command", "Wall time, seconds", "Maximum resident set size, kB", "The same in GiB", "Exit status", "Record"], rows, (2, 3, 4, 5)))
by_step = defaultdict(lambda: [0.0, 0])
for step, name, _what in STEPS:
    if (logs / f"{name}.time").exists():
        seconds, kb, _status = timed(name)
        by_step[step][0] = max(by_step[step][0], seconds) if name.endswith("samtools_view") or name.endswith(".records") else by_step[step][0] + seconds
        by_step[step][1] = max(by_step[step][1], kb)
parts.append("By step. The two commands of a pipe run at the same time, so a step with a pipe has the longer of the two as its time, and the peak is that of the one command with the highest:")
parts.append(md(["Step", "Wall time, seconds", "Peak memory, GiB"], [[step, f"{v[0]:.1f}", f"{v[1] / 1024 / 1024:.2f}"] for step, v in sorted(by_step.items())], (1, 2)))
sizes = {}
for letter in "LCDE":
    path = logs / f"sizes_and_lines.{letter}.tsv"
    if path.exists():
        for r in table(path):
            sizes[r["path"]] = r
rows = []
for name in ("long/records.tsv", "short/records.tsv"):
    r = sizes[str(work / name)]
    rows.append([f"`{name}`", n(r["bytes"]), n(r["lines"]), f"`{r['sha256']}`"])
parts.append("**The two records tables,** which stay on scratch. Each has a header and one line for a row of its evidence table:")
parts.append(md(["Table", "Bytes", "Lines", "SHA-256"], rows, (1, 2)))
rows = []
for step in (L, D, E):
    for end in ("introns.tsv", "junctions.tsv"):
        r = sizes[str(work / f"{step.prefix}.{end}")]
        rows.append([f"`{step.prefix}.{end}`", n(r["bytes"]), n(r["lines"]), "under 5 MB: in the folder" if int(r["bytes"]) < 5_000_000 else "not under 5 MB: stays on scratch"])
parts.append("The tables of introns and of junctions, which go into the folder if they are under 5 MB (taken here as 5,000,000 bytes):")
parts.append(md(["Table", "Bytes", "Lines", ""], rows, (1, 2)))
write("times", parts)

# ---- anything surprising, first


def said_lines(*files):
    lines = [line for file in files for line in text(logs / file).splitlines() if line.strip()]
    return sum(line.startswith("holds: ") for line in lines), sum(line.startswith("not compared: ") for line in lines), len(lines)


held_lines, not_compared, all_lines = said_lines("B.same.out.txt", "D.same.out.txt", "E.same.out.txt", "E.gapless_as.out.txt")
errors = sum(len(text(logs / file).strip()) for file in ("B.same.txt", "D.same.txt", "E.same.txt", "E.gapless_as.txt"))
assert held_lines + not_compared == all_lines and errors == 0 and THIRD == "holds"
parts = [f"**Nothing stopped, and every statement that the specification says is known beforehand holds,** in steps B, D, and E. `same_as_run_012.py` ran four times and printed {all_lines} lines: {held_lines} begin with `holds` and {not_compared} "
         f"with `not compared` (the report of run 013 has no intron table, as the specification says). It printed nothing on standard error. **The prediction for steps D and E, which the specification gives as inferred and not known, holds too.** {RAN}\n"]
parts.append(f"**What the specification could not say beforehand is what `gapless_K` above 1 costs on real reads** (\"For `gapless_K` above 1 I have no number to offer\"). Each sample within itself. {READ} (the specification)\n")
bullets = []
for step, name in ((L, "On the long reads"), (E, "On the pairs of ISO1, rows of run 013 (step E)")):
    c = step.conditions
    g5, held, g1, g3, now = c["gapless_5"], c[HELD], c["gapless_1"], c["gapless_3"], c["as_now"]
    chain = ["gapless_1", *(f"gapless_{k}" for k in KS[1:])]
    steps = {(a, b): int(c[a]["molecule_introns_left"]) - int(c[b]["molecule_introns_left"]) for a, b in zip(chain, chain[1:])}
    largest = max(steps, key=steps.get)
    row, most, total = step.most_taken
    bullets.append(f"- **{name},** `gapless_5` leaves {n(g5['introns_called_left'])} of {n(now['introns_called'])} called introns, {n(g5['genes_called_left'])} of {n(now['genes_called'])} genes, and {n(g5['molecule_introns_left'])} of "
                 f"{n(now['molecule_introns'])} pairs of a molecule and an intron. `{HELD}`, the condition of run 012 to set beside it, leaves {n(held['introns_called_left'])} introns, {n(held['genes_called_left'])} genes, and "
                 f"{n(held['molecule_introns_left'])} pairs. {plural(len(step.last_call_lost('gapless_5')), 'gene')} lose their last call under `gapless_5`, and {n(len(step.last_call_lost(HELD)))} under `{HELD}`. "
                 f"From `gapless_1` to `gapless_3` the pairs go from {n(g1['molecule_introns_left'])} to {n(g3['molecule_introns_left'])} and the called introns from {n(g1['introns_called_left'])} to {n(g3['introns_called_left'])}"
                 + (", which is the largest step in pairs between two K that follow each other" if largest == ("gapless_1", "gapless_3") else f"; the largest step in pairs between two K that follow each other is from `{largest[0]}` to `{largest[1]}`")
                 + f". Of the {n(total)} pairs that `gapless_5` leaves fewer than `{HELD}`, "
                 + (f"**{n(most)} ({pct(most, total)}) are at one intron,** " if most > total / 2 else f"the intron with the most has {n(most)} ({pct(most, total)}): ")
                 + f"`{row['gene_id']}` at `{row['contig']}` {n(row['intron_start'])} to {n(row['intron_end'])}. {RAN}")
parts.append("\n".join(bullets) + "\n")
flank = [r for r in L.listed if r["long_table_line"] in FIRST]
said = []
for line in flank:
    r = L.intron_of(line)
    by = {x["class"]: int(x["molecules"]) for x in of_listed(L, line, L.intron_breakdown)}
    two = [x for x in of_listed(L, line, L.intron_gaps) if x["class"] in GAP_CLASSES and x["counts"] == "yes"]
    total = sum(int(x["rows"]) for x in two)
    top = max(two, key=lambda x: int(x["rows"]))
    kind = {"D": "a deletion", "I": "an insertion", "N": "a skip"}[top["ends_with"]]
    said.append(f"at line {line['long_table_line']} (`{line['gene_id']}`), {n(by['inadequate_flank'])} of the {n(L.left(r, 'as_now'))} molecules that count are `inadequate_flank` and none is `gapless`; `gapless_1` leaves {n(L.left(r, 'gapless_1'))} "
                f"and `gapless_3` leaves {n(L.left(r, 'gapless_3'))}; {n(top['rows'])} of the {n(total)} rows that count of that class have, on the {top['side']} of the junction on the transcript, {kind} of {top['length']} "
                f"after a run of {nearest(top)} aligned {'base' if nearest(top) == '1' else 'bases'}")
parts.append("**Lines 648 and 693, the two of the stratum `flank` that the review asked this for** (long reads, classes for a K of 5): " + "; ".join(said) + f". The run does not say where such a gap comes from. {RAN}\n")
write("surprising", parts)

# ---- in short, for the first section
parts = []
for step, name in ((L, "Part L, the long reads"), (E, "Step E, the pairs of ISO1 on the rows of run 013, which is the main result for the pairs")):
    c = step.conditions
    header = ["Rule", "Molecules at an intron left", "Lost", "Introns called", "Genes called", "Genes that lose their last call"]
    rows = [[f"`{rule}`", n(c[rule]["molecule_introns_left"]), f"{n(c[rule]['molecule_introns_lost'])} ({pct(c[rule]['molecule_introns_lost'], c[rule]['molecule_introns'])})", n(c[rule]["introns_called_left"]), n(c[rule]["genes_called_left"]),
             n(len(step.last_call_lost(rule)))] for rule in RULES]
    parts.append(f"**{name}** (`{step.prefix}.conditions.tsv` and `.genes.tsv`):")
    parts.append(md(header, rows, right_from(1, header)))
write("short", parts)
print(f"tables written to {out}", file=sys.stderr)
