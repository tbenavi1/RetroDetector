#!/usr/bin/env python3
"""Run 016: the tables and counted statements of the report, as Markdown fragments.

    report_tables.py WORK_DIR CHECKOUT OUT_DIR

Written by the HPC agent. It reads the two tables of lost molecules and of breaks that the jobs
wrote under WORK_DIR, their logs, the draw, the list of introns of part S, and the sites of run
report 014 from the checkout, and nothing else. It reads no records table, so it sees no read
name. It looks no gene up: a gene is the name that the tables give it. It names no boundary: a
break is given as the table gives it, by side, by what ends the run, by length, and by run.
Every number of the report comes from here. A caption that ends in a colon is labelled [ran].

How it counts, as the specification says: each pair of rules apart and each sample apart, an
intron once, the share of an intron as with_top over lost, an intron without a lost molecule in
no class, an intron that the rule to start from does not call as "no line", and the tied introns
apart wherever top breaks are tallied.

The numbers that the specification says are known beforehand are written here as the
specification gives them (KNOWN), to be set beside what the run found.
"""

from __future__ import annotations

import csv
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

work, checkout, out = (Path(p) for p in sys.argv[1:4])
work, checkout = work.resolve(), checkout.resolve()
out.mkdir(parents=True, exist_ok=True)
REP = checkout / "docs/dev/run-reports"
RAN = "**[ran]**"
READ = "**[read]**"
PREFIX = "Dmel_"
WHERE = ("gene_id", "contig", "intron_start", "intron_end")
THREE, FIVE, NOMINATED = "gapless_1:gapless_3", "gapless_1:gapless_5", "aligned_5_and_boundary_aligned:gapless_5"
PAIRS = (THREE, FIVE, NOMINATED)
CLASSES = ("90_or_more", "50_to_90", "under_50")
CLASS_SAID = {"90_or_more": "90% or more", "50_to_90": "50% to under 90%", "under_50": "under 50%"}
BREAK = ("side", "ends_with", "length", "run")
TOP = ("top_side", "top_ends_with", "top_length", "top_run")
MOST_BREAKS = 12  # the breaks of a line are shown whole up to this many, and the ones with the most molecules above it

# pair -> (introns called under the first, lose the call, molecules lost, at introns that lose the call, at introns that keep it, keep the call and lose no molecule)
KNOWN = {
    "L": {THREE: (307, 78, 9301, 8002, 1299, 103), FIVE: (307, 100, 14695, 11162, 3533, 49), NOMINATED: (308, 101, 14028, 11281, 2747, 45), "either_loses": 109, "both_lose": 92, "either_calls": 316},
    "S": {THREE: (173, 5, 8616, 469, 8147, 158), FIVE: (173, 11, 9477, 9225, 252, 155), NOMINATED: (173, 11, 9208, 8983, 225, 154), "either_loses": 16, "both_lose": 6, "either_calls": 178},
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


def said_pair(pair):
    start, end = pair.split(":")
    return f"`{start}` to `{end}`"


def said_break(side, kind, length, run):
    """A break as the table gives it, in words. It names no boundary."""
    what = {"I": "an insertion", "D": "a deletion", "N": "a skip"}[kind]
    if side == "junction":
        return f"{what} of {length} between the two bases at the junction"
    return f"{what} of {length} on the {side}, after a run of {run}"


class Step:
    """The two tables of one step: long/aligned (step A) or short/aligned.run013 (step B)."""

    def __init__(self, key, letter, prefix, sample):
        self.key, self.letter, self.prefix, self.sample = key, letter, prefix, sample
        path = str(work / prefix)
        self.lost = table(path + ".lost.tsv")
        self.breaks = table(path + ".lost_breaks.tsv")
        self.summary = json.loads(text(path + ".summary.json"))
        assert tuple(self.summary["lost"]) == PAIRS
        self.of_pair = {pair: [r for r in self.lost if f"{r['from']}:{r['to']}" == pair] for pair in PAIRS}
        assert sum(len(v) for v in self.of_pair.values()) == len(self.lost)
        self.line = {(pair, plain(r)): r for pair, rows in self.of_pair.items() for r in rows}
        self.breaks_of = defaultdict(list)
        for b in self.breaks:
            self.breaks_of[(f"{b['from']}:{b['to']}", plain(b))].append(b)

    def loses(self, pair):
        return [r for r in self.of_pair[pair] if r["called_to"] == "no"]

    def keeps(self, pair):
        return [r for r in self.of_pair[pair] if r["called_to"] == "yes"]


LINE_HEAD = ["Gene", "Contig", "Intron start", "Intron end", "Molecules under the first rule", "Under the second", "Lost", "Called under the second", "Breaks", "Top break: side", "Ends with", "Length", "Run", "Tied",
             "With the top break alone", "With it and another", "Without it", "With it", "Share", "Class"]


def line_cells(r):
    return [f"`{r['gene_id']}`", f"`{r['contig']}`", n(r["intron_start"]), n(r["intron_end"]), n(r["supporting_from"]), n(r["supporting_to"]), n(r["lost"]), r["called_to"], r["breaks"],
            *(f"`{r[c]}`" if c in ("top_side", "top_ends_with") else r[c] for c in TOP), r["tied"], n(r["only_top"]), n(r["top_and_others"]), n(r["without_top"]),
            f"{n(r['with_top'])} of {n(r['lost'])}", r["share_with_top"], f"`{r['share_class']}`"]


def lines_table(rows):
    return md(LINE_HEAD, [line_cells(r) for r in rows], (2, 3, 4, 5, 6, 8, 11, 12, 13, 14, 15, 16, 17, 18))


def breaks_table(step, pair, r, most=MOST_BREAKS):
    """The breaks of one line, the ones with the most molecules first."""
    found = sorted(step.breaks_of[(pair, plain(r))], key=lambda b: (-int(b["molecules"]), b["side"], b["ends_with"], int(b["length"]), int(b["run"])))
    assert len(found) == int(r["breaks"])
    header = ["Side", "Ends with", "Length", "Run", "Lost molecules with it", "Of the lost", "With it and no other", "Rows with it"]
    rows = [[f"`{b['side']}`", f"`{b['ends_with']}`", b["length"], b["run"], n(b["molecules"]), pct(b["molecules"], r["lost"]), n(b["molecules_with_only_it"]), n(b["rows"])] for b in found]
    parts = [md(header, rows[:most], right_from(2, header))]
    if len(rows) > most:
        parts.append(f"The table shows the {most} breaks with the most molecules, of {len(rows)}. All are in `{step.prefix}.lost_breaks.tsv`. {RAN}\n")
    return parts


def classes_sentence(rows):
    """The introns of a group by the class of their share, the tied ones apart, and those without a lost molecule apart."""
    by = Counter(r["share_class"] for r in rows)
    tied = Counter(r["share_class"] for r in rows if int(r["tied"]) > 1)
    assert set(by) <= {*CLASSES, "no_loss"} and not tied["no_loss"]
    said = []
    for name in CLASSES:
        said.append(f"{n(by[name])} with the top break on {CLASS_SAID[name]} of the lost molecules" + (f" ({n(tied[name])} of them tied)" if tied[name] else ""))
    return by, tied, said


def tallies(step, rows, what):
    """The top breaks of introns with 90% or more and no tie, by side, by what ends the run, by length, and by run. An intron once."""
    parts = []
    if not rows:
        return parts
    total = len(rows)
    parts.append(f"**The top breaks of those {plural(total, 'intron')}** ({what}, with the top break on 90% or more of the lost molecules, and no tie), an intron once. `left` and `right` are on the transcript, "
                 "and `junction` is read bases inserted between the two bases that meet at the junction. A length is in reference bases for a deletion or a skip and in read bases for an insertion, "
                 "and a run is the aligned transcript bases between the junction and the break:")
    by_side = Counter(r["top_side"] for r in rows)
    by_kind = Counter(r["top_ends_with"] for r in rows)
    by_length = Counter(int(r["top_length"]) for r in rows)
    by_run = Counter(int(r["top_run"]) for r in rows)
    width = max(len(by_side), len(by_kind), len(by_length), len(by_run))
    columns = []
    for title, counter, key in (("Side", by_side, lambda k: ("junction", "left", "right").index(k)), ("Ends with", by_kind, lambda k: "IDN".index(k)), ("Length", by_length, lambda k: k), ("Run", by_run, lambda k: k)):
        cells = [(f"`{k}`" if isinstance(k, str) else str(k), n(counter[k])) for k in sorted(counter, key=key)]
        columns.append(cells + [("", "")] * (width - len(cells)))
    header = ["Side", "Introns", "Ends with", "Introns", "Length", "Introns", "Run", "Introns"]
    rows_md = [[cell for column in columns for cell in column[i]] for i in range(width)]
    parts.append(md(header, rows_md, (1, 3, 4, 5, 6, 7)))
    both = Counter((r["top_side"], r["top_ends_with"], int(r["top_length"]), int(r["top_run"])) for r in rows)
    common = sorted(both.items(), key=lambda kv: (-kv[1], kv[0]))[:5]
    parts.append("The four columns are four tallies of the same introns, and a line of the table is no break. The breaks that are the top break of the most introns: "
                 + "; ".join(f"{said_break(*k)}, at {plural(v, 'intron')}" for k, v in common) + f". {RAN}\n")
    return parts


def ties(step, pair, rows):
    """Every break that ties, for the tied introns of a group."""
    tied = [r for r in rows if int(r["tied"]) > 1]
    if not tied:
        return [f"No intron of these has a tie. {RAN}\n"]
    header = ["Gene", "Contig", "Intron start", "Intron end", "Lost", "Class", "Tied", "Side", "Ends with", "Length", "Run", "Lost molecules with it", "With it and no other"]
    lines = []
    for r in tied:
        found = step.breaks_of[(pair, plain(r))]
        most = max(int(b["molecules"]) for b in found)
        tying = sorted((b for b in found if int(b["molecules"]) == most), key=lambda b: (("junction", "left", "right").index(b["side"]), b["ends_with"], int(b["length"]), int(b["run"])))
        assert len(tying) == int(r["tied"]) and most == int(r["with_top"])
        for b in tying:
            lines.append([f"`{r['gene_id']}`", f"`{r['contig']}`", n(r["intron_start"]), n(r["intron_end"]), n(r["lost"]), f"`{r['share_class']}`", r["tied"], f"`{b['side']}`", f"`{b['ends_with']}`", b["length"], b["run"],
                          n(b["molecules"]), n(b["molecules_with_only_it"])])
    parts = [f"**The {plural(len(tied), 'tied intron')}, apart,** with every break that ties (`{step.prefix}.lost_breaks.tsv`). The share of such an intron is that of each of these breaks, and the line names only the first of them. "
             "A molecule with two breaks is on two lines, so the lines of an intron are not added:"]
    parts.append(md(header, lines, (2, 3, 4, 6, 9, 10, 11, 12)))
    return parts


def examples(step, pair):
    """The examples as the check prints them, each with its line of the table."""
    printed = [line for line in text(logs / f"{step.letter}.adds_up.out.txt").splitlines() if line.startswith(f"example: {pair}, ")]
    rows = []
    for line in printed:
        said, where = line[len(f"example: {pair}, "):].split(": ")[0:2]
        gene, contig, start, end = where.split(" ")
        r = step.line[(pair, plain({"gene_id": gene, "contig": contig, "intron_start": start, "intron_end": end}))]
        assert line.endswith(f"{r['lost']} of {r['supporting_from']} lost, {r['with_top']} with the top break ({r['share_with_top']}), which is {' '.join(r[c] for c in TOP)}, tied {r['tied']}")
        rows.append([said, *line_cells(r)])
    # the choice is that of the check: made here again, it is the same
    gone = step.loses(pair)
    key = lambda r: (r["gene_id"], r["contig"], int(r["intron_start"]), int(r["intron_end"]))
    most = sorted(gone, key=lambda r: (-int(r["lost"]), key(r)))[:5]
    lowest = sorted((r for r in gone if r not in most), key=lambda r: (Fraction(int(r["with_top"]), int(r["lost"])), key(r)))[:5]
    assert [plain(r) for r in most + lowest] == [plain({"gene_id": c[1].strip("`"), "contig": c[2].strip("`"), "intron_start": c[3].replace(",", ""), "intron_end": c[4].replace(",", "")}) for c in rows]
    parts = [f"**{plural(len(rows), 'example')}, as the check prints them** on its lines that begin with `example: {pair}`: the five with the most molecules lost, and then, of the others, up to five with the lowest share by the counts. "
             f"Their lines of `{step.prefix}.lost.tsv`:"]
    header = ["Chosen as", *LINE_HEAD]
    parts.append(md(header, rows, (3, 4, 5, 6, 7, 9, 12, 13, 14, 15, 16, 17, 18, 19)))
    return parts


def pair_block(step, pair, title):
    start, end = pair.split(":")
    gone, kept = step.loses(pair), step.keeps(pair)
    parts = [f"#### {title}: {said_pair(pair)}\n"]
    # the introns that lose the call
    by, tied, said = classes_sentence(gone)
    assert not by["no_loss"]
    parts.append(f"**{plural(len(gone), 'intron')} of the {n(len(step.of_pair[pair]))} that `{start}` calls lose the call under `{end}`,** with {n(sum(int(r['lost']) for r in gone))} molecules lost at them. "
                 f"By the share of the lost molecules that have the top break (`with_top` over `lost`), an intron once: " + "; ".join(said) + f". {RAN}\n")
    clear = [r for r in gone if r["share_class"] == "90_or_more" and int(r["tied"]) == 1]
    parts += tallies(step, clear, "that lose the call")
    parts += alike_block(step, pair)
    parts += ties(step, pair, gone)
    if gone:
        parts += examples(step, pair)
    # the introns that keep the call
    by, tied, said = classes_sentence(kept)
    parts.append(f"**As context, the {plural(len(kept), 'intron')} that keep the call:** {n(by['no_loss'])} lose no molecule and have no share (`no_loss`), and are in no class. Of the other {n(len(kept) - by['no_loss'])}, "
                 f"which lose {n(sum(int(r['lost']) for r in kept))} molecules together: " + "; ".join(said) + f". {RAN}\n")
    kept_tied = [r for r in kept if int(r["tied"]) > 1]
    if kept_tied:
        parts.append(f"The breaks of the {plural(len(kept_tied), 'tied intron')} among them are in `{step.prefix}.lost_breaks.tsv`. No top break is tallied by kind for the introns that keep the call, so they are not listed here. {RAN}\n")
    half = [r for r in kept if 2 * int(r["lost"]) >= int(r["supporting_from"]) and int(r["lost"]) > 0]
    half.sort(key=lambda r: (-int(r["lost"]), r["gene_id"], r["contig"], int(r["intron_start"]), int(r["intron_end"])))
    if half:
        parts.append(f"**{plural(len(half), 'intron')} {'loses' if len(half) == 1 else 'lose'} half of {'its' if len(half) == 1 else 'their'} molecules or more and {'stays' if len(half) == 1 else 'stay'} called** (`lost` is half of the support under `{start}` or more), a line for each:")
        parts.append(lines_table(half))
    else:
        parts.append(f"No intron loses half of its molecules or more and stays called. {RAN}\n")
    return parts


def alike(step, pair):
    """The introns that lose the call whose lines are the same in every column but the gene and the position."""
    groups = defaultdict(list)
    for r in step.loses(pair):
        groups[tuple(v for k, v in r.items() if k not in ("gene_id", "intron_start", "intron_end"))].append(r)
    return sorted((g for g in groups.values() if len(g) > 1), key=lambda g: -len(g))


def same_top(step, pair):
    """Of the introns that lose the call with 90% or more and no tie: the top break of the most introns, and those introns."""
    clear = [r for r in step.loses(pair) if r["share_class"] == "90_or_more" and int(r["tied"]) == 1]
    by = defaultdict(list)
    for r in clear:
        by[tuple(r[c] for c in TOP)].append(r)
    top = max(by, key=lambda k: (len(by[k]), k)) if by else None
    return top, by.get(top, []), clear


def alike_block(step, pair):
    """The introns that lose the call and have one and the same line. Nothing where there is no such group."""
    parts = []
    groups = alike(step, pair)
    if not groups:
        return parts
    top, with_it, clear = same_top(step, pair)
    header = ["Introns with one and the same line", "Genes", "Contig", "First intron start", "Last intron end", "Molecules under the first rule", "Lost", "Top break", "With it", "Class"]
    rows = [[n(len(g)), n(len({r["gene_id"] for r in g})), f"`{g[0]['contig']}`", n(min(int(r["intron_start"]) for r in g)), n(max(int(r["intron_end"]) for r in g)), n(g[0]["supporting_from"]), n(g[0]["lost"]),
             said_break(*(g[0][c] for c in TOP)), n(g[0]["with_top"]), f"`{g[0]['share_class']}`"] for g in groups]
    parts.append(f"**Introns with one and the same line, {said_pair(pair)}.** {plural(sum(len(g) for g in groups), 'intron')} that lose the call have a line that is the same as that of another in every column but the gene and the position, "
                 f"in {plural(len(groups), 'group')}. An intron is counted once in every tally of this report. The tables have no name of a molecule, so they do not say whether the introns of a group have the same molecules:")
    parts.append(md(header, rows, (0, 1, 3, 4, 5, 6, 8)))
    if len(with_it) > 1:
        contigs = Counter(r["contig"] for r in with_it)
        where = "; ".join(f"{n(v)} on `{k}`, between {n(min(int(r['intron_start']) for r in with_it if r['contig'] == k))} and {n(max(int(r['intron_end']) for r in with_it if r['contig'] == k))}" for k, v in contigs.most_common())
        parts.append(f"The top break of the most introns, {said_break(*top)}, is the top break of {n(len(with_it))} of the {n(len(clear))} introns with 90% or more and no tie. "
                     f"They are introns of {plural(len({r['gene_id'] for r in with_it}), 'gene')}: {where}. {RAN}\n")
    return parts


def known(step):
    """The nine lines that begin with counted, beside the table of the specification."""
    k = KNOWN[step.key]
    header = ["Pair of rules", "", "Introns called under the first", "Lose the call", "Molecules lost", "At introns that lose the call", "At introns that keep it", "Keep the call and lose no molecule", ""]
    rows = []
    for pair in PAIRS:
        gone, kept = step.loses(pair), step.keeps(pair)
        found = (len(step.of_pair[pair]), len(gone), sum(int(r["lost"]) for r in step.of_pair[pair]), sum(int(r["lost"]) for r in gone), sum(int(r["lost"]) for r in kept), sum(r["share_class"] == "no_loss" for r in kept))
        rows.append([said_pair(pair), "the specification", *(n(v) for v in k[pair]), ""])
        rows.append(["", "this run", *(n(v) for v in found), holds(found, k[pair])])
    parts = [md(header, rows, (2, 3, 4, 5, 6, 7))]
    lose2, lose3 = {plain(r) for r in step.loses(FIVE)}, {plain(r) for r in step.loses(NOMINATED)}
    call2, call3 = {plain(r) for r in step.of_pair[FIVE]}, {plain(r) for r in step.of_pair[NOMINATED]}
    found = (len(lose2 | lose3), len(lose2 & lose3), len(call2 | call3))
    parts.append(f"The introns that lose the call at a flank of five under one or the other rule to start from are {n(found[0])}, and {n(found[1])} of them under both. The introns that either rule calls are {n(found[2])}. "
                 f"The specification says {n(k['either_loses'])}, {n(k['both_lose'])}, and {n(k['either_calls'])}: {holds(found, (k['either_loses'], k['both_lose'], k['either_calls']))}. {RAN}\n")
    return parts


def named_line(step, pair, where, breaks=True, most=MOST_BREAKS):
    """The line of an intron under a pair of rules, with its breaks, or the statement that it has none."""
    r = step.line.get((pair, where))
    start = pair.split(":")[0]
    if r is None:
        return [f"- {said_pair(pair)}: **no line.** `{start}` does not call this intron. {RAN}\n"]
    parts = [f"- {said_pair(pair)}:"]
    parts.append(lines_table([r]))
    if breaks and int(r["lost"]):
        parts.append(f"Its {plural(r['breaks'], 'break')} (`{step.prefix}.lost_breaks.tsv`). A molecule with two breaks is on two lines, and the lines are not added:")
        parts += breaks_table(step, pair, r, most)
    return parts


# ------------------------------------------------------------------ the fragments

logs = work / "logs"
L = Step("L", "A", "long/aligned", "the long reads")
S_OK = text(logs / "part_S.inputs.txt").strip() == "ok"
S = Step("S", "B", "short/aligned.run013", "the pairs of ISO1, rows of run 013")
DRAW = table(checkout / "docs/dev/run-specs/014/draw.tsv")
PART_S = table(checkout / "docs/dev/run-specs/015/introns_of_part_s.tsv")

# ---- the checks of the inputs
parts = ["Each report against its own `files.sha256` (`provenance/run-logs/check.reports.txt`, and one file for each report beside it):", code(text(logs / "check.reports.txt"))]
parts.append("The checkout: its commit, the number of changed files, and the checksums and line counts of the two scripts, the draw, and the list of introns of part S (`provenance/run-logs/check.checkout.txt`):")
parts.append(code(text(logs / "check.checkout.txt").replace(str(checkout), "$C")))
for name, what in (("L", "**Part L,** the records table of run 015 and the rows of run 009"), ("S", "**Part S,** the records table of run 015 and the rows of run 013")):
    parts.append(f"{what}, against the manifests that the specification names (`provenance/run-logs/check.inputs_{name}.txt`):")
    parts.append(code(text(logs / f"check.inputs_{name}.txt")))
    rows = [[f"`{r[0]}`", n(r[1]), n(r[2]), n(r[3])] for r in (line.split("\t") for line in text(logs / f"check.lines_{name}.tsv").splitlines())]
    parts.append("Their lines, of the file, of the manifest, and of the specification:")
    parts.append(md(["File", "Lines of the file", "Of the manifest", "Of the specification"], rows, (1, 2, 3)))
parts.append(f"The result of the check of part S is `{text(logs / 'part_S.inputs.txt').strip()}` (`provenance/run-logs/part_S.inputs.txt`). The checksums that the two manifests give for the two records tables and for `ROWS13` are those that the specification gives. {RAN}\n")
write("checks", parts)

# ---- what the commands printed
for step in (L, S):
    parts = []
    for label, file in ((f"The comparison printed, on standard error", f"{step.letter}.compare.txt"), ("**Every line that `lost_adds_up.py` printed,** on standard output", f"{step.letter}.adds_up.out.txt"), ("and on standard error", f"{step.letter}.adds_up.txt")):
        body = text(logs / file)
        parts.append(f"{label} (`provenance/run-logs/{file}`{'' if body.strip() else ', which is empty'}):")
        if body.strip():
            parts.append(code(body.replace(str(checkout), "$C")))
    write(f"{step.key}_printed", parts)
    write(f"{step.key}_known", [f"**The nine lines that begin with `counted:` are above. Their first line for each pair of rules, beside the table of the specification** (the counts of this run are made here again from `{step.prefix}.lost.tsv`):", *known(step)])
    write(f"{step.key}_five", pair_block(step, FIVE, "From `junction_held`") + pair_block(step, NOMINATED, "From the nominated condition"))
    write(f"{step.key}_three", pair_block(step, THREE, "A flank of three"))


def draw_fragment(step, listed, sites_tables, what):
    """The listed introns: which have a line under which rule to start from, and the lines that there are."""
    parts = []
    header = ["Line of the draw", "Selection", "Stratum", "Gene", "Contig", "Intron start", "Intron end", "Line under `gapless_1`", "Line under `aligned_5_and_boundary_aligned`"]
    rows, with_line = [], []
    under1 = under3 = 0
    for d in listed:
        has1, has3 = (FIVE, plain(d)) in step.line, (NOMINATED, plain(d)) in step.line
        assert has1 == ((THREE, plain(d)) in step.line)
        under1 += has1
        under3 += has1 and has3
        rows.append([d["long_table_line"], f"`{d['selection']}`", f"`{d['stratum']}`", f"`{d['gene_id']}`", f"`{d['contig']}`", n(d["intron_start"]), n(d["intron_end"]), "yes" if has1 else "no line", "yes" if has3 else "no line"])
        if has1 or has3:
            with_line.append(d)
    neither = sum(1 for d in listed if (FIVE, plain(d)) not in step.line and (NOMINATED, plain(d)) not in step.line)
    only3 = sum(1 for d in listed if (FIVE, plain(d)) not in step.line and (NOMINATED, plain(d)) in step.line)
    parts.append(f"**{what}:** {n(under1)} of the {n(len(listed))} {'is' if under1 == 1 else 'are'} called under `gapless_1` and {'has' if under1 == 1 else 'have'} a line from it, "
                 + (f"{n(under3)} of those also under the nominated condition, " if under3 else "and not under the nominated condition, " if under1 == 1 else "none of those also under the nominated condition, ")
                 + (f"{n(only3)} under the nominated condition alone, " if only3 else "") + f"and {n(neither)} have no line under either rule, since neither calls them. An intron without a line is given as \"no line\", and not as a zero:")
    parts.append(md(header, rows, (5, 6)))
    header = ["Line of the draw", "Pair of rules", *LINE_HEAD[4:]]
    rows = []
    for d in with_line:
        for pair in PAIRS:
            r = step.line.get((pair, plain(d)))
            if r is not None:
                rows.append([d["long_table_line"], said_pair(pair), *line_cells(r)[4:]])
    if rows:
        parts.append(f"The lines that there are, each pair of rules apart (`{step.prefix}.lost.tsv`):")
        parts.append(md(header, rows, (2, 3, 4, 6, 9, 10, 11, 12, 13, 14, 15, 16)))
    # the sites of run report 014
    header = ["Line of the draw", "Gene", "Relation in run 014", "Site start", "Site end", "Pair of rules", *LINE_HEAD[4:]]
    rows, without = [], []
    for name, lines in sites_tables:
        for s in table(REP / "014" / name):
            if s["long_table_line"] not in lines:
                continue
            where = (s["gene_id"], s["contig"], s["site_start"], s["site_end"])
            for pair in PAIRS:
                r = step.line.get((pair, where))
                if r is None:
                    said_site = f"the `{s['relation']}` site of `{s['gene_id']}` from {n(s['site_start'])} to {n(s['site_end'])} under `{pair.split(':')[0]}`"
                    if said_site not in without:
                        without.append(said_site)
                else:
                    rows.append([s["long_table_line"], f"`{s['gene_id']}`", f"`{s['relation']}`", n(s["site_start"]), n(s["site_end"]), said_pair(pair), *line_cells(r)[4:]])
    said = " and ".join(f"`docs/dev/run-reports/014/{name}`" for name, _lines in sites_tables)
    parts.append(f"**The sites of run report 014** ({said}), as run 014 named them `drawn`, `candidate`, and `context`: the lines that there are, each pair of rules apart. **No form is named as the copied one,** and a break names no boundary. The table:")
    parts.append(md(header, rows, (3, 4, 6, 7, 8, 10, 13, 14, 15, 16, 17, 18, 19, 20)))
    if without:
        parts.append("**No line:** " + "; ".join(without) + f". The rule to start from does not call that site, so it has no line, and no zero is written for it. {RAN}\n")
    return parts


def where_of(gene, contig, start, end):
    return (gene[len(PREFIX):] if gene.startswith(PREFIX) else gene, contig, str(start), str(end))


# ---- part L: the three lines that the review named, and the draw
by_line = {d["long_table_line"]: d for d in DRAW}
parts = []
for number in ("648", "693"):
    d = by_line[number]
    parts.append(f"**Line {number} of the long reads** (`{d['gene_id']}`, stratum `{d['stratum']}`, `{d['contig']}` {n(d['intron_start'])} to {n(d['intron_end'])}):")
    for pair in PAIRS:
        parts += named_line(L, pair, plain(d))
d = by_line["661"]
assert plain(d) == ("CG32580", "NC_004354.4", "16048677", "16049412")
r2, r3 = L.line[(FIVE, plain(d))], L.line[(NOMINATED, plain(d))]
found = (int(r2["supporting_from"]), int(r3["supporting_from"]), int(r2["supporting_to"]), int(r2["lost"]), int(r3["lost"]))
parts.append(f"**Line 661 of the long reads** (`{d['gene_id']}`, `{d['contig']}` {n(d['intron_start'])} to {n(d['intron_end'])}). The specification says 351 molecules under `gapless_1`, 265 under the nominated condition, and 18 under `gapless_5`, "
             f"so 333 lost from the first and 247 from the second. The run found {n(found[0])}, {n(found[1])}, {n(found[2])}, {n(found[3])}, and {n(found[4])}: {holds(found, (351, 265, 18, 333, 247))}. Its lines and its breaks:")
for pair in PAIRS:
    parts += named_line(L, pair, plain(d))
write("L_named", parts)
targeted = {d["long_table_line"] for d in DRAW if d["selection"] == "targeted"}
write("L_draw", draw_fragment(L, DRAW, [("long/inspect.sites.tsv", targeted)], "The fifteen introns of the draw"))
called1 = sum((FIVE, plain(d)) in L.line for d in DRAW)
called3 = sum((FIVE, plain(d)) in L.line and (NOMINATED, plain(d)) in L.line for d in DRAW)
DRAW_KNOWN = (called1, called3, sum((FIVE, plain(d)) not in L.line and (NOMINATED, plain(d)) not in L.line for d in DRAW))

# ---- part S: the two introns that the specification names, and the four lines of part S
parts = []
where = where_of("Dmel_CR45851", "NW_007931121.1", 36404, 37482)
r2, r3 = S.line[(FIVE, where)], S.line[(NOMINATED, where)]
found = (int(r2["supporting_from"]), int(r3["supporting_from"]), int(r2["supporting_to"]), int(r2["lost"]), int(r3["lost"]))
parts.append(f"**`Dmel_CR45851` on `NW_007931121.1`, from 36,404 to 37,482.** The specification says 7,340 molecules under `gapless_1`, 7,348 under the nominated condition, and none under `gapless_5`, so 7,340 lost from the first and 7,348 from the second. "
             f"The run found {n(found[0])}, {n(found[1])}, {n(found[2])}, {n(found[3])}, and {n(found[4])}: {holds(found, (7340, 7348, 0, 7340, 7348))}. Its lines and all of its breaks:")
for pair in PAIRS:
    parts += named_line(S, pair, where, most=10 ** 6)
where = where_of("Dmel_CR46483", "NT_037436.4", 24965097, 24972537)
r3 = S.line.get((NOMINATED, where))
found = (int(r3["supporting_from"]), int(r3["supporting_to"]), (THREE, where) in S.line, (FIVE, where) in S.line) if r3 else None
parts.append(f"**`Dmel_CR46483` on `NT_037436.4`, from 24,965,097 to 24,972,537.** The specification says 249 molecules under the nominated condition and none under `gapless_1` or `gapless_5`, so a line from the nominated condition and none from `gapless_1`. "
             f"The run found {'no line from the nominated condition' if r3 is None else f'{n(found[0])} under the nominated condition, {n(found[1])} under `gapless_5`, and ' + ('a line' if found[2] or found[3] else 'no line') + ' from `gapless_1`'}: "
             f"{holds(found, (249, 0, False, False))}. Its lines and its breaks:")
for pair in PAIRS:
    parts += named_line(S, pair, where, most=10 ** 6)
write("S_named", parts)
write("S_draw", draw_fragment(S, PART_S, [("short/inspect.sites.tsv", {d["long_table_line"] for d in PART_S})], "The four lines of `introns_of_part_s.tsv`"))

# ---- resources
STEPS = [("A", "A.compare", "`aligned_at_junction.py compare --lost`, part L"), ("A", "A.adds_up", "`lost_adds_up.py`, part L"), ("B", "B.compare", "`aligned_at_junction.py compare --lost`, part S"), ("B", "B.adds_up", "`lost_adds_up.py`, part S")]


def timed(name):
    values = {}
    for line in text(logs / f"{name}.time").splitlines():
        key, _, value = line.strip().rpartition(": ")
        values[key] = value
    clock = values["Elapsed (wall clock) time (h:mm:ss or m:ss)"].split(":")
    seconds = sum(float(v) * 60 ** i for i, v in enumerate(reversed(clock)))
    return seconds, int(values["Maximum resident set size (kbytes)"]), values["Exit status"]


rows = []
by_step = defaultdict(lambda: [0.0, 0])
for step, name, what in STEPS:
    seconds, kb, status = timed(name)
    rows.append([step, what, f"{seconds:.2f}", n(kb), f"{kb / 1024 / 1024:.2f}", status, f"`provenance/time/{name}.time`"])
    by_step[step][0] += seconds
    by_step[step][1] = max(by_step[step][1], kb)
parts = ["Wall time and maximum resident set size of each command, each under `/usr/bin/time -v`:"]
parts.append(md(["Step", "Command", "Wall time, seconds", "Maximum resident set size, kB", "The same in GiB", "Exit status", "Record"], rows, (2, 3, 4, 5)))
parts.append("By step, the two commands of a step one after the other:")
parts.append(md(["Step", "Wall time, seconds", "Peak memory, GiB"], [[step, f"{v[0]:.1f}", f"{v[1] / 1024 / 1024:.2f}"] for step, v in sorted(by_step.items())], (1, 2)))
sizes = {}
for letter in "AB":
    for r in table(logs / f"sizes_and_lines.{letter}.tsv"):
        sizes[r["path"]] = r
rows = []
for step in (L, S):
    for end in ("lost.tsv", "lost_breaks.tsv", "summary.json"):
        r = sizes[str(work / f"{step.prefix}.{end}")]
        rows.append([f"`{step.prefix}.{end}`", n(r["bytes"]), n(r["lines"]), "in the folder" if end != "lost_breaks.tsv" or int(r["bytes"]) < 5_000_000 else "not under 5 MB: stays on scratch"])
parts.append("The tables of the two steps that the specification asks for. A table of breaks goes into the folder if it is under 5 MB (taken here as 5,000,000 bytes):")
parts.append(md(["Table", "Bytes", "Lines", ""], rows, (1, 2)))
write("times", parts)

# ---- anything surprising, and the results in short
all_lines = [line for step in (L, S) for line in text(logs / f"{step.letter}.adds_up.out.txt").splitlines() if line.strip()]
kinds = Counter(line.split(":")[0] for line in all_lines)
errors = sum(len(text(logs / f"{step.letter}.adds_up.txt").strip()) for step in (L, S))
assert set(kinds) == {"holds", "counted", "example"} and errors == 0 and kinds["counted"] == 18
known_ok = all("does not hold" not in text(out / f"{key}_known.md") for key in "LS") and "does not hold" not in text(out / "L_named.md") + text(out / "S_named.md")
assert known_ok and DRAW_KNOWN == (7, 3, 8), DRAW_KNOWN
parts = [f"**Nothing stopped, and every number that the specification says is known beforehand holds,** in steps A and B. `lost_adds_up.py` ran twice and printed {len(all_lines)} lines: {kinds['holds']} begin with `holds`, {kinds['counted']} with `counted`, "
         f"and {kinds['example']} with `example`. It printed nothing on standard error. The nine tables of run 015 came out byte for byte in both steps, and no records table was made again. {RAN}\n"]
parts.append(f"**What the lost molecules have beside the junction is what the specification says is not known beforehand.** It is this, each pair of rules apart and each sample apart. A break names no other boundary, and a break that recurs at an intron has more than one possible cause, "
             f"of which this run tells none from another. {READ} (the specification)\n")
header = ["Sample", "Pair of rules", "Introns that lose the call", "Top break on 90% or more of the lost", "Of them tied", "On 50% to under 90%", "Of them tied", "On under 50%", "Of them tied", "Molecules lost at them"]
rows = []
for step in (L, S):
    for pair in (FIVE, NOMINATED, THREE):
        gone = step.loses(pair)
        by, tied, _said = classes_sentence(gone)
        rows.append([step.sample, said_pair(pair), n(len(gone)), n(by["90_or_more"]), n(tied["90_or_more"]), n(by["50_to_90"]), n(tied["50_to_90"]), n(by["under_50"]), n(tied["under_50"]), n(sum(int(r["lost"]) for r in gone))])
parts.append(f"**The introns that lose the call, by the share of their lost molecules that have the top break** (`with_top` over `lost`; `long/aligned.lost.tsv` and `short/aligned.run013.lost.tsv`). An intron once, the three pairs of rules never added, "
             "and the cut-offs a way to count that defines no kind of intron:")
parts.append(md(header, rows, right_from(2, header)))
bullets = []
for step in (L, S):
    for pair in (FIVE, NOMINATED):
        clear = [r for r in step.loses(pair) if r["share_class"] == "90_or_more" and int(r["tied"]) == 1]
        if not clear:
            continue
        kind = Counter(r["top_ends_with"] for r in clear)
        side = Counter(r["top_side"] for r in clear)
        run = Counter(int(r["top_run"]) for r in clear)
        length = Counter(int(r["top_length"]) for r in clear)
        said_kind = " and ".join(f"{w} at {n(kind[k])}" for k, w in (("D", "a deletion"), ("I", "an insertion"), ("N", "a skip")) if kind[k])
        said_side = ", ".join((f"on the {k}" if k != "junction" else "between the two bases at the junction") + f" at {n(side[k])}" for k in ("left", "right", "junction") if side[k])
        said_run = ", ".join(f"of {k} at {n(run[k])}" for k in sorted(run))
        short = sum(v for k, v in length.items() if k <= 3)
        bullets.append(f"- **On {step.sample}, {said_pair(pair)}:** of the {n(len(clear))} introns that lose the call with the top break on 90% or more of the lost molecules and no tie, the top break is {said_kind}. "
                       f"It lies {said_side}, and comes after a run {said_run}. At {n(short)} of the {n(len(clear))} it has a length of 1 to 3, and the longest is {n(max(length))}. {RAN}")
parts.append("\n".join(bullets) + "\n")
top, with_it, clear = same_top(L, FIVE)
groups = alike(L, FIVE)
assert len(with_it) > 1 and groups and not alike(S, FIVE) and not alike(S, NOMINATED) and [len(g) for g in alike(L, NOMINATED)] == [len(g) for g in groups]
contig = Counter(r["contig"] for r in with_it).most_common(1)[0]
assert contig[1] == len(with_it)
parts.append(f"**On the long reads, many of the introns that lose the call are alike, and each is counted once.** From `gapless_1` to `gapless_5`, {n(len(with_it))} of the {n(len(clear))} introns with 90% or more and no tie have one top break, {said_break(*top)}. "
             f"They are introns of {plural(len({r['gene_id'] for r in with_it}), 'gene')}, all on `{contig[0]}` between {n(min(int(r['intron_start']) for r in with_it if r['contig'] == contig[0]))} and "
             f"{n(max(int(r['intron_end']) for r in with_it if r['contig'] == contig[0]))}. {plural(sum(len(g) for g in groups), 'intron')} of the {n(len(L.loses(FIVE)))} that lose the call have a line that is the same as that of another in every column "
             f"but the gene and the position, in {plural(len(groups), 'group')} of {', '.join(str(len(g)) for g in groups[:-1])}, and {len(groups[-1])} (section 7). It is so from the nominated condition too. On the pairs no two introns that lose the call have such a line. {RAN}\n")
parts.append("The tables of this run have no name of a molecule, so they cannot say whether introns that are alike have the same molecules. If they do, the tallies by intron count one thing several times. **[inferred]**\n")
parts.append("A later run could count the distinct lost molecules over the introns of each such group, from the rows of run 009 and the records of run 015, before a number of introns of this report is read as a number of separate cases. **[proposed]**\n")
r = S.line[(FIVE, where_of("Dmel_CR45851", "NW_007931121.1", 36404, 37482))]
parts.append(f"**On the pairs, most of the molecules that a flank of five takes are at one intron,** as run 015 found: `{r['gene_id']}` loses {n(r['lost'])} of the {n(sum(int(x['lost']) for x in S.of_pair[FIVE]))} that are lost from `gapless_1` to `gapless_5`. "
             f"{n(r['with_top'])} of them ({pct(r['with_top'], r['lost'])}) have its top break, {said_break(*(r[c] for c in TOP))}, and {n(r['only_top'])} have it alone. {RAN}\n")
write("surprising", parts)
print(f"tables written to {out}", file=sys.stderr)
