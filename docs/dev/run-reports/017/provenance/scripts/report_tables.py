#!/usr/bin/env python3
"""Run 017: the tables and counted statements of the report, as Markdown fragments.

    report_tables.py WORK_DIR CHECKOUT OUT_DIR

Written by the HPC agent. It reads the tables that the two steps wrote under WORK_DIR, their logs,
and the groups from the checkout, and nothing else. It reads no records table and no rows, so it
sees no read name and no sequence. It looks no gene up: a gene is the name that a table gives it.
Every number of the report comes from here. A caption that ends in a colon is labelled [ran].

Corrected on 13 December 2026, after the review of pull request 66: the section on the draw said that
the draw was applied to the loss sets of gapless_1 to gapless_5, which is not so for the lines of the
stratum "junction". The rules of a line are now read from its own row of long/shared.draw.tsv, and
"from" and "to" are shown with every line.

How it counts, as the specification says: each pair of rules apart and each sample apart;
"molecules at an intron" for a number that adds over introns and "molecules" for the size of a
union, both wherever one is given; an intron that the first rule does not call has no loss set and
no line; the same set and an overlap are two things; an intron is a gene and an interval, so the
introns and the distinct intervals are both given.

The numbers that the specification says are known beforehand are written here as the
specification gives them (KNOWN), to be set beside what the run found.
"""

from __future__ import annotations

import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

work, checkout, out = (Path(p) for p in sys.argv[1:4])
work, checkout = work.resolve(), checkout.resolve()
out.mkdir(parents=True, exist_ok=True)
logs = work / "logs"
RAN = "**[ran]**"
READ = "**[read]**"
INTRON = ("gene_id", "contig", "intron_start", "intron_end")
AS_NOW, THREE, FIVE, NOMINATED = "as_now:gapless_5", "gapless_1:gapless_3", "gapless_1:gapless_5", "aligned_5_and_boundary_aligned:gapless_5"
PAIRS = (AS_NOW, THREE, FIVE, NOMINATED)
GROUPS = ("left_insertion_of_3_after_2", "same_summary_of_14", "same_summary_of_5", "same_summary_of_2")

# pair -> (introns called under the first, lose the call, molecules at an intron lost, at introns that lose the call, at introns that keep it,
#          genes called under the first, genes that lose their last call, of those with support left)
KNOWN = {
    "L": {AS_NOW: (351, 144, 24008, 18247, 5761, 219, 94, 26), THREE: (307, 78, 9301, 8002, 1299, 200, 62, 18), FIVE: (307, 100, 14695, 11162, 3533, 200, 75, 23),
          NOMINATED: (308, 101, 14028, 11281, 2747, 200, 75, 22), "both": 69, "either": 81, "neither": 13},
    "S": {AS_NOW: (184, 22, 13749, 13295, 454, 134, 10, 2), THREE: (173, 5, 8616, 469, 8147, 130, 3, 0), FIVE: (173, 11, 9477, 9225, 252, 130, 6, 2),
          NOMINATED: (173, 11, 9208, 8983, 225, 131, 7, 2), "both": 4, "either": 9, "neither": 1},
}
KNOWN_NAMES = ("introns_called_from", "introns_losing_the_call", "molecule_introns_lost", "molecule_introns_lost_where_the_call_is_lost", "molecule_introns_lost_where_the_call_is_kept",
               "genes_called_from", "genes_losing_the_last_call", "losing_genes_with_support_left")
# group -> the molecules at an intron that it loses, under the four pairs in their order
KNOWN_GROUPS = {"left_insertion_of_3_after_2": (1220, 1220, 1220, 1220), "same_summary_of_14": (854, 854, 854, 854), "same_summary_of_5": (160, 150, 155, 155), "same_summary_of_2": (112, 0, 112, 112)}
KNOWN_LISTED = {"left_insertion_of_3_after_2": 21, "same_summary_of_14": 14, "same_summary_of_5": 5, "same_summary_of_2": 2}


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
    return f"{int(value):,}" if str(value).lstrip("-").isdigit() else str(value)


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


def said_pair(pair):
    start, end = pair.split(":")
    return f"`{start}` to `{end}`"


def of(rows, pair):
    start, end = pair.split(":")
    return [r for r in rows if r["from"] == start and r["to"] == end]


class Step:
    """The tables of one step: long/shared (step A) or short/shared.run013 (step B)."""

    def __init__(self, key, letter, prefix, sample):
        self.key, self.letter, self.prefix, self.sample = key, letter, prefix, sample
        path = str(work / prefix)
        self.t = {name: table(f"{path}.{name}.tsv") for name in ("shared", "shared_introns", "shared_pairs", "shared_components", "shared_molecules", "shared_genes")}
        self.totals = {pair: {r["count"] if "count" in r else list(r.values())[2]: int(list(r.values())[3]) for r in of(self.t["shared"], pair)} for pair in PAIRS}
        for pair in PAIRS:
            assert len(self.totals[pair]) == 28, (pair, len(self.totals[pair]))
        self.printed = [line for line in text(logs / f"{letter}.adds_up.out.txt").splitlines() if line.strip()]

    def total(self, pair, name):
        return self.totals[pair][name]

    def losing_genes(self, pair):
        return {r["gene_id"] for r in of(self.t["shared_genes"], pair) if r["loses_the_last_call"] == "yes"}


L = Step("L", "A", "long/shared", "the long reads")
S = Step("S", "B", "short/shared.run013", "the pairs of ISO1, rows of run 013")
L_GROUPS = table(work / "long/shared.shared_groups.tsv")
L_GROUP_PAIRS = table(work / "long/shared.shared_group_pairs.tsv")
DRAW = table(work / "long/shared.draw.tsv")
DRAW_PAIRS = table(work / "long/shared.draw_pairs.tsv")
LISTED = table(checkout / "docs/dev/run-specs/017/groups.tsv")

# ------------------------------------------------------------------ the checks of the inputs
parts = ["Each report against its own `files.sha256` (`provenance/run-logs/check.reports.txt`, and one file for each report beside it):", code(text(logs / "check.reports.txt"))]
parts.append("The checkout: its commit, the number of changed files, and the checksums and line counts of the scripts, the groups, and the draw (`provenance/run-logs/check.checkout.txt`):")
parts.append(code(text(logs / "check.checkout.txt").replace(str(checkout), "$C")))
parts.append("**The draw of the review agent,** against the SHA-256 that the specification gives, `14c6f3f1d0729a8012c3c3f8bd09d9126cbb0cd57df0ae93f043ee611993b2b5` (`provenance/run-logs/check.draw.txt`):")
parts.append(code(text(logs / "check.draw.txt").replace(str(checkout), "$C")))
for name, what in (("L", "**Part L,** the records table of run 015 and the rows of run 009"), ("S", "**Part S,** the records table of run 015 and the rows of run 013")):
    parts.append(f"{what}, against the manifests that the specification names (`provenance/run-logs/check.inputs_{name}.txt`):")
    parts.append(code(text(logs / f"check.inputs_{name}.txt")))
    rows = [[f"`{r[0]}`", n(r[1]), n(r[2]), n(r[3])] for r in (line.split("\t") for line in text(logs / f"check.lines_{name}.tsv").splitlines())]
    parts.append("Their lines, of the file, of the manifest, and of the specification:")
    parts.append(md(["File", "Lines of the file", "Of the manifest", "Of the specification"], rows, (1, 2, 3)))
parts.append(f"The result of the check of part S is `{text(logs / 'part_S.inputs.txt').strip()}` (`provenance/run-logs/part_S.inputs.txt`). The checksums that the manifests give for the two records tables and for `ROWS13` are those that the specification gives. {RAN}\n")
write("checks", parts)


# ------------------------------------------------------------------ what the commands printed, and the known numbers
def printed(step):
    parts = []
    for label, file in (("`shared_loss.py` printed, on standard output", f"{step.letter}.shared.out.txt"), ("and on standard error", f"{step.letter}.shared.txt"),
                        ("**Every line that `shared_adds_up.py` printed,** on standard output", f"{step.letter}.adds_up.out.txt"), ("and on standard error", f"{step.letter}.adds_up.txt")):
        body = text(logs / file)
        parts.append(f"{label} (`provenance/run-logs/{file}`{'' if body.strip() else ', which is empty'}):")
        if body.strip():
            parts.append(code(body.replace(str(checkout), "$C")))
    return parts


def known(step):
    k = KNOWN[step.key]
    header = ["Pair of rules", "", "Introns called under the first", "Lose the call", "Molecules at an intron lost", "At introns that lose the call", "At introns that keep it", "Genes called under the first",
              "Genes that lose their last call", "Of those, with support left under the second rule", ""]
    rows = []
    for pair in PAIRS:
        found = tuple(step.total(pair, name) for name in KNOWN_NAMES)
        rows.append([said_pair(pair), "the specification", *(n(v) for v in k[pair]), ""])
        rows.append(["", "this run", *(n(v) for v in found), holds(found, k[pair])])
    parts = [f"**The lines that begin with `counted:` are above. Beside the table of the specification** (the counts of this run are those of `{step.prefix}.shared.tsv`):", md(header, rows, range(2, 10))]
    g1, nom, now = step.losing_genes(FIVE), step.losing_genes(NOMINATED), step.losing_genes(AS_NOW)
    found = (len(g1 & nom), len(g1 | nom), len(now - g1 - nom))
    parts.append(f"**The genes that lose their last call to `gapless_5`, by their names** (`{step.prefix}.shared_genes.tsv`): {n(found[0])} lose it from both `gapless_1` and the nominated condition, {n(found[1])} from one or the other, "
                 f"and {n(found[2])} of the {n(len(now))} from the caller as it is are among neither. The specification says {k['both']}, {k['either']}, and {k['neither']}: {holds(found, (k['both'], k['either'], k['neither']))}. "
                 f"The lines that the second command prints for them, once: {RAN}\n")
    lines = [line for line in step.printed if line.startswith("counted: genes that lose their last call")]
    assert len(lines) == 4 and f"{found[0]} from both, {found[1]} from one or the other" in lines[2] and lines[3].endswith(f": {found[2]}")
    parts.append(code("\n".join(lines)))
    return parts


# ------------------------------------------------------------------ the molecules, once each
def once(step):
    header = ["Pair of rules", "Molecules at an intron lost", "Molecules lost", "At an intron where the call is lost: molecules at an intron", "Molecules", "Where the call is kept: molecules at an intron", "Molecules",
              "Molecules lost at both"]
    rows = []
    for pair in PAIRS:
        t = step.totals[pair]
        assert t["molecules_lost_where_a_call_is_lost"] + t["molecules_lost_where_a_call_is_kept"] - t["molecules_lost_at_both"] == t["molecules_lost"]
        assert t["molecule_introns_lost_where_the_call_is_lost"] + t["molecule_introns_lost_where_the_call_is_kept"] == t["molecule_introns_lost"]
        rows.append([said_pair(pair), n(t["molecule_introns_lost"]), n(t["molecules_lost"]), n(t["molecule_introns_lost_where_the_call_is_lost"]), n(t["molecules_lost_where_a_call_is_lost"]),
                     n(t["molecule_introns_lost_where_the_call_is_kept"]), n(t["molecules_lost_where_a_call_is_kept"]), n(t["molecules_lost_at_both"])])
    parts = [f"**The molecules at an intron lost, and the molecules lost** (`{step.prefix}.shared.tsv`). A number of molecules at an intron adds over introns, and a number of molecules is the size of a union. "
             "\"At both\" are the molecules that are lost at an intron that loses the call and at one that keeps it, so the two numbers of molecules add up to the molecules lost with these counted once:",
             md(header, rows, right_from(1, header))]
    # by where they are lost
    names = ["at one intron", "at two introns", "at three to five introns", "at six introns or more", "in one gene", "in two genes", "in three genes or more",
             "still count under the second rule at another intron", "of those, at an intron of a gene that they are lost in"]
    columns = []
    for pair in PAIRS:
        count = Counter()
        for r in of(step.t["shared_molecules"], pair):
            introns, genes, m = int(r["introns_losing_the_call"]) + int(r["introns_keeping_the_call"]), int(r["genes"]), int(r["molecules"])
            count["all"] += m
            count[names[0] if introns == 1 else names[1] if introns == 2 else names[2] if introns <= 5 else names[3]] += m
            count[names[4] if genes == 1 else names[5] if genes == 2 else names[6]] += m
            count[names[7]] += m * (int(r["kept_at_introns"]) > 0)
            count[names[8]] += m * (int(r["kept_in_a_gene_of_its_loss"]) > 0)
        t = step.totals[pair]
        assert count["all"] == t["molecules_lost"] and count[names[0]] == t["molecules_lost_at_one_intron"] and count[names[1]] + count[names[2]] + count[names[3]] == t["molecules_lost_at_more_introns"]
        assert count[names[5]] + count[names[6]] == t["molecules_lost_in_more_genes"] and count[names[7]] == t["molecules_lost_that_count_elsewhere"]
        columns.append(count)
    header = ["Molecules lost", *(said_pair(pair) for pair in PAIRS)]
    rows = [["all", *(n(c["all"]) for c in columns)]] + [[name, *(n(c[name]) for c in columns)] for name in names]
    parts.append(f"**The lost molecules by where they are lost** (`{step.prefix}.shared_molecules.tsv`), a molecule once. An intron here is one that the first rule calls, and \"another intron\" in the last two lines is any other intron, called or not:")
    parts.append(md(header, rows, right_from(1, header)))
    return parts


# ------------------------------------------------------------------ the same sets and the overlaps
COMPONENT_HEAD = ["Component", "Introns", "Distinct intervals", "Genes", "Lose the call", "Keep it", "Sum of the loss sets (molecules at an intron)", "Their union (molecules)", "In all of them", "Distinct sets",
                  "Most introns with one set", "Pairs of introns", "That overlap", "Smallest overlap", "Largest overlap"]
SET_COLUMNS = ("introns", "intervals", "genes", "lose_the_call", "keep_the_call", "lost_sum", "lost_union", "lost_in_all", "distinct_sets", "largest_same_set", "pairs", "pairs_overlapping", "smallest_overlap", "largest_overlap")


def sets(step):
    names = [("overlapping_pairs", "Pairs of introns that share a lost molecule"), ("pairs_with_the_same_set", "Of them, with the same set"), ("introns_overlapping_another", "Introns that share a lost molecule with another"),
             ("same_sets", "Same sets with two introns or more"), ("introns_in_same_sets", "Introns that they hold"), (None, "Introns of each same set"), ("components", "Components"),
             ("introns_in_components", "Introns in components"), (None, "Components of three introns or more")]
    sizes, large = {}, {}
    for pair in PAIRS:
        found = Counter(r["same_set"] for r in of(step.t["shared_introns"], pair) if r["same_set"] != ".")
        t = step.totals[pair]
        assert len(found) == t["same_sets"] and sum(found.values()) == t["introns_in_same_sets"]
        assert all(int(r["same_set_introns"]) == found[r["same_set"]] for r in of(step.t["shared_introns"], pair) if r["same_set"] != ".")
        sizes[pair] = ", ".join(str(v) for v in sorted(found.values(), reverse=True)) or "."
        components = of(step.t["shared_components"], pair)
        assert len(components) == t["components"] and sum(int(r["introns"]) for r in components) == t["introns_in_components"]
        assert len(of(step.t["shared_pairs"], pair)) == t["overlapping_pairs"] and sum(r["same_set"] == "yes" for r in of(step.t["shared_pairs"], pair)) == t["pairs_with_the_same_set"]
        large[pair] = [r for r in components if int(r["introns"]) >= 3]
    header = ["", *(said_pair(pair) for pair in PAIRS)]
    rows = []
    for name, said in names:
        if name:
            rows.append([said, *(n(step.total(pair, name)) for pair in PAIRS)])
        elif said.startswith("Introns of each"):
            rows.append([said, *(sizes[pair] for pair in PAIRS)])
        else:
            rows.append([said, *(n(len(large[pair])) for pair in PAIRS)])
    parts = [f"**The same sets and the overlaps** (`{step.prefix}.shared.tsv`, `.shared_introns.tsv`, `.shared_pairs.tsv`, and `.shared_components.tsv`). Two introns have the same set when each has every lost molecule of the other. "
             "A component is every intron that is joined to another by an overlap, directly or through others, and a chain of overlaps need not have a molecule in common: the column \"in all of them\" says whether a component has:",
             md(header, rows, right_from(1, header))]
    for pair in PAIRS:
        if not large[pair]:
            parts.append(f"{said_pair(pair)}: no component has three introns or more. {RAN}\n")
            continue
        parts.append(f"{said_pair(pair)}: a line for every component of three introns or more, {n(len(large[pair]))} of {n(step.total(pair, 'components'))} (`{step.prefix}.shared_components.tsv`):")
        parts.append(md(COMPONENT_HEAD, [[r["component"], *(n(r[c]) for c in SET_COLUMNS)] for r in large[pair]], right_from(0, COMPONENT_HEAD)))
    return parts


# ------------------------------------------------------------------ the genes that lose their last call
def genes(step):
    header = ["Pair of rules", "Genes called under the first", "Genes with a lost molecule", "Of them, keep a call", "Genes that lose their last call", "Of those: share a lost molecule with another gene that loses its last call",
              "Share one with any other gene", "Have a lost molecule that still counts at another intron of the gene", "Have support left under the second rule", "The most support that one has left"]
    rows = []
    for pair in PAIRS:
        g = of(step.t["shared_genes"], pair)
        t = step.totals[pair]
        losing = [r for r in g if r["loses_the_last_call"] == "yes"]
        with_loss = [r for r in g if int(r["lost_union"]) > 0]
        assert all(int(r["lost_union"]) > 0 for r in losing)
        found = (len(g), len(losing), sum(int(r["losing_genes_sharing"]) > 0 for r in losing), sum(int(r["genes_sharing"]) > 0 for r in losing), sum(int(r["kept_in_the_gene"]) > 0 for r in losing),
                 sum(int(r["most_supporting_to"]) > 0 for r in losing))
        assert found == tuple(t[name] for name in ("genes_called_from", "genes_losing_the_last_call", "losing_genes_sharing_with_a_losing_gene", "losing_genes_sharing_with_a_gene",
                                                    "losing_genes_with_a_lost_molecule_kept_in_the_gene", "losing_genes_with_support_left")), (pair, found)
        rows.append([said_pair(pair), n(found[0]), n(len(with_loss)), n(len(with_loss) - len(losing)), n(found[1]), n(found[2]), n(found[3]), n(found[4]), n(found[5]), n(max((int(r["most_supporting_to"]) for r in losing), default=0))])
    return [f"**The genes that lose their last call,** each pair of rules apart (`{step.prefix}.shared.tsv` and `{step.prefix}.shared_genes.tsv`, which has a line for every gene: this report lists none). "
            "A gene can lose molecules and keep its last call, so the genes with a lost molecule and the genes that lose their last call are two columns. "
            "\"Shares with another gene\" means that both genes lose the molecule at an intron that the first rule calls. A gene that loses its last call can have molecules left under the second rule, at an informative intron under the minimum of ten, "
            "and the last column is the largest `most_supporting_to` among them:",
            md(header, rows, right_from(1, header))]


for step in (L, S):
    write(f"{step.key}_printed", printed(step))
    write(f"{step.key}_known", known(step))
    write(f"{step.key}_once", once(step))
    write(f"{step.key}_sets", sets(step))
    write(f"{step.key}_genes", genes(step))

# ------------------------------------------------------------------ part L: the four groups
listed = defaultdict(set)
for r in LISTED:
    listed[r["group"]].add(tuple(r[c] for c in INTRON))
assert tuple(listed) == GROUPS and {g: len(v) for g, v in listed.items()} == KNOWN_LISTED
GROUP_HEAD = ["Pair of rules", "Group", "Introns", "Distinct intervals", "Genes", "Lose the call", "Keep it", "Sum of the loss sets (molecules at an intron)", "Their union (molecules)", "In all of them", "Distinct sets",
              "Most introns with one set", "Pairs of introns", "That overlap", "Smallest overlap of two", "Largest overlap of two"]


def said_group(r):
    """What the counts of a group show under a pair of rules, and no more."""
    introns, intervals, total, union, in_all = int(r["introns"]), int(r["intervals"]), int(r["lost_sum"]), int(r["lost_union"]), int(r["lost_in_all"])
    distinct, most, pairs, overlapping = int(r["distinct_sets"]), int(r["largest_same_set"]), int(r["pairs"]), int(r["pairs_overlapping"])
    where = f"its {n(introns)} introns ({plural(intervals, 'distinct interval')})"
    if total == 0:
        assert union == 0 and distinct == 1 and most == 0
        return f"{'both sets are' if introns == 2 else f'all {introns} sets are'} empty: {where} lose no molecule under this pair of rules, so the counts do not say that they lost the same molecules"
    if distinct == 1:
        assert most == introns and in_all == union and total == introns * union
        return f"{where} have one loss set: the {n(total)} molecules at an intron are {plural(union, 'molecule')}, each lost at every one of them"
    if overlapping == pairs:
        return (f"{where} have {n(distinct)} distinct loss sets that overlap, every two of them, by {n(r['smallest_overlap'])} to {n(r['largest_overlap'])} molecules. {n(most)} of the introns have one set. "
                f"The {n(total)} molecules at an intron are {plural(union, 'molecule')}, and " + (f"{n(in_all)} of them are in all of the sets" if in_all else "no molecule is in all of the sets"))
    if overlapping == 0:
        return f"{where} have {n(distinct)} loss sets that share nothing: the {n(total)} molecules at an intron are {plural(union, 'molecule')}"
    return f"{where} have {n(distinct)} distinct loss sets, and {n(overlapping)} of the {n(pairs)} pairs of introns overlap. The {n(total)} molecules at an intron are {plural(union, 'molecule')}"


rows, known_rows, all_hold = [], [], True
for pair in PAIRS:
    for group in GROUPS:
        (r,) = [x for x in of(L_GROUPS, pair) if x["group"] == group]
        assert int(r["listed"]) == KNOWN_LISTED[group] and int(r["not_called_from"]) == 0 and int(r["introns"]) == int(r["listed"])
        rows.append([said_pair(pair), f"`{group}`", *(n(r[c]) for c in SET_COLUMNS)])
for group in GROUPS:
    found = tuple(int([x for x in of(L_GROUPS, pair) if x["group"] == group][0]["lost_sum"]) for pair in PAIRS)
    all_hold &= found == KNOWN_GROUPS[group]
    known_rows.append([f"`{group}`", *(f"{n(k)}, {n(f)}" for k, f in zip(KNOWN_GROUPS[group], found)), holds(found, KNOWN_GROUPS[group])])
assert all_hold
parts = ["**The molecules at an intron that each group loses, known beforehand:** in each cell the number of the specification and then that of this run (`long/shared.shared_groups.tsv`, the column `lost_sum`):",
         md(["Group", *(said_pair(pair) for pair in PAIRS), ""], known_rows, (1, 2, 3, 4))]
parts.append("**The four groups, under each pair of rules** (`long/shared.shared_groups.tsv`). Every intron of every group is called under the first rule of each pair, so every one has a loss set and a line. "
             "The smallest overlap is over all pairs of introns of the group, and is 0 when two of them share nothing:")
parts.append(md(GROUP_HEAD, rows, right_from(2, GROUP_HEAD)))
parts.append(f"**What the counts show for each group, and no more.** `gapless_1` to `gapless_5` is the comparison that the groups were made from, and the other three pairs say how much the answer depends on the pair. "
             f"That introns have one loss set does not say why, and the run says of no gene that it is a copy of another. {READ} (the specification)\n")
bullets = []
for group in GROUPS:
    by_pair = {pair: said_group([x for x in of(L_GROUPS, pair) if x["group"] == group][0]) for pair in PAIRS}
    same = [pair for pair in PAIRS if by_pair[pair] == by_pair[FIVE]]
    line = f"- **`{group}`,** {said_pair(FIVE)}: {by_pair[FIVE]}."
    others = [pair for pair in PAIRS if pair != FIVE]
    if all(by_pair[pair] == by_pair[FIVE] for pair in others):
        line += " The counts are the same under the other three pairs of rules."
    else:
        alike = [pair for pair in others if by_pair[pair] == by_pair[FIVE]]
        if alike:
            line += f" The counts are the same under {' and '.join(said_pair(p) for p in alike)}."
        for pair in others:
            if pair not in alike:
                line += f" Under {said_pair(pair)}: {by_pair[pair]}."
    bullets.append(f"{line} {RAN}")
parts.append("\n".join(bullets) + "\n")
# where the groups lie among the components and the same sets
rows = []
for group in GROUPS:
    for pair in PAIRS:
        members = [r for r in of(L.t["shared_introns"], pair) if tuple(r[c] for c in INTRON) in listed[group]]
        assert len(members) == KNOWN_LISTED[group]
        components = Counter(r["component"] for r in members)
        same = Counter(r["same_set"] for r in members if r["same_set"] != ".")
        cells = []
        for number, count in sorted(components.items()):
            if number == ".":
                cells.append(f"{n(count)} in no component")
                continue
            (c,) = [x for x in of(L.t["shared_components"], pair) if x["component"] == number]
            cells.append(f"{n(count)} in component {number}, which has {plural(c['introns'], 'intron')}")
        rows.append([f"`{group}`", said_pair(pair), "; ".join(cells), "; ".join(f"{n(count)} in one same set" for _number, count in sorted(same.items())) or "none in a same set"])
parts.append("**Where the introns of the groups lie among the components and the same sets** (`long/shared.shared_introns.tsv`, the columns `component` and `same_set`, and `long/shared.shared_components.tsv`). "
             "A component can hold an intron that is in no group:")
parts.append(md(["Group", "Pair of rules", "Its introns by component", "By same set"], rows))
header = ["First group", "Second group", "Introns in both groups", "Union of the first (molecules)", "Union of the second (molecules)", "Molecules in both unions"]
six = of(L_GROUP_PAIRS, FIVE)
assert len(six) == 6
parts.append(f"**The six lines of `long/shared.shared_group_pairs.tsv` for {said_pair(FIVE)},** which set the unions of every two groups side by side:")
parts.append(md(header, [[f"`{r['first']}`", f"`{r['second']}`", n(r["introns_in_both"]), n(r["union_first"]), n(r["union_second"]), n(r["in_both_unions"])] for r in six], right_from(2, header)))
write("L_groups", parts)

# ------------------------------------------------------------------ part L: the draw
taken = sorted((r for r in DRAW if r["after"] == "taken"), key=lambda r: int(r["taken_order"]))
passed = [r for r in DRAW if r["after"] == "passed_over"]
not_reached = [r for r in DRAW if r["after"] == "not_reached"]
assert len(taken) + len(passed) + len(not_reached) == len(DRAW) == 93 and [int(r["taken_order"]) for r in taken] == list(range(1, len(taken) + 1))
strata = list(dict.fromkeys(r["stratum"] for r in DRAW))
initial = [r for r in DRAW if r["status"] == "initial"]
assert len(initial) == 13
stand = [r for r in initial if r["after"] == "taken"]
gone = [r for r in initial if r["after"] != "taken"]
reserves_taken = [r for r in taken if r["status"] == "reserve"]
WHAT = {"gene": "the gene", "interval": "the interval", "summary": "the same summary", "shares": "shared molecules"}


def conflicts(value):
    return ", ".join(WHAT[word] for word in value.split("+"))


def line_of(r):
    return f"{r['stratum']} {r['rank']}"


def site(r):
    return [f"`{r['gene_id']}`", f"`{r['contig']}`", n(r["intron_start"]), n(r["intron_end"])]


rows, short = [], []
for stratum in strata:
    here = [r for r in DRAW if r["stratum"] == stratum]
    want, got = sum(r["status"] == "initial" for r in here), sum(r["after"] == "taken" for r in here)
    if got < want:
        short.append(stratum)
    rows.append([f"`{stratum}`", n(len(here)), n(want), n(got), n(sum(r["status"] == "initial" and r["after"] == "taken" for r in here)),
                 ", ".join(f"rank {r['rank']}" for r in here if r["status"] == "reserve" and r["after"] == "taken") or ".", n(sum(r["after"] == "passed_over" for r in here)), n(sum(r["after"] == "not_reached" for r in here))])
assert len(taken) == 13 or short
both_taken = [r for r in DRAW_PAIRS if r["both_taken"] == "yes"]
# the rules of a site are those of its own line of the draw, and no pair of rules is assumed for all of them (correction of 13 December 2026)
NUMBER = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six"}
ends = Counter(r["to"] for r in taken)
starts = Counter(r["from"] for r in taken)
assert len(ends) == 1 and len(starts) == 2
(end,) = ends
(most, most_count), (fewer, fewer_count) = starts.most_common()
fewer_strata = sorted({r["stratum"] for r in taken if r["from"] == fewer})
assert len(fewer_strata) == 1 and all(r["from"] == fewer for r in taken if r["stratum"] == fewer_strata[0])
rules = (f"Each site uses the starting and ending rules in `long/shared.draw.tsv`. All {len(taken)} end at `{end}`. The {NUMBER[fewer_count]} selected `{fewer_strata[0]}` sites start at `{fewer}`. "
         f"The other {most_count} start at `{most}`.")
assert all((r["from"], r["to"]) == (x["from"], x["to"]) for r in DRAW for x in DRAW if r["stratum"] == x["stratum"])  # a stratum has one pair of rules
by_rules = Counter((r["from"], r["to"]) for r in DRAW)
parts = [f"**The draw of the review agent** (`long/shared.draw.tsv`). {rules} {RAN}\n"]
parts.append(f"Of all {len(DRAW)} lines of the draw, " + " and ".join(f"{n(count)} go from `{start}` to `{to}`" for (start, to), count in by_rules.most_common())
             + f": every line of a stratum has the rules of that stratum. The loss set of a line is that of its own two rules, and the columns `from` and `to` are shown with every line below. {RAN}\n")
parts.append(f"The sample stays provisional, and nobody looks at a sequence of any site until the review agent has checked both tables. {READ} (the specification)\n")
said = f"**{n(len(stand))} of the 13 initial choices stand" + (", and " + plural(len(gone), "was", "were") + " replaced.** " if gone else ".** ")
for r in gone:
    assert r["after"] == "passed_over"
    partner = [p for p in DRAW_PAIRS if (p["second_stratum"], p["second_rank"]) == (r["stratum"], r["rank"]) or (p["first_stratum"], p["first_rank"]) == (r["stratum"], r["rank"])]
    replaced_by = [x for x in reserves_taken if x["stratum"] == r["stratum"]]
    said += (f"The initial choice `{r['stratum']}` rank {r['rank']} (`{r['gene_id']}`, `{r['contig']}` {n(r['intron_start'])} to {n(r['intron_end'])}, {n(r['lost'])} lost molecules from `{r['from']}` to `{r['to']}`) was passed over. "
             f"Its conflicts when its stratum closed: {conflicts(r['passed_over_for'])}. {plural(r['shares_with'], 'line')} taken by then {'has' if r['shares_with'] == '1' else 'have'} {n(r['shared_molecules'])} of its {n(r['lost'])} lost molecules"
             + (f" (`{partner[0]['first_stratum']}` rank {partner[0]['first_rank']})" if len(partner) == 1 else "") + ". "
             + (f"In its place the rule took the reserve of rank {', '.join(x['rank'] for x in replaced_by)} of that stratum" + "".join(f" (`{x['gene_id']}`, `{x['contig']}` {n(x['intron_start'])} to {n(x['intron_end'])}, {n(x['lost'])} lost molecules from `{x['from']}` to `{x['to']}`)" for x in replaced_by) + ". " if replaced_by else ""))
said += (f"**No stratum stayed short:** {n(len(taken))} lines are taken, as many as the strata have initial choices. " if not short else f"**These strata stayed short:** {', '.join(f'`{s}`' for s in short)}. ")
second_pass = [r for r in taken if int(r["shares_with"]) > 0]
said += (f"No line that is taken shares a lost molecule with a line taken before it, so the second pass accepted no sharing. " if not second_pass else f"{plural(len(second_pass), 'line')} taken in the second pass share a lost molecule with a line taken before. ")
parts.append(said + RAN + "\n")
parts.append("By stratum, in the order of the table:")
parts.append(md(["Stratum", "Lines", "Initial choices", "Taken", "Initial choices that stand", "Reserves taken", "Passed over", "Not reached"], rows, (1, 2, 3, 4, 6, 7)))
header = ["Order of taking", "Stratum", "Rank", "Status in the draw", "From", "To", "Gene", "Contig", "Intron start", "Intron end", "Molecules under the first rule", "Under the second", "Lost molecules",
          "Lines taken before that share a molecule", "Its molecules that they have"]
parts.append(f"**Every line that was taken, in the order of taking** ({n(len(taken))} lines):")
parts.append(md(header, [[r["taken_order"], f"`{r['stratum']}`", r["rank"], r["status"], f"`{r['from']}`", f"`{r['to']}`", *site(r), n(r["supporting_from"]), n(r["supporting_to"]), n(r["lost"]), n(r["shares_with"]),
                  n(r["shared_molecules"])] for r in taken], (0, 2, 8, 9, 10, 11, 12, 13, 14)))
header = ["Stratum", "Rank", "Status in the draw", "From", "To", "Gene", "Contig", "Intron start", "Intron end", "Molecules under the first rule", "Under the second", "Lost molecules", "Its conflicts when its stratum closed",
          "Lines taken by then that share a molecule", "Its molecules that they have"]
parts.append(f"**Every line that was passed over** ({n(len(passed))} lines), with its conflicts when its stratum closed, which can be more than kept it out when it was first asked. The other {n(len(not_reached))} lines are `not_reached`: "
             "their stratum was full before their rank came:")
parts.append(md(header, [[f"`{r['stratum']}`", r["rank"], r["status"], f"`{r['from']}`", f"`{r['to']}`", *site(r), n(r["supporting_from"]), n(r["supporting_to"]), n(r["lost"]), conflicts(r["passed_over_for"]), n(r["shares_with"]),
                  n(r["shared_molecules"])] for r in passed], (1, 7, 8, 9, 10, 11, 13, 14)))
header = ["First line", "Its rules", "Second line", "Its rules", "Lost molecules of the first", "Of the second", "In both", "Both taken"]
rules_of = {(r["stratum"], r["rank"]): f"`{r['from']}` to `{r['to']}`" for r in DRAW}
if DRAW_PAIRS:
    parts.append(f"**`long/shared.draw_pairs.tsv`, whole** ({plural(len(DRAW_PAIRS), 'line')}): the pairs of lines that share a lost molecule, of a line and a line that it was set against:")
    parts.append(md(header, [[f"`{r['first_stratum']}` rank {r['first_rank']}", rules_of[(r["first_stratum"], r["first_rank"])], f"`{r['second_stratum']}` rank {r['second_rank']}", rules_of[(r["second_stratum"], r["second_rank"])],
                      n(r["lost_first"]), n(r["lost_second"]), n(r["in_both"]), r["both_taken"]] for r in DRAW_PAIRS], (4, 5, 6)))
else:
    parts.append(f"`long/shared.draw_pairs.tsv` is empty: no line shares a molecule with a line that it was set against. {RAN}\n")
parts.append(f"**The overlap among the sites that are taken:** {plural(len(both_taken), 'line')} of `long/shared.draw_pairs.tsv` {'has' if len(both_taken) == 1 else 'have'} `both_taken` = `yes`"
             + (f", with {n(sum(int(r['in_both']) for r in both_taken))} molecules in both between them. " if both_taken else f". All {n(len(DRAW_PAIRS))} lines of the table are of a line that was passed over, and are there so that the table can be checked. ") + RAN + "\n")
write("L_draw", parts)

# ------------------------------------------------------------------ part S: the intron that the specification names
where = ("Dmel_CR45851", "NW_007931121.1", "36404", "37482")
lines = [r for r in S.t["shared_introns"] if tuple(r[c] for c in INTRON) == where]
assert [f"{r['from']}:{r['to']}" for r in lines] == list(PAIRS)
r5 = [r for r in lines if f"{r['from']}:{r['to']}" == FIVE][0]
found = (int(r5["lost"]), S.total(FIVE, "molecule_introns_lost"))
header = ["Pair of rules", "Molecules under the first rule", "Under the second", "Lost", "Called under the second", "Lost here alone", "Lost at another intron too", "Of those, at an intron of another gene",
          "Still count at another intron", "Of those, at one of the gene", "Introns that overlap it", "Same set", "Component"]
parts = [f"**`Dmel_CR45851` on `NW_007931121.1`, from 36,404 to 37,482.** The specification says that it has 7,340 of the 9,477 molecules at an intron that are lost from `gapless_1` to `gapless_5`. The run found {n(found[0])} of {n(found[1])}: "
         f"{holds(found, (7340, 9477))}. Its lines of `short/shared.run013.shared_introns.tsv` under the four pairs of rules:"]
parts.append(md(header, [[said_pair(f"{r['from']}:{r['to']}"), n(r["supporting_from"]), n(r["supporting_to"]), n(r["lost"]), r["called_to"], n(r["lost_here_alone"]), n(r["lost_at_another_intron"]), n(r["lost_at_another_gene"]),
                          n(r["kept_elsewhere"]), n(r["kept_in_the_gene"]), n(r["overlapping_introns"]), r["same_set"], r["component"]] for r in lines], (1, 2, 3, 5, 6, 7, 8, 9, 10)))
on = [r for r in S.t["shared_pairs"] if tuple(r[f"first_{c}"] for c in INTRON) == where or tuple(r[f"second_{c}"] for c in INTRON) == where]
header = ["Pair of rules", "First intron", "Second intron", "Lost molecules of the first", "Of the second", "In both", "In either", "Same set", "Same gene", "Same interval", "First called under the second rule", "Second"]
parts.append(f"**Every line of `short/shared.run013.shared_pairs.tsv` that it is on** ({plural(len(on), 'line')}, of {n(len(S.t['shared_pairs']))} in the table):")
parts.append(md(header, [[said_pair(f"{r['from']}:{r['to']}"), f"`{r['first_gene_id']}` `{r['first_contig']}` {n(r['first_intron_start'])} to {n(r['first_intron_end'])}",
                          f"`{r['second_gene_id']}` `{r['second_contig']}` {n(r['second_intron_start'])} to {n(r['second_intron_end'])}", n(r["lost_first"]), n(r["lost_second"]), n(r["in_both"]), n(r["in_either"]),
                          r["same_set"], r["same_gene"], r["same_interval"], r["called_to_first"], r["called_to_second"]] for r in on], (3, 4, 5, 6)))
write("S_named", parts)

# ------------------------------------------------------------------ resources
STEPS = [("A", "A.shared", "`shared_loss.py`, part L, with the groups and the draw"), ("A", "A.adds_up", "`shared_adds_up.py`, part L"), ("B", "B.shared", "`shared_loss.py`, part S"), ("B", "B.adds_up", "`shared_adds_up.py`, part S")]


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
    assert status == "0"
    rows.append([step, what, f"{seconds:.2f}", n(kb), f"{kb / 1024 / 1024:.2f}", status, f"`provenance/time/{name}.time`"])
    by_step[step][0] += seconds
    by_step[step][1] = max(by_step[step][1], kb)
parts = ["Wall time and maximum resident set size of each command, each under `/usr/bin/time -v`:"]
parts.append(md(["Step", "Command", "Wall time, seconds", "Maximum resident set size, kB", "The same in GiB", "Exit status", "Record"], rows, (2, 3, 4, 5)))
parts.append("By step, the two commands of a step one after the other:")
parts.append(md(["Step", "Wall time, seconds", "Peak memory, GiB"], [[step, f"{v[0]:.1f}", f"{v[1] / 1024 / 1024:.2f}"] for step, v in sorted(by_step.items())], (1, 2)))
rows = []
for letter in "AB":
    for r in table(logs / f"sizes_and_lines.{letter}.tsv"):
        rows.append([f"`{Path(r['path']).relative_to(work)}`", n(r["bytes"]), n(r["lines"]), "in the folder" if not (r["path"].endswith("long/shared.shared_pairs.tsv") and int(r["bytes"]) > 5_000_000) else "over 5 MB: stays on scratch"])
assert len(rows) == 16
parts.append("The ten tables of step A and the six of step B, as the jobs wrote them (`provenance/run-logs/sizes_and_lines.A.tsv` and `.B.tsv`, which have their checksums). `long/shared.shared_pairs.tsv` would stay on scratch if it were over 5 MB:")
parts.append(md(["Table", "Bytes", "Lines", ""], rows, (1, 2)))
write("times", parts)

# ------------------------------------------------------------------ anything surprising, and the results in short
lines = L.printed + S.printed
kinds = Counter(line.split(":")[0] for line in lines)
errors = [text(logs / f"{step.letter}.adds_up.txt").strip() for step in (L, S)]
assert set(kinds) == {"holds", "counted"} and errors == ["every check holds"] * 2, (kinds, errors)
known_ok = all("does not hold" not in text(out / f"{name}.md") for name in ("L_known", "S_known", "L_groups", "S_named"))
assert known_ok
parts = [f"**Nothing stopped, and every number that the specification says is known beforehand holds,** in steps A and B. `shared_adds_up.py` ran twice and printed {len(lines)} lines on standard output: {kinds['holds']} begin with `holds` and "
         f"{kinds['counted']} with `counted`. On standard error it printed `every check holds` each time, and nothing else. No records table was made again. {RAN}\n"]
if gone:
    r = gone[0]
    replaced_by = [x for x in reserves_taken if x["stratum"] == r["stratum"]]
    assert len(gone) == 1 and len(replaced_by) == 1
    parts.append(f"**One of the 13 initial choices of the draw does not stand.** The specification says that with no molecule shared the script takes exactly those 13. With the loss sets of this run it takes {n(len(stand))} of them: "
                 f"`{r['stratum']}` rank {r['rank']} (`{r['gene_id']}`) was passed over for shared molecules, since {n(r['shared_molecules'])} of its {n(r['lost'])} lost molecules are lost molecules of a line taken before it, "
                 f"and the reserve of rank {replaced_by[0]['rank']} of that stratum (`{replaced_by[0]['gene_id']}`) is taken in its place. No stratum stayed short, and no two lines that are taken share a lost molecule (section 7, the draw). "
                 f"The sample stays provisional until the review agent has checked both tables of the draw. {RAN}\n")
parts.append(f"**What was not known beforehand: the lost molecules, once each.** A count of distinct molecules cannot by itself establish independent loci, or accuracy, and a set that two introns share has more than one possible cause, "
             f"of which this run tells none from another. {READ} (the specification)\n")
header = ["Sample", "Pair of rules", "Molecules at an intron lost", "Molecules lost", "Lost at more than one intron", "Lost in more than one gene", "Genes that lose their last call", "Of those, share a lost molecule with another such gene"]
rows = []
for step in (L, S):
    for pair in PAIRS:
        t = step.totals[pair]
        rows.append([step.sample, said_pair(pair), n(t["molecule_introns_lost"]), n(t["molecules_lost"]), n(t["molecules_lost_at_more_introns"]), n(t["molecules_lost_in_more_genes"]), n(t["genes_losing_the_last_call"]),
                     n(t["losing_genes_sharing_with_a_losing_gene"])])
parts.append("**The molecules at an intron and the molecules, and the genes that lose their last call** (`long/shared.shared.tsv` and `short/shared.run013.shared.tsv`). The pairs of rules are never added, and neither are the two samples:")
parts.append(md(header, rows, right_from(2, header)))
bullets = []
for group in GROUPS:
    (r,) = [x for x in of(L_GROUPS, FIVE) if x["group"] == group]
    bullets.append(f"- **`{group}`,** {said_pair(FIVE)}: {said_group(r)}. {RAN}")
parts.append(f"**The four groups of run 016, on the long reads** (`long/shared.shared_groups.tsv`; section 7 has the other three pairs of rules):")
parts.append("\n".join(bullets) + "\n")
t = S.totals[FIVE]
parts.append(f"**On the pairs, few molecules are lost at more than one intron.** From `gapless_1` to `gapless_5` the {n(t['molecule_introns_lost'])} molecules at an intron are {n(t['molecules_lost'])} molecules, and "
             f"`Dmel_CR45851` loses {n(r5['lost'])} of them, {n(r5['lost_here_alone'])} at that intron alone. No gene that loses its last call on the pairs shares a lost molecule with another gene that loses its last call, under any of the four pairs of rules. {RAN}\n")
assert all(S.total(pair, "losing_genes_sharing_with_a_losing_gene") == 0 for pair in PAIRS)
write("surprising", parts)
print(f"tables written to {out}", file=sys.stderr)
