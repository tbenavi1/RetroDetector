#!/usr/bin/env python3
"""Run 011: make the tables of the report from the files of the run.

    report_tables.py WORK_DIR CHECKOUT OUT_DIR

Writes one Markdown fragment per part of the report into OUT_DIR. Every number comes from a
summary or a small table of the run directory, or from a file of the checkout, and each fragment
names the file. Nothing is decided here: the tables set out the counts of the summaries of
reading_places.py by the groups that the summaries have. It opens no table of rows and no
alignment.
"""

from __future__ import annotations

import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path

work, checkout, out_dir = (Path(p) for p in sys.argv[1:4])
out_dir.mkdir(parents=True, exist_ok=True)
RAN = "**[ran]**"
DISTANCES = ("in_the_intron", "up_to_100", "up_to_1000", "up_to_10000", "up_to_100000", "farther")
DISTANCE_WORDS = {"in_the_intron": "In the intron", "up_to_100": "Up to 100", "up_to_1000": "Up to 1,000", "up_to_10000": "Up to 10,000", "up_to_100000": "Up to 100,000", "farther": "Farther"}
LISTS = {
    "pattern": ("rows_by_category_and_pattern", "pattern"),
    "distance": ("rows_by_category_and_distance_from_the_intron", "distance"),
    "length": ("rows_with_an_exon_and_an_intron_of_one_other_gene_by_category_and_intron_length", "intron_length"),
    "between": ("rows_with_exons_of_one_other_gene_by_category_and_its_introns_between", "introns_between"),
}
KINDS = ("same", "opposed", "other")
EXAMINED = ("all_examined", "capped")
CLASSES = ("intron_present", "intron_deleted", "mapped_elsewhere", "conflicting", "unclear", "no_genome_alignment")
CATEGORIES = ("parent_with_intron", "parent_without_intron", "elsewhere", "unclear", "not_aligned")
MAJORITIES = ("mapped_elsewhere", "intron_present", "intron_deleted", "conflicting", "none", "unclear", "not_in_the_comparison")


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


def code(text):
    return "```\n" + str(text).rstrip() + "\n```\n"


def write(name, parts):
    # a caption of a table or of a file's text is a statement about a file of this run too
    labelled = [part.rstrip() + f" {RAN}\n" if part.rstrip().endswith(":") and "**[" not in part and "\n|" not in part and "```" not in part else part for part in parts]
    (out_dir / f"{name}.md").write_text("\n".join(labelled).rstrip() + "\n")


def load(path):
    return json.loads(Path(path).read_text())


def table(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


opposed = load(work / "opposed/probe50.summary.json")
readings = load(work / "readings/places.summary.json")
every = load(work / "all/probe50.summary.json")
check = load(work / "readings/check.json")


def cells(summary, which):
    """(category, value of the list, group) -> rows, for one of the four lists of a summary."""
    key, second = LISTS[which]
    found = Counter()
    for item in summary[key]:
        inside = 0
        for group, rows in item["by_group"].items():
            found[(item["category"], item[second], tuple(group.split("/")))] += rows
            inside += rows
        assert inside == item["rows"], (key, item["category"], item[second])
    return found


def order(values, known):
    return [v for v in known if v in values] + sorted(v for v in values if v not in known)


# ---------------------------------------------------------------------------------- the checks
def checks():
    expected = {}
    for name in ("run005.expected.sha256", "run006.expected.sha256"):
        for line in (work / "logs" / name).read_text().splitlines():
            digest, path = line.split("  ", 1)
            expected[path] = digest
    sizes = {}
    for line in (work / "logs/inputs.ls.txt").read_text().splitlines():
        fields = line.split()
        sizes[fields[-1]] = next(f for f in fields[2:] if f.isdigit() and len(f) > 3)
    names = {"fly.junctions.tsv": "`J`", "fly.transcripts.tsv": "`T`", "ont_run001.junction_evidence.tsv": "`E`", "supporting.sam": "`G`", "ont_run001.probe50.genome_evidence.tsv": "`ALL`"}
    rows = []
    for log, manifest in (("check.run005_work.txt", "`left-on-cluster.tsv` of run report 005"), ("check.run006_work.txt", "`left-on-cluster.tsv` of run report 006")):
        for line in (work / "logs" / log).read_text().splitlines():
            path, _, result = line.rpartition(": ")
            rows.append([names[path.rsplit("/", 1)[-1]], f"`{path}`", n(sizes[path]), f"`{expected[path]}`", manifest, result])
    parts = ["The inputs on scratch, each against the manifest that lists it (`provenance/run-logs/check.run005_work.txt` and `check.run006_work.txt`; the digests asked for are in `run005.expected.sha256` and `run006.expected.sha256`):\n"]
    parts.append(md(["Name", "File", "Bytes", "SHA-256 asked for", "Manifest", "`sha256sum -c`"], rows, right=(2,)))
    lines = (work / "logs/check.lines_of_ALL.txt").read_text().strip()
    parts.append(f"`ALL` has {n(lines)} lines (`wc -l`, `provenance/run-logs/check.lines_of_ALL.txt`), as the specification gives. {RAN}\n")
    parts.append("The tables of runs 003 and 006 that the steps read are in the checkout. Every file of the two reports was checked against the report's own `files.sha256` (`provenance/run-logs/check.reports.txt`; every line of `check.report003.txt` and `check.report006.txt` ends with `OK`):\n")
    parts.append(code((work / "logs/check.reports.txt").read_text()))
    sums = readings["inputs_sha256"]
    same = [k for k in ("junctions", "transcripts", "calls") if opposed["inputs_sha256"][k] == sums[k] == every["inputs_sha256"][k]]
    parts.append("The three summaries of `reading_places.py` hold the checksums of what they read (`inputs_sha256`). "
                 f"`junctions` is `{sums['junctions']}` and `transcripts` is `{sums['transcripts']}` in all three, which are the digests of `J` and `T` above, and `calls` is `{sums['calls']}`: "
                 f"{'the three are the same in the three summaries' if len(same) == 3 else 'NOT the same in the three summaries'}. {RAN}\n")
    assert sums["junctions"] == expected[next(p for p in expected if p.endswith("fly.junctions.tsv"))] and sums["transcripts"] == expected[next(p for p in expected if p.endswith("fly.transcripts.tsv"))]
    assert every["inputs_sha256"]["rows"] == expected[next(p for p in expected if p.endswith("probe50.genome_evidence.tsv"))]
    write("checks", parts)


# ---------------------------------------------------------------------------------- step A
def step_a():
    parts = ["`provenance/run-logs/A.comparison.txt`, what the three `cmp` commands gave:\n", code((work / "logs/A.comparison.txt").read_text())]
    sizes = {r[0]: r for r in csv.reader(open(work / "logs/sizes_and_lines.tsv"), delimiter="\t")}
    parts.append("The three files, as made on the cluster (`provenance/run-logs/sizes_and_lines.tsv`):\n")
    parts.append(md(["File", "Bytes", "Lines"], [[f"`{name}`", n(sizes[name][1]), n(sizes[name][2])] for name in ("opposed/probe50.rows.tsv", "opposed/probe50.introns.tsv", "opposed/probe50.summary.json")], right=(1, 2)))
    parts.append(f"The summary has {n(opposed['rows'])} rows, {n(opposed['read_names'])} read names, {n(opposed['introns'])} introns, and {n(opposed['genes'])} genes, "
                 f"with {n(opposed['rows_not_in_the_annotation'])} rows that the annotation does not have and {n(opposed['rows_with_another_gene_in_the_annotation'])} with another gene there. {RAN}\n")
    write("A", parts)


# ---------------------------------------------------------------------------------- step B
def where_table(found_pattern, found_distance, keys, label):
    """One line for each key: the readings by where they lie. A key is a function of the group."""
    lines = {}
    for (category, pattern, group), rows in found_pattern.items():
        key = keys(category, group)
        if key is None:
            continue
        line = lines.setdefault(key, Counter())
        line["all"] += rows
        if pattern in ("other_contig", "no_place", "not_in_the_annotation"):
            line[pattern] += rows
    for (category, distance, group), rows in found_distance.items():
        key = keys(category, group)
        if key is None:
            continue
        lines[key][distance] += rows
    rows = []
    for key in sorted(lines, key=label[1]):
        line = lines[key]
        placed = sum(line[d] for d in DISTANCES)
        assert placed + line["other_contig"] + line["no_place"] + line["not_in_the_annotation"] == line["all"], key
        rows.append([*label[0](key), n(line["all"]), *(n(line[d]) for d in DISTANCES), n(line["other_contig"]), pct(line["other_contig"], line["all"]), n(line["no_place"]), n(line["not_in_the_annotation"])])
    return rows


def pattern_table(found, keys, label):
    lines, patterns = {}, set()
    for (category, pattern, group), rows in found.items():
        key = keys(category, group)
        if key is None:
            continue
        lines.setdefault(key, Counter())[pattern] += rows
        patterns.add(pattern)
    patterns = sorted(patterns, key=lambda p: (p in ("other_contig", "no_place", "not_in_the_annotation"), p))
    rows = [[*label[0](key), *(n(lines[key][p]) if lines[key][p] else "." for p in patterns), n(sum(lines[key].values()))] for key in sorted(lines, key=label[1])]
    return patterns, rows


def small_table(found, keys, label, values):
    lines = {}
    for (category, value, group), rows in found.items():
        key = keys(category, group)
        if key is None:
            continue
        lines.setdefault(key, Counter())[value] += rows
    return [[*label[0](key), *(n(lines[key][v]) for v in values), n(sum(lines[key].values()))] for key in sorted(lines, key=label[1])]


def step_b():
    parts = ["`provenance/run-logs/B.comparison.txt`, what the five `cmp` commands gave:\n", code((work / "logs/B.comparison.txt").read_text())]
    parts.append("`readings/check.json`, whole:\n")
    parts.append(code(json.dumps(check, indent=2)))
    parts.append(f"{sum(check['checks'].values())} of {len(check['checks'])} checks hold, and `same` is `{str(check['same']).lower()}`. {RAN}\n")
    write("B_checks", parts)

    pattern, distance, length, between = (cells(readings, which) for which in ("pattern", "distance", "length", "between"))
    assert readings["groups_are"][:3] == ["reading", "examined", "class_in_run_003"], readings["groups_are"]
    parts = [f"`readings/places.summary.json` has {n(readings['rows'])} readings of {n(readings['read_names'])} read names, at {n(readings['introns'])} introns of {n(readings['genes'])} genes. "
             f"`rows_not_in_the_annotation` is {n(readings['rows_not_in_the_annotation'])} and `rows_with_another_gene_in_the_annotation` is {n(readings['rows_with_another_gene_in_the_annotation'])}. "
             + ("**Every reading joins the annotation,** so no group has a reading without the join, and every share below is of all readings of its line. " if readings["rows_not_in_the_annotation"] == 0 else "**Some readings do not join the annotation:** the column `not in the annotation` of each table below has them. ")
             + f"A group of the summary is `{'/'.join(readings['groups_are'])}`. {RAN}\n"]
    # the readings by kind, group, and class
    counts = Counter()
    for (category, _pattern, group), rows in pattern.items():
        counts[(group[0], group[1], group[2], category)] += rows
    rows = []
    for kind in KINDS:
        for examined in EXAMINED:
            total = sum(v for k, v in counts.items() if k[:2] == (kind, examined))
            assert total == check["readings_by_kind"][examined][kind]
            rows.append([f"`{kind}`", f"`{examined}`", n(total), n(check["readings_by_kind"][examined][kind])])
    parts.append("The readings by kind and by whether every read of the junction was examined, from the summary of the places and from `readings/check.json`:\n")
    parts.append(md(["Kind of reading", "Junction", "Readings in `places.summary.json`", "Readings in `check.json`"], rows, right=(2, 3)))

    label = (lambda key: [f"`{key[0]}`", f"`{key[1]}`", f"`{key[2]}`"], lambda key: (KINDS.index(key[0]), order([key[1]], CLASSES) and CLASSES.index(key[1]) if key[1] in CLASSES else 99, CATEGORIES.index(key[2])))
    for examined in EXAMINED:
        keys = lambda category, group, examined=examined: (group[0], group[2], category) if group[1] == examined else None  # noqa: E731
        said = "every read of the junction was examined in run 003" if examined == "all_examined" else "run 003 examined 200 of the reads of the junction"
        parts.append(f"### `{examined}`: {said}\n")
        parts.append("Where the readings lie, by distance. One line for a kind of reading, the class of the read in run 003, and the category of run 006. The distance is the smaller distance of the two bases from the intron, in bases, on the contig of the gene. "
                     "A reading on another contig or without a place has no distance:\n")
        parts.append(md(["Kind", "Class in run 003", "Category in run 006", "Readings", *(DISTANCE_WORDS[d] for d in DISTANCES), "Other contig", "Share on another contig", "No place", "Not in the annotation"],
                        where_table(pattern, distance, keys, label), right=range(3, 14)))
        patterns, rows = pattern_table(pattern, keys, label)
        parts.append("The same readings by pattern, which is the places of the two bases:\n")
        parts.append(md(["Kind", "Class in run 003", "Category in run 006", *(f"`{p}`" for p in patterns), "All"], rows, right=range(3, 4 + len(patterns))))
        rows = small_table(length, keys, label, ("up_to_150", "up_to_1000", "longer"))
        parts.append("Of those with an exon of another gene: the readings with an exon and an annotated intron of one other gene, by the length of that intron (`rows_with_an_exon_and_an_intron_of_one_other_gene_by_category_and_intron_length`):\n")
        parts.append(md(["Kind", "Class in run 003", "Category in run 006", "Intron up to 150 bases", "Up to 1,000", "Longer", "All"], rows, right=range(3, 7)))
        rows = small_table(between, keys, label, ("none", "one_or_more"))
        parts.append("And the readings with exons of one other gene at both bases, by whether an annotated intron of that gene lies between the bases (`rows_with_exons_of_one_other_gene_by_category_and_its_introns_between`):\n")
        parts.append(md(["Kind", "Class in run 003", "Category in run 006", "No intron between", "One or more", "All"], rows, right=range(3, 6)))
    write("B", parts)

    # the opposed readings of both groups together against step A
    parts = []
    agree = {}
    for which in LISTS:
        mine = Counter()
        for (category, value, group), rows in cells(readings, which).items():
            if group[0] == "opposed":
                mine[(category, value)] += rows
        theirs = Counter()
        for (category, value, _group), rows in cells(opposed, which).items():
            theirs[(category, value)] += rows
        agree[which] = (mine == theirs, mine, theirs)
    rows = []
    for which, words in (("pattern", "By pattern"), ("distance", "By distance"), ("length", "With an exon and an intron of one other gene, by intron length"), ("between", "With exons of one other gene, by its introns between")):
        ok, mine, theirs = agree[which]
        for key in sorted(set(mine) | set(theirs)):
            rows.append([words, f"`{key[0]}`", f"`{key[1]}`", n(mine[key]), n(theirs[key]), "yes" if mine[key] == theirs[key] else "NO"])
    parts.append("The opposed readings of both groups together, from `readings/places.summary.json`, beside the summary of step A (`opposed/probe50.summary.json`, which is the committed one):\n")
    parts.append(md(["Count", "Category", "Value", "Step B, `opposed`, both groups", "Step A", "The same"], rows, right=(3, 4)))
    parts.append(("**Every count is the same.**" if all(v[0] for v in agree.values()) else "**NOT every count is the same.**") + f" {RAN}\n")
    write("B_opposed", parts)

    # the guess of the specification
    parts = []
    line = Counter()
    for (category, pattern_, group), rows in pattern.items():
        if group[0] == "same" and group[2] == "mapped_elsewhere" and category == "elsewhere":
            line[(group[1], "all")] += rows
            if pattern_ == "other_contig":
                line[(group[1], "other_contig")] += rows
    for (category, distance_, group), rows in distance.items():
        if group[0] == "same" and group[2] == "mapped_elsewhere" and category == "elsewhere":
            line[(group[1], distance_)] += rows
    opp = Counter()
    for (category, pattern_, group), rows in pattern.items():
        if group[0] == "opposed":
            opp[(group[1], "all")] += rows
            opp[(group[1], "other_contig")] += rows if pattern_ == "other_contig" else 0
    for (category, distance_, group), rows in distance.items():
        if group[0] == "opposed":
            opp[(group[1], distance_)] += rows
    rows = []
    for name, found in (("Both rules say elsewhere (`same`, `mapped_elsewhere`, `elsewhere`)", line), ("Opposed", opp)):
        for examined in EXAMINED:
            total = found[(examined, "all")]
            within = sum(found[(examined, d)] for d in DISTANCES[:-1])
            rows.append([name, f"`{examined}`", n(total), n(found[(examined, "other_contig")]), pct(found[(examined, "other_contig")], total), n(found[(examined, "farther")]), pct(found[(examined, "farther")], total),
                         n(within), pct(within, total)])
    parts.append(md(["Readings", "Junction", "Readings", "On another contig", "Share", "On the contig, farther than 100,000 bases", "Share", "Within 100,000 bases", "Share"], rows, right=range(2, 9)))
    write("B_guess", parts)
    guess = {examined: (line[(examined, "other_contig")] + line[(examined, "farther")], line[(examined, "all")]) for examined in EXAMINED}
    (out_dir / "guess.json").write_text(json.dumps({k: {"other_contig_or_farther": v[0], "all": v[1]} for k, v in guess.items()}) + "\n")

    # the introns of the readings
    parts = ["The introns of the readings by the one pattern that more than half of their read names have (`introns_by_the_pattern_of_most_read_names` of `readings/places.summary.json`):\n"]
    parts.append(md(["Pattern of most read names", "Introns"], [[f"`{k}`", n(v)] for k, v in readings["introns_by_the_pattern_of_most_read_names"].items()], right=(1,)))
    by = readings["introns_by_junctions_in_the_comparison"]
    parts.append(f"Introns with every junction in the comparison: {n(by['every_junction'])}; with some: {n(by['some_junctions'])}; with none: {n(by['no_junction'])}. `readings/places.introns.tsv` has one line for each intron and is in the folder. {RAN}\n")
    write("B_introns", parts)


# ---------------------------------------------------------------------------------- step C
def step_c():
    pattern, distance, length, between = (cells(every, which) for which in ("pattern", "distance", "length", "between"))
    assert every["groups_are"] == ["majority_in_run_003", "still_called"], every["groups_are"]
    parts = [md(["Count of `all/probe50.summary.json`", "Rows"], [
        ["`rows`", n(every["rows"])],
        ["`rows_not_in_the_annotation`: the annotation does not have the transcript", n(every["rows_not_in_the_annotation"])],
        ["`rows_with_another_gene_in_the_annotation`", n(every["rows_with_another_gene_in_the_annotation"])],
        ["`rows_whose_intron_differs_from_the_annotation`", n(every["rows_whose_intron_differs_from_the_annotation"])],
    ], right=(1,))]
    out = sum(every[k] for k in ("rows_not_in_the_annotation", "rows_with_another_gene_in_the_annotation", "rows_whose_intron_differs_from_the_annotation"))
    parts.append(f"The summary has {n(every['read_names'])} read names, {n(every['introns'])} introns, and {n(every['genes'])} genes. {n(out)} rows fall out, of {n(every['rows'])}, which is "
                 + ("none" if out == 0 else pct(out, every["rows"])) + f". {RAN}\n")
    groups = sorted({g for (_c, _p, g) in pattern}, key=lambda g: (MAJORITIES.index(g[0]) if g[0] in MAJORITIES else 99, g[1]))
    words = lambda g: "`not_in_the_comparison`" if g[0] == "not_in_the_comparison" else f"`{g[0]}`, {'still called' if g[1] == 'yes' else 'no longer called'}"  # noqa: E731
    # by group: all rows, with a place, no place, not in the annotation
    rows = []
    for g in groups:
        total = sum(v for (c, p, g2), v in pattern.items() if g2 == g)
        none = sum(v for (c, p, g2), v in pattern.items() if g2 == g and p == "no_place")
        out_ = sum(v for (c, p, g2), v in pattern.items() if g2 == g and p == "not_in_the_annotation")
        rows.append([words(g), n(total), n(total - none - out_), n(none), n(out_)])
    rows.append(["All", n(sum(pattern.values())), n(sum(v for (c, p, g), v in pattern.items() if p not in ("no_place", "not_in_the_annotation"))), n(sum(v for (c, p, g), v in pattern.items() if p == "no_place")),
                 n(sum(v for (c, p, g), v in pattern.items() if p == "not_in_the_annotation"))])
    parts.append("The rows by group. A group is what most reads of the row's junction were in run 003, and whether the junction is still called after the genome stage of run 006. "
                 "`no_place` is a row whose read has no genome record that could be used (`not_aligned`). No row is under `not_in_the_annotation`:\n")
    parts.append(md(["Group: majority in run 003, and run 006", "Rows", "With a place", "`no_place`", "`not_in_the_annotation`"], rows, right=(1, 2, 3, 4)))
    # not in the comparison, by category
    categories = order({c for (c, _p, _g) in pattern}, CATEGORIES)
    rows = []
    for g in groups:
        rows.append([words(g), *(n(sum(v for (c, p, g2), v in pattern.items() if g2 == g and c == category)) for category in categories), n(sum(v for (c, p, g2), v in pattern.items() if g2 == g))])
    rows.append(["All", *(n(sum(v for (c, p, g2), v in pattern.items() if c == category)) for category in categories), n(sum(pattern.values()))])
    parts.append("The rows by group and category. The line `not_in_the_comparison` is the rows of the junctions that run 006 did not compare:\n")
    parts.append(md(["Group", *(f"`{c}`" for c in categories), "All"], rows, right=range(1, 2 + len(categories))))
    # category x pattern x group
    keys = sorted({(c, p) for (c, p, _g) in pattern}, key=lambda k: (CATEGORIES.index(k[0]), k[1]))
    rows = [[f"`{c}`", f"`{p}`", *(n(pattern[(c, p, g)]) if pattern[(c, p, g)] else "." for g in groups), n(sum(pattern[(c, p, g)] for g in groups))] for c, p in keys]
    parts.append("The rows by category, pattern, and group, as the summary has them (`rows_by_category_and_pattern`):\n")
    parts.append(md(["Category", "Pattern", *(words(g) for g in groups), "All"], rows, right=range(2, 3 + len(groups))))
    keys = sorted({(c, d) for (c, d, _g) in distance}, key=lambda k: (CATEGORIES.index(k[0]), DISTANCES.index(k[1])))
    rows = [[f"`{c}`", DISTANCE_WORDS[d], *(n(distance[(c, d, g)]) if distance[(c, d, g)] else "." for g in groups), n(sum(distance[(c, d, g)] for g in groups))] for c, d in keys]
    parts.append("The rows by category, distance from the intron, and group (`rows_by_category_and_distance_from_the_intron`). A row on another contig or without a place has no distance and is not in this table:\n")
    parts.append(md(["Category", "Distance, bases", *(words(g) for g in groups), "All"], rows, right=range(2, 3 + len(groups))))
    for found, key, second, caption in ((length, ("up_to_150", "up_to_1000", "longer"), "Length of the intron", "The rows with an exon and an annotated intron of one other gene, by category, the length of that intron, and group"),
                                        (between, ("none", "one_or_more"), "Introns of that gene between the bases", "The rows with exons of one other gene at both bases, by category, whether an annotated intron of that gene lies between the bases, and group")):
        keys = sorted({(c, v) for (c, v, _g) in found}, key=lambda k: (CATEGORIES.index(k[0]), key.index(k[1])))
        rows = [[f"`{c}`", f"`{v}`", *(n(found[(c, v, g)]) if found[(c, v, g)] else "." for g in groups), n(sum(found[(c, v, g)] for g in groups))] for c, v in keys]
        parts.append(caption + ":\n")
        parts.append(md(["Category", second, *(words(g) for g in groups), "All"], rows, right=range(2, 3 + len(groups))))
    # the introns
    by = every["introns_by_junctions_in_the_comparison"]
    parts.append("The introns by how many of their junctions are in the comparison (`introns_by_junctions_in_the_comparison`):\n")
    parts.append(md(["Junctions of the intron in the comparison", "Introns"], [["Every one", n(by["every_junction"])], ["Some", n(by["some_junctions"])], ["None", n(by["no_junction"])], ["All", n(sum(by.values()))]], right=(1,)))
    assert sum(by.values()) == every["introns"]
    table_ = every["introns_with_every_junction_in_the_comparison"]
    assert sum(r["introns"] for r in table_) == by["every_junction"]
    parts.append(f"Of the {n(by['every_junction'])} introns with every junction in the comparison, the table of the summary (`introns_with_every_junction_in_the_comparison`), whole. `most_read_names` is the one pattern that more than half of the read names of the intron have:\n")
    parts.append(md(["`majorities_in_run_003`", "`a_junction_still_called`", "`most_read_names`", "Introns"], [[f"`{r['majorities_in_run_003']}`", r["a_junction_still_called"], f"`{r['most_read_names']}`", n(r["introns"])] for r in table_], right=(3,)))
    parts.append("All introns by the pattern of most read names, whatever their junctions (`introns_by_the_pattern_of_most_read_names`):\n")
    parts.append(md(["Pattern of most read names", "Introns"], [[f"`{k}`", n(v)] for k, v in every["introns_by_the_pattern_of_most_read_names"].items()], right=(1,)))
    write("C", parts)


# ---------------------------------------------------------------------------------- times
def times():
    order_ = (("A", "reading_places", "`python $B/reading_places.py`, the opposed readings"), ("B", "read_by_read", "`python $S/006/read_by_read.py --all-readings`"), ("B", "readings_check", "`python $S/011/readings_check.py`"),
              ("B", "reading_places", "`python $B/reading_places.py`, every reading"), ("C", "reading_places", "`python $B/reading_places.py`, every row"),
              ("addition", "rows_and_readings", "`python rows_and_readings.py`, added (section 10)"), ("addition", "readings_and_their_rows", "`python readings_and_their_rows.py`, added (section 10)"))
    rows, seen = [], set()
    for step, name, what in order_:
        path = work / f"logs/{step}.{name}.time"
        seen.add(path.name)
        text = path.read_text()
        wall = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", text)[1]
        rss = int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", text)[1])
        status = re.search(r"Exit status: (\d+)", text)[1]
        rows.append([step, what, f"`{path.name}`", wall, n(rss), f"{rss / 1048576:.2f}", status])
    assert not [p.name for p in (work / "logs").glob("*.time") if p.name not in seen]
    parts = ["Every `python` command, from the records of `/usr/bin/time -v` (`provenance/time/`):\n"]
    parts.append(md(["Step", "Command", "Record", "Wall time (m:ss)", "Maximum resident set size, kB", "GB", "Exit status"], rows, right=(3, 4, 5, 6)))
    parts.append("The seconds of each step of the main job (`provenance/run-logs/main.seconds.41708682.txt`):\n")
    parts.append(code((work / "logs/main.seconds.41708682.txt").read_text()))
    sizes = list(csv.reader(open(work / "logs/sizes_and_lines.tsv"), delimiter="\t"))
    parts.append("Every file that the steps wrote, with its size and lines (`provenance/run-logs/sizes_and_lines.tsv`):\n")
    parts.append(md(["File", "Bytes", "Lines"], [[f"`{r[0]}`", n(r[1]), n(r[2])] for r in sizes], right=(1, 2)))
    write("times", parts)


# ---------------------------------------------------------------------------------- the additions
def addition():
    first = table(work / "addition/rows_and_readings.tsv")
    names = table(work / "addition/rows_and_readings.read_names_at_junctions.tsv")
    assert sum(int(r["rows"]) for r in first) == every["rows"] == sum(int(r["rows"]) for r in names)
    rows = []
    for line in names:
        mine = [r for r in first if (r["junction"], r["read"]) == (line["junction"], line["read"])]
        pick = lambda test: sum(int(r["rows"]) for r in mine if test(r))  # noqa: E731
        elsewhere = pick(lambda r: r["category"] == "elsewhere")
        rows.append([f"`{line['junction']}`", "examined by run 003: a reading of step B" if line["read"] == "examined" else "not examined", n(line["junctions"]), n(line["read_names_at_junctions"]), n(line["rows"]), pct(line["rows"], every["rows"]),
                     f"{int(line['rows']) / int(line['read_names_at_junctions']):.2f}", n(elsewhere), n(pick(lambda r: r["category"] == "elsewhere" and r["pattern"] == "parent_exon+parent_exon")),
                     n(pick(lambda r: r["category"] == "elsewhere" and r["pattern"] == "other_contig"))])
    parts = ["**The rows of step C by whether their read is a reading of step B** (`addition/rows_and_readings.read_names_at_junctions.tsv` and `addition/rows_and_readings.tsv`). A read name at a junction is one read name with one junction of one transcript:\n"]
    parts.append(md(["Junction", "Read", "Junctions", "Read names at junctions", "Rows", "Share of all rows", "Rows for a read name at a junction", "Rows `elsewhere`", "of them `parent_exon+parent_exon`", "of them `other_contig`"], rows, right=range(2, 10)))
    examined = sum(int(r["read_names_at_junctions"]) for r in names if r["read"] == "examined")
    assert examined == readings["rows"]
    second = table(work / "addition/readings_and_their_rows.tsv")
    assert sum(int(r["readings"]) for r in second) == readings["rows"]
    kinds = ("one_row", "several_rows_of_one_pattern", "rows_of_several_patterns")
    lines = {}
    for r in second:
        key = (r["reading"], r["examined"], r["class_in_run_003"], r["category"])
        line = lines.setdefault(key, Counter())
        line[r["rows_of_the_category"]] += int(r["readings"])
        line["readings"] += int(r["readings"])
        line["rows"] += int(r["rows_of_the_readings"])
    rows = [[*(f"`{k}`" for k in key), n(line["readings"]), *(n(line[k]) for k in kinds), n(line["rows"])]
            for key, line in sorted(lines.items(), key=lambda item: (KINDS.index(item[0][0]), EXAMINED.index(item[0][1]), CLASSES.index(item[0][2]), CATEGORIES.index(item[0][3])))]
    total = Counter()
    for line in lines.values():
        total.update(line)
    rows.append(["All", "", "", "", n(total["readings"]), *(n(total[k]) for k in kinds), n(total["rows"])])
    parts.append("**The other rows of each reading** (`addition/readings_and_their_rows.tsv`). `read_by_read.py` writes one row for a reading: the first row, in the order of the table, of the category that it gives the reading. Step B says where that row lies. "
                 "Here are the readings by the rows of that category that the read name has for the junction: one row, several rows that all have the pattern of the written row, or rows of several patterns. The last column is every row of those read names for their junctions, of any category:\n")
    parts.append(md(["Kind", "Junction", "Class in run 003", "Category in run 006", "Readings", "One row of the category", "Several rows, one pattern", "Rows of several patterns", "All rows of these readings"], rows, right=range(4, 9)))
    by = {}
    for r in second:
        if r["category"] != "elsewhere":
            continue
        line = by.setdefault(r["pattern_of_the_written_row"], Counter())
        line["readings"] += int(r["readings"])
        line["rows"] += int(r["rows_of_the_readings_in_the_category"])
    rows = [[f"`{pattern}`", n(line["readings"]), n(line["rows"]), f"{line['rows'] / line['readings']:.2f}"] for pattern, line in sorted(by.items())]
    parts.append("The readings of the category `elsewhere`, of all three kinds and both groups of junctions, by the pattern of the written row, with the rows `elsewhere` that those read names have for their junctions:\n")
    parts.append(md(["Pattern of the written row", "Readings", "Their rows `elsewhere`", "Rows for a reading"], rows, right=(1, 2, 3)))
    patterns = table(work / "addition/readings_and_their_rows.patterns.tsv")
    sets = Counter()
    for r in patterns:
        sets[r["patterns_of_the_rows_of_the_category"]] += int(r["readings"])
    assert sum(sets.values()) == total["rows_of_several_patterns"]
    rows = [[", ".join(f"`{p}`" for p in key.split(",")), n(value)] for key, value in sets.most_common()]
    parts.append(f"The {n(total['rows_of_several_patterns'])} readings with rows of several patterns, by the patterns that the rows of the category have (`addition/readings_and_their_rows.patterns.tsv`, summed over its other columns):\n")
    parts.append(md(["Patterns of the rows of the category", "Readings"], rows, right=(1,)))
    write("addition", parts)
    return names, total, by


def answers(names, total, by):
    guess = load(out_dir / "guess.json")
    pattern, distance = cells(readings, "pattern"), cells(readings, "distance")
    def count(found, test):
        return sum(v for (c, value, g), v in found.items() if test(c, value, g))
    same_else = lambda c, g: g[0] == "same" and g[2] == "mapped_elsewhere" and c == "elsewhere"  # noqa: E731
    both = sum(v["all"] for v in guess.values())
    far = sum(v["other_contig_or_farther"] for v in guess.values())
    near = both - far
    opp = count(pattern, lambda c, v, g: g[0] == "opposed")
    opp_near = count(distance, lambda c, v, g: g[0] == "opposed" and v != "farther")
    parts = []
    parts.append(f"1. **Step A.** The three tables of the opposed readings, made on the cluster from the cluster's copy of the annotation, are the committed ones, byte for byte. {RAN}\n")
    by_kind = check["by_kind_of_both_groups"]
    parts.append(f"2. **Step B, the comparison made again.** The five files that `read_by_read.py` also wrote for run 006 are those of run 006, byte for byte, and the four checks of `readings_check.py` hold: {n(check['readings'])} readings, "
                 f"{n(by_kind['same'])} the same, {n(by_kind['opposed'])} opposed, and {n(by_kind['other'])} neither. Every reading joins the annotation. {RAN}\n")
    lines = []
    for examined in EXAMINED:
        v = guess[examined]
        contig = count(pattern, lambda c, value, g, e=examined: same_else(c, g) and g[1] == e and value == "other_contig")
        lines.append(f"`{examined}`: {n(v['all'])} readings, {n(contig)} on another contig ({pct(contig, v['all'])}) and {n(v['other_contig_or_farther'] - contig)} on the contig of the gene farther than 100,000 bases from the intron "
                     f"({pct(v['other_contig_or_farther'] - contig, v['all'])}), together {pct(v['other_contig_or_farther'], v['all'])}")
    parts.append(f"3. **The expectation of the specification.** The readings on which both rules say \"elsewhere\" lie mostly on another contig or far from the gene. {lines[0]}. {lines[1]}. "
                 f"The opposed readings: {n(opp_near)} of {n(opp)} within 100,000 bases, none on another contig. {RAN} So the guess holds for most of those readings and not for all: "
                 f"{n(near)} of the {n(both)} ({pct(near, both)}) lie within 100,000 bases of the intron, as every opposed reading does. **[inferred]**\n")
    ip = count(pattern, lambda c, v, g: g[0] == "same" and g[2] == "intron_present")
    ip_in = count(distance, lambda c, v, g: g[0] == "same" and g[2] == "intron_present" and v == "in_the_intron")
    idl = count(pattern, lambda c, v, g: g[0] == "same" and g[2] == "intron_deleted")
    idl_near = count(distance, lambda c, v, g: g[0] == "same" and g[2] == "intron_deleted" and v == "up_to_100")
    parts.append(f"4. **The other two kinds of sameness.** Of the {n(ip)} readings that both rules place at the gene with its intron, {n(ip_in)} have the intron between the two bases (distance 0), and the other {n(ip - ip_in)} lie within 100 bases. "
                 f"Of the {n(idl)} that both place at the gene without its intron, {'all lie' if idl == idl_near else n(idl_near) + ' lie'} within 100 bases of it, and none is on another contig. {RAN}\n")
    out = sum(every[k] for k in ("rows_not_in_the_annotation", "rows_with_another_gene_in_the_annotation", "rows_whose_intron_differs_from_the_annotation"))
    intr = every["introns_by_junctions_in_the_comparison"]
    outside = count(cells(every, "pattern"), lambda c, v, g: g[0] == "not_in_the_comparison")
    parts.append(f"5. **Step C.** Of the {n(every['rows'])} rows, {'none falls' if out == 0 else n(out) + ' fall'} out" + (": the annotation has every transcript, no row has another gene there, and no intron differs from the annotation's. " if out == 0 else " (section 9). ") + f"{n(outside)} rows are of junctions that the comparison does not have. "
                 f"Of the {n(every['introns'])} introns, {n(intr['every_junction'])} have every junction in the comparison, {n(intr['some_junctions'])} some, and {n(intr['no_junction'])} none. {RAN}\n")
    not_examined = next(r for r in names if r["junction"] == "capped" and r["read"] == "not_examined")
    pp = by["parent_exon+parent_exon"]
    else_rows = count(cells(every, "pattern"), lambda c, v, g: c == "elsewhere")
    else_pp = count(cells(every, "pattern"), lambda c, v, g: c == "elsewhere" and v == "parent_exon+parent_exon")
    else_readings = sum(line["readings"] for line in by.values())
    parts.append(f"6. **Rows are not readings, and the two tables look different for that reason** (my addition, section 10). Of the {n(else_rows)} rows `elsewhere` of step C, {n(else_pp)} ({pct(else_pp, else_rows)}) have both bases in exons of the gene itself. "
                 f"Of the {n(else_readings)} readings `elsewhere` of step B, {n(pp['readings'])} ({pct(pp['readings'], else_readings)}) have a written row of that pattern, and those read names have {n(pp['rows'])} rows `elsewhere` for their junctions, {pp['rows'] / pp['readings']:.1f} for a reading. "
                 f"{n(not_examined['rows'])} rows ({pct(not_examined['rows'], every['rows'])}) are of read names that run 003 did not examine, at the {n(not_examined['junctions'])} junctions where it stopped at 200 reads. {RAN}\n")
    parts.append(f"7. **The place of a reading is the place of one row, and for nearly all readings the other rows agree** (my addition). {n(total['rows_of_several_patterns'])} of {n(total['readings'])} readings ({pct(total['rows_of_several_patterns'], total['readings'])}) "
                 f"have rows of their category with more than one pattern. {RAN}\n")
    write("answers", parts)


checks()
step_a()
step_b()
step_c()
times()
answers(*addition())
print("fragments:", ", ".join(sorted(p.stem for p in out_dir.glob("*.md"))))
