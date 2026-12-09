#!/usr/bin/env python3
"""The control of the annotated assembly, by the length of the exons at each junction.

    python control_by_exon_length.py ROWS.per_junction.tsv SUMMARY.control.tsv \\
        ROWS.junctions.tsv OUT_PREFIX

``ROWS.per_junction.tsv`` and ``ROWS.junctions.tsv`` are the table per junction and the
table of rows that ``docs/dev/truth-sets/assembly_junctions.py`` wrote for the assembly
the annotation belongs to (``--annotated-assembly``), from a junction table that holds
the two exon lengths. ``SUMMARY.control.tsv`` is the table that
``docs/dev/run-specs/004/junction_table_summary.py`` wrote for the same rows: every
junction whose outcome at its own gene is not ``exact``. A junction that is not listed
there is ``exact``. It needs Python 3.10 and nothing else.

On that assembly every junction should come out with its intron at its gene. Run 004
found that most junctions that do not lie next to a short exon. This script counts, for
every length, how many junctions there are and how they came out, so that the length
below which a junction is set aside can be judged from numerators and denominators.

A junction is filed under the **shorter** of its two exons. On a tie that is the exon
before the junction. ``kind`` says whether that exon is ``terminal`` (the first or last
exon of its transcript) or ``internal``.

**Two things are counted, and they are not the same.** The *outcome* of a junction is
one answer for the junction: the best that any of its rows at the gene shows. A junction
with one row that has the intron exactly is ``exact``, whatever its other rows say.
``any_no_intron_at_gene`` asks something else of every junction, whatever its outcome:
does the table hold **any** row without the intron at the junction's own gene (a row in
the state ``no_intron`` with ``at_annotated_locus`` ``yes``)? Such a row makes a false
place at the gene, also when a second row of the same junction is right. Run 004 counted
13 junctions that are ``exact`` and have such a row as well.

``OUT_PREFIX.by_length.tsv``
    One line per kind (``internal``, ``terminal``, and ``all``) and range of lengths:
    the junctions, how many are ``right`` (``exact`` or ``exact_after_shift``), how
    many have each outcome, how many have any row without the intron at the gene
    (``any_no_intron_at_gene``), and how many of those are ``right`` by their outcome
    (``right_and_any_no_intron_at_gene``).
``OUT_PREFIX.by_cutoff.tsv``
    One line per kind and cutoff. A cutoff of 20 sets aside the junctions whose shorter
    exon has fewer than 20 bases. For those set aside and for those that still count:
    the junctions, how many are not right, how many are ``no_intron_at_gene`` by their
    outcome, and how many have any row without the intron at the gene. Junctions that
    are ``uninformative`` for a short intron are left out of this table, and counted
    in the JSON file.
``OUT_PREFIX.json``
    The totals, the cutoffs, the number of junctions with each outcome, and for each
    outcome the number with any row without the intron at the gene.

The tables describe one annotation on one assembly with one aligner. They do not choose
a cutoff.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter

OUTCOMES = (
    "exact",
    "exact_after_shift",
    "uninformative",
    "intron_elsewhere_in_gene",
    "no_intron_at_gene",
    "other_gap_at_gene",
    "no_row_at_gene",
)
RIGHT = ("exact", "exact_after_shift")
RANGES = ((1, 4), (5, 9), (10, 14), (15, 19), (20, 24), (25, 29), (30, 39), (40, 49), (50, 99))
CUTOFFS = (0, 5, 10, 15, 16, 18, 20, 22, 24, 26, 28, 30, 40, 50)
KINDS = ("internal", "terminal", "all")


def read_table(path: str, needed: set[str]) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = needed - set(reader.fieldnames or ())
        if missing:
            raise SystemExit(f"{path}: missing columns {', '.join(sorted(missing))}")
        return list(reader)


def range_of(length: int) -> str:
    for low, high in RANGES:
        if low <= length <= high:
            return f"{low}-{high}"
    return f"{RANGES[-1][1] + 1}+"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("per_junction")
    parser.add_argument("control")
    parser.add_argument("rows")
    parser.add_argument("prefix")
    options = parser.parse_args()
    key = ("transcript_id", "junction_index")
    junctions = read_table(
        options.per_junction, {*key, "left_exon_length", "right_exon_length", "set_aside"}
    )
    outcomes = {}
    for row in read_table(options.control, {*key, "outcome"}):
        if row["outcome"] not in OUTCOMES:
            raise SystemExit(f"{options.control}: unknown outcome {row['outcome']}")
        outcomes[(row["transcript_id"], row["junction_index"])] = row["outcome"]
    # any row without the intron at the junction's own gene, whatever else it has
    joined = set()
    answers = set()
    columns = {*key, "state", "at_annotated_locus"}
    for row in read_table(options.rows, columns):
        answers.add(row["at_annotated_locus"])
        if (row["state"], row["at_annotated_locus"]) == ("no_intron", "yes"):
            joined.add((row["transcript_id"], row["junction_index"]))
    if "." in answers or not answers:
        raise SystemExit(
            f"{options.rows}: at_annotated_locus is not filled. The rows must be those of "
            "the assembly the annotation belongs to, made with --annotated-assembly."
        )
    last = Counter()
    for row in junctions:
        last[row["transcript_id"]] = max(last[row["transcript_id"]], int(row["junction_index"]))
    seen = set()
    by_length: dict[tuple, Counter] = {}
    filed = []
    for row in junctions:
        name = (row["transcript_id"], row["junction_index"])
        seen.add(name)
        if "." in (row["left_exon_length"], row["right_exon_length"]):
            raise SystemExit(
                f"{options.per_junction}: {name[0]} junction {name[1]} has an exon of "
                "unknown length. Make the rows with a junction table of the current "
                "prepare-annotation, which holds the exon lengths."
            )
        left, right = int(row["left_exon_length"]), int(row["right_exon_length"])
        # the shorter exon, the one before the junction on a tie
        if left <= right:
            shorter, terminal = left, int(row["junction_index"]) == 1
        else:
            shorter, terminal = right, int(row["junction_index"]) == last[row["transcript_id"]]
        outcome = outcomes.get(name, "exact")
        kind = "terminal" if terminal else "internal"
        any_joined = name in joined
        # the two tables must be of the same rows
        if (outcome == "no_intron_at_gene" and not any_joined) or (
            outcome == "no_row_at_gene" and any_joined
        ):
            raise SystemExit(
                f"{name[0]} junction {name[1]} is {outcome} in {options.control}, and "
                f"{options.rows} has {'a' if any_joined else 'no'} row without its intron at "
                "the gene. The two tables must be of the same rows."
            )
        filed.append((shorter, kind, outcome, any_joined))
        for which in (kind, "all"):
            counts = by_length.setdefault((which, range_of(shorter)), Counter())
            counts[outcome] += 1
            counts["any_no_intron_at_gene"] += any_joined
            counts["right_and_any_no_intron_at_gene"] += any_joined and outcome in RIGHT
    unknown = (set(outcomes) | joined) - seen
    if unknown:
        raise SystemExit(
            f"{len(unknown)} junctions of the other two tables are not in {options.per_junction}, "
            f"for example {sorted(unknown)[0]}. The two tables must be of the same rows."
        )
    ranges = [f"{low}-{high}" for low, high in RANGES] + [f"{RANGES[-1][1] + 1}+"]
    with open(f"{options.prefix}.by_length.tsv", "w") as out:
        extra = ("any_no_intron_at_gene", "right_and_any_no_intron_at_gene")
        header = ("kind", "shorter_exon", "junctions", "right", *OUTCOMES, *extra)
        out.write("\t".join(header) + "\n")
        for kind in KINDS:
            for name in ranges:
                counts = by_length.get((kind, name), Counter())
                total = sum(counts[o] for o in OUTCOMES)
                values = (kind, name, total, sum(counts[o] for o in RIGHT))
                values += tuple(counts[o] for o in (*OUTCOMES, *extra))
                out.write("\t".join(map(str, values)) + "\n")
    columns = (
        "kind",
        "cutoff",
        "set_aside",
        "set_aside_not_right",
        "set_aside_no_intron_at_gene",
        "set_aside_any_no_intron_at_gene",
        "counted",
        "counted_not_right",
        "counted_no_intron_at_gene",
        "counted_any_no_intron_at_gene",
    )
    with open(f"{options.prefix}.by_cutoff.tsv", "w") as out:
        out.write("\t".join(columns) + "\n")
        for kind in KINDS:
            for cutoff in CUTOFFS:
                counts = Counter()
                for shorter, its_kind, outcome, any_joined in filed:
                    if outcome == "uninformative" or kind not in (its_kind, "all"):
                        continue
                    group = "set_aside" if shorter < cutoff else "counted"
                    counts[group] += 1
                    counts[f"{group}_not_right"] += outcome not in RIGHT
                    counts[f"{group}_no_intron_at_gene"] += outcome == "no_intron_at_gene"
                    counts[f"{group}_any_no_intron_at_gene"] += any_joined
                out.write(
                    "\t".join(map(str, (kind, cutoff, *(counts[c] for c in columns[2:])))) + "\n"
                )
    totals = Counter(outcome for _shorter, _kind, outcome, _joined in filed)
    with_joined = Counter(outcome for _shorter, _kind, outcome, any_joined in filed if any_joined)
    summary = {
        "per_junction": options.per_junction,
        "control": options.control,
        "rows": options.rows,
        "junctions": len(filed),
        "outcomes": {outcome: totals[outcome] for outcome in OUTCOMES},
        "any_no_intron_at_gene": sum(with_joined.values()),
        "any_no_intron_at_gene_by_outcome": {outcome: with_joined[outcome] for outcome in OUTCOMES},
        "set_aside_in_the_rows": Counter(row["set_aside"] for row in junctions),
        "ranges": ranges,
        "cutoffs": list(CUTOFFS),
    }
    with open(f"{options.prefix}.json", "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
