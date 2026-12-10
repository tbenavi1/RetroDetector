#!/usr/bin/env python3
"""What a rule for short exons sets aside on the annotated assembly, and what it leaves.

    python docs/dev/benchmarks/short_exon_rules.py ROWS.per_junction.tsv \\
        SUMMARY.control.tsv ROWS.junctions.tsv --out TABLE.tsv

The three tables are those that ``docs/dev/run-specs/005/control_by_exon_length.py``
reads: the table per junction and the rows that ``docs/dev/truth-sets/assembly_junctions.py``
wrote for the assembly the annotation belongs to (``--annotated-assembly``), and the
control table of ``docs/dev/run-specs/004/junction_table_summary.py`` for the same rows,
which lists every junction whose outcome at its own gene is not ``exact``. On that
assembly every junction should come out with its intron at its gene.

That script files a junction under the shorter of its two exons and gives one line per
cutoff. A rule with one length for an exon with a junction on both sides and another
for the first or last exon of a transcript asks **each** exon of a junction by its own
kind, which is not the same question. This script asks it with the function of the
junction script itself (``short_exons``), so that what is counted here is the rule as
that script applies it, for any pair of lengths.

``--rule INTERNAL:TERMINAL`` names a rule and can be given several times. Without it
the table has 20 for every exon (the rule of run 005, the first run that set junctions
aside), 22 for every exon, 22 and 20 (the rule since 10 December 2026), and 24 and 20.

The three tables must be of the same rows. As in the script of run 005, an outcome that
is not known ends the run, and so does a junction whose outcome and rows contradict
each other: ``no_intron_at_gene`` without a row that lacks the intron at the gene, or
``no_row_at_gene`` with one. The two seed settings of a run share every transcript and
junction name, so a control table set beside the rows of the other setting would
otherwise be counted without a word.

One line per rule: the junctions it sets aside and those that still count, and of each
how many are not right (their outcome is neither ``exact`` nor ``exact_after_shift``),
how many are ``no_intron_at_gene`` by their outcome, and how many have any row without
their intron at their own gene, whatever their outcome. ``set_aside_unknown`` counts
junctions with an exon of unknown length, which a table of the current
``prepare-annotation`` does not have. Junctions that are ``uninformative`` for a short
intron are counted in a column of their own and in no other.

The table describes one annotation on one assembly with one aligner. It needs Python
3.10 and nothing else.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import sys
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

TRUTH = Path(__file__).resolve().parents[1] / "truth-sets"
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
RULES = ((20, 20), (22, 22), (22, 20), (24, 20))
COUNTS = ("junctions", "not_right", "no_intron_at_gene", "any_no_intron_at_gene")
COLUMNS = (
    "short_exon",
    "short_terminal_exon",
    "junctions",
    "uninformative",
    "set_aside_unknown",
    *(f"set_aside_{name}" for name in COUNTS),
    *(f"counted_{name}" for name in COUNTS),
)


def load(name: str):
    spec = importlib.util.spec_from_file_location(name, TRUTH / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def read_table(path: str, needed: set[str]) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = needed - set(reader.fieldnames or ())
        if missing:
            raise SystemExit(f"{path}: missing columns {', '.join(sorted(missing))}")
        return list(reader)


def a_rule(text: str) -> tuple[int, int]:
    try:
        internal, terminal = (int(part) for part in text.split(":"))
    except ValueError:
        raise argparse.ArgumentTypeError(f"{text}: need INTERNAL:TERMINAL, as in 22:20") from None
    if internal < 0 or terminal < 0:
        raise argparse.ArgumentTypeError(f"{text}: need lengths of 0 or more")
    return internal, terminal


def checksum(path: str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def count(options) -> list[dict]:
    """One dictionary of counts for each rule, in the order of the rules."""
    short_exons = load("assembly_junctions").short_exons
    key = ("transcript_id", "junction_index")
    junctions = read_table(options.per_junction, {*key, "left_exon_length", "right_exon_length"})
    outcomes = {}
    for row in read_table(options.control, {*key, "outcome"}):
        if row["outcome"] not in OUTCOMES:
            raise SystemExit(f"{options.control}: unknown outcome {row['outcome']}")
        outcomes[(row["transcript_id"], row["junction_index"])] = row["outcome"]
    joined = set()
    answers = set()
    for row in read_table(options.rows, {*key, "state", "at_annotated_locus"}):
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
    names = {(row["transcript_id"], row["junction_index"]) for row in junctions}
    unknown = (set(outcomes) | joined) - names
    if unknown:
        raise SystemExit(
            f"{len(unknown)} junctions of the other two tables are not in {options.per_junction}, "
            f"for example {sorted(unknown)[0]}. The three tables must be of the same rows."
        )
    # the control table and the rows must be of the same alignments
    for name in sorted(names):
        outcome, any_joined = outcomes.get(name, "exact"), name in joined
        if (outcome == "no_intron_at_gene" and not any_joined) or (
            outcome == "no_row_at_gene" and any_joined
        ):
            raise SystemExit(
                f"{name[0]} junction {name[1]} is {outcome} in {options.control}, and "
                f"{options.rows} has {'a' if any_joined else 'no'} row without its intron at "
                "the gene. The two tables must be of the same rows."
            )
    lines = []
    for internal, terminal in options.rule:
        rule = SimpleNamespace(short_exon=internal, short_terminal_exon=terminal)
        counts = Counter()
        for row in junctions:
            name = (row["transcript_id"], row["junction_index"])
            left, right = (
                None if row[column] == "." else int(row[column])
                for column in ("left_exon_length", "right_exon_length")
            )
            number = int(row["junction_index"])
            aside = short_exons(left, right, number == 1, number == last[name[0]], rule)[
                "set_aside"
            ]
            outcome = outcomes.get(name, "exact")
            counts["junctions"] += 1
            if outcome == "uninformative":
                counts["uninformative"] += 1
                continue
            if aside == "unknown":
                counts["set_aside_unknown"] += 1
                continue
            where = "counted" if aside == "." else "set_aside"
            counts[f"{where}_junctions"] += 1
            counts[f"{where}_not_right"] += outcome not in RIGHT
            counts[f"{where}_no_intron_at_gene"] += outcome == "no_intron_at_gene"
            counts[f"{where}_any_no_intron_at_gene"] += name in joined
        lines.append(
            {
                **{column: counts[column] for column in COLUMNS},
                "short_exon": internal,
                "short_terminal_exon": terminal,
            }
        )
    return lines


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("per_junction")
    parser.add_argument("control")
    parser.add_argument("rows")
    parser.add_argument("--rule", type=a_rule, action="append", metavar="INTERNAL:TERMINAL")
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    options.rule = options.rule or list(RULES)
    lines = count(options)
    with open(options.out, "w") as out:
        out.write("# made by docs/dev/benchmarks/short_exon_rules.py\n")
        for path in (options.per_junction, options.control, options.rows):
            out.write(f"# {Path(path).name}\tsha256 {checksum(path)}\n")
        out.write("\t".join(COLUMNS) + "\n")
        for line in lines:
            out.write("\t".join(str(line[column]) for column in COLUMNS) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
