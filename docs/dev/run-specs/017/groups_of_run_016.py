#!/usr/bin/env python3
"""The groups of introns that run report 016 and its review name, by rule, from the
table of the long reads of that run.

    python groups_of_run_016.py --lost docs/dev/run-reports/016/long/aligned.lost.tsv \\
        --out docs/dev/run-specs/017/groups.tsv

Of the introns that are called under ``gapless_1`` and not under ``gapless_5``:

``left_insertion_of_3_after_2``
    those whose top break is on 90% or more of the lost molecules, without a tie, and
    is three read bases inserted on the left of the junction after two aligned bases.
``same_summary_of_N``
    those whose line is the line of another of them in every column but the gene and
    the place. A group for every such line, named by how many introns have it.

**The rule reads counts alone.** It does not say that the introns of a group lost the
same molecules. Run 017 counts that.
"""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict

INTRON = ("gene_id", "contig", "intron_start", "intron_end")
PAIR = ("gapless_1", "gapless_5")
TOP = {"top_side": "left", "top_ends_with": "I", "top_length": "3", "top_run": "2"}


def groups_of(lines: list[dict[str, str]]) -> dict[str, list[tuple]]:
    here = [
        line for line in lines if (line["from"], line["to"]) == PAIR and line["called_to"] == "no"
    ]
    groups: dict[str, list[tuple]] = {"left_insertion_of_3_after_2": []}
    same: dict[tuple, list[tuple]] = defaultdict(list)
    for line in here:
        intron = tuple(line[name] for name in INTRON)
        if line["share_class"] == "90_or_more" and line["tied"] == "1":
            if all(line[name] == value for name, value in TOP.items()):
                groups["left_insertion_of_3_after_2"].append(intron)
        same[tuple(value for name, value in line.items() if name not in INTRON)].append(intron)
    for introns in sorted((i for i in same.values() if len(i) > 1), key=len, reverse=True):
        name = f"same_summary_of_{len(introns)}"
        if name in groups:
            raise SystemExit(f"two groups of {len(introns)} introns with one summary each")
        groups[name] = introns
    return groups


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--lost", required=True)
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    with open(options.lost, newline="") as handle:
        groups = groups_of(list(csv.DictReader(handle, delimiter="\t")))
    with open(options.out, "w") as handle:
        handle.write("\t".join(("group", *INTRON)) + "\n")
        for name, introns in groups.items():
            for intron in introns:
                handle.write("\t".join((name, *intron)) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
