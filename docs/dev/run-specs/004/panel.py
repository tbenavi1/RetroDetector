#!/usr/bin/env python3
"""The panel of places that the older A4 assembly is asked about, for run 004.

The design uses the older A4 assembly as a cross-check on a panel that is chosen before
its answer is seen. This script chooses the panel by a fixed rule, from what the two
ISO1 assemblies say, and then reports what the older A4 assembly says about it. It needs
Python 3.10 and nothing else.

    python panel.py choose AT_FIRST.alleles.tsv AT_SECOND.alleles.tsv OUT_PREFIX

Both tables come from ``docs/dev/truth-sets/locus_alleles.py compare`` for the places of
one assembly (the newer A4 assembly), looked up in two others (Release 6 and the newer
ISO1 assembly). Writes ``OUT_PREFIX.panel.tsv`` and ``OUT_PREFIX.panel.json``. A place is
*stated* in a table when its state is ``occupied``, ``empty``, or ``with_introns``.

``discordant``
    Stated in both tables, with two different states. All of them are in the panel.
``unresolved``
    ``unresolved`` in at least one table. All of them are in the panel.
``concordant_occupied``, ``concordant_empty``, ``concordant_with_introns``
    Stated in both tables, with the same state. ``--sample`` of each (100) are in the
    panel, drawn with ``--seed`` (4) from the place IDs in sorted order, or all of them
    when there are no more.

A place that is ``unknown`` in a table and ``unresolved`` in neither is not in the panel.
The summary counts those as ``not_assessed``.

    python panel.py report OUT_PREFIX.panel.tsv AT_OLDER.alleles.tsv REPORT_PREFIX

``AT_OLDER.alleles.tsv`` is the table for the same places, looked up in the older A4
assembly. Writes ``REPORT_PREFIX.panel_report.tsv``, the panel with the state and reason
there, and ``REPORT_PREFIX.panel_report.json``, with the number of places of each group in
each state. Every place of the panel lies in the newer A4 assembly, so ``occupied`` is
agreement between the two A4 assemblies, ``empty`` and ``with_introns`` are
disagreement, and ``unresolved`` and ``unknown`` are places that the older assembly
cannot be asked about. The two A4 assemblies share stock history. Agreement corroborates
a place. It does not show that the sequenced F1 inherited it.
"""

from __future__ import annotations

import argparse
import csv
import json
import random
import sys
from collections import Counter
from pathlib import Path

STATED = ("occupied", "empty", "with_introns")
STATES = (*STATED, "unresolved", "unknown")
PANEL_COLUMNS = (
    "place_id",
    "group",
    "state_at_first",
    "reason_at_first",
    "state_at_second",
    "reason_at_second",
)


def read_table(path: str, needed: set[str]) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        lines = (line for line in handle if not line.startswith("#"))
        reader = csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = needed - set(reader.fieldnames or ())
        if missing:
            raise SystemExit(f"{path}: missing columns {', '.join(sorted(missing))}")
        return list(reader)


def alleles(path: str) -> dict[str, dict[str, str]]:
    rows = read_table(path, {"place_id", "state", "reason"})
    table = {row["place_id"]: row for row in rows}
    if len(table) != len(rows):
        raise SystemExit(f"{path}: a place ID appears more than once")
    strange = {row["state"] for row in rows} - set(STATES)
    if strange:
        raise SystemExit(f"{path}: unknown state {', '.join(sorted(strange))}")
    return table


def group_of(first: str, second: str) -> str:
    if "unresolved" in (first, second):
        return "unresolved"
    if "unknown" in (first, second):
        return "not_assessed"
    return f"concordant_{first}" if first == second else "discordant"


def choose(options) -> int:
    if options.sample < 0:
        raise SystemExit("--sample must be 0 or more")
    first, second = alleles(options.first), alleles(options.second)
    if set(first) != set(second):
        raise SystemExit(
            f"{options.first} and {options.second} do not hold the same places. "
            "Both must be comparisons of one places table."
        )
    groups: dict[str, list[str]] = {}
    for place in sorted(first):
        group = group_of(first[place]["state"], second[place]["state"])
        groups.setdefault(group, []).append(place)
    chosen: dict[str, list[str]] = {}
    generator = random.Random(options.seed)
    for group in sorted(groups):
        places = groups[group]
        if group == "not_assessed":
            continue
        if group.startswith("concordant_") and len(places) > options.sample:
            places = sorted(generator.sample(places, options.sample))
        chosen[group] = places
    with open(f"{options.prefix}.panel.tsv", "w") as out:
        out.write("\t".join(PANEL_COLUMNS) + "\n")
        for group, places in chosen.items():
            for place in places:
                row = (
                    place,
                    group,
                    first[place]["state"],
                    first[place]["reason"],
                    second[place]["state"],
                    second[place]["reason"],
                )
                out.write("\t".join(row) + "\n")
    summary = {
        "first": options.first,
        "second": options.second,
        "sample": options.sample,
        "seed": options.seed,
        "places": len(first),
        "places_by_group": {group: len(places) for group, places in sorted(groups.items())},
        "in_panel_by_group": {group: len(places) for group, places in chosen.items()},
        "in_panel": sum(len(places) for places in chosen.values()),
    }
    Path(f"{options.prefix}.panel.json").write_text(json.dumps(summary, indent=2) + "\n")
    json.dump(summary["in_panel_by_group"], sys.stderr)
    print(file=sys.stderr)
    return 0


def report(options) -> int:
    panel = read_table(options.panel, set(PANEL_COLUMNS))
    older = alleles(options.older)
    missing = [row["place_id"] for row in panel if row["place_id"] not in older]
    if missing:
        raise SystemExit(
            f"{len(missing)} places of the panel are not in {options.older}, "
            f"for example {missing[0]}"
        )
    counts: dict[str, Counter] = {}
    with open(f"{options.prefix}.panel_report.tsv", "w") as out:
        out.write("\t".join((*PANEL_COLUMNS, "state_at_older", "reason_at_older")) + "\n")
        for row in panel:
            there = older[row["place_id"]]
            counts.setdefault(row["group"], Counter())[there["state"]] += 1
            values = [row[column] for column in PANEL_COLUMNS]
            out.write("\t".join((*values, there["state"], there["reason"])) + "\n")
    summary = {
        "panel": options.panel,
        "older": options.older,
        "places": len(panel),
        "state_at_older_by_group": {
            group: {state: counter[state] for state in STATES}
            for group, counter in sorted(counts.items())
        },
    }
    Path(f"{options.prefix}.panel_report.json").write_text(json.dumps(summary, indent=2) + "\n")
    json.dump(summary["state_at_older_by_group"], sys.stderr)
    print(file=sys.stderr)
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    commands = parser.add_subparsers(dest="command", required=True)
    choose_ = commands.add_parser("choose", help="choose the panel from two comparisons")
    choose_.add_argument("first", help="alleles table of the places in one other assembly")
    choose_.add_argument("second", help="alleles table of the same places in a second one")
    choose_.add_argument("prefix", help="start of the two output file names")
    choose_.add_argument("--sample", type=int, default=100, help="places per concordant group")
    choose_.add_argument("--seed", type=int, default=4, help="seed of the sample")
    choose_.set_defaults(run=choose)
    report_ = commands.add_parser("report", help="what the older assembly says about the panel")
    report_.add_argument("panel", help="panel table of the first step")
    report_.add_argument("older", help="alleles table of the same places in the older assembly")
    report_.add_argument("prefix", help="start of the two output file names")
    report_.set_defaults(run=report)
    options = parser.parse_args()
    return options.run(options)


if __name__ == "__main__":
    sys.exit(main())
