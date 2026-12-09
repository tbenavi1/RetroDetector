#!/usr/bin/env python3
"""Set the places that an earlier run found in one state beside the places of this run.

    python place_crosswalk.py OLD.alleles.tsv NEW.alleles.tsv OUT_PREFIX \\
        [--state with_introns]

Both are tables of ``docs/dev/truth-sets/locus_alleles.py compare`` for the places of
the same assembly A in the same assembly B. ``OLD.alleles.tsv`` can be a table from
before junctions were set aside, as those of run 004 are. It needs Python 3.10 and
nothing else.

Run 004 listed 31 places of A4 that the reference holds with introns. Since then
junctions next to a short exon are set aside, so the places of a new run are not the
same list. This script does not decide which list is right. It keeps the old list as it
was, place by place and with its members as they were, and says what the new table has
at each of them.

A place of one table and a place of the other belong together when they overlap on the
same contig of A. ``OUT_PREFIX.crosswalk.tsv`` has one line for each old place in the
state, with ``category``:

``retained``
    One new place overlaps it. That place is not set aside, it has the same first and
    last base, and it overlaps no other old place.
``regrouped``
    New places that are not set aside overlap it, and it is not ``retained``: the place
    has other ends, there are several, or the new place also covers another old place.
``lost``
    No new place that is not set aside overlaps it. ``new_places`` still names the
    places that are set aside there, if there are any.

Then one line for each new place in the state that is not set aside and overlaps no old
place in the state, with the category ``new``. Its ``old_places`` are the old places in
other states that it overlaps, so that a place that is new can be told from a place
whose state is new.

``old_members`` are the members of the old place, unchanged. ``new_states`` and
``new_set_aside`` are given for each new place, in the order of ``new_places``.
``in_the_state_now`` says whether one of the new places is in the state and not set
aside. ``same_junctions`` is filled for ``retained``: whether the junctions of the old
place are the junctions of the new place that are not set aside, and
``junctions_now_set_aside`` names the old ones that are set aside now.

``OUT_PREFIX.crosswalk.json`` counts the lines by category, and those of the old places
by category and ``in_the_state_now``.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter

CATEGORIES = ("retained", "regrouped", "lost", "new")
NEEDED = {"place_id", "contig", "start", "end", "members", "state"}


def read_table(path: str, needed: set[str]) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        lines = (line for line in handle if not line.startswith("#"))
        reader = csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = needed - set(reader.fieldnames or ())
        if missing:
            raise SystemExit(f"{path}: missing columns {', '.join(sorted(missing))}")
        return list(reader)


def members_of(text: str) -> set[str]:
    members = set()
    for member in text.split(";") if text != "." else ():
        name, _, indexes = member.rpartition(":")
        members |= {f"{name}:{index}" for index in indexes.split(",")}
    return members


def overlapping(place: dict, others: dict[str, list[dict]]) -> list[dict]:
    return [
        other
        for other in others.get(place["contig"], ())
        if int(other["start"]) <= int(place["end"]) and int(other["end"]) >= int(place["start"])
    ]


def joined(values) -> str:
    return ";".join(values) or "."


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("old")
    parser.add_argument("new")
    parser.add_argument("prefix")
    parser.add_argument("--state", default="with_introns")
    options = parser.parse_args()
    old = read_table(options.old, NEEDED)
    new = read_table(options.new, NEEDED | {"set_aside", "members_set_aside"})
    old_by_contig: dict[str, list[dict]] = {}
    new_by_contig: dict[str, list[dict]] = {}
    for table, by_contig in ((old, old_by_contig), (new, new_by_contig)):
        for place in table:
            by_contig.setdefault(place["contig"], []).append(place)
    columns = (
        "category",
        "old_places",
        "old_states",
        "old_members",
        "new_places",
        "new_states",
        "new_set_aside",
        "new_members",
        "in_the_state_now",
        "same_junctions",
        "junctions_now_set_aside",
    )
    counts: Counter = Counter()
    now: Counter = Counter()
    with open(f"{options.prefix}.crosswalk.tsv", "w") as out:
        out.write("\t".join(columns) + "\n")
        for place in old:
            if place["state"] != options.state:
                continue
            found = overlapping(place, new_by_contig)
            counted = [other for other in found if other["set_aside"] == "."]
            same = aside = "."
            if not counted:
                category = "lost"
            elif (
                len(found) == 1
                and (counted[0]["start"], counted[0]["end"]) == (place["start"], place["end"])
                and len(overlapping(counted[0], old_by_contig)) == 1
            ):
                category = "retained"
                gone = members_of(counted[0]["members_set_aside"])
                kept = members_of(counted[0]["members"]) - gone
                same = "yes" if kept == members_of(place["members"]) else "no"
                aside = joined(sorted(members_of(place["members"]) & gone))
            else:
                category = "regrouped"
            there = any(other["state"] == options.state for other in counted)
            counts[category] += 1
            now[(category, "yes" if there else "no")] += 1
            values = (
                category,
                place["place_id"],
                place["state"],
                place["members"],
                joined(other["place_id"] for other in found),
                joined(other["state"] for other in found),
                joined(other["set_aside"] for other in found),
                joined(other["members"] for other in found) if found else ".",
                "yes" if there else "no",
                same,
                aside,
            )
            out.write("\t".join(values) + "\n")
        for place in new:
            if place["state"] != options.state or place["set_aside"] != ".":
                continue
            found = overlapping(place, old_by_contig)
            if any(other["state"] == options.state for other in found):
                continue
            counts["new"] += 1
            values = (
                "new",
                joined(other["place_id"] for other in found),
                joined(other["state"] for other in found),
                joined(other["members"] for other in found) if found else ".",
                place["place_id"],
                place["state"],
                place["set_aside"],
                place["members"],
                "yes",
                ".",
                ".",
            )
            out.write("\t".join(values) + "\n")
    summary = {
        "old": options.old,
        "new": options.new,
        "state": options.state,
        "old_places_in_the_state": sum(place["state"] == options.state for place in old),
        "new_places_in_the_state_not_set_aside": sum(
            place["state"] == options.state and place["set_aside"] == "." for place in new
        ),
        "lines_by_category": {category: counts[category] for category in CATEGORIES},
        "old_places_by_category_and_in_the_state_now": {
            category: {answer: now[(category, answer)] for answer in ("yes", "no")}
            for category in CATEGORIES[:3]
        },
    }
    with open(f"{options.prefix}.crosswalk.json", "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    json.dump(summary["lines_by_category"], sys.stderr)
    print(file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
