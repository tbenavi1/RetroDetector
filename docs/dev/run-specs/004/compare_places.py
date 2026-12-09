#!/usr/bin/env python3
"""Compare two tables of places of one assembly, for run 004.

    python compare_places.py FIRST.places.tsv SECOND.places.tsv OUT_PREFIX [--not-set-aside]

Both tables come from ``docs/dev/truth-sets/locus_alleles.py places`` for the same
assembly, for example from alignments made with two seed settings. A place of one table
is shared when it overlaps a place of the other table on the same contig. Writes
``OUT_PREFIX.json`` with the counts, and ``OUT_PREFIX.only_first.tsv`` and
``OUT_PREFIX.only_second.tsv`` with the places that the other table lacks. It needs
Python 3.10 and nothing else.

``--not-set-aside`` (added for run 005) compares the places that count only: the
places that are set aside are taken out of **both** tables before any overlap is
looked for. Without it, a place that counts in one table is called shared when the
other table has nothing there but a place that is set aside. Taking the places that
are set aside out of the list of unshared places afterward does not bring such a
place back. With the option, ``junctions_in_places_only_*`` adds up the junctions
that are not set aside.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from bisect import bisect_right
from pathlib import Path

NEEDED = {"place_id", "contig", "start", "end", "length", "members", "junctions"}


def read_places(path: str) -> tuple[list[str], list[dict[str, str]]]:
    with open(path, newline="") as handle:
        lines = (line for line in handle if not line.startswith("#"))
        reader = csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = NEEDED - set(reader.fieldnames or ())
        if missing:
            raise SystemExit(f"{path}: missing columns {', '.join(sorted(missing))}")
        return list(reader.fieldnames), list(reader)


def unshared(places: list[dict], others: list[dict]) -> list[dict]:
    """The places that overlap no place of the other table."""
    by_contig: dict[str, list[tuple[int, int]]] = {}
    for other in others:
        by_contig.setdefault(other["contig"], []).append((int(other["start"]), int(other["end"])))
    reach: dict[str, tuple[list[int], list[int]]] = {}
    for contig, intervals in by_contig.items():
        intervals.sort()
        furthest, ends = 0, []
        for _start, end in intervals:
            furthest = max(furthest, end)
            ends.append(furthest)
        reach[contig] = ([start for start, _ in intervals], ends)
    alone = []
    for place in places:
        starts, ends = reach.get(place["contig"], ([], []))
        # the intervals that start at or before the end of this place
        index = bisect_right(starts, int(place["end"]))
        if not index or ends[index - 1] < int(place["start"]):
            alone.append(place)
    return alone


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("first")
    parser.add_argument("second")
    parser.add_argument("prefix")
    parser.add_argument("--not-set-aside", action="store_true")
    options = parser.parse_args()
    header, first = read_places(options.first)
    second_header, second = read_places(options.second)
    summary: dict = {"first": options.first, "second": options.second}
    junctions = "junctions"
    if options.not_set_aside:
        for path, columns in ((options.first, header), (options.second, second_header)):
            if not {"set_aside", "junctions_not_set_aside"} <= set(columns):
                raise SystemExit(f"{path}: --not-set-aside needs the column set_aside")
        summary["places_set_aside_left_out"] = {
            name: sum(place["set_aside"] != "." for place in places)
            for name, places in (("first", first), ("second", second))
        }
        first = [place for place in first if place["set_aside"] == "."]
        second = [place for place in second if place["set_aside"] == "."]
        junctions = "junctions_not_set_aside"
    for name, places, others in (("first", first, second), ("second", second, first)):
        alone = unshared(places, others)
        with open(f"{options.prefix}.only_{name}.tsv", "w") as out:
            out.write("\t".join(header) + "\n")
            for place in alone:
                out.write("\t".join(place.get(column, ".") for column in header) + "\n")
        summary[f"places_{name}"] = len(places)
        summary[f"shared_{name}"] = len(places) - len(alone)
        summary[f"only_{name}"] = len(alone)
        summary[f"junctions_in_places_only_{name}"] = sum(int(p[junctions]) for p in alone)
    Path(f"{options.prefix}.json").write_text(json.dumps(summary, indent=2) + "\n")
    json.dump(summary, sys.stderr)
    print(file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
