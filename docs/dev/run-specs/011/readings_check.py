#!/usr/bin/env python3
"""Every reading that run 006 compared, checked against what run 006 published.

    python readings_check.py --readings readings/probe50.readings.tsv \\
        --opposed docs/dev/run-reports/006/reads/probe50.opposed.tsv \\
        --summary docs/dev/run-reports/006/reads/probe50.summary.json \\
        --out readings/check.json

``--readings`` is the table that ``docs/dev/run-specs/006/read_by_read.py`` writes with
``--all-readings``: one line for each read that run 003 examined at a junction, with
its class in run 003, its category in the genome stage, whether the two are ``same``,
``opposed``, or ``other``, and whether every read of its junction was examined.

Three checks, and the script ends with an error after writing ``--out`` when one fails:

- a read is there once for a junction,
- the readings by kind, for the junctions of which every read was examined and for
  those where run 003 stopped, are the counts of the published summary, and their sum
  is its number of readings,
- the opposed readings, without the two columns that the option adds, are the lines of
  the published table of opposed readings, in its order.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path

KINDS = ("same", "opposed", "other")
GROUPS = ("all_examined", "capped")


def lines(path: str) -> tuple[list[str], list[list[str]]]:
    with open(path, newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
    return rows[0], rows[1:]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--readings", required=True)
    parser.add_argument("--opposed", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    header, readings = lines(options.readings)
    if header[-2:] != ["reading", "examined"]:
        raise SystemExit(f"{options.readings}: not a table of --all-readings")
    published = json.loads(Path(options.summary).read_text())
    counts = Counter((row[-1], row[-2]) for row in readings)
    unknown = sorted(key for key in counts if key[0] not in GROUPS or key[1] not in KINDS)
    if unknown:
        raise SystemExit(f"{options.readings}: a reading of kind {unknown[0]}")
    keys = [header.index(name) for name in ("transcript_id", "junction_index", "read_name")]
    once = len({tuple(row[index] for index in keys) for row in readings}) == len(readings)
    by_kind = {group: {kind: counts[(group, kind)] for kind in KINDS} for group in GROUPS}
    opposed_header, opposed = lines(options.opposed)
    mine = [row[:-2] for row in readings if row[-2] == "opposed"]
    found = {
        "readings": len(readings),
        "readings_by_kind": by_kind,
        "by_kind_of_both_groups": {
            kind: sum(by_kind[group][kind] for group in GROUPS) for kind in KINDS
        },
        "checks": {
            "a_read_once_for_a_junction": once,
            "the_number_of_readings": len(readings) == published["readings"],
            "the_readings_by_kind": by_kind == published["readings_by_kind"],
            "the_opposed_readings_are_the_published_ones": header[:-2] == opposed_header
            and mine == opposed,
        },
    }
    found["same"] = all(found["checks"].values())
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    Path(options.out).write_text(json.dumps(found, indent=2) + "\n")
    if not found["same"]:
        failed = ", ".join(name for name, passed in found["checks"].items() if not passed)
        raise SystemExit(f"not what run 006 published: {failed}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
