#!/usr/bin/env python3
"""Run 011, an addition of the HPC agent: the rows of step C beside the readings of step B.

    rows_and_readings.py ALL_ROWS READINGS OUT

Step C describes every row of the evidence, and step B every reading that run 006 compared. A
reading is one read name at one junction, among the reads that run 003 examined, and the rows of
step C are every row of every read. This script counts the rows of step C by

- the junction of the row: ``all_examined`` or ``capped`` as its readings say in the table of step
  B, or ``not_in_the_comparison`` when the table of readings has no reading of it,
- whether the read name of the row is a reading of that junction (``examined``) or not
  (``not_examined``),
- the category and the pattern of the row.

It also counts the distinct read names at junctions behind each line of the first two. It reads two
tables of this run and nothing else, decides nothing, and changes no file.
"""

from __future__ import annotations

import csv
import sys
from collections import Counter

all_rows, readings, out = sys.argv[1:4]
csv.field_size_limit(1 << 30)
junction, seen = {}, set()
with open(readings, newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
        key = (row["transcript_id"], row["junction_index"])
        if junction.setdefault(key, row["examined"]) != row["examined"]:
            sys.exit(f"{key}: two values of examined")
        seen.add((*key, row["read_name"]))
rows, pairs = Counter(), {}
with open(all_rows, newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
        key = (row["transcript_id"], row["junction_index"])
        group = junction.get(key, "not_in_the_comparison")
        read = "examined" if (*key, row["read_name"]) in seen else "not_examined"
        rows[(group, read, row["category"], row["pattern"])] += 1
        pairs.setdefault((group, read), set()).add((*key, row["read_name"]))
found = {pair for group in pairs.values() for pair in group}
if not seen <= found:
    sys.exit(f"{len(seen - found)} readings have no row")
with open(out, "w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["junction", "read", "category", "pattern", "rows"])
    for key in sorted(rows):
        writer.writerow([*key, rows[key]])
with open(out.removesuffix(".tsv") + ".read_names_at_junctions.tsv", "w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["junction", "read", "junctions", "read_names_at_junctions", "rows"])
    for key in sorted(pairs):
        writer.writerow([*key, len({pair[:2] for pair in pairs[key]}), len(pairs[key]), sum(v for k, v in rows.items() if k[:2] == key)])
print(f"{sum(rows.values())} rows, {len(seen)} readings, {len(junction)} junctions with readings")
