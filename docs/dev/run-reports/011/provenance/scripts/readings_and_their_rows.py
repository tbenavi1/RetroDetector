#!/usr/bin/env python3
"""Run 011, an addition of the HPC agent: the other rows of each reading of step B.

    readings_and_their_rows.py ALL_ROWS PLACES_OF_THE_READINGS OUT_PREFIX

``read_by_read.py`` gives a reading the category of its rows by an order (``elsewhere`` first), and
writes one row for it: the first row of that category in the order of the table. Step B says where
that one row lies. A read name can have several rows for one junction. This script takes every
reading of ``readings/places.rows.tsv`` and its rows in ``all/probe50.rows.tsv``, and counts the
readings by whether the rows **of the reading's category** are

``one_row``
    one row, which is the written one,
``several_rows_of_one_pattern``
    several rows, all with the pattern of the written row,
``rows_of_several_patterns``
    several rows, of which at least one has another pattern than the written row.

``OUT_PREFIX.tsv`` has the counts by kind of reading, group of the junction, class in run 003,
category, and pattern of the written row. ``OUT_PREFIX.patterns.tsv`` has, for the readings of the
third kind, the patterns of the rows of the category, sorted, with the number of readings.
It checks that the written row is among the rows by its record number and its pattern. It reads
two tables of this run and nothing else, decides nothing, and changes no file.
"""

from __future__ import annotations

import csv
import sys
from collections import Counter, defaultdict

all_rows, places, prefix = sys.argv[1:4]
csv.field_size_limit(1 << 30)
readings = {}
with open(places, newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
        key = (row["transcript_id"], row["junction_index"], row["read_name"])
        if key in readings:
            sys.exit(f"{key}: twice")
        readings[key] = row
rows = defaultdict(list)
with open(all_rows, newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
        key = (row["transcript_id"], row["junction_index"], row["read_name"])
        if key in readings:
            rows[key].append((row["category"], row["pattern"], row["record_number"]))
counts, sums, patterns = Counter(), Counter(), Counter()
for key, reading in readings.items():
    mine = [found for found in rows[key] if found[0] == reading["category"]]
    if (reading["category"], reading["pattern"], reading["record_number"]) not in mine:
        sys.exit(f"{key}: the written row is not among the rows of the reading")
    seen = {found[1] for found in mine}
    kind = "one_row" if len(mine) == 1 else "several_rows_of_one_pattern" if len(seen) == 1 else "rows_of_several_patterns"
    group = (reading["reading"], reading["examined"], reading["class_in_run_003"], reading["category"], reading["pattern"], kind)
    counts[group] += 1
    sums[(group, "all")] += len(rows[key])
    sums[(group, "category")] += len(mine)
    if kind == "rows_of_several_patterns":
        patterns[(*group[:5], ",".join(sorted(seen)))] += 1
with open(prefix + ".tsv", "w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["reading", "examined", "class_in_run_003", "category", "pattern_of_the_written_row", "rows_of_the_category", "readings", "rows_of_the_readings", "rows_of_the_readings_in_the_category"])
    for group in sorted(counts):
        writer.writerow([*group, counts[group], sums[(group, "all")], sums[(group, "category")]])
with open(prefix + ".patterns.tsv", "w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["reading", "examined", "class_in_run_003", "category", "pattern_of_the_written_row", "patterns_of_the_rows_of_the_category", "readings"])
    for group in sorted(patterns):
        writer.writerow([*group, patterns[group]])
print(f"{len(readings)} readings, {sum(len(v) for v in rows.values())} rows of them")
