#!/usr/bin/env python3
"""Run specification 009, step C: the tabulations that the specification asks for, from
windows/records.rows.tsv of window_records.py. Written by the HPC agent.

    window_tabulate.py ROWS.tsv SUMMARY.tsv OUT_PREFIX

For each window of 25, 50, and 100 bases:

OUT_PREFIX.tabulation.tsv
    rows                              the rows of the table
    cover_the_window                  span is yes
    cover_and_over_the_allowance      span is yes and inserted is more than 10
    cover_and_pass                    passes is yes
    over_with_an_insertion_of_20_or_more
                                      of cover_and_over_the_allowance: largest_insertion is 20 or more
    pass_with_fewer_aligned_bases_than_the_window_on_a_side
                                      of cover_and_pass: aligned_left or aligned_right is less than the window
    the same for the left side alone, the right side alone, and both sides
OUT_PREFIX.distance_of_the_largest_insertion.tsv
    of the rows that cover the window, are over the allowance, and have a single insertion
    of 20 bases or more: the rows by the absolute value of largest_insertion_offset, in
    steps of 10 bases (0 to 9, 10 to 19, and so on)

It stops if its counts of the rows that cover, that are over the allowance, and that pass
are not those of SUMMARY.tsv, which window_records.py wrote. It reads the two tables and
nothing else.
"""
import csv
import sys
from collections import Counter

rows_path, summary_path, out = sys.argv[1:4]
WINDOWS = (25, 50, 100)
ALLOWANCE, LARGE = 10, 20
names = ("rows", "cover_the_window", "cover_and_over_the_allowance", "cover_and_pass", "over_with_an_insertion_of_20_or_more",
         "pass_with_fewer_aligned_bases_than_the_window_on_a_side", "pass_with_fewer_on_the_left_only", "pass_with_fewer_on_the_right_only", "pass_with_fewer_on_both_sides")
counts = {w: Counter() for w in WINDOWS}
distance = {w: Counter() for w in WINDOWS}
with open(rows_path, newline="") as handle:
    reader = csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
    header = next(reader)
    at = {name: index for index, name in enumerate(header)}
    for row in reader:
        for w in WINDOWS:
            here = counts[w]
            here["rows"] += 1
            span = row[at[f"span_{w}"]]
            passes = row[at[f"passes_{w}"]]
            if span not in ("yes", "no") or passes not in ("yes", "no"):
                raise SystemExit(f"record {row[0]}: span_{w} or passes_{w} is neither yes nor no")
            if span != "yes":
                if passes == "yes":
                    raise SystemExit(f"record {row[0]}: passes at {w} without covering the window")
                continue
            here["cover_the_window"] += 1
            over = int(row[at[f"inserted_{w}"]]) > ALLOWANCE
            if over == (passes == "yes"):
                raise SystemExit(f"record {row[0]}: passes_{w} does not follow from span_{w} and inserted_{w}")
            if over:
                here["cover_and_over_the_allowance"] += 1
                largest = row[at[f"largest_insertion_{w}"]]
                if largest != "." and int(largest) >= LARGE:
                    here["over_with_an_insertion_of_20_or_more"] += 1
                    distance[w][abs(int(row[at[f"largest_insertion_offset_{w}"]])) // 10] += 1
            else:
                here["cover_and_pass"] += 1
                left = int(row[at[f"aligned_left_{w}"]]) < w
                right = int(row[at[f"aligned_right_{w}"]]) < w
                here["pass_with_fewer_aligned_bases_than_the_window_on_a_side"] += left or right
                here["pass_with_fewer_on_the_left_only"] += left and not right
                here["pass_with_fewer_on_the_right_only"] += right and not left
                here["pass_with_fewer_on_both_sides"] += left and right

with open(summary_path, newline="") as handle:
    summary = {int(row["overhang"]): row for row in csv.DictReader(handle, delimiter="\t")}
for w in WINDOWS:
    for mine, theirs in (("rows", "rows"), ("cover_the_window", "with_span"), ("cover_and_over_the_allowance", "with_span_over_the_allowance"), ("cover_and_pass", "pass")):
        if counts[w][mine] != int(summary[w][theirs]):
            raise SystemExit(f"window {w}: {mine} is {counts[w][mine]} here and {theirs} is {summary[w][theirs]} in {summary_path}")

with open(f"{out}.tabulation.tsv", "w") as handle:
    handle.write("\t".join(("window", *names)) + "\n")
    for w in WINDOWS:
        handle.write("\t".join(map(str, (w, *(counts[w][name] for name in names)))) + "\n")
with open(f"{out}.distance_of_the_largest_insertion.tsv", "w") as handle:
    handle.write("window\tdistance_from_the_junction_from\tdistance_from_the_junction_to\trows\n")
    for w in WINDOWS:
        for step in range(0, max(distance[w], default=-1) + 1):
            handle.write(f"{w}\t{step * 10}\t{step * 10 + 9}\t{distance[w][step]}\n")
print("the counts of the rows that cover, are over the allowance, and pass are those of", summary_path)
