#!/usr/bin/env python3
"""Run specification 009, an addition to step C by the HPC agent: of the rows that pass with
each window, how many aligned bases the record has on the side of the junction where it has
fewer.

    window_aligned.py ROWS.tsv CLASSES.tsv OUT.tsv

ROWS.tsv is windows/records.rows.tsv of window_records.py. CLASSES.tsv is
compare/probe50.junctions.tsv of run report 006, with one line for each junction that run 003
called (majority_in_run_003, still_called).

For each window of 10, 25, 50, and 100 bases, and for the rows of that window with passes yes,
the smaller of aligned_left and aligned_right is put into one of four bins:

    the_whole_window    as many aligned bases as the window on both sides
    half_or_more        fewer than the window, and at least half of it
    fewer_than_half     at least one, and fewer than half of the window
    none                no aligned base on one side at least

and none_on_both_sides counts the rows without an aligned base on either side: a deletion or
a skip of the record covers the whole window.

One line for each window and each group of junctions: all rows, the rows of the junctions that
run 003 called by majority_in_run_003 and by whether run 006 kept the call, and the rows of
junctions that run 003 did not call. It reads the two tables and nothing else.
"""
import csv
import sys
from collections import Counter

rows_path, classes_path, out = sys.argv[1:4]
WINDOWS = (10, 25, 50, 100)
BINS = ("the_whole_window", "half_or_more", "fewer_than_half", "none", "none_on_both_sides")
with open(classes_path, newline="") as handle:
    group_of = {(row["transcript_id"], row["junction_index"]): (row["majority_in_run_003"], row["still_called"])
                for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)}
counts = Counter()
with open(rows_path, newline="") as handle:
    reader = csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
    header = next(reader)
    at = {name: index for index, name in enumerate(header)}
    for row in reader:
        group = group_of.get((row[at["transcript_id"]], row[at["junction_index"]]), ("not_called_by_run_003", "."))
        for w in WINDOWS:
            if row[at[f"passes_{w}"]] != "yes":
                continue
            left, right = int(row[at[f"aligned_left_{w}"]]), int(row[at[f"aligned_right_{w}"]])
            smaller = min(left, right)
            if smaller == w:
                name = "the_whole_window"
            elif smaller == 0:
                name = "none"
            elif 2 * smaller >= w:
                name = "half_or_more"
            else:
                name = "fewer_than_half"
            for key in (group, ("all", "all")):
                counts[(w, key, "rows_that_pass")] += 1
                counts[(w, key, name)] += 1
                counts[(w, key, "none_on_both_sides")] += left == 0 and right == 0
groups = sorted({key for _w, key, _name in counts}, key=lambda k: (k[0] == "all", k[0] == "not_called_by_run_003", k))
with open(out, "w") as handle:
    handle.write("\t".join(("window", "majority_in_run_003", "kept_by_run_006", "rows_that_pass", *BINS)) + "\n")
    for w in WINDOWS:
        for key in groups:
            handle.write("\t".join(map(str, (w, *key, counts[(w, key, "rows_that_pass")], *(counts[(w, key, name)] for name in BINS)))) + "\n")
