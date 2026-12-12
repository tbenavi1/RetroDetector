#!/usr/bin/env python3
"""Run 013, step F: is there a surprise in what before_and_after.py wrote?

    surprise.py PREFIX        (reads PREFIX.summary.json and PREFIX.introns.tsv)

Written by the HPC agent. The specification of step F says what is a surprise: a row whose
category changed in another way than from parent_with_intron to unclear, a column other than
category that differs, and an intron that loses a call or a molecule. The script prints each
that it finds, and then one line, "surprise: yes" or "surprise: no". The job runs the control on
the same files when the line says yes.
"""
import csv
import json
import sys

prefix = sys.argv[1]
summary = json.load(open(prefix + ".summary.json"))
found = []
for change, rows in summary["rows_by_change"].items():
    if change != "parent_with_intron to unclear":
        found.append(f"{rows} rows changed from {change}")
for column, rows in summary["columns_that_differ"].items():
    if column != "category":
        found.append(f"the column {column} differs in {rows} rows")
for name in ("call", "resolved_call"):
    if summary[name]["introns_lost"]:
        found.append(f"{summary[name]['introns_lost']} introns lost by {name}")
fewer = {"supporting_molecules": 0, "resolved_molecules": 0}
with open(prefix + ".introns.tsv", newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        for name in fewer:
            fewer[name] += int(row[name + "_after"]) < int(row[name + "_before"])
for name, introns in fewer.items():
    if introns:
        found.append(f"{introns} introns have fewer {name} after than before")
for line in found:
    print(line)
print("surprise: yes" if found else "surprise: no")
