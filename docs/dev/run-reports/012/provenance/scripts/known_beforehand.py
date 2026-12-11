#!/usr/bin/env python3
"""Run 012: the things that the specification says are known beforehand, checked on the tables
that `aligned_at_junction.py compare` wrote. Written by the HPC agent. It reads the tables and
counts nothing of its own from a read or a row of the genome stage.

    known_beforehand.py long  PREFIX SUMMARY_OF_RUN_011 OUT.tsv
    known_beforehand.py short PREFIX SUMMARY_OF_STEP_E_OF_RUN_010 OUT.tsv

It writes one line for each check (what, expected, found, holds) and ends with status 1 when a
check does not hold, so that the job stops there, as the specification asks.
"""

from __future__ import annotations

import csv
import json
import sys
from collections import Counter
from pathlib import Path

part, prefix, summary_path, out = sys.argv[1:5]
AS_NOW = "as_now"
checks = []


def table(end):
    with open(f"{prefix}.{end}", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def check(what, expected, found):
    checks.append((what, expected, found, "yes" if expected == found else "no"))


conditions = table("conditions.tsv")
now = next(r for r in conditions if r["condition"] == AS_NOW)
by = {r["condition"]: r for r in conditions}


def more_than_as_now():
    """Lines of any table on which a condition has more rows, molecules, or calls than as_now."""
    more = Counter()
    pairs = (("rows_left", "rows_left"), ("counting_rows_left", "counting_rows_left"), ("molecule_introns_left", "molecule_introns_left"),
             ("introns_called_left", "introns_called_left"), ("genes_called_left", "genes_called_left"))
    for r in conditions:
        more["conditions.tsv"] += any(int(r[a]) > int(now[b]) for a, b in pairs)
    for end in ("introns.tsv", "junctions.tsv"):
        if not Path(f"{prefix}.{end}").exists():
            continue
        for r in table(end):
            for name in by:
                if name == AS_NOW:
                    continue
                if int(r[f"supporting_{name}"]) > int(r["supporting"]) or (r[f"called_{name}"] == "yes" and r["called"] != "yes"):
                    more[end] += 1
                    break
            else:
                more[end] += 0
    if Path(f"{prefix}.by_class.tsv").exists():
        rows = table("by_class.tsv")
        first = [k for k in rows[0] if k not in ("condition", "junctions", "junctions_with_rows", "genes", "called", "genes_called", "molecules")]
        base = {tuple(r[k] for k in first): r for r in rows if r["condition"] == AS_NOW}
        more["by_class.tsv"] += sum(any(int(r[k]) > int(base[tuple(r[c] for c in first)][k]) for k in ("junctions", "junctions_with_rows", "genes", "called", "genes_called", "molecules")) for r in rows)
    if Path(f"{prefix}.by_row_class.tsv").exists():
        more["by_row_class.tsv"] += sum(any(int(v) > int(r["rows"]) for k, v in r.items() if k.startswith("left_")) for r in table("by_row_class.tsv"))
    return more


if part == "long":
    check("conditions.tsv: lines on which rows is not 673,272", 0, sum(r["rows"] != "673272" for r in conditions))
    check("conditions.tsv: rows that aligned_10 leaves", 176868, int(by["aligned_10"]["rows_left"]))
    check("conditions.tsv: rows that aligned_1 rejects", 235448, int(by["aligned_1"]["rows_rejected"]))
    check("as_now: introns called", 351, int(now["introns_called"]))
    check("as_now: genes called", 219, int(now["genes_called"]))
    classes = [r for r in table("by_class.tsv") if r["condition"] == AS_NOW]
    pairs = [r for r in classes if r["majority_in_run_003"] != "not_in_the_table"]
    absent = [r for r in classes if r["majority_in_run_003"] == "not_in_the_table"]
    check("by_class.tsv, as_now: the junctions of the seven pairs, in the order of the table", "10, 45, 734, 133, 574, 4, 1", ", ".join(r["junctions"] for r in pairs))
    check("by_class.tsv, as_now: the pairs", "conflicting/yes, intron_deleted/yes, intron_present/no, intron_present/yes, mapped_elsewhere/yes, none/yes, unclear/yes",
          ", ".join(f"{r['majority_in_run_003']}/{r['still_called']}" for r in pairs))
    check("by_class.tsv, as_now: junctions under not_in_the_table", "1695", ", ".join(r["junctions"] for r in absent))
    check("by_class.tsv, as_now: pairs with yes whose junctions are not all called", 0, sum(r["called"] != r["junctions"] for r in pairs if r["still_called"] == "yes"))
    check("by_class.tsv, as_now: called junctions of the pairs with yes, together", 767, sum(int(r["called"]) for r in pairs if r["still_called"] == "yes"))
    check("by_class.tsv, as_now: called junctions of the pair with no (the 734)", 0, sum(int(r["called"]) for r in pairs if r["still_called"] == "no"))
    check("by_class.tsv, as_now: called junctions under not_in_the_table", 0, sum(int(r["called"]) for r in absent))
    rows = table("by_row_class.tsv")
    check("by_row_class.tsv: rows under not_in_the_table", 0, sum(int(r["rows"]) for r in rows if r["pattern"] == "not_in_the_table"))
    mine = {(r["category"], r["pattern"]): int(r["rows"]) for r in rows}
    theirs = {(r["category"], r["pattern"]): int(r["rows"]) for r in json.load(open(summary_path))["rows_by_category_and_pattern"]}
    check("by_row_class.tsv: pairs of a category and a pattern", len(theirs), len(mine))
    check("by_row_class.tsv: pairs whose rows are not those of rows_by_category_and_pattern of run 011", 0, len(set(mine.items()) ^ set(theirs.items())))
    check("by_row_class.tsv: rows in all", 673272, sum(mine.values()))
else:
    summary = json.load(open(summary_path))
    check("as_now: introns called, against introns_meeting_min_support of step E of run 010", summary["introns_meeting_min_support"], int(now["introns_called"]))
    check("as_now: genes called, against genes_meeting_min_support_by_an_intron of step E of run 010", summary["genes_meeting_min_support_by_an_intron"], int(now["genes_called"]))
for name, count in sorted(more_than_as_now().items()):
    check(f"{name}: lines on which a condition has more than as_now", 0, count)

with open(out, "w") as handle:
    handle.write("check\texpected\tfound\tholds\n")
    for line in checks:
        handle.write("\t".join(map(str, line)) + "\n")
bad = [line for line in checks if line[3] != "yes"]
print(f"{len(checks) - len(bad)} of {len(checks)} checks hold", file=sys.stderr)
for line in bad:
    print("does not hold: " + " | ".join(map(str, line)), file=sys.stderr)
sys.exit(1 if bad else 0)
