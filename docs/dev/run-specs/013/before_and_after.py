#!/usr/bin/env python3
"""The rows and the introns of the genome stage before and after a change of its rule.

    python before_and_after.py --before-rows old.genome_evidence.tsv \\
        --after-rows new.genome_evidence.tsv \\
        --before-introns old.genome_intron_support.tsv \\
        --after-introns new.genome_intron_support.tsv --out compare/rule

Both pairs of tables are of ``retrodetector genome-evidence`` on the same evidence
table and the same genome records, at the same probe. Only the code of the stage
differs. So the two row tables must have the same rows in the same order, by record
number, read group, read name, mate, transcript, and junction, and the two intron
tables the same introns. The script stops when they do not.

``.categories.tsv``
    the rows by their category before and after.
``.columns.tsv``
    for every column of the row tables, the rows whose value differs. A change of the
    rule changes ``category``. Another column that differs is reported, and is not
    expected.
``.changed_rows.tsv``
    every row whose category changed, as the table after has it, with
    ``category_before`` in front.
``.introns.tsv``
    every intron whose counts or calls differ, with the molecules that count, the
    resolved molecules, and the two calls, before and after. ``call`` and
    ``resolved_call`` say ``gained``, ``lost``, ``called_in_both``, or
    ``called_in_neither``.
``.summary.json``
    the counts of all of that, and the introns and genes that are called before and
    after, gained, and lost, by ``meets_min_support`` and by
    ``resolved_meets_min_support``. A gene is called when one of its introns is.

It describes what a change of the code moved. It does not say which of the two is
right for a row: nobody knows where these reads came from.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path

ROW_KEY = ("record_number", "read_group", "read_name", "mate", "transcript_id", "junction_index")
INTRON_KEY = ("gene_id", "contig", "intron_start", "intron_end")
COUNTS = ("supporting_molecules", "resolved_molecules", "unclear", "parent_with_intron")
CALLS = {"call": "meets_min_support", "resolved_call": "resolved_meets_min_support"}
INTRON_COLUMNS = (
    *INTRON_KEY,
    *(f"{name}_{when}" for name in COUNTS for when in ("before", "after")),
    *CALLS,
)


def header(path: str, needed: tuple[str, ...]) -> list[str]:
    with open(path, newline="") as handle:
        names = next(csv.reader(handle, delimiter="\t"), [])
    missing = [name for name in needed if name not in names]
    if missing:
        raise SystemExit(f"{path}: no column {', '.join(missing)}")
    return names


def rows(path: str):
    with open(path, newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)


def introns(path: str) -> dict[tuple, dict[str, str]]:
    header(path, (*INTRON_KEY, *COUNTS, *CALLS.values()))
    found = {}
    for row in rows(path):
        key = tuple(row[name] for name in INTRON_KEY)
        if key in found:
            raise SystemExit(f"{path}: {' '.join(key)} is there twice")
        found[key] = row
    return found


def change(before: str, after: str) -> str:
    return {
        ("yes", "yes"): "called_in_both",
        ("no", "yes"): "gained",
        ("yes", "no"): "lost",
    }.get((before, after), "called_in_neither")


def compare_rows(before: str, after: str, out: str) -> dict:
    names = header(before, (*ROW_KEY, "category"))
    names_after = header(after, (*ROW_KEY, "category"))
    shared = [name for name in names_after if name in names]
    categories: Counter = Counter()
    differs: Counter = Counter()
    total = 0
    first, second = rows(before), rows(after)
    with open(out + ".changed_rows.tsv", "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE)
        writer.writerow(["category_before", *names_after])
        for was in first:
            now = next(second, None)
            if now is None:
                raise SystemExit(f"{after} ends after {total} rows, and {before} goes on")
            total += 1
            if any(was[name] != now[name] for name in ROW_KEY):
                raise SystemExit(
                    f"row {total}: {before} has "
                    f"{' '.join(was[name] for name in ROW_KEY)} and {after} has "
                    f"{' '.join(now[name] for name in ROW_KEY)}. The two tables are not of "
                    "the same evidence."
                )
            categories[(was["category"], now["category"])] += 1
            for name in shared:
                differs[name] += was[name] != now[name]
            if was["category"] != now["category"]:
                writer.writerow([was["category"], *(now[name] for name in names_after)])
        if next(second, None) is not None:
            raise SystemExit(f"{before} ends after {total} rows, and {after} goes on")
    with open(out + ".categories.tsv", "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["category_before", "category_after", "rows"])
        for (was, now), n in sorted(categories.items()):
            writer.writerow([was, now, n])
    with open(out + ".columns.tsv", "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["column", "rows_that_differ"])
        for name in shared:
            writer.writerow([name, differs[name]])
    return {
        "rows": total,
        "rows_whose_category_changed": sum(n for (was, now), n in categories.items() if was != now),
        "rows_by_change": {
            f"{was} to {now}": n for (was, now), n in sorted(categories.items()) if was != now
        },
        "columns_only_before": [name for name in names if name not in names_after],
        "columns_only_after": [name for name in names_after if name not in names],
        "columns_that_differ": {name: n for name, n in differs.items() if n},
    }


def compare_introns(before: str, after: str, out: str) -> dict:
    old, new = introns(before), introns(after)
    if set(old) != set(new):
        only = sorted(set(old) ^ set(new))
        raise SystemExit(
            f"{len(only)} introns are in one of the two tables only, the first "
            f"{' '.join(only[0])}. The two tables are not of the same evidence."
        )
    summary: dict = {"introns": len(old), "introns_with_another_count_or_call": 0}
    by: dict[str, Counter] = {name: Counter() for name in CALLS}
    genes: dict[str, dict[str, set]] = {name: {"before": set(), "after": set()} for name in CALLS}
    with open(out + ".introns.tsv", "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(INTRON_COLUMNS)
        for key in sorted(old, key=lambda key: (key[0], key[1], int(key[2]), int(key[3]))):
            was, now = old[key], new[key]
            calls = {}
            for name, column in CALLS.items():
                calls[name] = change(was[column], now[column])
                by[name][calls[name]] += 1
                if was[column] == "yes":
                    genes[name]["before"].add(key[0])
                if now[column] == "yes":
                    genes[name]["after"].add(key[0])
            if any(was[name] != now[name] for name in (*COUNTS, *CALLS.values())):
                summary["introns_with_another_count_or_call"] += 1
                counts = [value for name in COUNTS for value in (was[name], now[name])]
                writer.writerow([*key, *counts, *(calls[name] for name in CALLS)])
    for name in CALLS:
        before_genes, after_genes = genes[name]["before"], genes[name]["after"]
        summary[name] = {
            "introns_called_before": by[name]["called_in_both"] + by[name]["lost"],
            "introns_called_after": by[name]["called_in_both"] + by[name]["gained"],
            "introns_gained": by[name]["gained"],
            "introns_lost": by[name]["lost"],
            "genes_called_before": len(before_genes),
            "genes_called_after": len(after_genes),
            "genes_gained": sorted(after_genes - before_genes),
            "genes_lost": sorted(before_genes - after_genes),
        }
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--before-rows", required=True)
    parser.add_argument("--after-rows", required=True)
    parser.add_argument("--before-introns", required=True)
    parser.add_argument("--after-introns", required=True)
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    summary = compare_rows(options.before_rows, options.after_rows, options.out)
    summary.update(compare_introns(options.before_introns, options.after_introns, options.out))
    with open(options.out + ".summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    print(
        f"{summary['rows']} rows, {summary['rows_whose_category_changed']} with another "
        f"category. Introns called: {summary['call']['introns_called_before']} before and "
        f"{summary['call']['introns_called_after']} after, "
        f"{summary['call']['introns_gained']} gained and {summary['call']['introns_lost']} lost.",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
