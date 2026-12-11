#!/usr/bin/env python3
"""The introns of a sample counted with its records, and with the places of tags added.

    python with_tags.py --records records.genome_intron_support.tsv \\
        --with-tags tags.genome_intron_support.tsv --out compare/with_tags

Both tables are of ``retrodetector genome-evidence`` on the same pairs. The second was
made from the same alignments with a record added for every place that only an ``XA``
tag names (``docs/dev/benchmarks/tag_places.py``). The stage counts a molecule by its
read group and its read name, and the added records carry the read group of their
read, so the counts of the two tables are of the same molecules.

``.introns.tsv`` has one row for each intron of either table, with the molecules that
count and the call in each, and what changed: ``same``, ``more_molecules``,
``called_with_tags_only``, or ``new_with_tags`` for an intron that the first table does
not have. ``.summary.json`` counts the rows by what changed, and the introns and genes
that are called in each table.

An added record can only add a molecule to an intron or leave it as it was. So the
script stops when an intron has fewer molecules with the tags than without, or loses
its call: the two tables are then not of the same alignments.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path

KEY = ("gene_id", "contig", "intron_start", "intron_end")
NEEDED = (*KEY, "molecules", "supporting_molecules", "meets_min_support")


def introns(path: str) -> dict[tuple, dict[str, str]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [name for name in NEEDED if name not in (reader.fieldnames or ())]
        if missing:
            raise SystemExit(f"{path}: no column {', '.join(missing)}")
        found = {}
        for row in reader:
            key = tuple(row[name] for name in KEY)
            if key in found:
                raise SystemExit(f"{path}: {' '.join(key)} is there twice")
            found[key] = row
    return found


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--records", required=True)
    parser.add_argument("--with-tags", required=True)
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    records, tags = introns(options.records), introns(options.with_tags)
    lost = sorted(set(records) - set(tags))
    if lost:
        raise SystemExit(
            f"{len(lost)} introns of {options.records} are not in {options.with_tags}, first "
            f"{' '.join(lost[0])}. The tables are not of the same alignments."
        )
    changes: Counter = Counter()
    called = {"records": set(), "with_tags": set()}
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    columns = (*KEY, "molecules_records", "molecules_with_tags", "supporting_records")
    columns += ("supporting_with_tags", "called_records", "called_with_tags", "change")
    with open(options.out + ".introns.tsv", "w") as out:
        out.write("\t".join(columns) + "\n")
        for key in sorted(tags):
            now, then = tags[key], records.get(key)
            before = (0, 0, "no")
            if then is not None:
                before = (
                    int(then["molecules"]),
                    int(then["supporting_molecules"]),
                    then["meets_min_support"],
                )
            after = (int(now["molecules"]), int(now["supporting_molecules"]))
            after += (now["meets_min_support"],)
            if (
                after[0] < before[0]
                or after[1] < before[1]
                or (before[2], after[2]) == ("yes", "no")
            ):
                raise SystemExit(
                    f"{' '.join(key)}: {before[1]} of {before[0]} molecules count with the "
                    f"records ({before[2]}), and {after[1]} of {after[0]} with the tags added "
                    f"({after[2]}). The tables are not of the same alignments."
                )
            if then is None:
                change = "new_with_tags"
            elif after[2] != before[2]:
                change = "called_with_tags_only"
            elif after[:2] != before[:2]:
                change = "more_molecules"
            else:
                change = "same"
            changes[change] += 1
            for name, call in (("records", before[2]), ("with_tags", after[2])):
                if call == "yes":
                    called[name].add(key)
            values = [*key, before[0], after[0], before[1], after[1], before[2], after[2], change]
            out.write("\t".join(map(str, values)) + "\n")
    new_calls = called["with_tags"] - called["records"]
    summary = {
        "records": options.records,
        "with_tags": options.with_tags,
        "introns": len(tags),
        "introns_by_change": {
            name: changes[name]
            for name in ("same", "more_molecules", "called_with_tags_only", "new_with_tags")
        },
        "introns_called_with_records": len(called["records"]),
        "introns_called_with_tags": len(called["with_tags"]),
        "introns_called_with_tags_only": len(new_calls),
        "genes_called_with_records": len({key[0] for key in called["records"]}),
        "genes_called_with_tags": len({key[0] for key in called["with_tags"]}),
        "genes_called_with_tags_only": len(
            {key[0] for key in new_calls} - {key[0] for key in called["records"]}
        ),
    }
    with open(options.out + ".summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
