#!/usr/bin/env python3
"""The genome evidence of each called junction, beside what run 003 said of its reads.

    python by_class_of_run_003.py GENOME_SUPPORT.tsv INTRONS.junctions.tsv \\
        REACH.junctions.tsv OUT_PREFIX

``GENOME_SUPPORT.tsv`` is the support table of ``retrodetector genome-evidence``.
``INTRONS.junctions.tsv`` and ``REACH.junctions.tsv`` are the tables of run 003 for the
same evidence (``docs/dev/run-reports/003/introns/`` and ``reach/``): for every called
junction, ``majority`` is the class of more than half of its reads by what their genome
alignments show at the intron, and ``group`` says where the legacy workflow put the
best cluster of the gene (``parent_only``, ``distant``, or ``none``).

Run 003 and the new stage read the same genome alignments with different rules. Run 003
asked whether any genome alignment of a read has intron bases aligned. The new stage
asks whether the read runs straight on through the intron at the read bases that give
the evidence. Neither is truth. Where they agree, the new stage leaves out the
junctions that run 003 called ``intron_present`` and keeps the others, and the
junctions where they disagree are the ones to look at.

``OUT_PREFIX.by_class.tsv``
    One line per class of run 003 and group, and a line ``all`` for each class: the
    junctions, how many still meet the minimum support, the molecules, and the
    molecules in each category of the new stage.
``OUT_PREFIX.disagree.tsv``
    The junctions that run 003 called ``intron_present`` and that still meet the
    minimum, and the junctions of any other class that no longer do, with their counts.

Every junction of ``INTRONS.junctions.tsv`` must be in the two other tables, and must
have met the minimum before. The script stops when one is not, since the tables would
then not be of the same evidence. It needs Python 3.10 and nothing else.
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter

CATEGORIES = ("elsewhere", "parent_without_intron", "unclear", "not_aligned", "parent_with_intron")
COUNTS = ("junctions", "still_called", "molecules", *CATEGORIES)
KEY = ("transcript_id", "junction_index")


def read_table(path: str, needed: tuple[str, ...]) -> dict[tuple[str, str], dict[str, str]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = [name for name in (*KEY, *needed) if name not in (reader.fieldnames or ())]
        if missing:
            raise SystemExit(f"{path}: missing columns {', '.join(missing)}")
        return {(row["transcript_id"], row["junction_index"]): row for row in reader}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("support")
    parser.add_argument("introns")
    parser.add_argument("reach")
    parser.add_argument("prefix")
    options = parser.parse_args()
    needed = ("molecules", "meets_min_support", "met_min_support_before", *CATEGORIES)
    support = read_table(options.support, needed)
    introns = read_table(options.introns, ("gene_id", "majority"))
    reach = read_table(options.reach, ("group",))
    for name, table in ((options.support, support), (options.reach, reach)):
        absent = sorted(set(introns) - set(table))
        if absent:
            raise SystemExit(
                f"{len(absent)} junctions of {options.introns} are not in {name}, for example "
                f"{absent[0][0]} junction {absent[0][1]}. The tables must be of the same evidence."
            )
    not_called = sorted(k for k in introns if support[k]["met_min_support_before"] != "yes")
    if not_called:
        raise SystemExit(
            f"{len(not_called)} junctions of {options.introns} did not meet the minimum support "
            f"before in {options.support}, for example {not_called[0][0]} junction "
            f"{not_called[0][1]}. The tables must be of the same evidence and the same minimum."
        )
    counts: dict[tuple[str, str], Counter] = {}
    disagree = []
    for where, row in introns.items():
        found = support[where]
        still = found["meets_min_support"] == "yes"
        for group in (reach[where]["group"], "all"):
            here = counts.setdefault((row["majority"], group), Counter())
            here["junctions"] += 1
            here["still_called"] += still
            here["molecules"] += int(found["molecules"])
            for category in CATEGORIES:
                here[category] += int(found[category])
        if (row["majority"] == "intron_present") == still:
            disagree.append(
                [row["gene_id"], *where, row["majority"], reach[where]["group"]]
                + ["yes" if still else "no", found["molecules"]]
                + [found[category] for category in CATEGORIES]
            )
    with open(f"{options.prefix}.by_class.tsv", "w") as out:
        out.write("\t".join(("majority_in_run_003", "group", *COUNTS)) + "\n")
        for majority, group in sorted(counts, key=lambda k: (k[0], k[1] != "all", k[1])):
            here = counts[(majority, group)]
            out.write("\t".join([majority, group, *(str(here[name]) for name in COUNTS)]) + "\n")
    with open(f"{options.prefix}.disagree.tsv", "w") as out:
        header = ("gene_id", *KEY, "majority_in_run_003", "group", "still_called", "molecules")
        out.write("\t".join((*header, *CATEGORIES)) + "\n")
        for line in sorted(disagree):
            out.write("\t".join(line) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
