#!/usr/bin/env python3
"""Which called junctions keep their call, by what run 003 said of most of their reads.

    python by_class_of_run_003.py GENOME_SUPPORT.tsv INTRONS.junctions.tsv \\
        REACH.junctions.tsv OUT_PREFIX

``GENOME_SUPPORT.tsv`` is the support table of ``retrodetector genome-evidence``.
``INTRONS.junctions.tsv`` and ``REACH.junctions.tsv`` are the tables of run 003 for the
same evidence (``docs/dev/run-reports/003/introns/`` and ``reach/``): for every called
junction, ``majority`` is the class of more than half of its reads by what their genome
alignments show at the intron, and ``group`` says where the legacy workflow put the
best cluster of the gene (``parent_only``, ``distant``, or ``none``).

**This table describes, and does not compare the two rules.** Run 003 labeled a
junction by the majority of at most 200 of its reads. The new stage calls a junction
when ten molecules are left. A junction with 158 reads that hold the intron and 26 that
lie elsewhere is ``intron_present`` by its majority, and keeps its call with the 26,
and the two rules can agree on every one of its reads. Whether they agree is asked read
by read, in ``read_by_read.py``.

``OUT_PREFIX.by_class.tsv``
    One line per majority class of run 003 and group, and a line ``all`` for each
    class: the junctions, how many still meet the minimum support
    (``still_called``), how many meet it with the resolved molecules alone
    (``still_called_on_resolved``, those that are ``elsewhere`` or
    ``parent_without_intron``), how many meet it only with molecules of which nothing
    is known (``still_called_only_with_unresolved``), the molecules, and the molecules
    in each category of the new stage.
``OUT_PREFIX.junctions.tsv``
    The same for every called junction of run 003, one line each.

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
CALLS = ("still_called", "still_called_on_resolved", "still_called_only_with_unresolved")
COUNTS = ("junctions", *CALLS, "molecules", *CATEGORIES)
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
    needed = ("molecules", "meets_min_support", "resolved_meets_min_support")
    needed += ("met_min_support_before", *CATEGORIES)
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
    lines = []
    for where, row in introns.items():
        found = support[where]
        still = found["meets_min_support"] == "yes"
        resolved = found["resolved_meets_min_support"] == "yes"
        if resolved and not still:
            raise SystemExit(
                f"{options.support}: {where[0]} junction {where[1]} meets the minimum with its "
                "resolved molecules and not with all that count"
            )
        calls = (still, resolved, still and not resolved)
        for group in (reach[where]["group"], "all"):
            here = counts.setdefault((row["majority"], group), Counter())
            here["junctions"] += 1
            here.update(dict(zip(CALLS, calls, strict=True)))
            here["molecules"] += int(found["molecules"])
            for category in CATEGORIES:
                here[category] += int(found[category])
        lines.append(
            [row["gene_id"], *where, row["majority"], reach[where]["group"]]
            + ["yes" if flag else "no" for flag in calls]
            + [found["molecules"]]
            + [found[category] for category in CATEGORIES]
        )
    with open(f"{options.prefix}.by_class.tsv", "w") as out:
        out.write("\t".join(("majority_in_run_003", "group", *COUNTS)) + "\n")
        for majority, group in sorted(counts, key=lambda k: (k[0], k[1] != "all", k[1])):
            here = counts[(majority, group)]
            out.write("\t".join([majority, group, *(str(here[name]) for name in COUNTS)]) + "\n")
    with open(f"{options.prefix}.junctions.tsv", "w") as out:
        header = ("gene_id", *KEY, "majority_in_run_003", "group", *CALLS, "molecules")
        out.write("\t".join((*header, *CATEGORIES)) + "\n")
        for line in sorted(lines):
            out.write("\t".join(line) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
