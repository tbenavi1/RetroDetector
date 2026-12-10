#!/usr/bin/env python3
"""On real reads: what a longer reach past a junction leaves of the called junctions.

    python docs/dev/benchmarks/junction_reach_rules.py EVIDENCE.tsv INTRONS.junctions.tsv \\
        --out TABLE.tsv

``EVIDENCE.tsv`` is the evidence table of ``retrodetector junction-evidence`` for a
sample. ``INTRONS.junctions.tsv`` is the table that
``docs/dev/run-specs/003/intron_in_reads.py classify`` wrote for the same evidence: one
line for every called junction, with ``majority``, the class of more than half of its
supporting reads by what their genome alignments show at the intron of the junction.
``intron_present`` junctions are supported by reads that hold the intron, which are
reads of the gene itself. ``mapped_elsewhere`` junctions are supported by reads that
align somewhere else in the genome, as reads of a copy do.

A junction is called with ``--min-support`` molecules (10). The table says, for each
rule on the transcript alignment, how many junctions of each class are still called
and how many molecules they keep. A rule that told reads of the gene from reads of a
copy would bring ``intron_present`` to zero and leave the other classes as they are.

Rules: ``reach_N`` asks that the alignment cover N transcript bases on each side of the
junction (10 is the present rule). ``reach_N_unless_the_read_ends`` also accepts a side
with a shorter reach when at most 10 read bases are clipped there.

The classes come from another script and a majority of at most 200 reads a junction,
and they are labels of junctions, not of reads. It needs Python 3.10 and nothing else.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import sys
from collections import defaultdict
from pathlib import Path

REACHES = (10, 16, 20, 25, 30, 40, 50)
CLASSES = (
    "intron_present",
    "mapped_elsewhere",
    "intron_deleted",
    "conflicting",
    "unclear",
    "no_genome_alignment",
    "none",
)
COLUMNS = (
    "rule",
    *(f"{name}_{what}" for name in CLASSES for what in ("junctions_called", "molecules")),
)


def checksum(path: str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("evidence")
    parser.add_argument("introns")
    parser.add_argument("--min-support", type=int, default=10)
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    majority = {}
    with open(options.introns, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["majority"] not in CLASSES:
                raise SystemExit(f"{options.introns}: unknown class {row['majority']}")
            majority[(row["transcript_id"], row["junction_index"])] = row["majority"]
    rules = [(reach, False) for reach in REACHES] + [(reach, True) for reach in REACHES[1:]]
    support: dict[tuple, dict[tuple, set]] = {rule: defaultdict(set) for rule in rules}
    with open(options.evidence, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            where = (row["transcript_id"], row["junction_index"])
            if where not in majority or row["read_name"] == "*":
                continue
            junction, start, end = (
                int(row[name]) for name in ("junction_position", "alignment_start", "alignment_end")
            )
            sides = (
                (junction - start + 1, int(row["left_clip"])),
                (end - junction, int(row["right_clip"])),
            )
            molecule = (row["read_group"], row["read_name"])
            for reach, unless_the_read_ends in rules:
                if all(
                    covered >= reach or (unless_the_read_ends and clipped <= 10)
                    for covered, clipped in sides
                ):
                    support[(reach, unless_the_read_ends)][where].add(molecule)
    present = support[(10, False)]
    not_called = [where for where in majority if len(present[where]) < options.min_support]
    if not_called:
        raise SystemExit(
            f"{len(not_called)} junctions of {options.introns} do not have "
            f"{options.min_support} molecules in {options.evidence}, for example "
            f"{not_called[0][0]} junction {not_called[0][1]}. The two tables must be of the "
            "same evidence."
        )
    with open(options.out, "w") as out:
        out.write("# made by docs/dev/benchmarks/junction_reach_rules.py\n")
        for path in (options.evidence, options.introns):
            out.write(f"# {Path(path).name}\tsha256 {checksum(path)}\n")
        out.write("\t".join(COLUMNS) + "\n")
        for reach, unless_the_read_ends in rules:
            found = support[(reach, unless_the_read_ends)]
            values = [f"reach_{reach}" + ("_unless_the_read_ends" if unless_the_read_ends else "")]
            for name in CLASSES:
                counts = [len(found[where]) for where, which in majority.items() if which == name]
                values.append(str(sum(count >= options.min_support for count in counts)))
                values.append(str(sum(counts)))
            out.write("\t".join(values) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
