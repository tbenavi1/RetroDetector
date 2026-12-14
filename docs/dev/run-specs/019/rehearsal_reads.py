#!/usr/bin/env python3
"""Run specification 019: reads of development data for the rehearsal, as two runs of
a line that is called ``rehearsal``.

The scored run is made once, so its steps are run first, in the same jobs and with the
same tools, on reads that are not of the nine lines: the first pairs of a public sample
of ISO1, which is development data. This script cuts them into two runs and writes the
two tables that the steps read for a line, as the preflight wrote them for the real
ones.

    python rehearsal_reads.py --r1 ISO1_1.fastq.gz --r2 ISO1_2.fastq.gz \\
        --pairs 2000000 --out rehearsal

It writes

``<out>/fastq/REHEARSALA_1.fastq.gz`` and ``_2``, ``REHEARSALB_1.fastq.gz`` and ``_2``
    the first half of the pairs and the second half, as two runs,
``<out>/tables/preflight.lines.tsv`` and ``preflight.runs.tsv``
    the line ``rehearsal`` with its two runs, and the records of each of their files.

It ends with an error when the two files do not have the pairs asked for, or when the
names of two mates do not agree after a ``/1`` or ``/2`` at their end is taken off.
**It is never given a file of the nine lines.**
"""

from __future__ import annotations

import argparse
import gzip
import sys
from collections import Counter
from pathlib import Path

LINE = "rehearsal"
RUNS = ("REHEARSALA", "REHEARSALB")
GENOME = 168_000_000


def name_of(header: str) -> str:
    name = header[1:].split()[0] if header.startswith("@") else ""
    return name[:-2] if name.endswith(("/1", "/2")) else name


def cut(first: Path, second: Path, pairs: int, out: Path) -> dict[str, dict]:
    """Write the two runs, and return what was written for each."""
    if pairs < 2:
        raise SystemExit("--pairs must be at least 2")
    (out / "fastq").mkdir(parents=True)
    counted: dict[str, dict] = {}
    with gzip.open(first, "rt") as one, gzip.open(second, "rt") as two:
        for run, wanted in zip(RUNS, (pairs // 2, pairs - pairs // 2), strict=True):
            lengths = (Counter(), Counter())
            written = 0
            with (
                gzip.open(out / "fastq" / f"{run}_1.fastq.gz", "wt", compresslevel=1) as left,
                gzip.open(out / "fastq" / f"{run}_2.fastq.gz", "wt", compresslevel=1) as right,
            ):
                while written < wanted:
                    records = [[handle.readline() for _ in range(4)] for handle in (one, two)]
                    if not records[0][3] or not records[1][3]:
                        raise SystemExit(
                            f"{first} and {second} do not have {pairs} pairs: they end "
                            f"after {sum(found['records'] for found in counted.values()) + written}"
                        )
                    names = [name_of(record[0]) for record in records]
                    if not names[0] or names[0] != names[1]:
                        raise SystemExit(
                            f"the mates {records[0][0].strip()!r} and {records[1][0].strip()!r} "
                            "are not of one pair"
                        )
                    for record, handle, lengths_of in zip(
                        records, (left, right), lengths, strict=True
                    ):
                        handle.writelines(record)
                        lengths_of[len(record[1].strip())] += 1
                    written += 1
            counted[run] = {"records": written, "lengths": lengths}
    return counted


def write_tables(counted: dict[str, dict], out: Path) -> None:
    (out / "tables").mkdir(parents=True)
    pairs = sum(found["records"] for found in counted.values())
    bases = sum(
        length * count
        for found in counted.values()
        for lengths in found["lengths"]
        for length, count in lengths.items()
    )
    all_lengths = sorted(
        {length for found in counted.values() for lengths in found["lengths"] for length in lengths}
    )
    with open(out / "tables/preflight.lines.tsv", "w") as handle:
        handle.write(
            "line\truns_used\truns_not_used\tpairs\tbases\tdepth_at_168_mb\tmate_lengths\tstate\n"
        )
        handle.write(
            f"{LINE}\t{';'.join(counted)}\t.\t{pairs}\t{bases}\t{bases / GENOME:.1f}\t"
            f"{';'.join(map(str, all_lengths))}\tok\n"
        )
    with open(out / "tables/preflight.runs.tsv", "w") as handle:
        handle.write("line\trun_accession\trecords_1\trecords_2\tlengths_1\tlengths_2\tused\n")
        for run, found in counted.items():
            lengths = [
                ";".join(f"{length}:{count}" for length, count in sorted(of_mate.items()))
                for of_mate in found["lengths"]
            ]
            handle.write(
                f"{LINE}\t{run}\t{found['records']}\t{found['records']}\t{lengths[0]}\t"
                f"{lengths[1]}\tyes\n"
            )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--r1", type=Path, required=True)
    parser.add_argument("--r2", type=Path, required=True)
    parser.add_argument("--pairs", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    options = parser.parse_args()
    counted = cut(options.r1, options.r2, options.pairs, options.out)
    write_tables(counted, options.out)
    for run, found in counted.items():
        print(f"{run}: {found['records']} pairs", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
