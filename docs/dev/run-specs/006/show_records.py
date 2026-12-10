#!/usr/bin/env python3
"""The genome records of some reads, at the places that decide a row.

    python show_records.py FOR_REVIEW.tsv JUNCTIONS.tsv GENOME.sam > shown.txt

``FOR_REVIEW.tsv`` is a table of ``read_by_read.py``: for each line a junction, a read,
and the two read bases that the new stage looked up (``probe_before`` and
``probe_after``). ``JUNCTIONS.tsv`` says where the intron of each junction lies.

For each line, every genome record of the read is printed with its flag, contig, first
and last reference base, and strand, and then the operations of its CIGAR that lie

- within ``--around`` reference bases (30 by default) of the first or last base of the
  intron, when the record is on the contig of the intron, and
- within ``--around`` read bases of either of the two read bases.

Each operation is shown with the reference bases and the read bases it covers. Read
bases are counted in the read as it was sequenced, as the tables of the stage count
them, so a record of the reverse strand runs from high read bases to low ones. A
deletion or a skip covers no read base, and is shown when it lies beside one of the
two. The
first and last operations of a long CIGAR can leave out the place under review, which
is why the operations are chosen by where they lie.

Nothing is decided here. It needs Python 3.10 and nothing else.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import defaultdict

OPERATION = re.compile(r"(\d+)([MIDNSHP=X])")


def table(path: str, needed: tuple[str, ...]) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = [name for name in needed if name not in (reader.fieldnames or ())]
        if missing:
            raise SystemExit(f"{path}: missing columns {', '.join(missing)}")
        return list(reader)


def operations(cigar: str, position: int, reverse: bool):
    """Each operation with the reference and read bases it covers, counted from 1.

    Read bases are those of the read as sequenced. An operation without reference
    bases, or without read bases, has None for them.
    """
    found = [(int(length), code) for length, code in OPERATION.findall(cigar)]
    whole = sum(length for length, code in found if code in "MIS=XH")
    reference, read = position, 0
    for length, code in found:
        on_reference = (reference, reference + length - 1) if code in "MDN=X" else None
        in_read = None
        # a deletion or a skip lies between two read bases
        first, last = read, read + 1
        if code in "MIS=XH":
            first, last = read + 1, read + length
            read += length
        beside = (whole - last + 1, whole - first + 1) if reverse else (first, last)
        if code in "MIS=XH":
            in_read = beside
        if on_reference:
            reference += length
        yield length, code, on_reference, in_read, beside
    yield 0, "end", (reference - 1, reference - 1), None, None


def near(span: tuple[int, int] | None, points: list[int], around: int) -> bool:
    return span is not None and any(span[0] - around <= p <= span[1] + around for p in points)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("review")
    parser.add_argument("junctions")
    parser.add_argument("genome_sam")
    parser.add_argument("--around", type=int, default=30)
    options = parser.parse_args()
    key = ("transcript_id", "junction_index")
    lines = table(options.review, (*key, "read_name", "probe_before", "probe_after"))
    introns = {
        (row["transcript_id"], row["junction_index"]): row
        for row in table(options.junctions, (*key, "contig", "intron_start", "intron_end"))
    }
    names = {line["read_name"] for line in lines}
    records = defaultdict(list)
    with open(options.genome_sam) as handle:
        for number, text in enumerate(line for line in handle if not line.startswith("@")):
            fields = text.split("\t", 6)
            if len(fields) >= 6 and fields[0] in names:
                records[fields[0]].append((number + 1, fields))
    for line in lines:
        intron = introns[(line["transcript_id"], line["junction_index"])]
        start, end = int(intron["intron_start"]), int(intron["intron_end"])
        probes = [int(line[name]) for name in ("probe_before", "probe_after") if line[name] != "."]
        print(
            f"== {line['transcript_id']} junction {line['junction_index']}, read "
            f"{line['read_name']}: intron {intron['contig']}:{start}-{end}, read bases "
            f"{line['probe_before']} and {line['probe_after']}"
        )
        for number, fields in records.get(line["read_name"], []):
            flag = int(fields[1])
            if flag & 4 or fields[5] == "*":
                print(f"  record {number}: flag {flag}, unmapped")
                continue
            reverse = bool(flag & 16)
            found = list(operations(fields[5], int(fields[3]), reverse))
            last = found[-1][2][0]
            kind = "secondary, " if flag & 256 else "supplementary, " if flag & 2048 else ""
            print(
                f"  record {number}: flag {flag}, {kind}{fields[2]}:{fields[3]}-{last}, "
                f"{'reverse' if reverse else 'forward'} strand, {len(found) - 1} operations"
            )
            at_intron = [start, end] if fields[2] == intron["contig"] else []
            for length, code, on_reference, in_read, beside in found[:-1]:
                if not (
                    near(on_reference, at_intron, options.around)
                    or near(beside, probes, options.around)
                ):
                    continue
                where = "-" if on_reference is None else f"{on_reference[0]}-{on_reference[1]}"
                bases = "-" if in_read is None else f"{in_read[0]}-{in_read[1]}"
                print(f"    {length}{code}\treference {where}\tread {bases}")
        if line["read_name"] not in records:
            print("  no genome record")
    return 0


if __name__ == "__main__":
    sys.exit(main())
