#!/usr/bin/env python3
"""Write the places that ``bwa`` names only in an ``XA`` tag as records of their own.

    samtools collate -O -u TX.bam | samtools view -h - | python tag_places.py \\
        --made made.tsv --summary tags.summary.json > with_tags.sam

``bwa mem`` writes one record for a read and can name other places of it in the tag
``XA``, as ``reference,±position,CIGAR,edit distance;``. ``retrodetector`` reads
records and no tags. This script copies its input and adds one record for each place
that is only in a tag, so that the same stages can be run with and without those
places and the two results compared. It is a tool for that comparison. It is no part
of the package, and what it adds is no better evidence than the tag was.

**The input must have the records of a read together,** as ``samtools collate`` or a
sort by name gives them. A place of a tag is compared with the records of the same
read and mate, and is added only when no record has it already. The script stops when
a read name comes back after other reads.

A record that is made from a tag has:

- the name of the read, and of its flag only what is true of the read whatever its
  alignment: paired (1), first (64), and second (128). It is secondary (256), and it
  has the strand that the tag gives (16). Nothing of the pair is carried over: not
  "properly paired", not the mate's place, and not the length of the fragment.
- the reference, the position, and the CIGAR of the tag,
- a mapping quality of 255, which says that none is available. The quality of the
  record that carried the tag belongs to another place.
- no sequence and no qualities (``*``), and the tags ``NM`` (from the tag) and
  ``xa:i:1``, which marks it.

``--made`` lists the added records with the number that each has among the records
of the output, counted from 1 as ``retrodetector junction-evidence`` counts them, so
that a row of an evidence table can be told to come from a tag.

``--summary`` counts the records read, those with an ``XA`` tag, the places in those
tags, how many of them a record had already and how many were added, and the same for
``SA``: ``bwa`` writes every place of an ``SA`` tag as a supplementary record as
well, so a place of an ``SA`` tag without a record is counted and reported, and none
is added.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from collections import Counter

_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
READ_BITS = 0x1 | 0x40 | 0x80


def clips_as_soft(cigar: str) -> str:
    """A CIGAR with hard clips written as soft clips, so that two records of one
    alignment compare equal however the aligner clipped them."""
    return cigar.replace("H", "S")


def places_of(tag: str) -> list[tuple[str, int, str, str, str]]:
    """(reference, position, strand, CIGAR, edit distance) of the places of an XA or SA
    tag value. ``XA`` has ``ref,±pos,CIGAR,NM``, and ``SA`` has
    ``ref,pos,strand,CIGAR,mapQ,NM``."""
    found = []
    for item in tag.split(";"):
        fields = item.split(",")
        if len(fields) == 4 and fields[1][:1] in "+-":
            found.append((fields[0], int(fields[1][1:]), fields[1][0], fields[2], fields[3]))
        elif len(fields) == 6 and fields[2] in "+-":
            found.append((fields[0], int(fields[1]), fields[2], fields[3], fields[5]))
        elif item:
            raise SystemExit(f"a place of a tag is not understood: {item!r}")
    return found


def with_tag_places(lines, counts: Counter, made: list) -> list[str]:
    """The records of one read, with a record added for each place that only a tag has."""
    have = set()
    parsed = []
    for line in lines:
        columns = line.rstrip("\r\n").split("\t")
        flag = int(columns[1])
        parsed.append((columns, flag))
        if not flag & 0x4 and columns[5] != "*":
            strand = "-" if flag & 0x10 else "+"
            have.add((flag & 0xC0, columns[2], int(columns[3]), strand, clips_as_soft(columns[5])))
    out = list(lines)
    for columns, flag in parsed:
        counts["records"] += 1
        for tag in columns[11:]:
            name = tag[:5]
            if name not in ("XA:Z:", "SA:Z:"):
                continue
            kind = name[:2]
            counts[f"records_with_{kind}"] += 1
            for reference, position, strand, cigar, distance in places_of(tag[5:]):
                counts[f"{kind}_places"] += 1
                key = (flag & 0xC0, reference, position, strand, clips_as_soft(cigar))
                if key in have:
                    counts[f"{kind}_places_that_a_record_has"] += 1
                    continue
                if kind == "SA":
                    counts["SA_places_without_a_record"] += 1
                    continue
                have.add(key)
                counts["XA_places_added"] += 1
                new_flag = (flag & READ_BITS) | 0x100 | (0x10 if strand == "-" else 0)
                record = [columns[0], str(new_flag), reference, str(position), "255", cigar]
                record += ["*", "0", "0", "*", "*", f"NM:i:{distance}", "xa:i:1"]
                out.append("\t".join(record) + "\n")
                made.append((columns[0], new_flag, reference, position, strand, cigar))
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--made", required=True)
    parser.add_argument("--summary", required=True)
    options = parser.parse_args()
    counts: Counter = Counter()
    seen: set[str] = set()
    group: list[str] = []
    name = None
    number = 0  # records written so far
    with open(options.made, "w") as listed:
        listed.write("record_number\tread_name\tflag\treference\tposition\tstrand\tcigar\n")

        def flush() -> None:
            nonlocal number
            if not group:
                return
            made: list = []
            written = with_tag_places(group, counts, made)
            sys.stdout.writelines(written)
            first_new = number + len(group) + 1
            for offset, entry in enumerate(made):
                listed.write("\t".join(map(str, (first_new + offset, *entry))) + "\n")
            number += len(written)
            counts["reads"] += 1

        for line in sys.stdin:
            if line.startswith("@"):
                sys.stdout.write(line)
                continue
            if not line.strip():
                continue
            read = line.split("\t", 1)[0]
            if read != name:
                flush()
                group = []
                if read in seen:
                    raise SystemExit(
                        f"the records of {read} are not together. Give the alignments "
                        "as 'samtools collate' or a sort by name writes them."
                    )
                seen.add(read)
                name = read
            group.append(line)
        flush()
    summary = {
        name: counts[name]
        for name in (
            "reads",
            "records",
            "records_with_XA",
            "XA_places",
            "XA_places_that_a_record_has",
            "XA_places_added",
            "records_with_SA",
            "SA_places",
            "SA_places_that_a_record_has",
            "SA_places_without_a_record",
        )
    }
    summary["records_written"] = number
    with open(options.summary, "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
