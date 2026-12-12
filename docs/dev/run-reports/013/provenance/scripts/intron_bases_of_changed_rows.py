#!/usr/bin/env python3
"""Run 013, an addition to step F: what the genome records of the changed rows do at the intron.

    intron_bases_of_changed_rows.py CHANGED_ROWS.tsv SUPPORTING.sam OUT.tsv

Written by the HPC agent. The specification asks for the genome records of the first five changed
rows. This gives, for every changed row, the genome records that the row names (``record_before``
and ``record_after``, the number of the record among the records of the file), with flag, position,
and CIGAR, and three counts from the CIGAR: the
bases of the intron to which a read base is aligned (M, =, or X), and the aligned bases of the
record before the first and after the last base of the intron. It describes records. It does not
say where a read came from.

Revised after the review of pull request 53: a record is taken by its number, and its read group,
read name, and mate must be those of the row. The first version took every record of the same read
name and mate that was not secondary and lay on the contig of the row, which is the same record only
when a mate has one such record. On the 37 changed rows of run 013 both give the same table.
"""
import csv
import re
import sys

changed_path, sam_path, out_path = sys.argv[1:4]
with open(changed_path, newline="") as handle:
    changed = list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
numbers = set()
for row in changed:
    for column in ("record_before", "record_after"):
        if not row[column].isdigit():
            sys.exit(f"row {row['record_number']}: {column} is {row[column]!r}, and not the number of a record")
        numbers.add(int(row[column]))
records = {}
number = 0
with open(sam_path) as handle:
    for line in handle:
        if line.startswith("@"):
            continue
        number += 1
        if number in numbers:
            fields = line.rstrip("\n").split("\t")
            group = [f[5:] for f in fields[11:] if f.startswith("RG:Z:")]
            records[number] = (fields[0], int(fields[1]), fields[2], int(fields[3]), fields[5], group[0] if group else "")


def aligned_blocks(position, cigar):
    """The stretches of the reference to which read bases are aligned, first and last base."""
    at = position
    for length, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        length = int(length)
        if op in "M=X":
            yield at, at + length - 1
        if op in "M=XDN":
            at += length


with open(out_path, "w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["record_number", "read_name", "mate", "gene_id", "intron_start", "intron_end", "intron_length", "intron_aligned_of_the_row", "flag", "contig", "position", "cigar",
                     "intron_bases_with_an_aligned_read_base", "aligned_bases_before_the_intron", "aligned_bases_after_the_intron"])
    for row in changed:
        start, end = int(row["intron_start"]), int(row["intron_end"])
        mate_bit = 64 if row["mate"] == "1" else 128
        for number in sorted({int(row["record_before"]), int(row["record_after"])}):
            if number not in records:
                sys.exit(f"row {row['record_number']}: the file has no record {number}")
            name, flag, contig, position, cigar, group = records[number]
            if (group, name) != (row["read_group"], row["read_name"]) or not flag & mate_bit:
                sys.exit(f"row {row['record_number']}: record {number} is of {group} {name} with flag {flag}, and not of {row['read_group']} {row['read_name']} mate {row['mate']}")
            inside = before = after = 0
            for first, last in aligned_blocks(position, cigar):
                inside += max(0, min(last, end) - max(first, start) + 1)
                before += max(0, min(last, start - 1) - first + 1)
                after += max(0, last - max(first, end + 1) + 1)
            writer.writerow([row["record_number"], row["read_name"], row["mate"], row["gene_id"], start, end, end - start + 1, row["intron_aligned"], flag, contig, position, cigar, inside, before, after])
