#!/usr/bin/env python3
"""Run 013, an addition to step F: what the genome records of the changed rows do at the intron.

    intron_bases_of_changed_rows.py CHANGED_ROWS.tsv SUPPORTING.sam OUT.tsv

Written by the HPC agent. The specification asks for the genome records of the first five changed
rows. This gives, for every changed row, each genome record of the same read and the same mate
that is not secondary, with its flag, position, and CIGAR, and three counts from the CIGAR: the
bases of the intron to which a read base is aligned (M, =, or X), and the aligned bases of the
record before the first and after the last base of the intron. It describes records. It does not
say where a read came from.
"""
import csv
import re
import sys

changed_path, sam_path, out_path = sys.argv[1:4]
with open(changed_path, newline="") as handle:
    changed = list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
wanted = {row["read_name"] for row in changed}
records = {}
with open(sam_path) as handle:
    for line in handle:
        if line.startswith("@"):
            continue
        name, flag, contig, position, _mapq, cigar = line.split("\t", 6)[:6]
        if name in wanted:
            records.setdefault(name, []).append((int(flag), contig, int(position), cigar))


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
        for flag, contig, position, cigar in records.get(row["read_name"], []):
            if not flag & mate_bit or flag & 256 or flag & 4 or contig != row["contig"]:
                continue
            inside = before = after = 0
            for first, last in aligned_blocks(position, cigar):
                inside += max(0, min(last, end) - max(first, start) + 1)
                before += max(0, min(last, start - 1) - first + 1)
                after += max(0, last - max(first, end + 1) + 1)
            writer.writerow([row["record_number"], row["read_name"], row["mate"], row["gene_id"], start, end, end - start + 1, row["intron_aligned"], flag, contig, position, cigar, inside, before, after])
