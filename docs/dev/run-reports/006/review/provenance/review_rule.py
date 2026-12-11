#!/usr/bin/env python3
"""Run 006, the review agent's draw: the one rule for "the record of the line".

Written by the HPC agent for the correction of pull request 39. ``review_trace.py`` and
``review_md.py`` both import this module, so the two cannot name different records.

A line of the draw names its supporting record by ``record_number``: the position of the record
among the alignment records of the full transcript BAM, counted from 1, as
``retrodetector junction-evidence`` counted it when it read ``samtools view -h`` of that BAM
(``src/retrodetector/junction_evidence.py``).

The rule:

1. Where every candidate record has its record number of the full BAM, the record of the line is
   the candidate with the ``record_number`` of the line.
2. Otherwise it is the candidate with the flag, first base, last base, and clips of the line of
   the evidence table.
3. Exactly one candidate must be found, and the script stops if not.
4. A record that is found by its number must also have the flag, first base, last base, and
   clips of the line of the evidence table, and the script stops if not.

Clips are soft plus hard at each end, as ``clip_lengths`` of ``src/retrodetector/cigar.py``
counts them.
"""

from __future__ import annotations

import re


def ends(position, cigar):
    """Last reference base, clipped bases at the start, and clipped bases at the end."""
    operations = [(int(length), code) for length, code in re.findall(r"(\d+)([MIDNSHP=X])", cigar)]
    last = int(position) + sum(length for length, code in operations if code in "MDN=X") - 1
    left = right = 0
    for length, code in operations:
        if code not in "SH":
            break
        left += length
    for length, code in reversed(operations):
        if code not in "SH":
            break
        right += length
    return last, left, right


def as_the_evidence_row(row, flag, position, cigar):
    """Does a record have the flag, first base, last base, and clips of a line of the evidence table?"""
    last, left, right = ends(position, cigar)
    return (str(flag), str(position), str(last), str(left), str(right)) == (
        row["flag"], row["alignment_start"], row["alignment_end"], row["left_clip"], row["right_clip"])


def record_of_the_line(reading, row, candidates):
    """The index of the record of the line among ``candidates``, and how it was found.

    ``row`` is the line of the evidence table. ``candidates`` are the records of the read on the
    transcript of the line, each ``(record number of the full BAM or None, flag, position, cigar)``.
    """
    if candidates and all(number is not None for number, *_ in candidates):
        how = "record number of the full BAM"
        found = [i for i, (number, *_) in enumerate(candidates) if str(number) == row["record_number"]]
    else:
        how = "flag, first base, last base, and clips"
        found = [i for i, (_number, *record) in enumerate(candidates) if as_the_evidence_row(row, *record)]
    if len(found) != 1:
        raise SystemExit(f"reading {reading}: {len(found)} records are the record of the line by {how}, and it must be exactly one")
    if not as_the_evidence_row(row, *candidates[found[0]][1:]):
        raise SystemExit(f"reading {reading}: the record with number {row['record_number']} does not have the flag, first base, "
                         "last base, and clips of the line of the evidence table")
    return found[0], how
