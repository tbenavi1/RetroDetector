#!/usr/bin/env python3
"""Read bases aligned at a junction: what the support for an intron would be if a record
had to align some, or had to hold the junction's own two bases.

``retrodetector junction-evidence`` counts a record for a junction when the record
**covers** ten transcript bases on each side of it, with at most ten read bases
inserted there. It does not ask that a read base is aligned to any of them. A record
with a deletion or a skip over the junction covers the window and counts. This script
measures what would change if it did not, for candidate rules that the package does
not have. **It describes. It changes no count and no call of the package.**

Two steps.

    samtools view TX.bam | python aligned_at_junction.py records \\
        --evidence tx.junction_evidence.tsv --out records.tsv

reads the alignments that the evidence table was made from, in the same order, and
writes for every row of the table what its record does at the junction (one row for a
record and a junction, with the read group, the read name, and the mate of the record):

``aligned_left``, ``aligned_right``
    read bases aligned to the last ``--overhang`` transcript bases before the junction
    and to the first after it (``retrodetector.cigar.junction_window``). The step
    stops when a table that has these columns gives other numbers, which is how a
    wrong ``--overhang`` is found.
``before_aligned``, ``after_aligned``
    whether a read base is aligned to the last base before the junction and to the
    first after it: the two bases that meet there.
``crossed_by``
    ``D`` or ``N`` when one deletion or skip covers both of those bases.
``gap_length``
    reference bases of the longest deletion or skip that covers either of them.
``inserted_at_junction``
    read bases inserted between the two.
``run_left``, ``run_right``
    the transcript bases next to the junction, on each side, that the record aligns
    in one stretch without an insertion, a deletion, or a skip: 0 when the base at
    the junction on that side has no read base, and otherwise counted from that base
    outward to the first gap or to the end of the alignment. A substitution is no gap.
``left_break``, ``left_break_length``, ``right_break``, ``right_break_length``
    what ends that stretch on the far side, and its length: ``I``, ``D``, or ``N``,
    ``S`` or ``H`` for clipped read bases, or ``end`` with 0 where the alignment ends
    with nothing clipped. With a run of 0 it is what lies at the base itself.

Record numbers count every line that is neither a header nor blank, from 1, as
``retrodetector junction-evidence`` counts them. The step stops when a record is not
the one that the table gives for its number, by read name, flag, transcript, first
base on the transcript, and read group (the ``RG`` tag of the record, or none).

    python aligned_at_junction.py compare --records records.tsv \\
        --rows g.genome_evidence.tsv --introns g.genome_intron_support.tsv \\
        --out compare/aligned

applies each condition to the rows of the genome stage, **row by row, before the
molecules of an intron are counted again.** A row is one record at one junction. A
molecule still counts for an intron when one row of it, of either mate and at any
transcript of the gene that has the intron, passes the condition and is not
``parent_with_intron``. That is how the genome stage counts, with rows left out. No
condition can add a molecule or a call.

**The conditions.** ``as_now`` leaves every row. The others leave a row when

``aligned_K``
    at least K read bases are aligned on each side, of the ``--overhang`` bases there
    (``--aligned``, by default 1, 5, and 10). With K equal to the overhang, every
    base of the window is aligned.
``not_crossed``
    no deletion or skip covers both bases that meet at the junction.
``boundary_aligned``
    a read base is aligned to each of those two bases. A deletion that begins or ends
    at the junction fails this and passes ``not_crossed``.
``aligned_K_and_not_crossed``, ``aligned_K_and_boundary_aligned``
    both, for each K below the overhang.

Those leave the insertion allowance of the evidence stage as it is: a row with read
bases inserted at the junction passes every one of them that its aligned bases pass.
Two more conditions are measured beside them and do not:

``junction_held``
    ``boundary_aligned``, and no read base is inserted between the two bases. The
    read then has the two bases next to each other, as the transcript has them.
``aligned_K_and_junction_held``
    both, for each K between 1 and the overhang.

``--gapless K ...`` adds, for each K,

``gapless_K``
    ``junction_held``, and each of the two runs is at least K: the two bases that meet
    at the junction lie in one stretch of the alignment without an insertion, a
    deletion, or a skip, with K transcript bases of that stretch on each side. The
    read has the 2K bases around the junction next to each other, as the transcript
    has them. ``gapless_1`` is ``junction_held``. K is not limited by the overhang.
    It needs a records table with the runs, which tables written before 12 December
    2026 do not have.

**Tables.** ``.conditions.tsv`` has one row for a condition: the rows left and
rejected, those of them whose category counts, the pairs of a molecule and an intron
that count now and under the condition (``molecule_introns``; the difference is the
molecules that lose their last row that qualifies at an intron), and the introns
called now and under the condition. ``.introns.tsv`` has one row for each row of the
intron table, with the molecules that count and the call under each condition.
``.kinds.tsv`` counts the rows by what their record does at the junction and by their
category. ``.summary.json`` repeats the conditions table with the parameters, and
names by their SHA-256 the three tables that were read and the table of introns that
was written, with the revision of the code. ``records`` writes the same for its step
beside its table (``records.tsv`` gets ``records.summary.json``): the evidence table
that it read and the table that it wrote. So a table can be told from one of another
run.

With ``--gapless`` the step also writes three tables of what fails, for the K of
``--breakdown-flank`` (5). **The class of a row** is the first of these that holds:

``crossed``
    one deletion or skip covers both bases at the junction.
``one_boundary_base``, ``no_boundary_base``
    one of the two bases, or neither, has a read base, and the row is not crossed.
``inserted_at_boundary``
    both have one, and read bases are inserted between them.
``gapless``
    the row passes ``gapless_K``.
``inadequate_flank``
    the two bases are in one stretch, and fewer than K read bases are aligned on a
    side, of the bases of the window there. The row fails ``aligned_K`` as well.
``gap_beside``
    the two bases are in one stretch with K aligned bases on each side of the window,
    and an insertion, a deletion, or a skip lies within K bases of the junction. The
    row passes ``aligned_K_and_junction_held`` and fails ``gapless_K``.

K is at most the overhang. A row of the evidence stage covers the whole window on
each side, so its alignment cannot end within K bases of the junction.

``.genes.tsv`` has, for each gene with an intron in the table, its introns, those
called now, and those called under each condition. A gene whose count under a
condition is 0 where it is above 0 now has lost its last call. ``.breakdown.tsv`` has
the rows of each class, those of them whose category counts, and the pairs of a
molecule and an intron: a molecule is ``gapless`` when one of its rows that count is,
has otherwise the class that all its rows that count share, is ``mixed`` when they
differ, and is ``left_out`` when none of its rows counts. A row that does not count
never gives a molecule a class. ``.gaps.tsv`` has the rows that count of the classes
``inadequate_flank`` and ``gap_beside``, each row once, by

``side``
    the side with the shorter run, ``left`` or ``right`` on the transcript, or ``tie``
    when the two runs are the same.
``ends_with``, ``length``
    what ends the run there, and its length (in full to 10, then ``11+``, and ``.``
    for clipped bases and ends). On a tie both, the left one first, as ``I/D`` and
    ``1/2``.
``run``
    the run on that side.
``short_side``
    the side with fewer than K aligned bases in the window: ``left``, ``right``,
    ``both``, or ``.`` for neither. It need not be the side with the shorter run: a
    run of three ended by an insertion can have ten aligned bases in its window, while
    the other side has a run of four and four aligned bases.

``--gap-introns TABLE`` (with ``--gapless``) takes a table with ``gene_id``,
``contig``, ``intron_start``, and ``intron_end``, such as a draw, and writes two
tables for those introns. A gene is found with or without ``--gene-prefix``, and is
written as the rows have it. An intron of the table without a row is an error.

``.intron_breakdown.tsv``
    for each listed intron and each class, the molecules, **by the rule of
    ``.breakdown.tsv``: one class for a molecule at an intron.** For an intron its
    classes add up to the molecules there, those without ``left_out`` to the molecules
    that count now, and ``gapless`` is the molecules that ``gapless_K`` leaves.
``.intron_gaps.tsv``
    for each listed intron, the rows by class, by whether the category counts, and by
    the five columns of ``.gaps.tsv`` with the two runs in place of the one, each to
    K. ``molecules_with_such_a_row`` counts the molecules that have a row of the
    line. **Those do not add up:** a molecule with rows in two lines is in both, and
    the table cannot say which molecules have rows of two kinds. For molecules by
    class, read ``.intron_breakdown.tsv``.

Padding (``P``) is no gap and ends no stretch.

``--lost RULE:gapless_K ...`` (review agent, 12 December 2026) counts the molecules
that a flank takes away, **one molecule once at an intron.** For each pair of a rule
to start from and a ``gapless_K``, and each intron that is called under the first: a
molecule is lost when it counts under the first and not under the second. **The second
must be the stricter rule by what the two ask for,** so that the lost molecules are the
support under the first less the support under the second. A pair where a row could
pass the second rule and not the first is refused before the rows are read, whether or
not the rows of the run have such a row (review agent). ``gapless_5`` is stricter than
``gapless_1`` (``junction_held``) and than ``aligned_5_and_boundary_aligned``.
``gapless_3`` is stricter than the first of those and not than the second, which asks
for five aligned bases. As a second check the step stops at a molecule that counts
under the second rule alone, at any intron, called or not. For a lost molecule,
every row of it that counts and passes the first rule fails the second, and each such
row has one or more **breaks**: the sides of the junction where its run is under K,
each with what ends the run, its length in full, and the run, and read bases inserted
between the two bases that meet at the junction as the side ``junction`` with a run
of 0. The breaks of a molecule are those of all such rows of it, each once.

``.lost.tsv``
    one line for a pair of rules and an intron: the support under both, the molecules
    lost, whether the intron is called under each, how many different breaks the lost
    molecules have, and **the break that the most of them have** (``top_...``).
    ``tied`` is how many breaks have that many molecules: above 1, the one named is
    the first of them by side, kind, length, and run, and the others are in the table
    of breaks. ``only_top`` are the lost molecules with that break and no other,
    ``top_and_others`` those with it and another, and ``without_top`` those without
    it. The three add up to the molecules lost. ``with_top`` is the first two
    together, ``share_with_top`` is that over the molecules lost, and
    ``share_class`` says where the share lies, by the counts and not by the rounded
    share: ``90_or_more``, ``50_to_90`` (from 50% to under 90%), ``under_50``, or
    ``no_loss`` for an intron without a lost molecule, whose share is ``.``. With a
    tie, the share is that of every break that ties, and the molecules with one of
    them alone can differ from break to break. **An intron that the first rule does
    not call has no line.**
``.lost_breaks.tsv``
    one line for a pair of rules, an intron, and a break: the lost molecules that have
    it, those that have it and no other, and the rows with it. **The molecules of the
    lines of an intron do not add up:** a molecule with two breaks is on two lines.

Lengths are in full here, and not ``11+``. ``left`` and ``right`` are on the
transcript. A break says where a record has a gap. It names no other boundary: a gap
of some length beside a junction does not show that the copy has another junction
there.

``--junction-support`` takes the support table of the same run of the genome stage
(``genome_support.tsv``) and adds ``.junctions.tsv``: the same for each junction of a
transcript, where a molecule counts by its rows at that junction alone. The row for
an intron stays the unit of a call. The junctions are for setting a run beside an
older one that named junctions.

``--classes TABLE`` with ``--class-columns NAME ...`` (both need ``--junction-support``)
adds ``.by_class.tsv``. The table has one line for a junction (``gene_id``,
``transcript_id``, ``junction_index``) and says something of it in the named columns,
as the table of run 006 says what most reads of a junction were in run 003. For each
combination of those values and each condition: the junctions, those that are called,
the genes with one that is called, and the molecules that count. A junction of the
table that has no row here is counted, with zero, and is never left out. A junction
with rows that the table does not have is counted under ``not_in_the_table``.

``--row-classes TABLE`` with ``--row-class-columns NAME ...`` adds ``.by_row_class.tsv``.
The table has one line for a row of the genome stage (``record_number``,
``transcript_id``, ``junction_index``) and says something of it in the named columns,
as the table of run 011 says where the two read bases of a row lie. For each
combination of those values and each category: the rows, and the rows that each
condition leaves. A row that the table does not have is counted under
``not_in_the_table``. This is a table of rows, and rows are not molecules.

A record number says which record only within one reading of the alignments, so the
records table carries the read group, the read name, and the mate of every record,
and the step compares them with those of the rows of the genome stage. Two tables that
were made from the same alignments in another order agree in every count of ``as_now``
and would give other counts under a condition. The same holds for ``--row-classes``:
where that table has ``read_name`` or ``category``, they must be those of the row.

The step stops when the tables are not of one run: when a row of the genome stage has
no row in the records table, or is there twice, or is of another read, or when the
molecules of an intron or of a junction counted here under ``as_now`` are not those of
the table of the stage.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path
from types import SimpleNamespace
from typing import NamedTuple

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "src"))

from retrodetector.cigar import (  # noqa: E402
    ALIGNED,
    REFERENCE_CONSUMING,
    junction_boundary,
    junction_window,
    parse_cigar,
)
from retrodetector.junction_evidence import code_revision  # noqa: E402

NOT_COUNTED = "parent_with_intron"
CATEGORIES = ("elsewhere", "parent_without_intron", "unclear", "not_aligned", "parent_with_intron")
# the columns of an evidence table that say which record a row is of, in the order of
# the first four fields of a SAM line
RECORD = ("read_name", "flag", "transcript_id", "alignment_start")
RECORD_COLUMNS = (
    "record_number",
    "read_group",
    "read_name",
    "mate",
    "transcript_id",
    "junction_index",
    "overhang",
    "aligned_left",
    "aligned_right",
    "before_aligned",
    "after_aligned",
    "crossed_by",
    "gap_length",
    "inserted_at_junction",
)
# the stretch without a gap on each side of the junction, which tables written before
# 12 December 2026 do not have
RUN_COLUMNS = ("run_left", "left_break", "left_break_length")
RUN_COLUMNS += ("run_right", "right_break", "right_break_length")
END = "end"
DEFAULT_OVERHANG = 10
DEFAULT_ALIGNED = (1, 5, 10)
DEFAULT_FLANK = 5
AS_NOW = "as_now"
FAILURES = ("crossed", "one_boundary_base", "no_boundary_base", "inserted_at_boundary")
FAILURES += ("inadequate_flank", "gap_beside")
BREAKDOWN = ("gapless", *FAILURES, "mixed", "left_out")


class Measured(NamedTuple):
    """What one record does at one junction."""

    overhang: int
    aligned_left: int
    aligned_right: int
    before_aligned: bool
    after_aligned: bool
    crossed_by: str
    gap_length: int
    inserted: int
    # whose record it is, as the records table says: read group, read name, and mate.
    # Empty when not known, and then not compared.
    read: tuple[str, str, str] = ("", "", "")
    # the stretch without a gap on each side of the junction, and what ends it. A run
    # of -1 is a records table without these columns.
    run_left: int = -1
    left_break: str = ""
    left_break_length: int = 0
    run_right: int = -1
    right_break: str = ""
    right_break_length: int = 0


def columns_of(path: str, needed: tuple[str, ...]) -> tuple[list[str], list[dict[str, str]]]:
    """The columns and rows of a table that must have these columns."""
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        names = list(reader.fieldnames or ())
        missing = [name for name in needed if name not in names]
        if missing:
            raise SystemExit(f"{path}: no column {', '.join(missing)}")
        return names, list(reader)


def yes(flag: bool) -> str:
    return "yes" if flag else "no"


def runs(operations, position: int, junction: int) -> tuple[int, str, int, int, str, int]:
    """On each side of a junction, the transcript bases next to it that a record aligns
    in one stretch without an insertion, a deletion, or a skip, and what ends that
    stretch on the far side with its length: the six values of ``RUN_COLUMNS``.
    ``junction`` is the last base before the junction. ``60M`` from base 1 at a junction
    after base 20 gives 20 bases that ``end`` ends and 40 that ``end`` ends."""
    # the stretches: first base, last base, what is before, and what is after
    blocks: list[list] = []
    gaps: list[tuple[int, int, str]] = []  # deleted or skipped: first base, last, which
    at = position - 1  # last reference base consumed so far
    before = (END, 0)
    open_block = None
    for length, code in operations:
        if code in ALIGNED:
            if open_block is None:
                open_block = [at + 1, at + length, before, (END, 0)]
                blocks.append(open_block)
            else:
                open_block[1] = at + length
            at += length
            continue
        if code == "P":
            continue
        if open_block is not None:
            open_block[3] = (code, length)
            open_block = None
        before = (code, length)
        if code in REFERENCE_CONSUMING:
            gaps.append((at + 1, at + length, code))
            at += length

    def side(base: int, left: bool) -> tuple[int, str, int]:
        for start, end, ahead, behind in blocks:
            if start <= base <= end:
                return (base - start + 1, *ahead) if left else (end - base + 1, *behind)
        for start, end, code in gaps:
            if start <= base <= end:
                return (0, code, end - start + 1)
        if blocks and base < blocks[0][0]:
            return (0, *blocks[0][2])
        if blocks and base > blocks[-1][1]:
            return (0, *blocks[-1][3])
        return (0, END, 0)

    return (*side(junction, True), *side(junction + 1, False))


def measure(cigar: str, position: int, junction: int, overhang: int) -> Measured:
    operations = parse_cigar(cigar)
    window = junction_window(operations, position, junction, overhang)
    boundary = junction_boundary(operations, position, junction)
    return Measured(
        overhang,
        window.aligned_left,
        window.aligned_right,
        boundary.before_aligned,
        boundary.after_aligned,
        boundary.crossed_by,
        boundary.gap_length,
        boundary.inserted,
        ("", "", ""),
        *runs(operations, position, junction),
    )


def gapless(at: Measured, flank: int) -> bool:
    """Whether the two bases at the junction lie in one stretch without a gap that has
    ``flank`` transcript bases on each side."""
    if at.run_left < 0:
        raise SystemExit(
            "the records table has no runs (run_left and the columns after it). Write "
            "it again with the records step of this version."
        )
    joined = at.before_aligned and at.after_aligned and not at.inserted
    return joined and min(at.run_left, at.run_right) >= flank


def limiting(at: Measured) -> tuple[str, str, str, int]:
    """The side with the shorter run (``tie`` when they are the same), what ends the
    run there, its length as the tables give it, and the run. On a tie, what ends each
    of the two runs, the left one first."""
    left = (at.left_break, length_said(at.left_break, at.left_break_length))
    right = (at.right_break, length_said(at.right_break, at.right_break_length))
    if at.run_left == at.run_right:
        return ("tie", f"{left[0]}/{right[0]}", f"{left[1]}/{right[1]}", at.run_left)
    if at.run_left < at.run_right:
        return ("left", *left, at.run_left)
    return ("right", *right, at.run_right)


def short_side(at: Measured, flank: int) -> str:
    """The side with fewer than ``flank`` aligned bases in the window, or ``.``."""
    left, right = at.aligned_left < flank, at.aligned_right < flank
    return "both" if left and right else "left" if left else "right" if right else "."


def failure(at: Measured, flank: int) -> str:
    """The class of a row for the breakdown: ``gapless``, or the first of the ways to
    fail it that holds."""
    if at.crossed_by:
        return "crossed"
    if not (at.before_aligned and at.after_aligned):
        return "one_boundary_base" if at.before_aligned or at.after_aligned else "no_boundary_base"
    if at.inserted:
        return "inserted_at_boundary"
    if gapless(at, flank):
        return "gapless"
    return "inadequate_flank" if min(at.aligned_left, at.aligned_right) < flank else "gap_beside"


def breaks_of(at: Measured, flank: int) -> tuple[tuple[str, str, int, int], ...]:
    """What keeps a row from ``gapless`` with this flank: read bases inserted between
    the two bases that meet at the junction, as ``("junction", "I", how many, 0)``, and
    each side whose run is under the flank, as the side, what ends the run, its length
    in full, and the run. A row that is ``gapless`` has none, and every other row has
    one or more."""
    if at.run_left < 0:
        raise SystemExit("the records table has no runs. Write it again with this version.")
    found = []
    if at.inserted:
        found.append(("junction", "I", at.inserted, 0))
    if at.run_left < flank:
        found.append(("left", at.left_break, at.left_break_length, at.run_left))
    if at.run_right < flank:
        found.append(("right", at.right_break, at.right_break_length, at.run_right))
    return tuple(found)


def flank_that_implies(name: str) -> int | None:
    """The smallest K for which every row that passes ``gapless_K`` passes this
    condition, by what the condition asks for, or ``None`` for a condition that this
    cannot be said of. ``gapless_K`` has both bases at the junction aligned with
    nothing inserted between them and K aligned bases on each side."""
    least = 1
    for part in name.split("_and_"):
        kind, _, number = part.rpartition("_")
        if kind in ("gapless", "aligned") and number.isdigit():
            least = max(least, int(number))
        elif part not in (AS_NOW, "not_crossed", "boundary_aligned", "junction_held"):
            return None
    return least


SHARE_CLASSES = ("90_or_more", "50_to_90", "under_50", "no_loss")


def share_class(with_top: int, gone: int) -> str:
    """Where the share of the lost molecules with the top break lies, by the counts."""
    if not gone:
        return SHARE_CLASSES[3]
    if 10 * with_top >= 9 * gone:
        return SHARE_CLASSES[0]
    return SHARE_CLASSES[1] if 2 * with_top >= gone else SHARE_CLASSES[2]


SIDES = ("junction", "left", "right")
INTRON = ("gene_id", "contig", "intron_start", "intron_end")
LOST_COLUMNS = ("from", "to", *INTRON, "junction_informative", "supporting_from")
LOST_COLUMNS += ("supporting_to", "lost", "called_from", "called_to", "breaks", "top_side")
LOST_COLUMNS += ("top_ends_with", "top_length", "top_run", "tied", "only_top")
LOST_COLUMNS += ("top_and_others", "without_top", "with_top", "share_with_top", "share_class")
BREAK_COLUMNS = ("from", "to", *INTRON, "side", "ends_with", "length", "run", "molecules")
BREAK_COLUMNS += ("molecules_with_only_it", "rows")


def lost_pairs(said_pairs, conditions: dict, option: str = "--lost") -> list[tuple[str, str, int]]:
    """The pairs of ``--lost`` as the rule to start from, the ``gapless_K``, and K. A
    pair is refused when a row could pass the second rule and not the first. ``option``
    is the name that a message gives the option, for another script that takes pairs
    (``shared_loss.py``)."""
    pairs = []
    for said in said_pairs:
        if list(said_pairs).count(said) > 1:
            raise SystemExit(f"{option} {said}: the pair is given more than once")
        start, _, end = said.partition(":")
        if start not in conditions or end not in conditions or not end.startswith("gapless_"):
            raise SystemExit(f"{option} {said}: give RULE:gapless_K, both conditions of this run")
        flank = int(end.split("_")[1])
        needed = flank_that_implies(start)
        if needed is None or flank < needed:
            raise SystemExit(
                f"{option} {said}: {end} is not the stricter rule. A row can pass it and "
                f"not {start}."
                + ("" if needed is None else f" From a flank of {needed} it could not.")
            )
        pairs.append((start, end, flank))
    return pairs


def lost(options, rows: list[dict[str, str]], measured: dict, conditions: dict, found) -> None:
    """The molecules that count under a rule and not under ``gapless_K``, by intron and
    by what their rows have beside the junction: ``.lost.tsv`` and ``.lost_breaks.tsv``."""
    pairs = lost_pairs(options.lost, conditions)
    needed = (*INTRON, "junction_informative")
    informative = {
        tuple(row[name] for name in INTRON): row["junction_informative"]
        for row in columns_of(options.introns, needed)[1]
    }
    counted = SimpleNamespace(rows=rows, measured=measured, conditions=conditions, found=found)
    lines, break_lines = lost_lines(pairs, counted, informative, options.min_support)
    for suffix, columns, table in (
        ("lost", LOST_COLUMNS, lines),
        ("lost_breaks", BREAK_COLUMNS, break_lines),
    ):
        with open(f"{options.out}.{suffix}.tsv", "w") as handle:
            handle.write("\t".join(columns) + "\n")
            for values in table:
                handle.write("\t".join(map(str, values)) + "\n")


def lost_lines(pairs, counted, informative: dict, min_support: int) -> tuple[list, list]:
    """The lines of ``.lost.tsv`` and of ``.lost_breaks.tsv`` for the pairs of
    ``lost_pairs``. ``counted`` has the rows, what was measured at each, the conditions,
    and what ``regroup`` found, and ``informative`` the ``junction_informative`` of the
    support table for every intron. Another script can count a sample of its own with
    it (``lost_on_controls.py``)."""
    rows, measured, conditions, found = (
        counted.rows,
        counted.measured,
        counted.conditions,
        counted.found,
    )
    starts = list(dict.fromkeys(start for start, _end, _flank in pairs))
    # for each rule to start from: intron -> molecule -> its rows that count and pass
    passing: dict[str, dict[tuple, dict[tuple, list[Measured]]]] = {
        name: defaultdict(dict) for name in starts
    }
    for row in rows:
        if row["category"] == NOT_COUNTED:
            continue
        at = measured[(int(row["record_number"]), row["transcript_id"], row["junction_index"])]
        intron = tuple(row[name] for name in INTRON)
        molecule = (row["read_group"], row["read_name"])
        for name in starts:
            if conditions[name](at):
                passing[name][intron].setdefault(molecule, []).append(at)
    lines, break_lines = [], []
    for start, end, flank in pairs:
        # at every intron with a molecule under either rule, called or not, and before
        # any is left out: no molecule counts under the second rule alone
        for intron in sorted(set(passing[start]) | set(found.counting[end])):
            if not found.counting[end].get(intron, set()) <= set(passing[start].get(intron, ())):
                raise SystemExit(
                    f"{' '.join(intron)}: a molecule counts under {end} and not under "
                    f"{start}, so {end} is not a stricter rule than {start}"
                )
        introns = sorted(passing[start], key=lambda key: (key[0], key[1], int(key[2]), int(key[3])))
        for intron in introns:
            of_start = passing[start][intron]
            kept = found.counting[end].get(intron, set())
            if set(of_start) != found.counting[start].get(intron, set()):
                raise SystemExit(f"{' '.join(intron)}: {start} counted in two ways")
            called = len(of_start) >= min_support and informative[intron] != "no"
            if not called:
                continue
            gone = sorted(set(of_start) - kept)
            molecules: Counter = Counter()
            alone: Counter = Counter()
            of_rows: Counter = Counter()
            for molecule in gone:
                here: set[tuple] = set()
                for at in of_start[molecule]:
                    of_row = set(breaks_of(at, flank))
                    if not of_row or conditions[end](at):
                        raise SystemExit(f"{' '.join(intron)}: a row of a lost molecule passes")
                    of_rows.update(of_row)
                    here |= of_row
                molecules.update(here)
                if len(here) == 1:
                    alone.update(here)
            order = sorted(
                molecules, key=lambda item: (-molecules[item], SIDES.index(item[0]), *item[1:])
            )
            top = order[0] if order else (".", ".", ".", ".")
            with_top = molecules[top] if order else 0
            tied = sum(molecules[item] == with_top for item in order)
            calls = [yes(called), yes(len(kept) >= min_support)]
            values = [start, end, *intron, informative[intron], len(of_start), len(kept)]
            values += [len(gone), *calls, len(order), *top, tied, alone[top]]
            values += [with_top - alone[top], len(gone) - with_top, with_top]
            values += [f"{with_top / len(gone):.4f}" if gone else "."]
            values += [share_class(with_top, len(gone))]
            lines.append(values)
            for item in order:
                counts = (molecules[item], alone[item], of_rows[item])
                break_lines.append([start, end, *intron, *item, *counts])
    return lines, break_lines


def length_said(kind: str, length: int) -> str:
    """The length of what ends a run, as the tables give it."""
    if kind not in ("I", "D", "N"):
        return "."
    return str(length) if length <= 10 else "11+"


def write_records(lines, evidence, out_path, overhang: int = DEFAULT_OVERHANG) -> int:
    """What the record of every row of an evidence table does at the row's junction,
    from the lines of the alignments that the table was made from. Returns the number
    of rows written."""
    if overhang < 1:
        raise SystemExit("--overhang must be at least 1")
    needed = ("record_number", *RECORD, "junction_index", "junction_position")
    needed += ("read_group", "mate")
    names, rows = columns_of(str(evidence), needed)
    checked = "window_aligned_left" in names and "window_aligned_right" in names
    # what the table says of a record, and the junctions that it has a row for
    wanted: dict[int, tuple[str, ...]] = {}
    junctions: dict[int, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        number = int(row["record_number"])
        record = tuple(row[name] for name in RECORD)
        if wanted.setdefault(number, record) != record:
            raise SystemExit(f"{evidence}: record {number} is two records")
        junctions[number].append(row)
    found = written = number = 0
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as out:
        out.write("\t".join((*RECORD_COLUMNS, *RUN_COLUMNS)) + "\n")
        for line in lines:
            if line.startswith("@") or not line.strip():
                continue
            number += 1
            # every line is read, also after the last record of the table: a program
            # that writes into a closed pipe ends with an error
            record = wanted.get(number)
            if record is None:
                continue
            fields = line.rstrip("\r\n").split("\t")
            if tuple(fields[:4]) != record:
                raise SystemExit(
                    f"record {number} is {' '.join(fields[:4])}, and {evidence} gives "
                    f"{' '.join(record)} (read, flag, transcript, first base). "
                    "These are not the alignments that the table was made from, in their order."
                )
            # The read group is read from the record itself, as the evidence stage reads
            # it: the RG tag, or nothing. Two reads of two groups can share a name, a
            # flag, a transcript, and a first base, and copying the group from the
            # table would then agree with any record.
            group = next((tag[5:] for tag in fields[11:] if tag.startswith("RG:Z:")), "")
            if any(row["read_group"] != group for row in junctions[number]):
                raise SystemExit(
                    f"record {number}, of read {record[0]!r}, is of read group {group!r}, and "
                    f"{evidence} gives {junctions[number][0]['read_group']!r}. "
                    "These are not the alignments that the table was made from, in their order."
                )
            found += 1
            for row in junctions[number]:
                at = measure(fields[5], int(fields[3]), int(row["junction_position"]), overhang)
                if checked and (at.aligned_left, at.aligned_right) != (
                    int(row["window_aligned_left"]),
                    int(row["window_aligned_right"]),
                ):
                    raise SystemExit(
                        f"record {number}, junction {row['junction_index']} of "
                        f"{row['transcript_id']}: {at.aligned_left} and {at.aligned_right} "
                        f"aligned bases in a window of {overhang}, and {evidence} gives "
                        f"{row['window_aligned_left']} and {row['window_aligned_right']}. "
                        "Give the --overhang that the evidence was made with."
                    )
                values = [number, row["read_group"], record[0], row["mate"]]
                values += [row["transcript_id"], row["junction_index"]]
                values += [overhang, at.aligned_left, at.aligned_right]
                values += [yes(at.before_aligned), yes(at.after_aligned), at.crossed_by]
                values += [at.gap_length, at.inserted]
                values += [at.run_left, at.left_break, at.left_break_length]
                values += [at.run_right, at.right_break, at.right_break_length]
                out.write("\t".join(map(str, values)) + "\n")
                written += 1
    if found != len(wanted):
        raise SystemExit(
            f"{len(wanted) - found} of the {len(wanted)} records of {evidence} were not "
            f"among the {number} records read"
        )
    return written


def sha256_of(path) -> str:
    """The SHA-256 of a file, read in pieces."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for piece in iter(lambda: handle.read(1 << 20), b""):
            digest.update(piece)
    return digest.hexdigest()


def records_summary(out) -> Path:
    """Where ``records`` writes what it read and wrote: beside its table."""
    out = Path(out)
    return out.with_name(out.name.removesuffix(".tsv") + ".summary.json")


def records(options) -> int:
    written = write_records(sys.stdin, options.evidence, options.out, options.overhang)
    # what was read and what was written, by their digests, so that a later step can
    # tell that a table is the one of this run (the scored run on the lines of Tan et al.)
    summary = {
        "evidence": options.evidence,
        "evidence_table_sha256": sha256_of(options.evidence),
        "overhang": options.overhang,
        "rows": written,
        "records_table_sha256": sha256_of(options.out),
        "code_revision": code_revision(),
    }
    with open(records_summary(options.out), "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    print(f"{written} rows of {options.evidence}", file=sys.stderr)
    return 0


def load_records(path: str) -> dict[tuple[int, str, str], Measured]:
    """The records table, by record number, transcript, and junction."""
    measured: dict[tuple[int, str, str], Measured] = {}
    names, rows = columns_of(path, RECORD_COLUMNS)
    with_runs = all(name in names for name in RUN_COLUMNS)
    for row in rows:
        key = (int(row["record_number"]), row["transcript_id"], row["junction_index"])
        if key in measured:
            raise SystemExit(f"{path}: record {key[0]} is there twice for one junction")
        run = ()
        if with_runs:
            run = (int(row["run_left"]), row["left_break"], int(row["left_break_length"]))
            run += (int(row["run_right"]), row["right_break"], int(row["right_break_length"]))
        measured[key] = Measured(
            int(row["overhang"]),
            int(row["aligned_left"]),
            int(row["aligned_right"]),
            row["before_aligned"] == "yes",
            row["after_aligned"] == "yes",
            row["crossed_by"],
            int(row["gap_length"]),
            int(row["inserted_at_junction"]),
            (row["read_group"], row["read_name"], row["mate"]),
            *run,
        )
    return measured


def conditions_for(aligned: tuple[int, ...], overhang: int, flanks: tuple[int, ...] = ()) -> dict:
    """The conditions, by name, each a test of what a record does at a junction."""
    if any(count < 1 or count > overhang for count in aligned):
        raise SystemExit(f"--aligned must be from 1 to the overhang of the records, {overhang}")
    if any(flank < 1 for flank in flanks):
        raise SystemExit("--gapless must be at least 1")

    def at_least(count: int):
        return lambda at: min(at.aligned_left, at.aligned_right) >= count

    def not_crossed(at: Measured) -> bool:
        return not at.crossed_by

    def boundary(at: Measured) -> bool:
        return at.before_aligned and at.after_aligned

    def held(at: Measured) -> bool:
        return boundary(at) and not at.inserted

    def both(first, second):
        return lambda at: first(at) and second(at)

    found = {AS_NOW: lambda at: True}
    counts = sorted(set(aligned))
    for count in counts:
        found[f"aligned_{count}"] = at_least(count)
    tests = {"not_crossed": not_crossed, "boundary_aligned": boundary, "junction_held": held}
    found.update(tests)
    for name, test in tests.items():
        for count in counts:
            # with every base of the window aligned, the first two hold already, and
            # the two bases at the junction are a narrower test than one base on each
            # side. The third is given with the counts between those two only.
            if count == overhang or (count == 1 and name != "not_crossed"):
                continue
            found[f"aligned_{count}_and_{name}"] = both(at_least(count), test)
    for flank in sorted(set(flanks)):
        found[f"gapless_{flank}"] = lambda at, flank=flank: gapless(at, flank)
    return found


class Regrouped(NamedTuple):
    """The rows of the genome stage under each condition, counted again."""

    rows: int
    counting_rows: int
    rows_left: Counter  # by condition
    counting_rows_left: Counter
    molecules: dict  # intron -> every molecule with a row there
    counting: dict  # condition -> intron -> the molecules that count
    kinds: Counter  # (smaller flank, boundary, crossed by, inserted, category) -> rows
    # the same two for a junction of a transcript: (gene, transcript, junction index)
    junction_molecules: dict
    junction_counting: dict


def boundary_of(at: Measured) -> str:
    return ("neither", "one", "both")[at.before_aligned + at.after_aligned]


def regroup(rows: list[dict[str, str]], measured: dict, conditions: dict, source: str = "rows"):
    """Apply each condition to the rows, and count the molecules of every intron again.

    A molecule is a read group and a read name, and an intron is a gene, a contig, and
    the first and last base, as in the genome stage.
    """
    rows_left: Counter = Counter()
    counting_rows_left: Counter = Counter()
    molecules: dict[tuple, set] = defaultdict(set)
    counting: dict[str, dict[tuple, set]] = {name: defaultdict(set) for name in conditions}
    at_junction: dict[tuple, set] = defaultdict(set)
    counting_at: dict[str, dict[tuple, set]] = {name: defaultdict(set) for name in conditions}
    kinds: Counter = Counter()
    counting_rows = 0
    taken: set[tuple] = set()
    for row in rows:
        key = (int(row["record_number"]), row["transcript_id"], row["junction_index"])
        at = measured.get(key)
        if at is None:
            raise SystemExit(
                f"{source}: record {key[0]} at junction {key[2]} of {key[1]} has no row "
                "in the records table. The tables are not of one run."
            )
        if key in taken:
            raise SystemExit(
                f"{source}: record {key[0]} has two rows at junction {key[2]} of {key[1]}"
            )
        taken.add(key)
        # A record number says which record only within one reading of the alignments.
        # Two tables made from the same alignments in another order agree in every
        # count and name other records, so the read is compared too.
        here = (row["read_group"], row["read_name"], row.get("mate", at.read[2]))
        if at.read[1] and here != at.read:
            raise SystemExit(
                f"{source}: record {key[0]} at junction {key[2]} of {key[1]} is of read "
                f"group {here[0]!r}, read {here[1]!r}, mate {here[2]}, and the records "
                f"table gives {at.read[0]!r}, {at.read[1]!r}, {at.read[2]}. The two tables "
                "were not made from the same alignments in the same order."
            )
        if row["category"] not in CATEGORIES:
            raise SystemExit(f"{source}: a category {row['category']!r}")
        intron = (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
        molecule = (row["read_group"], row["read_name"])
        counts = row["category"] != NOT_COUNTED
        counting_rows += counts
        molecules[intron].add(molecule)
        junction = (row["gene_id"], row["transcript_id"], row["junction_index"])
        at_junction[junction].add(molecule)
        smaller = min(at.aligned_left, at.aligned_right)
        kinds[(smaller, boundary_of(at), at.crossed_by, at.inserted, row["category"])] += 1
        for name, test in conditions.items():
            if test(at):
                rows_left[name] += 1
                if counts:
                    counting_rows_left[name] += 1
                    counting[name][intron].add(molecule)
                    counting_at[name][junction].add(molecule)
    return Regrouped(
        len(rows),
        counting_rows,
        rows_left,
        counting_rows_left,
        molecules,
        counting,
        kinds,
        at_junction,
        counting_at,
    )


NOT_IN_THE_TABLE = "not_in_the_table"


def by_row_class(options, rows: list[dict[str, str]], measured: dict, conditions: dict) -> None:
    """The rows by what another table says of each, and what each condition leaves."""
    if not options.row_class_columns:
        raise SystemExit("--row-classes needs --row-class-columns")
    names = tuple(options.row_class_columns)
    key = ("record_number", "transcript_id", "junction_index")
    class_of: dict[tuple, tuple[str, ...]] = {}
    # what the table says of the row itself, where it has the column, to compare
    same = ("read_name", "category")
    said_of: dict[tuple, dict[str, str]] = {}
    columns, lines = columns_of(options.row_classes, (*key, *names))
    for row in lines:
        which = (int(row["record_number"]), row["transcript_id"], row["junction_index"])
        if which in class_of:
            raise SystemExit(
                f"{options.row_classes}: two lines for record {which[0]} at {which[1:]}"
            )
        class_of[which] = tuple(row[name] for name in names)
        said_of[which] = {name: row[name] for name in same if name in columns}
    absent = (NOT_IN_THE_TABLE,) * len(names)
    counts: dict[tuple, Counter] = defaultdict(Counter)
    for row in rows:
        which = (int(row["record_number"]), row["transcript_id"], row["junction_index"])
        for name, value in said_of.get(which, {}).items():
            if value != row[name]:
                raise SystemExit(
                    f"record {which[0]} at junction {which[2]} of {which[1]}: {name} is "
                    f"{row[name]!r} in {options.rows} and {value!r} in {options.row_classes}. "
                    "The two tables are not of the same rows."
                )
        here = counts[(*class_of.get(which, absent), row["category"])]
        here["rows"] += 1
        at = measured[which]
        for name, test in conditions.items():
            here[name] += test(at)
    others = [name for name in conditions if name != AS_NOW]
    with open(str(options.out) + ".by_row_class.tsv", "w") as handle:
        handle.write("\t".join([*names, "category", "rows", *(f"left_{n}" for n in others)]) + "\n")
        for group in sorted(counts):
            values = [*group, counts[group]["rows"], *(counts[group][name] for name in others)]
            handle.write("\t".join(map(str, values)) + "\n")


def junctions_and_classes(options, found: Regrouped, conditions: dict) -> None:
    """The table of junctions and, when asked, the table by class. See the head."""
    minimum = options.min_support
    others = [name for name in conditions if name != AS_NOW]
    needed = ("gene_id", "transcript_id", "junction_index", "junction_informative")
    needed += ("molecules", "supporting_molecules", "meets_min_support")
    columns = ["gene_id", "transcript_id", "junction_index", "junction_informative"]
    columns += ["molecules", "supporting", "called"]
    columns += [f"supporting_{name}" for name in others]
    columns += [f"called_{name}" for name in others]
    # junction -> condition -> (molecules that count, called)
    result: dict[tuple, dict[str, tuple[int, bool]]] = {}
    with open(str(options.out) + ".junctions.tsv", "w") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in columns_of(options.junction_support, needed)[1]:
            junction = (row["gene_id"], row["transcript_id"], row["junction_index"])
            if junction in result:
                raise SystemExit(f"{options.junction_support}: {' '.join(junction)} twice")
            now = len(found.junction_counting[AS_NOW].get(junction, ()))
            everyone = len(found.junction_molecules.get(junction, ()))
            if (everyone, now) != (int(row["molecules"]), int(row["supporting_molecules"])):
                raise SystemExit(
                    f"{' '.join(junction)}: {everyone} molecules and {now} that count in "
                    f"{options.rows}, and {row['molecules']} and {row['supporting_molecules']} "
                    f"in {options.junction_support}. The tables are not of one run."
                )
            informative = row["junction_informative"] != "no"
            if (row["meets_min_support"] == "yes") != (now >= minimum and informative):
                raise SystemExit(
                    f"{' '.join(junction)}: meets_min_support is {row['meets_min_support']} "
                    f"with {now} molecules in {options.junction_support}. Give the "
                    "--min-support of the run."
                )
            left = {
                name: len(found.junction_counting[name].get(junction, ())) for name in conditions
            }
            result[junction] = {
                name: (left[name], left[name] >= minimum and informative) for name in conditions
            }
            values = [*junction, row["junction_informative"], everyone, now]
            values += [yes(result[junction][AS_NOW][1])]
            values += [left[name] for name in others]
            values += [yes(result[junction][name][1]) for name in others]
            handle.write("\t".join(map(str, values)) + "\n")
    missing = set(found.junction_molecules) - set(result)
    if missing:
        raise SystemExit(
            f"{len(missing)} junctions of {options.rows} have no row in "
            f"{options.junction_support}. The tables are not of one run."
        )
    if not options.classes:
        if options.class_columns:
            raise SystemExit("--class-columns needs --classes")
        return
    if not options.class_columns:
        raise SystemExit("--classes needs --class-columns")
    names = tuple(options.class_columns)
    class_of: dict[tuple, tuple[str, ...]] = {}
    key = ("gene_id", "transcript_id", "junction_index")
    for row in columns_of(options.classes, (*key, *names))[1]:
        junction = tuple(row[name] for name in key)
        if junction in class_of:
            raise SystemExit(f"{options.classes}: {' '.join(junction)} twice")
        class_of[junction] = tuple(row[name] for name in names)
    nothing = {name: (0, False) for name in conditions}
    counts: dict[tuple, Counter] = defaultdict(Counter)
    genes: dict[tuple, set] = defaultdict(set)
    called_genes: dict[tuple, set] = defaultdict(set)
    absent = (NOT_IN_THE_TABLE,) * len(names)
    for junction in sorted(set(class_of) | set(result)):
        group = class_of.get(junction, absent)
        for name in conditions:
            supporting, called = result.get(junction, nothing)[name]
            here = counts[(group, name)]
            here["junctions"] += 1
            here["junctions_with_rows"] += junction in result
            here["called"] += called
            here["molecules"] += supporting
            genes[(group, name)].add(junction[0])
            if called:
                called_genes[(group, name)].add(junction[0])
    with open(str(options.out) + ".by_class.tsv", "w") as handle:
        head = [*names, "condition", "junctions", "junctions_with_rows", "genes", "called"]
        head += ["genes_called", "molecules"]
        handle.write("\t".join(head) + "\n")
        for group in sorted({group for group, _name in counts}):
            for name in conditions:
                here = counts[(group, name)]
                values = [*group, name, here["junctions"], here["junctions_with_rows"]]
                values += [len(genes[(group, name)]), here["called"]]
                values += [len(called_genes[(group, name)]), here["molecules"]]
                handle.write("\t".join(map(str, values)) + "\n")


def breakdown(options, rows: list[dict[str, str]], measured: dict) -> None:
    """The tables of what fails ``gapless``. See the head."""
    flank = options.breakdown_flank
    overhang = next(iter(measured.values())).overhang if measured else DEFAULT_OVERHANG
    if not 1 <= flank <= overhang:
        raise SystemExit(f"--breakdown-flank must be from 1 to the overhang, {overhang}")
    out = str(options.out)
    by_class = {name: Counter() for name in BREAKDOWN}
    gaps: Counter = Counter()
    # the classes of the rows that count, for each molecule at each intron
    of_molecule: dict[tuple, set[str]] = defaultdict(set)
    prefix = options.gene_prefix

    def plain(intron: tuple) -> tuple:
        """An intron with its gene as a list names it, without the prefix."""
        gene = intron[0]
        return (gene[len(prefix) :] if prefix and gene.startswith(prefix) else gene, *intron[1:])

    # the listed introns, each with the intron of the rows that it is once that is seen
    wanted: dict[tuple, tuple | None] = {}
    if options.gap_introns:
        needed = ("gene_id", "contig", "intron_start", "intron_end")
        for line in columns_of(options.gap_introns, needed)[1]:
            wanted[plain(tuple(line[name] for name in needed))] = None
    of_intron: dict[tuple, dict[tuple, list]] = {intron: {} for intron in wanted}
    for row in rows:
        key = (int(row["record_number"]), row["transcript_id"], row["junction_index"])
        at = measured[key]
        name = failure(at, flank)
        counts = row["category"] != NOT_COUNTED
        intron = (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
        molecule = (row["read_group"], row["read_name"])
        by_class[name]["rows"] += 1
        by_class[name]["counting_rows"] += counts
        seen = of_molecule[(intron, molecule)]
        if counts:
            seen.add(name)
        side, kind, length, run = limiting(at)
        short = short_side(at, flank)
        if counts and name in ("inadequate_flank", "gap_beside"):
            gaps[(name, side, kind, length, run, short)] += 1
        if wanted and plain(intron) in of_intron:
            wanted[plain(intron)] = intron
            group = (name, yes(counts), side, kind, length)
            group += (min(at.run_left, flank), min(at.run_right, flank), short)
            here = of_intron[plain(intron)].setdefault(group, [0, set()])
            here[0] += 1
            here[1].add(molecule)
    by_intron: dict[tuple, Counter] = defaultdict(Counter)
    for (intron, _molecule), seen in of_molecule.items():
        if not seen:
            name = "left_out"
        elif "gapless" in seen:
            name = "gapless"
        else:
            name = next(iter(seen)) if len(seen) == 1 else "mixed"
        by_class[name]["molecule_introns"] += 1
        if wanted and plain(intron) in of_intron:
            by_intron[plain(intron)][name] += 1
    with open(out + ".breakdown.tsv", "w") as handle:
        handle.write("class\trows\tcounting_rows\tmolecule_introns\n")
        for name in BREAKDOWN:
            here = by_class[name]
            values = (name, here["rows"], here["counting_rows"], here["molecule_introns"])
            handle.write("\t".join(map(str, values)) + "\n")
    with open(out + ".gaps.tsv", "w") as handle:
        handle.write("class\tside\tends_with\tlength\trun\tshort_side\tcounting_rows\n")
        for group in sorted(gaps):
            handle.write("\t".join(map(str, (*group, gaps[group]))) + "\n")
    if not wanted:
        return
    absent = [intron for intron, found in of_intron.items() if not found]
    if absent:
        raise SystemExit(
            f"{options.gap_introns}: no row of {options.rows} at {' '.join(absent[0])}"
            + (f" and {len(absent) - 1} more" if len(absent) > 1 else "")
        )
    where = ["gene_id", "contig", "intron_start", "intron_end"]
    with open(out + ".intron_breakdown.tsv", "w") as handle:
        handle.write("\t".join([*where, "class", "molecules"]) + "\n")
        for listed, intron in wanted.items():
            for name in BREAKDOWN:
                values = (*intron, name, by_intron[listed][name])
                handle.write("\t".join(map(str, values)) + "\n")
    with open(out + ".intron_gaps.tsv", "w") as handle:
        head = [*where, "class", "counts", "side", "ends_with", "length", "run_left"]
        head += ["run_right", "short_side", "rows", "molecules_with_such_a_row"]
        handle.write("\t".join(head) + "\n")
        for listed, intron in wanted.items():
            for group in sorted(of_intron[listed]):
                count, molecules = of_intron[listed][group]
                said = [f"{run}+" if run == flank else run for run in group[5:7]]
                values = (*intron, *group[:5], *said, group[7], count, len(molecules))
                handle.write("\t".join(map(str, values)) + "\n")


CONDITION_COLUMNS = (
    "condition",
    "rows",
    "rows_left",
    "rows_rejected",
    "counting_rows",
    "counting_rows_left",
    "counting_rows_rejected",
    "molecule_introns",
    "molecule_introns_left",
    "molecule_introns_lost",
    "introns_with_a_molecule_lost",
    "introns_called",
    "introns_called_left",
    "introns_called_lost",
    "genes_called",
    "genes_called_left",
)


def compare(options) -> int:
    Path(str(options.out)).parent.mkdir(parents=True, exist_ok=True)
    measured = load_records(options.records)
    overhangs = {at.overhang for at in measured.values()}
    if len(overhangs) > 1:
        raise SystemExit(f"{options.records}: more than one overhang")
    overhang = overhangs.pop() if overhangs else DEFAULT_OVERHANG
    flanks = tuple(options.gapless or ())
    if not flanks and options.gap_introns:
        raise SystemExit("--gap-introns needs --gapless")
    conditions = conditions_for(tuple(options.aligned), overhang, flanks)
    # a pair of --lost that cannot be counted stops the step here, before the rows
    lost_pairs(options.lost or (), conditions)
    needed = ("record_number", "read_group", "read_name", "mate", "gene_id", "transcript_id")
    needed += ("junction_index", "contig", "intron_start", "intron_end", "category")
    rows = columns_of(options.rows, needed)[1]
    found = regroup(rows, measured, conditions, options.rows)
    if flanks:
        breakdown(options, rows, measured)
    if options.lost:
        lost(options, rows, measured, conditions, found)
    if options.row_classes:
        by_row_class(options, rows, measured, conditions)
    elif options.row_class_columns:
        raise SystemExit("--row-class-columns needs --row-classes")

    minimum = options.min_support
    needed = ("gene_id", "contig", "intron_start", "intron_end", "junction_informative")
    needed += ("molecules", "supporting_molecules", "meets_min_support")
    totals = {name: Counter() for name in conditions}
    genes = {name: set() for name in conditions}
    per_gene: dict[str, Counter] = defaultdict(Counter)
    others = [name for name in conditions if name != AS_NOW]
    intron_columns = ["gene_id", "contig", "intron_start", "intron_end", "junction_informative"]
    intron_columns += ["molecules", "supporting", "called"]
    intron_columns += [f"supporting_{name}" for name in others]
    intron_columns += [f"called_{name}" for name in others]
    out = Path(str(options.out) + ".introns.tsv")
    out.parent.mkdir(parents=True, exist_ok=True)
    seen = set()
    with open(out, "w") as handle:
        handle.write("\t".join(intron_columns) + "\n")
        for row in columns_of(options.introns, needed)[1]:
            intron = (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
            if intron in seen:
                raise SystemExit(f"{options.introns}: {' '.join(intron)} is there twice")
            seen.add(intron)
            now = len(found.counting[AS_NOW].get(intron, ()))
            everyone = len(found.molecules.get(intron, ()))
            if (everyone, now) != (int(row["molecules"]), int(row["supporting_molecules"])):
                raise SystemExit(
                    f"{' '.join(intron)}: {everyone} molecules and {now} that count in "
                    f"{options.rows}, and {row['molecules']} and {row['supporting_molecules']} "
                    f"in {options.introns}. The tables are not of one run."
                )
            informative = row["junction_informative"] != "no"
            called = row["meets_min_support"] == "yes"
            if called != (now >= minimum and informative):
                raise SystemExit(
                    f"{' '.join(intron)}: meets_min_support is {row['meets_min_support']} "
                    f"with {now} molecules and junction_informative "
                    f"{row['junction_informative']}. Give the --min-support of the run. A run "
                    "that counts uninformative junctions is not read by this script."
                )
            left = {name: len(found.counting[name].get(intron, ())) for name in conditions}
            calls = {name: left[name] >= minimum and informative for name in conditions}
            per_gene[row["gene_id"]]["introns"] += 1
            for name in conditions:
                per_gene[row["gene_id"]][name] += calls[name]
                here = totals[name]
                here["molecule_introns"] += now
                here["molecule_introns_left"] += left[name]
                here["introns_with_a_molecule_lost"] += left[name] < now
                here["introns_called"] += called
                here["introns_called_left"] += calls[name]
                if calls[name]:
                    genes[name].add(row["gene_id"])
            values = [*intron, row["junction_informative"], everyone, now, yes(called)]
            values += [left[name] for name in others]
            values += [yes(calls[name]) for name in others]
            handle.write("\t".join(map(str, values)) + "\n")
    not_in_table = set(found.molecules) - seen
    if not_in_table:
        raise SystemExit(
            f"{len(not_in_table)} introns of {options.rows} have no row in {options.introns}. "
            "The tables are not of one run."
        )

    if flanks:
        with open(str(options.out) + ".genes.tsv", "w") as handle:
            head = ["gene_id", "introns", "called", *(f"called_{name}" for name in others)]
            handle.write("\t".join(head) + "\n")
            for gene in sorted(per_gene):
                here = per_gene[gene]
                values = [gene, here["introns"], here[AS_NOW], *(here[name] for name in others)]
                handle.write("\t".join(map(str, values)) + "\n")

    if options.junction_support:
        junctions_and_classes(options, found, conditions)
    elif options.classes or options.class_columns:
        raise SystemExit("--classes and --class-columns need --junction-support")

    lines = []
    for name in conditions:
        here = totals[name]
        rows_left, counting_left = found.rows_left[name], found.counting_rows_left[name]
        lines.append(
            {
                "condition": name,
                "rows": found.rows,
                "rows_left": rows_left,
                "rows_rejected": found.rows - rows_left,
                "counting_rows": found.counting_rows,
                "counting_rows_left": counting_left,
                "counting_rows_rejected": found.counting_rows - counting_left,
                "molecule_introns": here["molecule_introns"],
                "molecule_introns_left": here["molecule_introns_left"],
                "molecule_introns_lost": here["molecule_introns"] - here["molecule_introns_left"],
                "introns_with_a_molecule_lost": here["introns_with_a_molecule_lost"],
                "introns_called": here["introns_called"],
                "introns_called_left": here["introns_called_left"],
                "introns_called_lost": here["introns_called"] - here["introns_called_left"],
                "genes_called": len(genes[AS_NOW]),
                "genes_called_left": len(genes[name]),
            }
        )
    with open(str(options.out) + ".conditions.tsv", "w") as handle:
        handle.write("\t".join(CONDITION_COLUMNS) + "\n")
        for line in lines:
            handle.write("\t".join(str(line[column]) for column in CONDITION_COLUMNS) + "\n")
    with open(str(options.out) + ".kinds.tsv", "w") as handle:
        handle.write("smaller_flank\tboundary\tcrossed_by\tinserted_at_junction\tcategory\trows\n")
        for kind in sorted(found.kinds, key=lambda kind: (kind[0], kind[1], kind[2], kind[3])):
            handle.write("\t".join(map(str, (*kind, found.kinds[kind]))) + "\n")
    summary = {
        "records": options.records,
        "rows": options.rows,
        "introns": options.introns,
        "overhang": overhang,
        "aligned": sorted(set(options.aligned)),
        "min_support": minimum,
        "junction_support": options.junction_support,
        "classes": options.classes,
        "class_columns": options.class_columns,
        "row_classes": options.row_classes,
        "row_class_columns": options.row_class_columns,
        "rows_by_boundary": {
            name: sum(count for kind, count in found.kinds.items() if kind[1] == name)
            for name in ("both", "one", "neither")
        },
        "rows_crossed_by": {
            code: sum(count for kind, count in found.kinds.items() if kind[2] == code)
            for code in ("D", "N")
        },
        "rows_with_read_bases_inserted_at_the_junction": sum(
            count for kind, count in found.kinds.items() if kind[3]
        ),
        "rows_with_no_aligned_base_on_a_side": sum(
            count for kind, count in found.kinds.items() if kind[0] == 0
        ),
        "conditions": lines,
    }
    if flanks:
        summary["gapless"] = sorted(set(flanks))
        summary["breakdown_flank"] = options.breakdown_flank
        summary["gap_introns"] = options.gap_introns
    if options.lost:
        summary["lost"] = list(options.lost)
    # the three tables that were read and the table of introns that was written, by
    # their digests, and the code that counted
    summary["records_table_sha256"] = sha256_of(options.records)
    summary["rows_table_sha256"] = sha256_of(options.rows)
    summary["intron_support_table_sha256"] = sha256_of(options.introns)
    summary["introns_table_sha256"] = sha256_of(str(options.out) + ".introns.tsv")
    summary["code_revision"] = code_revision()
    with open(str(options.out) + ".summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    for line in lines:
        print(
            f"{line['condition']}: {line['rows_rejected']} of {line['rows']} rows rejected, "
            f"{line['molecule_introns_lost']} of {line['molecule_introns']} molecules at an "
            f"intron lost, {line['introns_called_left']} of {line['introns_called']} introns "
            "still called",
            file=sys.stderr,
        )
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    steps = parser.add_subparsers(dest="step", required=True)
    step = steps.add_parser("records", help="what every record does at its junction")
    step.add_argument("--evidence", required=True)
    step.add_argument("--overhang", type=int, default=DEFAULT_OVERHANG)
    step.add_argument("--out", required=True)
    step.set_defaults(run=records)
    step = steps.add_parser("compare", help="the support of every intron under each condition")
    step.add_argument("--records", required=True)
    step.add_argument("--rows", required=True)
    step.add_argument("--introns", required=True)
    step.add_argument("--aligned", type=int, nargs="+", default=list(DEFAULT_ALIGNED))
    step.add_argument("--gapless", type=int, nargs="+")
    step.add_argument("--breakdown-flank", type=int, default=DEFAULT_FLANK)
    step.add_argument("--gap-introns")
    step.add_argument("--lost", nargs="+", metavar="RULE:GAPLESS_K")
    step.add_argument("--gene-prefix", default="Dmel_")
    step.add_argument("--min-support", type=int, default=10)
    step.add_argument("--junction-support")
    step.add_argument("--classes")
    step.add_argument("--class-columns", nargs="+")
    step.add_argument("--row-classes")
    step.add_argument("--row-class-columns", nargs="+")
    step.add_argument("--out", required=True)
    step.set_defaults(run=compare)
    options = parser.parse_args()
    return options.run(options)


if __name__ == "__main__":
    sys.exit(main())
