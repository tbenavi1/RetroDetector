"""CIGAR arithmetic.

Coordinates are 1-based and inclusive. An operation is a ``(length, code)`` pair, with
the codes of the SAM specification: M, I, D, N, S, H, P, =, and X.
"""

from __future__ import annotations

import re
from bisect import bisect_right
from dataclasses import dataclass

Operation = tuple[int, str]

_OPERATION = re.compile(r"(\d+)([MIDNSHP=X])")
ALIGNED = frozenset("M=X")  # read bases placed against reference bases
REFERENCE_CONSUMING = frozenset("MDN=X")
READ_CONSUMING = frozenset("MIS=X")
CLIP = frozenset("SH")


def parse_cigar(cigar: str) -> tuple[Operation, ...]:
    """Split a CIGAR string into operations. Raise ValueError if it is not valid."""
    operations = []
    end = 0
    for match in _OPERATION.finditer(cigar):
        if match.start() != end:
            break
        operations.append((int(match.group(1)), match.group(2)))
        end = match.end()
    if not operations or end != len(cigar):
        raise ValueError(f"invalid CIGAR string: {cigar!r}")
    return tuple(operations)


def reference_length(operations: tuple[Operation, ...]) -> int:
    """Number of reference bases the alignment covers."""
    return sum(length for length, code in operations if code in REFERENCE_CONSUMING)


def read_length(operations: tuple[Operation, ...]) -> int:
    """Length of the whole read, including hard-clipped bases absent from the record."""
    return sum(length for length, code in operations if code in READ_CONSUMING or code == "H")


def clip_lengths(operations: tuple[Operation, ...]) -> tuple[int, int]:
    """Clipped bases, soft plus hard, at the start and at the end of the CIGAR."""
    left = 0
    for length, code in operations:
        if code not in CLIP:
            break
        left += length
    right = 0
    for length, code in reversed(operations):
        if code not in CLIP:
            break
        right += length
    return left, right


def read_bases_at(
    operations: tuple[Operation, ...], position: int, junction: int
) -> tuple[int | None, int | None]:
    """Where in the record the read bases on the two sides of a junction lie.

    ``position`` is the leftmost reference base of the alignment and ``junction`` is the
    last reference base before the junction. The first value is for the last reference
    base at or before the junction that has a read base aligned to it, and the second
    for the first such reference base after the junction. Each is the index of that
    read base in the read as the record gives it, counted from 0 and counting clipped
    bases, soft and hard. A value is None when the alignment has no aligned base on
    that side.

    The two read bases are next to each other when the alignment has neither an
    insertion nor a deletion at the junction.
    """
    before = after = None
    reference = position
    read = 0
    for length, code in operations:
        if code in ALIGNED:
            if reference <= junction:
                before = read + min(length - 1, junction - reference)
            if reference + length - 1 > junction:
                after = read + max(0, junction + 1 - reference)
                break
            reference += length
            read += length
        elif code in REFERENCE_CONSUMING:
            reference += length
        elif code in READ_CONSUMING or code == "H":
            read += length
    return before, after


def as_sequenced(index: int, whole_read: int, reverse: bool) -> int:
    """Position, counted from 1, in the read as it was sequenced.

    ``index`` is counted from 0 in the read as a record gives it, clipped bases
    included. A record on the reverse strand gives the read reversed.
    """
    return whole_read - index if reverse else index + 1


def reference_positions(
    operations: tuple[Operation, ...], position: int, indices: list[int]
) -> dict[int, int]:
    """The reference base aligned to each of some read bases of a record.

    ``indices`` are counted as in ``read_bases_at`` and must be in rising order. A read
    base that is clipped or inserted has no reference base and is left out.
    """
    found: dict[int, int] = {}
    reference = position
    read = 0
    wanted = iter(indices)
    index = next(wanted, None)
    for length, code in operations:
        if index is None:
            break
        if code in ALIGNED:
            while index is not None and index < read + length:
                if index >= read:
                    found[index] = reference + index - read
                index = next(wanted, None)
            reference += length
            read += length
        elif code in REFERENCE_CONSUMING:
            reference += length
        elif code in READ_CONSUMING or code == "H":
            while index is not None and index < read + length:
                index = next(wanted, None)
            read += length
    return found


Piece = tuple[int, int, int, bool]


def alignment_pieces(operations: tuple[Operation, ...], position: int) -> list[Piece]:
    """The stretches of reference that an alignment covers, in the order of the record.

    Each piece is ``(read index, reference position, length, aligned)``. An aligned
    piece places ``length`` read bases, from the read index on, against as many
    reference bases. A piece that is not aligned is a deletion or a skip: ``length``
    reference bases that have no read base, lying directly before the read base with
    that index. Read indices are counted as in ``read_bases_at``.
    """
    pieces = []
    reference = position
    read = 0
    for length, code in operations:
        if code in ALIGNED:
            pieces.append((read, reference, length, True))
            reference += length
            read += length
        elif code in REFERENCE_CONSUMING:
            pieces.append((read, reference, length, False))
            reference += length
        elif code in READ_CONSUMING or code == "H":
            read += length
    return pieces


def _read_end(piece: Piece) -> int:
    return piece[0] + piece[2] if piece[3] else piece[0]


Stretch = tuple[int, int]


def reference_stretches(
    pieces: list[Piece], first: int, last: int, start: int, end: int
) -> tuple[list[Stretch], list[Stretch]]:
    """Which bases of a stretch of reference some read bases of a record hold.

    The read bases are those with an index from ``first`` to ``last``, and the stretch
    runs from ``start`` to ``end``. The first list has the parts of it that have one of
    those read bases aligned to them, each with its first and last base. The second has
    the parts in a deletion or a skip that lies between two of those read bases.
    """
    aligned, skipped = [], []
    for index in range(bisect_right(pieces, first, key=_read_end), len(pieces)):
        read, reference, length, is_aligned = pieces[index]
        if read > last:
            break
        if is_aligned:
            low = max(reference + max(first - read, 0), start)
            high = min(reference + min(last - read, length - 1), end)
            if high >= low:
                aligned.append((low, high))
        elif first < read:
            low, high = max(reference, start), min(reference + length - 1, end)
            if high >= low:
                skipped.append((low, high))
    return aligned, skipped


def reference_cover(
    pieces: list[Piece], first: int, last: int, start: int, end: int
) -> tuple[int, int]:
    """How much of a stretch of reference some read bases of a record hold: the number
    of bases in each of the two lists of ``reference_stretches``."""
    aligned, skipped = reference_stretches(pieces, first, last, start, end)
    return (
        sum(high - low + 1 for low, high in aligned),
        sum(high - low + 1 for low, high in skipped),
    )


def read_cover(pieces: list[Piece], first: int, last: int) -> list[tuple[int, int, int]]:
    """The read bases with an index from ``first`` to ``last`` that a record aligns.

    Returned as stretches in rising order: the index of the first read base and of the
    last one, and the reference base of the first. An inserted or clipped read base is
    in none of them.
    """
    found = []
    for index in range(bisect_right(pieces, first, key=_read_end), len(pieces)):
        read, reference, length, is_aligned = pieces[index]
        if read > last:
            break
        if is_aligned:
            begin = max(read, first)
            found.append((begin, min(read + length - 1, last), reference + begin - read))
    return found


@dataclass(frozen=True)
class JunctionWindow:
    """What an alignment does within ``overhang`` reference bases of a junction."""

    inserted: int  # read bases inserted between reference positions inside the window
    aligned_left: int  # read bases aligned to the last ``overhang`` bases before the junction
    aligned_right: int  # read bases aligned to the first ``overhang`` bases after it


def junction_window(
    operations: tuple[Operation, ...], position: int, junction: int, overhang: int
) -> JunctionWindow:
    """Profile an alignment around a junction on its reference.

    ``position`` is the leftmost reference base of the alignment and ``junction`` is the
    last reference base before the junction. The window is the ``overhang`` bases on each
    side: ``junction - overhang + 1`` to ``junction + overhang``.

    An insertion counts when it lies between two reference positions that are both
    inside the window. Deleted and skipped reference bases (D and N) cover the window
    without contributing aligned bases, so ``aligned_left`` and ``aligned_right`` can be
    smaller than ``overhang`` even when the alignment spans the whole window.
    """
    window_start = junction - overhang + 1
    window_end = junction + overhang
    inserted = aligned_left = aligned_right = 0
    last = position - 1  # last reference base consumed so far
    for length, code in operations:
        if code in REFERENCE_CONSUMING:
            start, end = last + 1, last + length
            if code in ALIGNED:
                aligned_left += max(0, min(end, junction) - max(start, window_start) + 1)
                aligned_right += max(0, min(end, window_end) - max(start, junction + 1) + 1)
            last = end
            if last >= window_end:
                break
        elif code == "I" and window_start <= last < window_end:
            inserted += length
    return JunctionWindow(inserted, aligned_left, aligned_right)


@dataclass(frozen=True)
class JunctionBoundary:
    """What an alignment does at the two reference bases that meet at a junction."""

    before_aligned: bool  # a read base is aligned to the last base before the junction
    after_aligned: bool  # and to the first base after it
    crossed_by: str  # "D" or "N" when one deletion or skip covers both bases, else ""
    gap_length: int  # reference bases of the longest deletion or skip that covers either
    inserted: int  # read bases inserted between the two bases


def junction_boundary(
    operations: tuple[Operation, ...], position: int, junction: int
) -> JunctionBoundary:
    """What an alignment does at a junction itself, on its reference.

    ``position`` is the leftmost reference base of the alignment and ``junction`` is the
    last reference base before the junction. The two bases asked about are ``junction``
    and ``junction + 1``. A read holds the junction as the reference has it when a read
    base is aligned to each of the two and no read base is inserted between them.

    ``junction_window`` counts the aligned bases on each side. It cannot say this:
    ``9M2D9M`` on a junction after its tenth base has nine aligned bases on each side,
    and neither of the two bases that meet at the junction. A deletion that ends or
    begins at the junction covers one of them and does not cross it, so ``crossed_by``
    is empty and one of the two is not aligned.

    A base that the alignment does not reach is not aligned.
    """
    before = after = False
    crossed = ""
    gap = inserted = 0
    last = position - 1  # last reference base consumed so far
    for length, code in operations:
        if code in REFERENCE_CONSUMING:
            start, end = last + 1, last + length
            holds_before = start <= junction <= end
            holds_after = start <= junction + 1 <= end
            if code in ALIGNED:
                before = before or holds_before
                after = after or holds_after
            elif holds_before or holds_after:
                gap = max(gap, length)
                if holds_before and holds_after:
                    crossed = code
            last = end
            if last > junction:
                break
        elif code == "I" and last == junction:
            inserted += length
    return JunctionBoundary(before, after, crossed, gap, inserted)
