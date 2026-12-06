"""CIGAR arithmetic.

Coordinates are 1-based and inclusive. An operation is a ``(length, code)`` pair, with
the codes of the SAM specification: M, I, D, N, S, H, P, =, and X.
"""

from __future__ import annotations

import re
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
