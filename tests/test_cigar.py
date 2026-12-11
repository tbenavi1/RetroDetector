"""Tests for CIGAR arithmetic."""

from __future__ import annotations

import pytest

from retrodetector.cigar import (
    JunctionWindow,
    clip_lengths,
    junction_boundary,
    junction_window,
    parse_cigar,
    read_length,
    reference_length,
)


def test_parse_and_lengths():
    operations = parse_cigar("5H3S10M2I4D6=1X7N8M9S")
    assert operations[:3] == ((5, "H"), (3, "S"), (10, "M"))
    assert reference_length(operations) == 10 + 4 + 6 + 1 + 7 + 8
    assert read_length(operations) == 5 + 3 + 10 + 2 + 6 + 1 + 8 + 9
    assert clip_lengths(operations) == (8, 9)
    assert clip_lengths(parse_cigar("20M")) == (0, 0)
    assert clip_lengths(parse_cigar("20M4H")) == (0, 4)


@pytest.mark.parametrize("cigar", ["", "*", "10", "M10", "10M5", "10Q", "10M 5M", "-3M", "1.5M"])
def test_invalid_cigar_strings_are_rejected(cigar):
    with pytest.raises(ValueError, match="invalid CIGAR"):
        parse_cigar(cigar)


def window(cigar: str, position: int, junction: int = 20, overhang: int = 10) -> JunctionWindow:
    return junction_window(parse_cigar(cigar), position, junction, overhang)


def test_plain_match_fills_both_sides():
    # window is reference 11-30 for junction 20 and overhang 10
    assert window("40M", 1) == JunctionWindow(0, 10, 10)
    assert window("20M", 11) == JunctionWindow(0, 10, 10)
    # an alignment that stops short is reported as it is
    assert window("15M", 11) == JunctionWindow(0, 10, 5)
    assert window("5S15M", 16) == JunctionWindow(0, 5, 10)


def test_insertions_count_only_between_bases_inside_the_window():
    # inserted between reference 20 and 21, at the junction itself
    assert window("20M7I20M", 1) == JunctionWindow(7, 10, 10)
    # between 10 and 11: the left neighbour is outside the window
    assert window("10M7I30M", 1).inserted == 0
    # between 11 and 12: the first position that counts
    assert window("11M7I29M", 1).inserted == 7
    # between 29 and 30: the last position that counts
    assert window("29M7I11M", 1).inserted == 7
    # between 30 and 31: the right neighbour is outside the window
    assert window("30M7I10M", 1).inserted == 0
    assert window("15M2I5M3I20M", 1) == JunctionWindow(5, 10, 10)


def test_deleted_and_skipped_bases_cover_the_window_without_aligning():
    # reference 16-25 is deleted: the window is spanned but only half of it is aligned
    assert window("15M10D15M", 1) == JunctionWindow(0, 5, 5)
    assert window("15M10N15M", 1) == JunctionWindow(0, 5, 5)
    # the whole window is skipped
    assert window("10M20N10M", 1) == JunctionWindow(0, 0, 0)
    assert window("12=3X5=4D16M", 1) == JunctionWindow(0, 10, 6)


BOUNDARY_CASES = (
    # CIGAR, first base, junction: before, after, crossed by, longest gap, inserted
    ("20M", 1, 10, (True, True, "", 0, 0)),
    # the review's two records: nine aligned bases on each side and neither base
    ("9M2D9M", 1, 10, (False, False, "D", 2, 0)),
    ("9M2N9M", 1, 10, (False, False, "N", 2, 0)),
    # a deletion that begins at the junction covers the base after it and crosses nothing
    ("10M3D10M", 1, 10, (True, False, "", 3, 0)),
    ("7M3D10M", 1, 10, (False, True, "", 3, 0)),
    # a whole flank deleted, as a copy without a short exon shows it
    ("50M20D50M", 1, 50, (True, False, "", 20, 0)),
    ("50M20D50M", 1, 70, (False, True, "", 20, 0)),
    # a deletion beside the junction that reaches neither base
    ("8M1D11M", 1, 10, (True, True, "", 0, 0)),
    ("11M1D8M", 1, 10, (True, True, "", 0, 0)),
    # inserted read bases between the two, and not those one base away
    ("10M4I10M", 1, 10, (True, True, "", 0, 4)),
    ("9M4I11M", 1, 10, (True, True, "", 0, 0)),
    ("11M4I9M", 1, 10, (True, True, "", 0, 0)),
    # clips take no reference base, and the first base is where the record says
    ("5S20M3H", 101, 110, (True, True, "", 0, 0)),
    # = and X are aligned bases
    ("10=1X9=", 1, 10, (True, True, "", 0, 0)),
    # two deletions, each over one of the two bases: nothing crosses, neither is aligned
    ("9M1D1I1D9M", 1, 10, (False, False, "", 1, 1)),
    # an alignment that ends at the junction
    ("10M", 1, 10, (True, False, "", 0, 0)),
    ("10M5S", 1, 10, (True, False, "", 0, 0)),
)


@pytest.mark.parametrize(("cigar", "position", "junction", "expected"), BOUNDARY_CASES)
def test_junction_boundary(cigar, position, junction, expected):
    found = junction_boundary(parse_cigar(cigar), position, junction)
    assert (
        found.before_aligned,
        found.after_aligned,
        found.crossed_by,
        found.gap_length,
        found.inserted,
    ) == expected


def test_the_window_counts_cannot_tell_what_the_boundary_tells():
    # nine aligned bases on each side, with the junction's two bases and without them
    crossed = parse_cigar("9M2D9M")
    beside = parse_cigar("5M1D9M1D5M")
    assert junction_window(crossed, 1, 10, 10) == junction_window(beside, 2, 12, 10)
    assert junction_boundary(crossed, 1, 10).crossed_by == "D"
    held = junction_boundary(beside, 2, 12)
    assert (held.before_aligned, held.after_aligned, held.crossed_by) == (True, True, "")
