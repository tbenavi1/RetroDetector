"""Tests for CIGAR arithmetic."""

from __future__ import annotations

import pytest

from retrodetector.cigar import (
    JunctionWindow,
    clip_lengths,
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
