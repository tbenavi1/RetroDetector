"""What the genome alignment of a read shows where the read supports a junction."""

import csv
import json
from pathlib import Path

import pytest

from retrodetector import cli
from retrodetector.cigar import (
    alignment_pieces,
    as_sequenced,
    parse_cigar,
    read_bases_at,
    reference_cover,
    reference_positions,
)
from retrodetector.genome_evidence import (
    CATEGORIES,
    MOST_RECORDS,
    Found,
    GenomeEvidenceError,
    allowance,
    explain,
    intron_held,
    jump_where_they_meet,
    not_covered,
    one_record,
    probes,
    two_records,
    write_genome_evidence,
)
from retrodetector.junction_evidence import write_junction_evidence

ARTIFACT_DATA = Path(__file__).parent / "data/parent_read_artifact"

# One gene on the forward strand of chr1: exons 1001-1100 and 1601-1700, with the
# intron 1101-1600 between them. Its transcript has 200 bases and one junction, after
# base 100.
JUNCTIONS = (
    "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
    "intron_start\tintron_end\tintron_length\tleft_exon_length\tright_exon_length\n"
    "g\tt\t1\t100\tchr1\t+\t1101\t1600\t500\t100\t100\n"
)


def record(name: str, flag: int, reference: str, position: int, cigar: str) -> str:
    return f"{name}\t{flag}\t{reference}\t{position}\t60\t{cigar}\t*\t0\t0\t*\t*\n"


# ---- where the junction lies in a read


@pytest.mark.parametrize(
    ("cigar", "position", "junction", "wanted"),
    [
        ("200M", 1, 100, (99, 100)),
        ("100S200M100S", 1, 100, (199, 200)),
        ("100H200M", 1, 100, (199, 200)),
        # the alignment starts ten bases before the junction
        ("389S111M500S", 90, 100, (399, 400)),
        # an insertion at the junction lies between the two read bases
        ("100M5I100M", 1, 100, (99, 105)),
        # a deletion across the junction: the nearest aligned bases on each side
        ("95M10D95M", 1, 100, (94, 95)),
        # an insertion before the junction moves both
        ("50M3I150M", 1, 100, (102, 103)),
        # nothing aligned after the junction, or before it
        ("100M", 1, 100, (99, None)),
        ("100M", 101, 100, (None, 0)),
        ("60=40X100=", 1, 100, (99, 100)),
    ],
)
def test_the_read_bases_on_the_two_sides_of_a_junction(cigar, position, junction, wanted):
    assert read_bases_at(parse_cigar(cigar), position, junction) == wanted


def test_a_position_in_the_read_as_it_was_sequenced():
    # a record on the forward strand gives the read as sequenced, counted from 0
    assert as_sequenced(0, 400, False) == 1 and as_sequenced(399, 400, False) == 400
    # one on the reverse strand gives it reversed
    assert as_sequenced(0, 400, True) == 400 and as_sequenced(399, 400, True) == 1
    assert as_sequenced(199, 400, True) == 201


def test_the_reference_base_of_a_read_base():
    operations = parse_cigar("10S20M5I20M100N20M10H")
    found = reference_positions(operations, 1001, [0, 9, 10, 29, 30, 34, 35, 54, 55, 74, 75, 84])
    assert found == {10: 1001, 29: 1020, 35: 1021, 54: 1040, 55: 1141, 74: 1160}
    assert reference_positions(operations, 1001, []) == {}
    # hard-clipped bases at the start are counted, as in the read
    assert reference_positions(parse_cigar("200H100M300H"), 1001, [249]) == {249: 1050}


def test_the_probes_lie_further_out_in_the_direction_of_the_transcript():
    assert probes(200, 201, 50, 400) == (150, 251)
    # a read of the other strand holds the transcript backward
    assert probes(201, 200, 50, 400) == (251, 150)
    assert probes(200, 201, 0, 400) == (200, 201)
    # past an end of the read there is no base
    assert probes(30, 31, 50, 400) is None
    assert probes(370, 371, 50, 400) is None
    assert probes(51, 52, 50, 102) == (1, 102)


# ---- what a record holds of a stretch of reference


def test_what_a_record_holds_of_a_stretch_of_reference():
    # 50 bases, a deletion of 1041 to 1100, and 150 bases from 1101 on
    pieces = alignment_pieces(parse_cigar("50M60D150M"), 991)
    assert pieces == [(0, 991, 50, True), (50, 1041, 60, False), (50, 1101, 150, True)]
    # the read bases 50 to 151 hold all of 1101 to 1160, and skip all of 1041 to 1100
    assert reference_cover(pieces, 49, 150, 1101, 1160) == (60, 0)
    assert reference_cover(pieces, 49, 150, 1041, 1100) == (0, 60)
    # a deletion counts only between two of the read bases that are asked for
    assert reference_cover(pieces, 50, 150, 1041, 1100) == (0, 0)
    assert reference_cover(pieces, 0, 49, 1041, 1100) == (0, 0)
    assert reference_cover(pieces, 0, 49, 1031, 1100) == (10, 0)
    assert reference_cover(pieces, 60, 69, 1101, 1160) == (10, 0)
    # clipped and inserted read bases hold nothing
    pieces = alignment_pieces(parse_cigar("20S80M60N5M60I55M30H"), 1021)
    assert pieces == [(20, 1021, 80, True), (100, 1101, 60, False), (100, 1161, 5, True)] + [
        (165, 1166, 55, True)
    ]
    assert reference_cover(pieces, 0, 250, 1101, 1160) == (0, 60)
    assert reference_cover(pieces, 0, 250, 1001, 1300) == (140, 60)
    assert reference_cover(pieces, 105, 164, 1001, 1300) == (0, 0)
    assert reference_cover(pieces, 0, 19, 1, 9999) == (0, 0)


# ---- the category of a row that one record explains, or two

INTRON = ("chr1", 1101, 1600, 10)


EVERY_BASE = ((1, 10**6),)


def found(
    before, after, aligned=0, skipped=0, contig="chr1", reverse=False, record=1, covered=EVERY_BASE
):
    """What a record shows. A number of intron bases stands for that many from 1101 on,
    or up to 1600 for skipped ones. Stretches of the genome can be given instead."""
    if isinstance(aligned, int):
        aligned = ((1101, 1100 + aligned),) if aligned else ()
    if isinstance(skipped, int):
        skipped = ((1601 - skipped, 1600),) if skipped else ()
    return Found(record, contig, reverse, before, after, aligned, skipped, covered)


def straight(pair, first, second):
    """Give two records their ends, as records without a gap around their read base."""
    low, high = sorted(pair)

    def ends(record, base, place):
        step = -1 if record.reverse else 1
        reads = [max(record.covered[0][0], low), min(record.covered[-1][1], high)]
        return record._replace(ends=tuple((read, place + (read - base) * step) for read in reads))

    return ends(first, pair[0], first.before), ends(second, pair[1], second.after)


@pytest.mark.parametrize(
    ("record", "wanted"),
    [
        # straight on at another place: a copy that the reference has
        (found(5150, 5251, contig="chr2"), ("elsewhere", 0)),
        (found(90150, 90251), ("elsewhere", 0)),
        # the bases of the intron between the two are aligned: the gene itself
        (found(1550, 1651, aligned=51), ("parent_with_intron", 0)),
        (found(1300, 1401, aligned=102), ("parent_with_intron", 0)),
        (found(1050, 1158, aligned=51, skipped=7), ("parent_with_intron", 7)),
        # a single base of the intron at the far end of the stretch shows nothing
        (found(1000, 1101, aligned=1), ("unclear", 0)),
        (found(1011, 1112, aligned=12), ("unclear", 0)),
        (found(1039, 1140, aligned=40), ("parent_with_intron", 0)),
        # the record skips the intron, from one exon to the next
        (found(1050, 1651, skipped=500), ("parent_without_intron", 500)),
        (found(1651, 1050, skipped=500), ("parent_without_intron", 500)),
        # the skip is laid three bases to the side, or the copy lacks nine more bases
        (found(1050, 1651, aligned=3, skipped=497), ("parent_without_intron", 500)),
        (found(1050, 1660, skipped=500), ("parent_without_intron", 509)),
        # a jump that is not the intron
        (found(1050, 1700, skipped=500), ("unclear", 549)),
        (found(1050, 1351, aligned=51, skipped=200), ("unclear", 200)),
        # the length of the intron, and not across it
        (found(3050, 3651), ("unclear", 500)),
        # straight on beside the intron, in an exon of the gene
        (found(900, 1001), ("elsewhere", 0)),
        (found(1601, 1702), ("elsewhere", 0)),
    ],
)
def test_the_category_of_a_row_that_one_record_explains(record, wanted):
    assert one_record((150, 251), 50, record, *INTRON) == wanted


def test_an_intron_that_is_skipped_beside_an_insertion_is_not_held():
    # the two bases are as far apart in the genome as in the read, and the intron is gone
    short = ("chr1", 1101, 1160, 10)
    assert one_record((150, 251), 50, found(1050, 1151, skipped=60), *short) == ("unclear", 0)
    # the other way round: the jump of the intron, with the intron aligned
    assert one_record((150, 251), 50, found(1040, 1201, aligned=60), *short) == (
        "parent_with_intron",
        60,
    )


def test_what_may_be_aligned_or_skipped_goes_by_the_length_of_the_intron():
    assert [allowance(length, 10) for length in (11, 14, 15, 49, 50, 500)] == [2, 2, 3, 9, 10, 10]
    assert allowance(500, 4) == 4
    # an intron of 11 bases, 1101 to 1111. One base of it is deleted and ten are aligned:
    # the read holds the intron, and is not a read that lacks all of it but the slack.
    tiny = ("chr1", 1101, 1111, 10)
    assert one_record((150, 251), 50, found(1050, 1152, aligned=10, skipped=1), *tiny) == (
        "parent_with_intron",
        1,
    )
    # all of it skipped, or all but two bases
    assert (
        one_record((150, 251), 50, found(1050, 1162, skipped=11), *tiny)[0]
        == "parent_without_intron"
    )
    assert one_record((150, 251), 50, found(1050, 1160, aligned=2, skipped=9), *tiny)[0] == (
        "parent_without_intron"
    )
    # between the two, nothing is said
    for aligned in range(3, 9):
        record = found(1050, 1151 + 11 - aligned, aligned=aligned, skipped=11 - aligned)
        assert one_record((150, 251), 50, record, *tiny)[0] == "unclear", aligned
    # the same for two records: three bases of the intron aligned at an end of one
    first, second = straight((150, 251), *halves(1050, 1162, first={"aligned": 3}))
    assert two_records((150, 251), 50, first, second, *tiny) == ("unclear", 11, True)
    first, second = straight((150, 251), *halves(1050, 1162, first={"aligned": 2}))
    assert two_records((150, 251), 50, first, second, *tiny)[0] == "parent_without_intron"


def test_the_intron_must_be_held_where_the_junction_is():
    # the two read bases right at the junction: one base of the intron is all there is,
    # and that shows nothing (since the dev code review of 11 December 2026)
    assert one_record((200, 201), 0, found(1600, 1601, aligned=1), *INTRON)[0] == "unclear"
    # 50 bases out, about 50 bases of the intron lie between the two, or all of a short one
    assert (
        one_record((150, 251), 50, found(1561, 1662, aligned=40), *INTRON)[0]
        == "parent_with_intron"
    )
    assert one_record((150, 251), 50, found(1562, 1663, aligned=39), *INTRON)[0] == "unclear"
    short = ("chr1", 1101, 1130, 10)  # 30 bases, of which a fifth may be missing
    assert one_record((150, 251), 50, found(1050, 1181, aligned=24, skipped=6), *short)[0] == (
        "parent_with_intron"
    )
    assert (
        one_record((150, 251), 50, found(1050, 1181, aligned=23, skipped=7), *short)[0] == "unclear"
    )


def test_an_intron_no_longer_than_the_slack_cannot_be_judged():
    assert (
        one_record((150, 251), 50, found(1050, 1159, skipped=8), "chr1", 1101, 1108, 10)[0]
        == "unclear"
    )
    assert (
        one_record((150, 251), 50, found(1050, 1151, aligned=8), "chr1", 1101, 1108, 10)[0]
        == "unclear"
    )
    first, second = straight((150, 251), *halves(1050, 1159))
    assert two_records((150, 251), 50, first, second, "chr1", 1101, 1108, 10)[0] == "unclear"
    # with a slack of 0 nothing is allowed
    record = found(1550, 1652, aligned=51, skipped=1)
    assert one_record((150, 251), 50, record, "chr1", 1101, 1600, 0) == ("unclear", 1)
    assert one_record((150, 251), 50, found(900, 1002), "chr1", 1101, 1600, 0) == ("unclear", 1)


def halves(before, after, **options):
    # the read up to base 200 in one record, and from base 201 on in the other
    first = {"covered": ((1, 200),), **options.pop("first", {})}
    second = {"covered": ((201, 10**6),), **options.pop("second", {})}
    return found(before, None, **first), found(None, after, record=2, **second)


OTHER = {"contig": "c"}


@pytest.mark.parametrize(
    ("pair", "records", "wanted"),
    [
        # each exon at the gene in its own record, in order: the intron is left out
        ((150, 251), halves(1050, 1651), ("parent_without_intron", 500, True)),
        # the read is of the other strand, and so are both records
        (
            (251, 150),
            halves(1050, 1651, first={"reverse": True}, second={"reverse": True}),
            ("parent_without_intron", 500, True),
        ),
        # a few bases of the intron are aligned at an end of a record
        (
            (150, 251),
            halves(1050, 1651, first={"aligned": 6}),
            ("parent_without_intron", 500, True),
        ),
        ((150, 251), halves(1050, 1651, first={"aligned": 30}), ("unclear", 500, True)),
        # the second record is turned around: the two cannot be taken together
        ((150, 251), halves(1050, 1651, second={"reverse": True}), ("unclear", 500, False)),
        # the two records are in the other order in the genome
        ((150, 251), halves(1651, 1050), ("unclear", 500, False)),
        ((251, 150), halves(1050, 1651), ("unclear", 500, False)),
        # two contigs
        ((150, 251), halves(1050, 1651, second={"contig": "chr3"}), ("unclear", None, False)),
        # in order and straight on at another place
        ((150, 251), halves(5150, 5251, first=OTHER, second=OTHER), ("elsewhere", 0, True)),
        ((150, 251), halves(5150, 5951, first=OTHER, second=OTHER), ("unclear", 700, True)),
        # in order and straight on through the intron
        (
            (150, 251),
            halves(
                1550,
                1651,
                first={"aligned": ((1550, 1589),)},
                second={"aligned": ((1590, 1600),)},
            ),
            ("parent_with_intron", 0, True),
        ),
        # through the intron, with a jump that is not the intron
        ((150, 251), halves(1350, 1651, first={"aligned": 40}), ("unclear", 200, True)),
        # the two records overlap in the read by seven bases, and both align 1594 to
        # 1600: those seven bases of the intron are counted once, 44 and not 51
        (
            (150, 251),
            halves(
                1550,
                1651,
                first={"aligned": ((1550, 1600),), "covered": ((1, 200),)},
                second={"aligned": ((1594, 1600),), "covered": ((194, 400),)},
            ),
            ("parent_with_intron", 0, True),
        ),
        (
            (150, 251),
            halves(
                1565,
                1666,
                first={"aligned": ((1565, 1600),), "covered": ((1, 192),)},
                second={"aligned": ((1594, 1600),), "covered": ((179, 400),)},
            ),
            ("unclear", 0, True),
        ),
        # both at the same base
        ((150, 251), halves(1050, 1050), ("unclear", -101, False)),
        # the junction is aligned in neither: 55 read bases at one end and 55 at the other
        # of a read of 200, with the 90 between them unaligned. At the distance of the
        # intron, and at another place.
        (
            (50, 151),
            halves(1050, 1651, first={"covered": ((1, 55),)}, second={"covered": ((146, 200),)}),
            ("unclear", 500, False),
        ),
        (
            (50, 151),
            halves(
                5050,
                5151,
                first={**OTHER, "covered": ((1, 55),)},
                second={**OTHER, "covered": ((146, 200),)},
            ),
            ("unclear", 0, False),
        ),
        # eleven read bases between the two records are aligned in neither, and ten
        (
            (150, 251),
            halves(1050, 1651, second={"covered": ((212, 400),)}),
            ("unclear", 500, False),
        ),
        (
            (150, 251),
            halves(1050, 1651, second={"covered": ((211, 400),)}),
            ("parent_without_intron", 500, True),
        ),
        # the first record inserts read bases 156 to 234, and the junction with them
        (
            (150, 251),
            halves(
                1050,
                1651,
                first={"covered": ((101, 155), (235, 245))},
                second={"covered": ((246, 400),)},
            ),
            ("unclear", 500, False),
        ),
    ],
)
def test_the_category_of_a_row_that_two_records_explain(pair, records, wanted):
    assert two_records(pair, 50, *straight(pair, *records), *INTRON) == wanted


def test_the_read_bases_that_no_record_aligns():
    whole = found(1, 2)
    assert not_covered((150, 251), whole) == 0
    assert not_covered((251, 150), whole) == 0
    # counted from one of the two bases to the other, both included
    assert not_covered((150, 251), found(1, 2, covered=((150, 150), (251, 251)))) == 100
    assert not_covered((150, 251), found(1, 2, covered=())) == 102
    # two records side by side, one base apart, and overlapping
    first, second = halves(1050, 1651)
    assert not_covered((150, 251), first, second) == 0
    first, second = halves(1050, 1651, second={"covered": ((202, 400),)})
    assert not_covered((150, 251), first, second) == 1
    first, second = halves(1050, 1651, second={"covered": ((180, 400),)})
    assert not_covered((150, 251), first, second) == 0
    # a base that both records align is one base
    first, second = halves(1050, 1651, first={"covered": ((1, 160), (190, 200))})
    assert not_covered((150, 251), first, second) == 29
    # with a slack of 0, two records side by side are still taken together
    beside = straight((150, 251), *halves(1050, 1651))
    assert two_records((150, 251), 50, *beside, "chr1", 1101, 1600, 0) == (
        "parent_without_intron",
        500,
        True,
    )
    apart = straight((150, 251), *halves(1050, 1651, second={"covered": ((202, 400),)}))
    assert two_records((150, 251), 50, *apart, "chr1", 1101, 1600, 0)[2] is False


def test_one_record_that_inserts_the_junction_shows_no_read_without_the_intron():
    # as far apart in the genome as in the read, away from the gene: 40 read bases are
    # inserted and as many bases of the genome skipped
    record = found(5150, 5251, contig="chr2", covered=((150, 160), (201, 251)))
    assert one_record((150, 251), 50, record, *INTRON) == ("unclear", 0)
    # ten bases inserted is within the slack
    record = found(5150, 5251, contig="chr2", covered=((150, 190), (201, 251)))
    assert one_record((150, 251), 50, record, *INTRON) == ("elsewhere", 0)
    # the intron skipped, and the junction of the read in an insertion beside the skip
    record = found(1050, 1651, skipped=500, covered=((150, 160), (240, 251)))
    assert one_record((150, 251), 50, record, *INTRON) == ("unclear", 500)
    # A read that holds the intron holds it with ten bases inserted, which is the slack.
    # With thirty inserted, most of what lies between the two bases is not aligned, and
    # the record shows the intron no more than it shows its absence.
    record = found(1550, 1651, aligned=45, covered=((150, 190), (201, 251)))
    assert one_record((150, 251), 50, record, *INTRON)[0] == "parent_with_intron"
    record = found(1550, 1651, aligned=45, covered=((150, 180), (211, 251)))
    assert one_record((150, 251), 50, record, *INTRON)[0] == "unclear"


def test_a_record_with_both_bases_is_preferred_and_disagreement_is_unclear():
    pairs = {(150, 251): 50, (149, 252): 51}
    near, further = pairs
    whole = found(1550, 1651, aligned=51)
    stray = found(7150, None, contig="chr9", record=2)
    # a record elsewhere that holds one of the two bases changes nothing
    result = explain(pairs, {near: [stray, whole]}, set(), *INTRON)
    assert (result.category, result.first, result.second) == ("parent_with_intron", whole, whole)
    assert (result.explanations, result.disagree) == (1, False)
    # nor does it when the record with both bases is found one base further out
    result = explain(pairs, {near: [stray, found(None, 1651)], further: [whole]}, set(), *INTRON)
    assert (result.category, result.pair) == ("parent_with_intron", further)
    # without such a record, the two are looked at together, and cannot be taken together
    result = explain(pairs, {near: [stray, found(None, 1651)]}, set(), *INTRON)
    assert (result.category, result.extra, result.disagree) == ("unclear", None, False)
    # two records that each explain the row, and do not agree, in either order
    other = found(5150, 5251, contig="chr2", record=3)
    for records in ([whole, other], [other, whole]):
        result = explain(pairs, {near: records}, set(), *INTRON)
        assert (result.category, result.disagree, result.explanations) == ("unclear", True, 2)
        assert result.first == whole
    again = found(1550, 1651, aligned=51, record=4)
    result = explain(pairs, {near: [again, whole]}, set(), *INTRON)
    assert (result.category, result.disagree, result.explanations) == (
        "parent_with_intron",
        False,
        2,
    )
    # more records than are looked at
    result = explain(pairs, {near: [whole]}, {near}, *INTRON)
    assert (result.category, result.too_many) == ("unclear", True)
    assert explain(pairs, {}, set(), *INTRON).category == "not_aligned"
    assert explain({}, {}, set(), *INTRON).category == "not_aligned"


def test_two_records_that_cannot_be_taken_together_are_no_explanation():
    pairs = {(150, 251): 50, (149, 252): 51}
    near, further = pairs
    # two records side by side at the gene, straight on through the intron
    first, second = straight(
        near,
        *halves(
            1550, 1651, first={"aligned": ((1550, 1589),)}, second={"aligned": ((1590, 1600),)}
        ),
    )
    stray = found(7150, None, contig="chr9", record=3)
    for records in ([first, second, stray], [stray, second, first]):
        result = explain(pairs, {near: records}, set(), *INTRON)
        assert (result.category, result.disagree, result.fits) == (
            "parent_with_intron",
            False,
            True,
        )
        assert (result.first, result.second, result.explanations) == (first, second, 1)
    # two pairs that can both be taken together, and do not agree
    rival, _ = straight(near, *halves(1050, 1651))
    rival = rival._replace(record=4)
    result = explain(pairs, {near: [first, second, rival]}, set(), *INTRON)
    assert (result.category, result.disagree, result.explanations) == ("unclear", True, 2)
    # no pair that can be taken together at the nearest distance, and one further out
    result = explain(pairs, {near: [stray, second], further: [first, second]}, set(), *INTRON)
    assert (result.category, result.pair) == ("parent_with_intron", further)
    # none at any distance: unclear, shown with the nearest, and marked as not fitting
    result = explain(pairs, {near: [stray, second], further: [stray, second]}, set(), *INTRON)
    assert (result.category, result.pair, result.explanations) == ("unclear", near, 1)
    assert (result.disagree, result.fits) == (False, False)


def test_the_second_record_must_not_lie_back_behind_the_end_of_the_first():
    pair = (150, 251)
    # side by side in the read and in the genome: nothing between them
    first, second = straight(pair, *halves(5150, 5251, first=OTHER, second=OTHER))
    assert jump_where_they_meet(pair, first, second) == 0
    # the intron between them
    first, second = straight(pair, *halves(1050, 1651))
    assert jump_where_they_meet(pair, first, second) == 500
    # seven read bases in both records, at the same place in the genome
    first, second = straight(pair, *halves(5150, 5251, second={"covered": ((194, 400),)}))
    assert jump_where_they_meet(pair, first, second) == 0
    # the same on the other strand, where the genome runs back as the read runs on
    turned = {"reverse": True}
    first, second = straight(pair, *halves(1651, 1050, first=turned, second=turned))
    assert jump_where_they_meet(pair, first, second) == 500
    assert two_records(pair, 50, first, second, *INTRON) == ("parent_without_intron", 500, True)
    # The first record skips 630 bases before its end, and the second starts 129 bases
    # back from there. The two read bases are apart by the intron all the same.
    first, second = straight(pair, *halves(1050, 1651))
    first = first._replace(ends=((150, 1050), (200, 1730)), skipped_at=((1101, 1600),))
    second = second._replace(ends=((201, 1601), (251, 1651)))
    assert jump_where_they_meet(pair, first, second) == -130
    assert two_records(pair, 50, first, second, *INTRON) == ("unclear", 500, False)
    # ten bases back is within the slack, and eleven is not
    for back, fits in ((10, True), (11, False)):
        first, second = straight(pair, *halves(5150, 5251, first=OTHER, second=OTHER))
        second = second._replace(ends=((201, 5201 - back), (251, 5251)))
        assert two_records(pair, 50, first, second, *INTRON)[2] is fits


# ---- the stage on constructed reads

# Reads of 400 bases or more. In each, where the transcript lies in the read is given.
TRANSCRIPT_RECORDS = {
    # a copy at another place: read bases 101 to 300 are the transcript
    "copy": [record("copy", 0, "t", 1, "100S200M100S")],
    # the same, sequenced from the other strand
    "rev": [record("rev", 16, "t", 1, "100S200M100S")],
    # a read of the gene. Read bases 401 to 500 are the second exon, and the alignment
    # reaches 11 bases further left, across the junction, into the end of the intron
    "parent": [record("parent", 0, "t", 90, "389S111M500S")],
    # a copy that the reference does not have: read bases 201 to 400
    "novel": [record("novel", 0, "t", 1, "200S200M200S")],
    "skip": [record("skip", 0, "t", 1, "200S200M200S")],
    # a read of 60 bases: nothing lies 50 bases out
    "tiny": [record("tiny", 0, "t", 71, "60M")],
    # a read that holds the gene and, further on, a copy
    "both": [
        record("both", 0, "t", 90, "389S111M1500S"),
        record("both", 256, "t", 1, "1300S200M500S"),
    ],
    # a read whose two halves lie on two contigs
    "split": [record("split", 0, "t", 1, "100S200M100S")],
}
GENOME_RECORDS = {
    "copy": [record("copy", 0, "chr2", 5001, "400M")],
    "rev": [record("rev", 16, "chr2", 5001, "400M")],
    "parent": [record("parent", 0, "chr1", 1201, "1000M")],
    # the flanks at the place of the copy, and each exon at the gene, in four records
    "novel": [
        record("novel", 0, "chr3", 7001, "200M400S"),
        record("novel", 2048, "chr1", 1001, "200H100M300H"),
        record("novel", 2048, "chr1", 1601, "300H100M200H"),
        record("novel", 2048, "chr3", 7201, "400H200M"),
    ],
    # both exons at the gene in one record that skips the intron
    "skip": [record("skip", 0, "chr1", 1001, "200S100M500N100M200S")],
    "tiny": [record("tiny", 0, "chr2", 5071, "60M")],
    "both": [
        record("both", 0, "chr1", 1201, "1000M1000S"),
        record("both", 2048, "chr2", 5001, "1200H400M400H"),
    ],
    "split": [
        record("split", 0, "chr2", 5001, "200M200S"),
        record("split", 2048, "chr4", 9001, "200H200M"),
    ],
}
WANTED = {
    "copy": "elsewhere",
    "rev": "elsewhere",
    "parent": "parent_with_intron",
    "novel": "parent_without_intron",
    "skip": "parent_without_intron",
    "tiny": "not_aligned",
    "both": "elsewhere",
    "split": "unclear",
}


def stage(tmp_path, names, genome=None, junctions=JUNCTIONS, **options):
    """Both stages on some of the reads. Returns the rows, the support, and the summary."""
    tmp_path.mkdir(exist_ok=True)
    table = tmp_path / "junctions.tsv"
    table.write_text(junctions)
    transcript = [line for name in names for line in TRANSCRIPT_RECORDS[name]]
    if not (tmp_path / "out/tx").exists():
        write_junction_evidence(transcript, table, tmp_path / "out", "tx")
    if genome is None:
        genome = [line for name in names for line in GENOME_RECORDS[name]]
    prefix = options.pop("prefix", "genome")
    summary = write_genome_evidence(
        genome,
        table,
        tmp_path / "out/tx/tx.junction_evidence.tsv",
        tmp_path / "out",
        prefix,
        **options,
    )
    tables = []
    for name in ("genome_evidence.tsv", "genome_support.tsv"):
        with open(tmp_path / f"out/{prefix}/{prefix}.{name}", newline="") as handle:
            tables.append(list(csv.DictReader(handle, delimiter="\t")))
    return tables[0], tables[1], summary


@pytest.mark.parametrize("name", sorted(WANTED))
def test_each_kind_of_read_by_itself(tmp_path, name):
    rows, support, summary = stage(tmp_path, [name])
    assert {row["category"] for row in rows} <= set(CATEGORIES)
    (junction,) = support
    counts = {category: int(junction[category]) for category in CATEGORIES}
    assert counts == {category: int(category == WANTED[name]) for category in CATEGORIES}
    assert int(junction["supporting_molecules"]) == int(WANTED[name] != "parent_with_intron")
    assert summary.molecules == 1 and summary.evidence_rows == len(rows)


def test_the_rows_say_what_was_looked_up_and_found(tmp_path):
    rows, _support, _summary = stage(tmp_path, ["copy", "rev", "parent", "novel", "tiny"])
    by_name = {row["read_name"]: row for row in rows}
    shown = ("read_base_before", "read_base_after", "probe_before", "probe_after")
    places = ("genome_before", "genome_after", "extra")
    assert [by_name["copy"][c] for c in shown] == ["200", "201", "150", "251"]
    assert [by_name["copy"][c] for c in places] == ["chr2:5150", "chr2:5251", "0"]
    # the read of the other strand holds the transcript backward, and its genome record
    # gives it reversed: the same two places, in the other order
    assert [by_name["rev"][c] for c in shown] == ["201", "200", "251", "150"]
    assert [by_name["rev"][c] for c in places] == ["chr2:5150", "chr2:5251", "0"]
    # the read of the gene runs straight on, from inside the intron into the exon
    assert [by_name["parent"][c] for c in shown] == ["400", "401", "350", "451"]
    assert [by_name["parent"][c] for c in places] == ["chr1:1550", "chr1:1651", "0"]
    # the copy that the reference lacks: one base in each exon, in two records
    assert [by_name["novel"][c] for c in places] == ["chr1:1050", "chr1:1651", "500"]
    # which records, and what they hold of the intron between the two bases
    records = ("records", "record_before", "record_after", "intron_aligned", "intron_skipped")
    assert [by_name["copy"][c] for c in records] == ["1", "1", "1", "0", "0"]
    assert [by_name["parent"][c] for c in records] == ["1", "3", "3", "51", "0"]
    assert [by_name["novel"][c] for c in records] == ["2", "5", "6", "0", "0"]
    assert [by_name["tiny"][c] for c in records] == ["."] * 5
    assert {row["explanations"] for row in rows} == {"0", "1"}
    assert [by_name["tiny"][c] for c in (*shown[2:], *places)] == ["."] * 5
    for row in rows:
        assert (row["contig"], row["intron_start"], row["intron_end"]) == ("chr1", "1101", "1600")


def test_only_a_read_that_holds_the_intron_is_left_out(tmp_path):
    rows, support, summary = stage(tmp_path, sorted(WANTED), min_support=8)
    (junction,) = support
    assert junction["molecules"] == "8" and junction["supporting_molecules"] == "7"
    assert (junction["met_min_support_before"], junction["meets_min_support"]) == ("yes", "no")
    # those that are shown to lack the intron here, and those of which nothing is known
    assert (junction["resolved_molecules"], junction["unresolved_molecules"]) == ("5", "2")
    assert junction["resolved_meets_min_support"] == "no"
    assert summary.rows_explained_by_one_record == 6
    # the copy that the reference lacks, in two records. The read on two contigs has
    # two records that cannot be taken together, and is not counted as explained.
    assert summary.rows_explained_by_two_records == 1
    assert summary.rows_with_two_records_that_do_not_fit == 1
    by_name = {row["read_name"]: row for row in rows}
    assert (by_name["novel"]["records"], by_name["novel"]["taken_together"]) == ("2", "yes")
    assert (by_name["split"]["records"], by_name["split"]["taken_together"]) == ("2", "no")
    assert (by_name["copy"]["records"], by_name["copy"]["taken_together"]) == ("1", ".")
    assert summary.junctions_meeting_min_support_before == 1
    assert summary.junctions_meeting_min_support == 0
    assert summary.junctions_no_longer_meeting_min_support == 1
    assert (summary.genes_meeting_min_support_before, summary.genes_meeting_min_support) == (1, 0)
    # the read that holds the gene and a copy has a row of each, and counts
    both = sorted(row["category"] for row in rows if row["read_name"] == "both")
    assert both == ["elsewhere", "parent_with_intron"]
    assert summary.rows_by_category["parent_with_intron"] == 2
    assert summary.molecule_junctions_by_category == {
        "elsewhere": 3,
        "parent_without_intron": 2,
        "unclear": 1,
        "not_aligned": 1,
        "parent_with_intron": 1,
    }
    written = json.loads((tmp_path / "out/genome/genome.genome_evidence.summary.json").read_text())
    assert (written["probe"], written["slack"], written["min_support"]) == (50, 10, 8)
    assert written["schema_version"] == 4
    # a junction can meet the minimum only with the molecules of which nothing is known
    _rows, support, summary = stage(tmp_path, sorted(WANTED), min_support=6, prefix="six")
    assert (support[0]["meets_min_support"], support[0]["resolved_meets_min_support"]) == (
        "yes",
        "no",
    )
    assert summary.junctions_meeting_min_support == 1
    assert summary.junctions_meeting_min_support_on_resolved_molecules == 0
    _rows, support, summary = stage(tmp_path, sorted(WANTED), min_support=5, prefix="five")
    assert support[0]["resolved_meets_min_support"] == "yes"
    assert summary.junctions_meeting_min_support_on_resolved_molecules == 1


def test_a_smaller_probe_reaches_into_short_reads(tmp_path):
    # 20 bases out, the read of 60 bases can be looked up
    rows, _support, _summary = stage(tmp_path / "short", ["tiny"], probe=20)
    assert [(row["probe_before"], row["probe_after"], row["category"]) for row in rows] == [
        ("10", "51", "elsewhere")
    ]
    # right at the junction, this read of the gene runs straight on, and so would a
    # read of a copy: a probe of zero shows neither
    rows, _support, _summary = stage(tmp_path / "gene", ["parent"], probe=0)
    assert [(row["probe_before"], row["probe_after"], row["category"]) for row in rows] == [
        ("400", "401", "unclear")
    ]
    # five bases out it is shown to hold the intron
    rows, _support, _summary = stage(tmp_path / "gene5", ["parent"], probe=5)
    assert [row["category"] for row in rows] == ["parent_with_intron"]


def test_a_probe_base_that_is_not_aligned_is_tried_further_out(tmp_path):
    # read base 150 is inserted in the genome record, and so is 149
    genome = [record("copy", 0, "chr2", 5001, "148M2I250M")]
    rows, _support, _summary = stage(tmp_path, ["copy"], genome=genome)
    (row,) = rows
    assert (row["probe_before"], row["probe_after"]) == ("148", "253")
    assert (row["genome_before"], row["genome_after"], row["extra"]) == (
        "chr2:5148",
        "chr2:5251",
        "-2",
    )
    assert row["category"] == "elsewhere"
    # four distances are tried, and then the row is not_aligned
    genome = [record("copy", 0, "chr2", 5001, "140M10I250M")]
    rows, _support, _summary = stage(tmp_path, ["copy"], genome=genome, prefix="longer")
    assert [row["category"] for row in rows] == ["not_aligned"]


def test_records_that_are_not_used(tmp_path):
    genome = [
        "@SQ\tSN:chr1\tLN:99999\n",
        "@SQ\tSN:chr2\tLN:99999\n",
        # a secondary record that would say otherwise
        record("copy", 256, "chr1", 1051, "400M"),
        record("copy", 0, "chr2", 5001, "400M"),
        # another read under the same name: 300 bases
        record("copy", 2048, "chr1", 1051, "300M"),
        record("copy", 4, "*", 0, "*"),
        record("stranger", 0, "chr1", 1051, "400M"),
        "\n",
    ]
    rows, _support, summary = stage(tmp_path, ["copy"], genome=genome)
    assert [row["category"] for row in rows] == ["elsewhere"]
    assert summary.genome_records == 5
    assert summary.genome_records_secondary == 1
    assert summary.genome_records_of_another_length == 1
    assert summary.genome_records_unmapped == 1
    assert summary.genome_records_unmapped_of_these_reads == 1
    assert summary.genome_records_of_other_reads == 1
    assert summary.genome_records_used == 1
    assert summary.molecules_with_a_genome_record == 1


# A second gene with an intron of 60 bases, 1101 to 1160, for what a record holds of it.
SHORT_INTRON = JUNCTIONS.replace("\t1101\t1600\t500\t", "\t1101\t1160\t60\t")


def whole_read(tmp_path, genome, **options):
    """The stage for one read of 200 bases that is the transcript, and its row."""
    tmp_path.mkdir(exist_ok=True)
    table = tmp_path / "junctions.tsv"
    table.write_text(options.pop("junctions", SHORT_INTRON))
    if not (tmp_path / "out/tx").exists():
        write_junction_evidence([record("r", 0, "t", 1, "200M")], table, tmp_path / "out", "tx")
    evidence = tmp_path / "out/tx/tx.junction_evidence.tsv"
    prefix = options.pop("prefix", "genome")
    summary = write_genome_evidence(genome, table, evidence, tmp_path / "out", prefix, **options)
    with open(tmp_path / f"out/{prefix}/{prefix}.genome_evidence.tsv", newline="") as handle:
        (row,) = csv.DictReader(handle, delimiter="\t")
    return row, summary


def test_the_parent_categories_go_by_what_the_record_covers(tmp_path):
    shown = ("genome_before", "genome_after", "extra", "intron_aligned", "intron_skipped")
    # 60 bases of the exon are deleted, 1041 to 1100, and the whole intron is aligned.
    # The two bases are apart by the length of the intron, and the read holds it.
    row, _summary = whole_read(tmp_path, [record("r", 0, "chr1", 991, "50M60D150M")])
    assert [row[c] for c in shown] == ["chr1:1040", "chr1:1201", "60", "60", "0"]
    assert row["category"] == "parent_with_intron"
    # the whole intron is skipped, and 60 bases are inserted five bases on. The two
    # bases are as far apart as in the read, and the read does not hold the intron.
    genome = [record("r", 0, "chr1", 1021, "80M60D5M60I55M")]
    row, summary = whole_read(tmp_path, genome, prefix="skipped")
    assert [row[c] for c in shown] == ["chr1:1070", "chr1:1171", "0", "0", "60"]
    assert row["category"] == "unclear"
    assert summary.molecule_junctions_by_category["parent_with_intron"] == 0
    # the intron is skipped and nothing else: a read without it, at the gene
    row, _summary = whole_read(tmp_path, [record("r", 0, "chr1", 1001, "100M60N100M")], prefix="n")
    assert [row[c] for c in shown] == ["chr1:1050", "chr1:1211", "60", "0", "60"]
    assert row["category"] == "parent_without_intron"
    # the skip laid four bases to the side
    row, _summary = whole_read(tmp_path, [record("r", 0, "chr1", 1001, "96M60D104M")], prefix="d")
    assert [row[c] for c in shown[2:]] == ["60", "4", "56"]
    assert row["category"] == "parent_without_intron"
    # a record of the other strand gives the read reversed: the same places, turned round
    row, _summary = whole_read(tmp_path, [record("r", 16, "chr1", 991, "50M60D150M")], prefix="r")
    assert [row[c] for c in shown] == ["chr1:1201", "chr1:1040", "60", "60", "0"]
    assert row["category"] == "parent_with_intron"


def test_ten_bases_of_an_intron_of_eleven_are_not_a_lost_intron(tmp_path):
    # the intron is 1101 to 1111. Each read has its first base deleted and the other
    # ten aligned.
    table = tmp_path / "junctions.tsv"
    table.write_text(JUNCTIONS.replace("\t1101\t1600\t500\t", "\t1101\t1111\t11\t"))
    names = [f"r{number}" for number in range(10)]
    write_junction_evidence(
        [record(name, 0, "t", 1, "200M") for name in names], table, tmp_path / "out", "tx"
    )
    summary = write_genome_evidence(
        [record(name, 0, "chr1", 1001, "100M1D100M") for name in names],
        table,
        tmp_path / "out/tx/tx.junction_evidence.tsv",
        tmp_path / "out",
        "genome",
    )
    assert summary.molecule_junctions_by_category["parent_with_intron"] == 10
    assert summary.junctions_meeting_min_support_before == 1
    assert summary.junctions_meeting_min_support == 0
    assert summary.junctions_meeting_min_support_on_resolved_molecules == 0
    with open(tmp_path / "out/genome/genome.genome_evidence.tsv", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert {(row["intron_aligned"], row["intron_skipped"], row["extra"]) for row in rows} == {
        ("10", "1", "1")
    }


def test_one_base_of_the_intron_beside_an_insertion_at_the_junction_is_unclear(tmp_path):
    # read bases 66 to 144 are inserted, so the junction of the read, after base 100,
    # lies in the insertion. The second of the two bases touches the first base of the
    # intron, 1101.
    shown = ("genome_before", "genome_after", "extra", "intron_aligned", "intron_skipped")
    for number, junctions in enumerate((SHORT_INTRON, JUNCTIONS)):
        row, summary = whole_read(
            tmp_path / str(number),
            [record("r", 0, "chr1", 1030, "65M79I56M")],
            junctions=junctions,
        )
        assert [row[c] for c in shown] == ["chr1:1079", "chr1:1101", "-79", "1", "0"]
        assert row["category"] == "unclear"
        assert summary.molecule_junctions_by_category["parent_with_intron"] == 0


def test_two_records_far_from_a_junction_that_neither_aligns_are_unclear(tmp_path):
    # read bases 1 to 55 and 146 to 200 are aligned, and the 90 between them, with the
    # junction, are not. The two bases are apart by the intron of 60 bases, at the gene.
    genome = [record("r", 0, "chr1", 1001, "55M145S"), record("r", 2048, "chr1", 1206, "145H55M")]
    row, summary = whole_read(tmp_path / "gene", genome)
    assert (row["genome_before"], row["genome_after"], row["extra"]) == (
        "chr1:1050",
        "chr1:1211",
        "60",
    )
    assert (row["records"], row["intron_aligned"], row["intron_skipped"]) == ("2", "0", "0")
    assert row["category"] == "unclear"
    # the same away from the gene, as far apart as in the read
    genome = [record("r", 0, "chr2", 5001, "55M145S"), record("r", 2048, "chr2", 5146, "145H55M")]
    row, summary = whole_read(tmp_path / "away", genome)
    assert (row["extra"], row["category"]) == ("0", "unclear")
    assert summary.molecule_junctions_by_category == {
        "elsewhere": 0,
        "parent_without_intron": 0,
        "unclear": 1,
        "not_aligned": 0,
        "parent_with_intron": 0,
    }
    # with the two records side by side in the read, they are taken together
    genome = [record("r", 0, "chr2", 5001, "100M100S"), record("r", 2048, "chr2", 5101, "100H100M")]
    row, _summary = whole_read(tmp_path / "joined", genome)
    assert (row["records"], row["extra"], row["category"]) == ("2", "0", "elsewhere")


def test_read_bases_that_a_record_inserts_are_not_aligned(tmp_path):
    # ten reads of 200 bases. The first record inserts read bases 56 to 134, and the
    # junction after base 100 with them. The second record holds bases 146 to 200. The
    # two ends are apart by the intron, 1101 to 1600.
    table = tmp_path / "junctions.tsv"
    table.write_text(JUNCTIONS)
    names = [f"r{number}" for number in range(10)]
    write_junction_evidence(
        [record(name, 0, "t", 1, "200M") for name in names], table, tmp_path / "out", "tx"
    )
    genome = []
    for name in names:
        genome += [
            record(name, 0, "chr1", 1001, "55M79I11M55S"),
            record(name, 2048, "chr1", 1646, "145H55M"),
        ]
    summary = write_genome_evidence(
        genome, table, tmp_path / "out/tx/tx.junction_evidence.tsv", tmp_path / "out", "genome"
    )
    assert summary.molecule_junctions_by_category["unclear"] == 10
    # the two records of each are shown, and are not counted as an explanation
    assert summary.rows_explained_by_two_records == 0
    assert summary.rows_with_two_records_that_do_not_fit == 10
    # they stay in the count of what is not shown to hold the intron, and are not resolved
    assert summary.junctions_meeting_min_support == 1
    assert summary.junctions_meeting_min_support_on_resolved_molecules == 0
    with open(tmp_path / "out/genome/genome.genome_support.tsv", newline="") as handle:
        (junction,) = csv.DictReader(handle, delimiter="\t")
    assert (junction["supporting_molecules"], junction["resolved_molecules"]) == ("10", "0")
    assert (junction["meets_min_support"], junction["resolved_meets_min_support"]) == ("yes", "no")
    with open(tmp_path / "out/genome/genome.genome_evidence.tsv", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert {(row["genome_before"], row["genome_after"], row["extra"]) for row in rows} == {
        ("chr1:1050", "chr1:1651", "500")
    }
    assert {(row["records"], row["taken_together"]) for row in rows} == {("2", "no")}
    # one record away from the gene that inserts 40 read bases and skips as many
    row, _summary = whole_read(tmp_path / "one", [record("r", 0, "chr2", 5001, "60M40I40D100M")])
    assert (row["records"], row["extra"], row["category"]) == ("1", "0", "unclear")


def ten_reads(tmp_path, records, junctions=JUNCTIONS):
    """The stage for ten reads of 200 bases that are the transcript, each with the same
    genome records. Returns the rows, the one line of support, and the summary."""
    tmp_path.mkdir(exist_ok=True)
    table = tmp_path / "junctions.tsv"
    table.write_text(junctions)
    names = [f"r{number}" for number in range(10)]
    write_junction_evidence(
        [record(name, 0, "t", 1, "200M") for name in names], table, tmp_path / "out", "tx"
    )
    genome = [record(name, *fields) for name in names for fields in records]
    summary = write_genome_evidence(
        genome, table, tmp_path / "out/tx/tx.junction_evidence.tsv", tmp_path / "out", "genome"
    )
    tables = []
    for name in ("genome_evidence.tsv", "genome_support.tsv"):
        with open(tmp_path / f"out/genome/genome.{name}", newline="") as handle:
            tables.append(list(csv.DictReader(handle, delimiter="\t")))
    return tables[0], tables[1][0], summary


def test_a_second_record_that_lies_back_in_the_genome_is_not_taken_with_the_first(tmp_path):
    # Every read base is aligned. The first record has read bases 1 to 80 at 1001, skips
    # 630 bases, and has bases 81 to 100 at 1711 to 1730. The second has bases 101 to
    # 200 at 1601, which is 129 bases back from where the first one ends. The two read
    # bases are apart by the intron, 1101 to 1600, all the same.
    back = [(0, "chr1", 1001, "80M630D20M100S"), (2048, "chr1", 1601, "100H100M")]
    rows, support, summary = ten_reads(tmp_path / "back", back)
    assert {(row["genome_before"], row["genome_after"], row["extra"]) for row in rows} == {
        ("chr1:1050", "chr1:1651", "500")
    }
    assert {(row["category"], row["taken_together"]) for row in rows} == {("unclear", "no")}
    assert (support["supporting_molecules"], support["resolved_molecules"]) == ("10", "0")
    assert (support["meets_min_support"], support["resolved_meets_min_support"]) == ("yes", "no")
    assert summary.rows_with_two_records_that_do_not_fit == 10
    # the same away from the gene
    away = [(0, "chr2", 5001, "80M130D20M100S"), (2048, "chr2", 5101, "100H100M")]
    rows, support, _summary = ten_reads(tmp_path / "away", away)
    assert {(row["extra"], row["category"]) for row in rows} == {("0", "unclear")}
    assert support["resolved_molecules"] == "0"
    # two records in order, on either strand, are still a read without the intron
    forward = [(0, "chr1", 1001, "100M100S"), (2048, "chr1", 1601, "100H100M")]
    rows, support, _summary = ten_reads(tmp_path / "forward", forward)
    assert {(row["category"], row["taken_together"]) for row in rows} == {
        ("parent_without_intron", "yes")
    }
    assert support["resolved_meets_min_support"] == "yes"
    # a record of the other strand gives the read reversed: bases 101 to 200 first
    reverse = [(16, "chr1", 1001, "100M100S"), (2064, "chr1", 1601, "100H100M")]
    rows, support, _summary = ten_reads(tmp_path / "reverse", reverse)
    assert {(row["genome_before"], row["genome_after"], row["category"]) for row in rows} == {
        ("chr1:1651", "chr1:1050", "parent_without_intron")
    }
    assert support["resolved_meets_min_support"] == "yes"


def test_a_base_of_the_intron_that_two_records_align_is_counted_once(tmp_path):
    assert intron_held(found(1, 2, aligned=((1101, 1107),)), found(1, 2, aligned=35)) == (35, 0)
    assert intron_held(found(1, 2, aligned=7, skipped=20), found(1, 2, skipped=30)) == (7, 30)
    # A read that runs on from the exon into the intron, from 985 on: 35 bases of the
    # intron lie between the two read bases, which is fewer than the 40 that are asked.
    whole = [(0, "chr1", 985, "200M")]
    # the same in two records side by side, and in two that share seven read bases,
    # 117 to 123, which both have at 1101 to 1107
    beside = [(0, "chr1", 985, "116M84S"), (2048, "chr1", 1101, "116H84M")]
    shared = [(0, "chr1", 985, "123M77S"), (2048, "chr1", 1101, "116H84M")]
    for name, records in (("whole", whole), ("beside", beside), ("shared", shared)):
        rows, support, _summary = ten_reads(tmp_path / name, records)
        assert {(row["intron_aligned"], row["intron_skipped"], row["extra"]) for row in rows} == {
            ("35", "0", "0")
        }, name
        assert {row["category"] for row in rows} == {"unclear"}, name
        assert support["supporting_molecules"] == "10", name
    # five bases more of the intron, and the read holds it, in one record or in two
    whole = [(0, "chr1", 990, "200M")]
    shared = [(0, "chr1", 990, "118M82S"), (2048, "chr1", 1101, "111H89M")]
    for name, records in (("whole40", whole), ("shared40", shared)):
        rows, support, _summary = ten_reads(tmp_path / name, records)
        assert {(row["intron_aligned"], row["category"]) for row in rows} == {
            ("40", "parent_with_intron")
        }, name
        assert support["supporting_molecules"] == "0", name


def test_how_much_of_the_read_two_records_may_leave_between_them(tmp_path):
    def split(folder: str, first: int, second: int, **options) -> str:
        """Read bases 1 to ``first`` in one record and ``second`` to 200 in the other,
        as far apart in the genome as in the read."""
        genome = [
            record("r", 0, "chr2", 5001, f"{first}M{200 - first}S"),
            record("r", 2048, "chr2", 5000 + second, f"{second - 1}H{201 - second}M"),
        ]
        row, _summary = whole_read(tmp_path / folder, genome, **options)
        assert (row["records"], row["extra"]) == ("2", "0")
        return row["category"]

    # ten bases aligned in neither are within the slack of 10, and eleven are not
    assert split("ten", 95, 106) == "elsewhere"
    assert split("eleven", 94, 106) == "unclear"
    assert split("nine", 96, 106) == "elsewhere"
    # with a slack of 0, two records side by side are taken together, and one base apart not
    assert split("none", 100, 101, slack=0) == "elsewhere"
    assert split("one", 100, 102, slack=0) == "unclear"
    assert split("over", 110, 91, slack=0) == "elsewhere"


def test_a_record_elsewhere_does_not_stand_against_two_that_fit(tmp_path):
    # the read of the gene in two records side by side, and a supplementary record on
    # another contig that holds the first of the two bases
    halves = [
        record("parent", 0, "chr1", 1201, "380M620S"),
        record("parent", 2048, "chr1", 1581, "380H620M"),
    ]
    stray = record("parent", 2048, "chr9", 1, "300H100M600H")
    for number, genome in enumerate((halves, [*halves, stray], [stray, *reversed(halves)])):
        rows, support, _summary = stage(tmp_path / str(number), ["parent"], genome=genome)
        (row,) = rows
        assert (row["genome_before"], row["genome_after"]) == ("chr1:1550", "chr1:1651")
        assert (row["records"], row["intron_aligned"], row["explanations"]) == ("2", "51", "1")
        assert row["category"] == "parent_with_intron"
        assert support[0]["supporting_molecules"] == "0"
    # without the second half, the stray record and the first half cannot be taken together
    rows, _support, _summary = stage(tmp_path / "none", ["parent"], genome=[halves[0], stray])
    assert [row["category"] for row in rows] == ["not_aligned"]
    other = record("parent", 2048, "chr9", 5001, "420H580M")
    rows, _support, _summary = stage(tmp_path / "two", ["parent"], genome=[halves[0], other])
    assert [(row["category"], row["extra"]) for row in rows] == [("unclear", ".")]


def test_a_record_elsewhere_with_one_of_the_two_bases_changes_nothing(tmp_path):
    # the read of the gene, and a supplementary record on another contig that holds
    # read bases 301 to 400: the first of the two bases, and not the second
    stray = record("parent", 2048, "chr9", 1, "300H100M600H")
    for number, genome in enumerate(
        ([*GENOME_RECORDS["parent"], stray], [stray, *GENOME_RECORDS["parent"]])
    ):
        rows, support, summary = stage(tmp_path / str(number), ["parent"], genome=genome)
        assert [row["category"] for row in rows] == ["parent_with_intron"]
        assert (rows[0]["records"], rows[0]["explanations"]) == ("1", "1")
        assert support[0]["supporting_molecules"] == "0"
        assert summary.genome_records_used == 2
    # ten such reads do not make a junction
    table = tmp_path / "junctions.tsv"
    table.write_text(JUNCTIONS)
    names = [f"parent{number}" for number in range(10)]
    transcript = [record(name, 0, "t", 90, "389S111M500S") for name in names]
    write_junction_evidence(transcript, table, tmp_path / "out", "tx")
    genome = []
    for name in names:
        genome += [
            record(name, 2048, "chr9", 1, "300H100M600H"),
            record(name, 0, "chr1", 1201, "1000M"),
        ]
    summary = write_genome_evidence(
        genome, table, tmp_path / "out/tx/tx.junction_evidence.tsv", tmp_path / "out", "genome"
    )
    assert summary.molecule_junctions_by_category["parent_with_intron"] == 10
    assert summary.junctions_meeting_min_support_before == 1
    assert summary.junctions_meeting_min_support == 0


def test_two_records_must_lie_as_the_read_does(tmp_path):
    # each exon at the gene in its own record: in order, and with the second turned
    flanks = [GENOME_RECORDS["novel"][0], GENOME_RECORDS["novel"][3]]
    first = record("novel", 2048, "chr1", 1001, "200H100M300H")
    in_order = record("novel", 2048, "chr1", 1601, "300H100M200H")
    turned = record("novel", 2064, "chr1", 1601, "200H100M300H")
    rows, _support, _summary = stage(tmp_path / "a", ["novel"], genome=[*flanks, first, in_order])
    assert [(row["category"], row["records"]) for row in rows] == [("parent_without_intron", "2")]
    rows, _support, _summary = stage(tmp_path / "b", ["novel"], genome=[*flanks, first, turned])
    assert [(row["category"], row["extra"]) for row in rows] == [("unclear", "499")]
    # the second exon before the first in the genome, at the distance of the intron
    before = record("novel", 2048, "chr1", 399, "300H100M200H")
    rows, _support, _summary = stage(tmp_path / "c", ["novel"], genome=[*flanks, first, before])
    assert [(row["genome_before"], row["genome_after"], row["category"]) for row in rows] == [
        ("chr1:1050", "chr1:449", "unclear")
    ]


def test_more_records_than_are_looked_at_is_unclear_in_any_order(tmp_path):
    # nine records hold the first of the two bases of the read of the gene
    strays = [record("parent", 2048, f"chr{n}", 1, "300H100M600H") for n in range(MOST_RECORDS)]
    for number, genome in enumerate(
        ([*strays, *GENOME_RECORDS["parent"]], [*GENOME_RECORDS["parent"], *strays])
    ):
        rows, _support, summary = stage(tmp_path / str(number), ["parent"], genome=genome)
        assert [row["category"] for row in rows] == ["unclear"]
        assert (rows[0]["probe_before"], rows[0]["genome_before"]) == ("350", ".")
        assert summary.rows_with_too_many_records == 1
    # eight are looked at
    rows, _support, summary = stage(
        tmp_path / "8", ["parent"], genome=[*strays[1:], *GENOME_RECORDS["parent"]]
    )
    assert [row["category"] for row in rows] == ["parent_with_intron"]
    assert summary.rows_with_too_many_records == 0


def test_a_read_that_is_not_aligned_is_one_of_the_reads(tmp_path):
    # the only genome record is of the read, and says that it is unmapped
    for number, sequence in enumerate(("*", "A" * 400)):
        line = f"copy\t4\t*\t0\t0\t*\t*\t0\t0\t{sequence}\t*\n"
        rows, support, summary = stage(tmp_path / str(number), ["copy"], genome=[line])
        assert [row["category"] for row in rows] == ["not_aligned"]
        assert support[0]["supporting_molecules"] == "1"
        assert (
            summary.genome_records_unmapped,
            summary.genome_records_unmapped_of_these_reads,
        ) == (
            1,
            1,
        )
        assert summary.molecules_with_a_genome_record == 0
    # an unmapped record of another read does not make the inputs belong together
    with pytest.raises(GenomeEvidenceError, match="none of the 1 genome alignment records"):
        stage(tmp_path / "other", ["copy"], genome=["stranger\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n"])


def test_the_junction_table_must_be_that_of_the_evidence(tmp_path):
    row, _summary = whole_read(
        tmp_path, [record("r", 0, "chr1", 991, "50M60D150M")], junctions=JUNCTIONS
    )
    evidence = tmp_path / "out/tx/tx.junction_evidence.tsv"

    def again(text: str, message: str) -> None:
        (tmp_path / "other.tsv").write_text(text)
        with pytest.raises(GenomeEvidenceError, match=message):
            write_genome_evidence([], tmp_path / "other.tsv", evidence, tmp_path / "out", "x")

    line = "g\tt\t1\t100\tchr1\t+\t1101\t1600\t500\t100\t100\n"
    assert line in JUNCTIONS
    # another position of the junction in the transcript, and another intron
    moved = JUNCTIONS.replace(line, "g\tt\t1\t135\tchr1\t+\t1101\t1130\t30\t135\t65\n")
    again(moved, "junction_position is 100 and 135; the intron has 500 and 30 bases")
    again(JUNCTIONS.replace("g\tt\t1\t", "other\tt\t1\t"), "gene_id is g and other")
    again(
        JUNCTIONS.replace("\t1600\t500\t", "\t1630\t500\t"), "intron_length of t junction 1 is 500"
    )
    again(JUNCTIONS.replace("\t1101\t1600\t500\t", "\t1601\t1100\t500\t"), "ends before it starts")
    again(JUNCTIONS + line.replace("\t1101\t1600\t500\t", "\t2101\t2600\t500\t"), "listed twice")
    assert sorted(path.name for path in (tmp_path / "out").iterdir()) == ["genome", "tx"]
    # the same line twice is the same junction
    (tmp_path / "twice.tsv").write_text(JUNCTIONS + line)
    genome = [record("r", 0, "chr1", 991, "50M60D150M")]
    with pytest.raises(GenomeEvidenceError, match="is not the junction table that the evidence"):
        write_genome_evidence(genome, tmp_path / "twice.tsv", evidence, tmp_path / "out", "no")
    taken = write_genome_evidence(
        genome,
        tmp_path / "twice.tsv",
        evidence,
        tmp_path / "out",
        "twice",
        unverified_junction_table=True,
    )
    assert taken.junction_table_check == "not_verified_another_table"
    # a table that says only where the introns lie is taken as it is
    columns = (1, 2, 4, 6, 7)
    bare = "\n".join(
        "\t".join(text.split("\t")[i] for i in columns) for text in JUNCTIONS.splitlines()
    )
    (tmp_path / "bare.tsv").write_text(bare + "\n")
    write_genome_evidence(
        genome,
        tmp_path / "bare.tsv",
        evidence,
        tmp_path / "out",
        "bare",
        unverified_junction_table=True,
    )
    assert row["category"] == "parent_with_intron"


def test_a_read_without_a_genome_record_counts(tmp_path):
    genome = GENOME_RECORDS["copy"]
    rows, support, summary = stage(tmp_path, ["copy", "parent"], genome=genome)
    assert {row["read_name"]: row["category"] for row in rows} == {
        "copy": "elsewhere",
        "parent": "not_aligned",
    }
    assert support[0]["supporting_molecules"] == "2"
    assert (summary.molecules, summary.molecules_with_a_genome_record) == (2, 1)


def test_read_groups_and_mates_are_part_of_the_read(tmp_path):
    table = tmp_path / "junctions.tsv"
    table.write_text(JUNCTIONS)
    transcript = [
        record("pair", 0x40 | 0x1, "t", 1, "100S200M100S").rstrip("\n") + "\tRG:Z:a\n",
        record("pair", 0x80 | 0x1, "t", 90, "389S111M500S").rstrip("\n") + "\tRG:Z:a\n",
    ]
    write_junction_evidence(transcript, table, tmp_path / "out", "tx")
    genome = [
        record("pair", 0x40 | 0x1, "chr2", 5001, "400M").rstrip("\n") + "\tRG:Z:a\n",
        record("pair", 0x80 | 0x1, "chr1", 1201, "1000M").rstrip("\n") + "\tRG:Z:a\n",
        # the same name in another read group is another read
        record("pair", 0x40 | 0x1, "chr1", 1051, "400M").rstrip("\n") + "\tRG:Z:b\n",
    ]
    evidence = tmp_path / "out/tx/tx.junction_evidence.tsv"
    summary = write_genome_evidence(genome, table, evidence, tmp_path / "out", "genome")
    with open(tmp_path / "out/genome/genome.genome_evidence.tsv", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert sorted((row["mate"], row["category"]) for row in rows) == [
        ("1", "elsewhere"),
        ("2", "parent_with_intron"),
    ]
    # the two mates are one molecule, and one of them counts
    assert summary.molecules == 1
    assert summary.molecule_junctions_by_category["elsewhere"] == 1
    assert summary.molecule_junctions_by_category["parent_with_intron"] == 0
    assert summary.genome_records_of_other_reads == 1


def test_inputs_that_do_not_belong_together_are_errors(tmp_path):
    with pytest.raises(GenomeEvidenceError, match="none of the 1 genome alignment records"):
        stage(tmp_path, ["copy"], genome=GENOME_RECORDS["parent"])
    # a junction table without the places of the introns, as the legacy table is
    legacy = "\n".join("\t".join(line.split("\t")[:4]) for line in JUNCTIONS.splitlines()) + "\n"
    (tmp_path / "legacy.tsv").write_text(legacy)
    evidence = tmp_path / "out/tx/tx.junction_evidence.tsv"
    with pytest.raises(GenomeEvidenceError, match="missing column.*contig"):
        write_genome_evidence([], tmp_path / "legacy.tsv", evidence, tmp_path / "out", "a")
    # an evidence table from before the stage said where the junction lies in the read
    header, *lines = evidence.read_text().splitlines()
    keep = [i for i, name in enumerate(header.split("\t")) if not name.startswith("read_base_")]
    old = ["\t".join(line.split("\t")[i] for i in keep) for line in (header, *lines)]
    (tmp_path / "old.tsv").write_text("\n".join(old) + "\n")
    with pytest.raises(GenomeEvidenceError, match="read_base_before"):
        write_genome_evidence(
            [], tmp_path / "junctions.tsv", tmp_path / "old.tsv", tmp_path / "out", "b"
        )
    # a junction of the evidence that the table does not have
    (tmp_path / "other.tsv").write_text(JUNCTIONS.replace("\tt\t1\t", "\tt\t2\t"))
    with pytest.raises(GenomeEvidenceError, match="t junction 1 is not in"):
        write_genome_evidence([], tmp_path / "other.tsv", evidence, tmp_path / "out", "c")
    for options in ({"probe": -1}, {"slack": -1}, {"min_support": 0}):
        with pytest.raises(GenomeEvidenceError):
            write_genome_evidence(
                [], tmp_path / "junctions.tsv", evidence, tmp_path / "out", "d", **options
            )
    with pytest.raises(GenomeEvidenceError, match="expected at least 11"):
        write_genome_evidence(
            ["copy\t0\tchr2\n"], tmp_path / "junctions.tsv", evidence, tmp_path / "out", "e"
        )
    # nothing was written by any of them
    assert sorted(path.name for path in (tmp_path / "out").iterdir()) == ["tx"]


def test_an_evidence_table_without_rows_is_not_an_error(tmp_path):
    table = tmp_path / "junctions.tsv"
    table.write_text(JUNCTIONS)
    write_junction_evidence([record("far", 0, "t", 120, "80M")], table, tmp_path / "out", "tx")
    evidence = tmp_path / "out/tx/tx.junction_evidence.tsv"
    summary = write_genome_evidence(
        GENOME_RECORDS["copy"], table, evidence, tmp_path / "out", "genome"
    )
    assert (summary.evidence_rows, summary.junctions_with_support_before) == (0, 0)
    assert summary.genome_records_of_other_reads == 1


def test_the_command_line(tmp_path, capsys):
    table = tmp_path / "junctions.tsv"
    table.write_text(JUNCTIONS)
    names = ["copy", "parent"]
    (tmp_path / "tx.sam").write_text("".join(line for n in names for line in TRANSCRIPT_RECORDS[n]))
    (tmp_path / "genome.sam").write_text("".join(line for n in names for line in GENOME_RECORDS[n]))
    out = str(tmp_path / "out")
    assert (
        cli.main(
            ["junction-evidence", "-j", str(table), "-s", str(tmp_path / "tx.sam"), "-o", out]
            + ["--prefix", "tx", "--min-support", "2"]
        )
        == 0
    )
    arguments = ["genome-evidence", "-j", str(table), "-o", out, "--min-support", "2"]
    arguments += ["-e", str(tmp_path / "out/tx/tx.junction_evidence.tsv")]
    arguments += ["-s", str(tmp_path / "genome.sam")]
    capsys.readouterr()
    assert cli.main([*arguments, "--prefix", "genome"]) == 0
    said = capsys.readouterr().err
    assert "1 pairs of a molecule and a junction hold the intron" in said
    assert "at least 2 supporting molecules: 0, of 1 before. 0 of them meet it with" in said
    # a directory that holds results is not written into again
    assert cli.main([*arguments, "--prefix", "genome"]) == 2
    assert "already exists" in capsys.readouterr().err
    assert cli.main([*arguments, "--prefix", "wide", "--probe", "5000"]) == 0
    assert "of 1 before" in capsys.readouterr().err
    with open(tmp_path / "out/wide/wide.genome_support.tsv", newline="") as handle:
        (junction,) = csv.DictReader(handle, delimiter="\t")
    assert (junction["not_aligned"], junction["supporting_molecules"]) == ("2", "2")
    assert (junction["meets_min_support"], junction["resolved_meets_min_support"]) == ("yes", "no")
    assert junction["met_min_support_before"] == "yes"


# ---- the reads behind the defect


def test_the_saved_parent_reads_hold_the_intron(tmp_path):
    """The 23 reads of the gene that support a junction of tx017 (see the README there).

    The evidence stage counts all 23, as the legacy script does. Their genome
    alignments show that each of them runs straight on through the intron, and none
    is left.
    """
    table = ARTIFACT_DATA / "junctions.genome.tsv"
    lines = (ARTIFACT_DATA / "alignments.sam").read_text().splitlines(keepends=True)
    before = write_junction_evidence(lines, table, tmp_path / "out", "tx")
    assert before.junctions_meeting_min_support == 1 and before.supporting_molecules == 23
    genome = (ARTIFACT_DATA / "genome.sam").read_text().splitlines(keepends=True)
    evidence = tmp_path / "out/tx/tx.junction_evidence.tsv"
    summary = write_genome_evidence(genome, table, evidence, tmp_path / "out", "genome")
    assert summary.molecules == summary.molecules_with_a_genome_record == 23
    assert summary.molecule_junctions_by_category == {
        "elsewhere": 0,
        "parent_without_intron": 0,
        "unclear": 0,
        "not_aligned": 0,
        "parent_with_intron": 23,
    }
    assert summary.junctions_meeting_min_support_before == 1
    assert summary.junctions_meeting_min_support == 0
    with open(tmp_path / "out/genome/genome.genome_support.tsv", newline="") as handle:
        (junction,) = csv.DictReader(handle, delimiter="\t")
    assert (junction["transcript_id"], junction["junction_position"]) == ("tx017", "819")
    assert (junction["molecules"], junction["supporting_molecules"]) == ("23", "0")


HAND_READS = Path(__file__).parent / "data/run003_hand_reads"
CHOSEN = Path(__file__).resolve().parents[1] / "docs/dev/run-reports/003/hand-reads/chosen.json"


def test_the_twenty_real_reads_that_run_003_looked_at_by_hand(tmp_path):
    """Real reads of a fly, with the alignments of run 001 (see the README there).

    Run 003 found, read by read, that the ten reads at ``parent_only`` junctions hold
    the intron at the parent gene and that the ten at ``distant`` junctions align
    somewhere else. The stage says the same of all twenty.
    """
    chosen = json.loads(CHOSEN.read_text())
    assert len(chosen) == 20
    header = "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
    lines = {header + "intron_start\tintron_end\tintron_length": None}
    for read in chosen:
        values = [read[name] for name in ("gene_id", "transcript_id", "junction_index")]
        values += [read["junction_position"], read["contig"], "."]
        values += [read["intron_start"], read["intron_end"]]
        values += [read["intron_end"] - read["intron_start"] + 1]
        lines["\t".join(map(str, values))] = None
    table = tmp_path / "junctions.tsv"
    table.write_text("\n".join(lines) + "\n")
    transcript = (HAND_READS / "transcript.sam").read_text().splitlines(keepends=True)
    before = write_junction_evidence(transcript, table, tmp_path / "out", "tx")
    assert (before.evidence_rows, before.supporting_molecules) == (20, 20)
    genome = (HAND_READS / "genome.sam").read_text().splitlines(keepends=True)
    evidence = tmp_path / "out/tx/tx.junction_evidence.tsv"
    summary = write_genome_evidence(genome, table, evidence, tmp_path / "out", "genome")
    assert (summary.genome_records, summary.genome_records_secondary) == (26, 5)
    assert summary.genome_records_used == 21 and summary.genome_records_of_another_length == 0
    with open(tmp_path / "out/genome/genome.genome_evidence.tsv", newline="") as handle:
        category = {row["read_name"]: row for row in csv.DictReader(handle, delimiter="\t")}
    for read in chosen:
        row = category[read["read_name"]]
        if read["set"].startswith("parent_only"):
            assert read["junction_majority_class"] == "intron_present"
            assert row["category"] == "parent_with_intron", read["read_name"]
            # the two read bases lie on either side of an end of the intron
            places = sorted(
                int(row[name].split(":")[1]) for name in ("genome_before", "genome_after")
            )
            ends = (read["intron_start"], read["intron_end"])
            assert any(places[0] <= end <= places[1] for end in ends), read["read_name"]
        else:
            assert read["set"] == "distant"
            assert row["category"] == "elsewhere", read["read_name"]
        assert abs(int(row["extra"])) <= 2
    assert summary.molecule_junctions_by_category["parent_with_intron"] == 10
    assert summary.molecule_junctions_by_category["elsewhere"] == 10
