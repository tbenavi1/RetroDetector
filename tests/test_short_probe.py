"""The genome stage at a short probe.

The dev code review of 11 December 2026 found that one intron base between the probes
left a read out. With a probe of 10 and a slack of 10, which is what the rule for Tan
et al. proposes, the number of intron bases that a record had to hold between the two
probe bases fell to one for an intron of 50 bases or more, and for one record the
check of what the record covers had no part in leaving a read out.

Since then the minimum is measured against what the read can show (the reach, or all
of a shorter intron), a reach below five bases shows nothing, and one record must cover
the read between the two bases, all but the slack, before it leaves a read out. The
first cases below are those of the review, and the last ones those of its second round.
"""

import csv

import pytest

from retrodetector.genome_evidence import (
    LEAST_REACH,
    PROBE_STEPS,
    Found,
    intron_bases_needed,
    one_record,
    two_records,
    write_genome_evidence,
)
from retrodetector.junction_evidence import write_junction_evidence

# a junction after base 60 of the transcript, with the intron at chr1:101-200
JUNCTIONS = (
    "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
    "intron_start\tintron_end\tintron_length\tleft_exon_length\tright_exon_length\n"
    "g\tt\t1\t60\tchr1\t+\t101\t200\t100\t60\t60\n"
)


def record(name: str, reference: str, position: int, cigar: str) -> str:
    return f"{name}\t0\t{reference}\t{position}\t60\t{cigar}\t*\t0\t0\t*\t*\n"


def category(tmp_path, cigar, position, probe=10, probes=("50", "71"), on="chr1") -> dict:
    """Ten reads of 76 bases across the junction, with this genome record each."""
    tmp_path.mkdir(exist_ok=True)
    table = tmp_path / "junctions.tsv"
    table.write_text(JUNCTIONS)
    names = [f"r{number}" for number in range(10)]
    write_junction_evidence([record(name, "t", 1, "76M") for name in names], table, tmp_path, "tx")
    evidence = tmp_path / "tx/tx.junction_evidence.tsv"
    genome = [record(name, on, position, cigar) for name in names]
    summary = write_genome_evidence(genome, table, evidence, tmp_path, "g", probe=probe)
    with open(tmp_path / "g/g.genome_evidence.tsv", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if probes is not None:
        assert (rows[0]["probe_before"], rows[0]["probe_after"]) == probes
    (found,) = {row["category"] for row in rows}
    return {"category": found, "aligned": rows[0]["intron_aligned"], "called": summary}


def test_eleven_intron_bases_between_the_probes_leave_the_read_out(tmp_path):
    found = category(tmp_path, "76M", 41)
    assert (found["category"], found["aligned"]) == ("parent_with_intron", "11")
    assert found["called"].junctions_meeting_min_support == 0


def test_one_intron_base_between_the_probes_does_not_leave_the_read_out(tmp_path):
    found = category(tmp_path, "76M", 31)
    assert found["aligned"] == "1"
    # the review agent, 11 December 2026: both cases should be unclear
    assert found["category"] == "unclear"


def test_an_insertion_of_twenty_bases_at_the_junction_is_unclear(tmp_path):
    # the junction of the read lies inside the insertion. The documentation of the
    # stage calls this unclear.
    found = category(tmp_path, "50M20I6M", 51)
    assert found["aligned"] == "1"
    assert found["category"] == "unclear"


@pytest.mark.parametrize(
    ("intron", "reach", "needed"),
    [
        # the review's candidate: 8 at a reach of 10, and 40 at a reach of 50
        (100, 10, 8),
        (100, 50, 40),
        (100, 5, 4),
        (100, 8, 7),
        # all of a shorter intron, less a fifth of it
        (30, 50, 24),
        (12, 50, 10),
        (12, 10, 8),
        # as before the change wherever the reach is 50 or more
        (500, 53, 43),
        (60, 50, 40),
    ],
)
def test_the_intron_bases_that_a_read_must_show(intron, reach, needed):
    assert intron_bases_needed(intron, reach, 10) == needed


def test_a_reach_below_five_shows_nothing():
    """The review agent, 11 December 2026: an actual reach of at least five before a
    read is said to hold an intron. A shorter intron is asked for by its own length
    once the reach is there."""
    assert LEAST_REACH == 5
    for reach in range(LEAST_REACH):
        assert intron_bases_needed(100, reach, 10) is None, reach
        assert intron_bases_needed(12, reach, 10) is None, reach
    assert intron_bases_needed(100, LEAST_REACH, 10) == 4
    assert intron_bases_needed(3, 5, 0) == 3
    assert intron_bases_needed(0, 10, 10) is None
    # no probe of 0 or 1 reaches the floor by the further distances, and 2 does
    assert max(PROBE_STEPS) == 3
    assert [probe for probe in range(6) if probe + max(PROBE_STEPS) >= LEAST_REACH] == [2, 3, 4, 5]


INTRON = ("chr1", 101, 200, 10)


def a_record(before, after, aligned=0, skipped=0, covered=None, pair=(50, 71), reverse=False):
    low, high = sorted(pair)
    return Found(
        1,
        "chr1",
        reverse,
        before,
        after,
        ((101, 100 + aligned),) if aligned else (),
        ((101, 100 + skipped),) if skipped else (),
        covered if covered is not None else ((low, high),),
        ((low, min(before, after)), (high, max(before, after))),
    )


@pytest.mark.parametrize("reverse", [False, True])
def test_one_record_at_each_probe(reverse):
    """A read of the gene that runs from the exon into the intron, and a read with the
    junction's read bases beside each other in the genome, at probes of 0, 5, 10, and
    50, on either strand."""
    for reach in (5, 10, 50):
        pair = (100 - reach, 101 + reach)
        if reverse:
            pair = pair[::-1]
        apart = 2 * reach + 1
        # the read holds the intron: straight on, with the far base `reach` bases in
        held = a_record(100 - reach, 100 + reach + 1, aligned=reach + 1, pair=pair, reverse=reverse)
        assert one_record(pair, reach, held, *INTRON)[0] == "parent_with_intron", reach
        # one base of the intron, and the rest of the stretch in the exon before it
        one = a_record(100 - apart + 1, 101, aligned=1, pair=pair, reverse=reverse)
        assert one_record(pair, reach, one, *INTRON)[0] == "unclear", reach
        # one base fewer than is needed, and exactly what is needed
        needed = intron_bases_needed(100, reach, 10)
        short = a_record(100 - apart + needed - 1, 100 + needed - 1, aligned=needed - 1, pair=pair)
        assert one_record(pair, reach, short, *INTRON)[0] == "unclear", reach
        enough = a_record(100 - apart + needed, 100 + needed, aligned=needed, pair=pair)
        assert one_record(pair, reach, enough, *INTRON)[0] == "parent_with_intron", reach
        # a copy elsewhere is elsewhere at every reach
        copy = Found(1, "chr2", reverse, 5000, 5000 + apart, (), (), (tuple(sorted(pair)),), None)
        assert one_record(pair, reach, copy, *INTRON)[0] == "elsewhere", reach
        # the intron skipped at the gene: the read lacks it there
        without = a_record(100 - reach, 201 + reach, skipped=100, pair=pair, reverse=reverse)
        assert one_record(pair, reach, without, *INTRON)[0] == "parent_without_intron", reach
    # at the junction itself nothing shows that the read holds the intron
    at_it = a_record(100, 101, aligned=1, pair=(100, 101))
    assert one_record((100, 101), 0, at_it, *INTRON)[0] == "unclear"
    # nor does a reach of 1 to 4, with every base of it aligned in the intron
    for reach in range(1, LEAST_REACH):
        pair = (100 - reach, 101 + reach)
        near = a_record(100 - reach, 100 + reach + 1, aligned=reach + 1, pair=pair)
        assert one_record(pair, reach, near, *INTRON)[0] == "unclear", reach


def test_one_record_must_cover_the_read_between_the_two_bases():
    pair = (50, 71)
    # eleven intron bases aligned, and the read between the two bases covered
    whole = a_record(90, 111, aligned=11)
    assert one_record(pair, 10, whole, *INTRON)[0] == "parent_with_intron"
    # the same with ten of the 22 read bases inserted: within the slack
    most = a_record(90, 111, aligned=11, covered=((50, 55), (66, 71)))
    assert one_record(pair, 10, most, *INTRON)[0] == "parent_with_intron"
    # and with eleven inserted: more than the slack
    less = a_record(90, 111, aligned=11, covered=((50, 55), (67, 71)))
    assert one_record(pair, 10, less, *INTRON)[0] == "unclear"


def test_two_records_at_a_short_probe():
    """Two records that meet at the junction of the read, at a probe of 10."""
    pair = (50, 71)

    def halves(before, after, aligned):
        first = Found(
            1, "chr1", False, before, None, (), (), ((50, 60),), ((50, before), (60, before + 10))
        )
        intron = ((101, 100 + aligned),) if aligned else ()
        second = Found(
            2, "chr1", False, None, after, intron, (), ((61, 71),), ((61, after - 10), (71, after))
        )
        return first, second

    # straight on into the intron: eleven bases of it
    assert two_records(pair, 10, *halves(90, 111, 11), *INTRON)[0] == "parent_with_intron"
    # one base of the intron
    assert two_records(pair, 10, *halves(80, 101, 1), *INTRON)[0] == "unclear"
    # seven is one fewer than is needed, and eight is enough
    assert two_records(pair, 10, *halves(86, 107, 7), *INTRON)[0] == "unclear"
    assert two_records(pair, 10, *halves(87, 108, 8), *INTRON)[0] == "parent_with_intron"
    # at the junction itself nothing shows it
    first = Found(1, "chr1", False, 100, None, (), (), ((100, 100),), ((100, 100), (100, 100)))
    second = Found(
        2, "chr1", False, None, 101, ((101, 101),), (), ((101, 101),), ((101, 101), (101, 101))
    )
    assert two_records((100, 101), 0, first, second, *INTRON)[0] == "unclear"
    # nor at a reach of 1 to 4, straight on into the intron
    for reach in range(1, LEAST_REACH):
        near = (60 - reach, 61 + reach)
        first = Found(
            1,
            "chr1",
            False,
            100 - reach,
            None,
            (),
            (),
            ((near[0], 60),),
            ((near[0], 100 - reach), (60, 100)),
        )
        second = Found(
            2,
            "chr1",
            False,
            None,
            101 + reach,
            ((101, 101 + reach),),
            (),
            ((61, near[1]),),
            ((61, 101), (near[1], 101 + reach)),
        )
        assert two_records(near, reach, first, second, *INTRON)[0] == "unclear", reach
    straight = (55, 66)
    first = Found(1, "chr1", False, 95, None, (), (), ((55, 60),), ((55, 95), (60, 100)))
    second = Found(
        2, "chr1", False, None, 106, ((101, 106),), (), ((61, 66),), ((61, 101), (66, 106))
    )
    assert two_records(straight, 5, first, second, *INTRON)[0] == "parent_with_intron"


def test_reads_of_the_gene_and_of_a_copy_through_the_stage(tmp_path):
    """Ten reads of the gene that run 16 bases into the intron are left out at probes of
    5 and 10 and are unclear at 0. Ten reads of a copy elsewhere count at every probe."""
    for probe, expected in ((0, "unclear"), (5, "parent_with_intron"), (10, "parent_with_intron")):
        found = category(tmp_path / f"gene{probe}", "76M", 41, probe=probe, probes=None)
        assert found["category"] == expected, probe
        called = found["called"].junctions_meeting_min_support
        assert called == (0 if expected == "parent_with_intron" else 1)
        copy = category(tmp_path / f"copy{probe}", "76M", 5001, probe=probe, probes=None, on="chr2")
        assert copy["category"] == "elsewhere"
        assert copy["called"].junctions_meeting_min_support_on_resolved_molecules == 1


def test_a_probe_of_zero_leaves_no_read_out_also_when_it_goes_further(tmp_path):
    """The review agent's case, 11 December 2026. With the read base after the junction
    inserted, the stage goes one base further out on each side, to read bases 59 and
    62, and finds one base of the intron there. Until the floor that left the read out
    at a probe of 0, where the same read without the insertion was unclear."""
    straight = category(tmp_path / "straight", "76M", 41, probe=0, probes=("60", "61"))
    assert straight["category"] == "unclear"
    further = category(tmp_path / "further", "60M1I15M", 41, probe=0, probes=("59", "62"))
    assert (further["category"], further["aligned"]) == ("unclear", "1")
    assert further["called"].junctions_meeting_min_support == 1
    by_category = further["called"].rows_by_category
    assert (by_category["unclear"], by_category["parent_with_intron"]) == (10, 0)


def test_a_probe_below_five_can_still_reach_five(tmp_path):
    # at a probe of 4 the two read bases are found at 4, and nothing is shown
    at_four = category(tmp_path / "four", "76M", 41, probe=4, probes=("56", "65"))
    assert at_four["category"] == "unclear"
    # with read base 56 inserted they are found at 5, and five bases of the intron show it
    at_five = category(tmp_path / "five", "55M1I20M", 41, probe=4, probes=("55", "66"))
    assert (at_five["category"], at_five["aligned"]) == ("parent_with_intron", "5")
    # a probe of 1 is below the floor, also when the stage goes one base further
    at_one = category(tmp_path / "one", "76M", 41, probe=1, probes=("59", "62"))
    assert (at_one["category"], at_one["aligned"]) == ("unclear", "2")
    at_two = category(tmp_path / "two", "58M1I17M", 41, probe=1, probes=("58", "63"))
    assert (at_two["category"], at_two["aligned"]) == ("unclear", "2")


def test_an_insertion_that_holds_the_junction_does_not_by_itself_make_a_row_unclear(tmp_path):
    """The review agent's example, 11 December 2026. Both read bases at the junction lie
    in an insertion of ten read bases, eight bases of the intron are aligned between
    the two read bases, and ten read bases is the slack: the read holds the intron. One
    inserted base more, and it is unclear."""
    found = category(tmp_path / "ten", "55M10I11M", 48)
    assert (found["category"], found["aligned"]) == ("parent_with_intron", "8")
    # eleven inserted, with the record moved so that eight intron bases stay aligned
    more = category(tmp_path / "eleven", "52M11I13M", 49)
    assert (more["category"], more["aligned"]) == ("unclear", "8")


def test_the_floor_leaves_the_two_resolved_categories_alone(tmp_path):
    """The review agent, 11 December 2026: no floor for ``elsewhere`` and
    ``parent_without_intron``. Its four records, as the stage decides them."""
    # four read bases inserted before the junction: at a probe of 1 the stage goes on to
    # read bases 58 and 63, which lie beside each other in the exon. Elsewhere says
    # where the stretch between the two read bases lies, and that can be the exon of
    # the gene itself. At 5 and 10 the far base is in the intron, and the row is unclear.
    near = category(tmp_path / "near", "58M4I14M", 41, probe=1, probes=("58", "63"))
    assert near["category"] == "elsewhere"
    for probe in (5, 10):
        further = category(tmp_path / f"further{probe}", "58M4I14M", 41, probe=probe, probes=None)
        assert further["category"] == "unclear", probe
    # a record that skips the whole intron lacks it at any distance
    skipped = category(tmp_path / "skipped", "60M100D16M", 41, probe=1, probes=("59", "62"))
    assert skipped["category"] == "parent_without_intron"
    # another contig says where the stretch lies at any distance
    away = category(tmp_path / "away", "76M", 41, probe=1, probes=("59", "62"), on="chr2")
    assert away["category"] == "elsewhere"
    # both read bases in the exon at a probe of 10, while the record runs on five bases
    # into the intron: the stretch is elsewhere, and no floor decides that
    same_exon = category(tmp_path / "same_exon", "76M", 30)
    assert (same_exon["category"], same_exon["aligned"]) == ("elsewhere", "0")
