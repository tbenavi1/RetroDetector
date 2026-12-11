"""The genome stage at a short probe.

The dev code review of 11 December 2026 found that one intron base between the probes
left a read out. With a probe of 10 and a slack of 10, which is what the rule for Tan
et al. proposes, the number of intron bases that a record had to hold between the two
probe bases fell to one for an intron of 50 bases or more, and for one record the
check of what the record covers had no part in leaving a read out.

Since then the minimum is measured against what the read can show (the reach, or all
of a shorter intron), a reach of zero shows nothing, and one record must cover the read
between the two bases, all but the slack, before it leaves a read out. The first cases
below are those of the review.
"""

import csv

import pytest

from retrodetector.genome_evidence import (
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
        (100, 4, 4),
        (100, 1, 1),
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


def test_a_reach_of_zero_shows_nothing():
    assert intron_bases_needed(100, 0, 10) is None
    assert intron_bases_needed(0, 10, 10) is None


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
