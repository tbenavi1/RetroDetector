"""The genome stage at a short probe: one intron base between the probes leaves a read
out. Found by the dev code review of 11 December 2026, and not fixed yet.

With a probe of 10 and a slack of 10, which is what the rule for Tan et al. proposes,
the number of intron bases that a record must hold between the two probe bases falls
to one for an intron of 50 bases or more, and for one record the check of what the
record covers no longer has a part in leaving a read out. The two cases below that
are marked as expected failures are what must change. Both should become ``unclear``
(review agent, 11 December 2026). What the change costs on reads of known origin is to
be measured before a cutoff is chosen. The candidate to measure, from the same review:
with the reach r as the smaller of the intron length and the distance between the
probes that were found, at least r - min(slack, r // 5) aligned intron bases for a
reach above zero (8 at a reach of 10, and 40 at a reach of 50), and a rule of its own
for zero.
"""

import csv

import pytest

from retrodetector.genome_evidence import write_genome_evidence
from retrodetector.junction_evidence import write_junction_evidence

# a junction after base 60 of the transcript, with the intron at chr1:101-200
JUNCTIONS = (
    "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
    "intron_start\tintron_end\tintron_length\tleft_exon_length\tright_exon_length\n"
    "g\tt\t1\t60\tchr1\t+\t101\t200\t100\t60\t60\n"
)


def record(name: str, reference: str, position: int, cigar: str) -> str:
    return f"{name}\t0\t{reference}\t{position}\t60\t{cigar}\t*\t0\t0\t*\t*\n"


def category(tmp_path, cigar: str, position: int, probe: int = 10) -> dict[str, str]:
    """Ten reads of 76 bases across the junction, with this genome record each."""
    table = tmp_path / "junctions.tsv"
    table.write_text(JUNCTIONS)
    names = [f"r{number}" for number in range(10)]
    write_junction_evidence([record(name, "t", 1, "76M") for name in names], table, tmp_path, "tx")
    evidence = tmp_path / "tx/tx.junction_evidence.tsv"
    genome = [record(name, "chr1", position, cigar) for name in names]
    summary = write_genome_evidence(genome, table, evidence, tmp_path, "g", probe=probe)
    with open(tmp_path / "g/g.genome_evidence.tsv", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert (rows[0]["probe_before"], rows[0]["probe_after"]) == ("50", "71")
    (found,) = {row["category"] for row in rows}
    return {"category": found, "aligned": rows[0]["intron_aligned"], "called": summary}


def test_eleven_intron_bases_between_the_probes_leave_the_read_out(tmp_path):
    found = category(tmp_path, "76M", 41)
    assert (found["category"], found["aligned"]) == ("parent_with_intron", "11")
    assert found["called"].junctions_meeting_min_support == 0


@pytest.mark.xfail(strict=True, reason="one intron base between the probes leaves a read out")
def test_one_intron_base_between_the_probes_does_not_leave_the_read_out(tmp_path):
    found = category(tmp_path, "76M", 31)
    assert found["aligned"] == "1"
    # the review agent, 11 December 2026: both cases should be unclear
    assert found["category"] == "unclear"


@pytest.mark.xfail(strict=True, reason="one intron base between the probes leaves a read out")
def test_an_insertion_of_twenty_bases_at_the_junction_is_unclear(tmp_path):
    # the junction of the read lies inside the insertion. The documentation of the
    # stage calls this unclear.
    found = category(tmp_path, "50M20I6M", 51)
    assert found["aligned"] == "1"
    assert found["category"] == "unclear"
