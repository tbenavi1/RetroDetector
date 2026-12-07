"""The short-read junction stage, measured against simulated truth.

Read pairs are simulated from a genome with known retrocopies and taken through the
workflow's short-read stage as the workflow runs it: bwa mem to the spliced transcripts
and to the genome, the table of reads that map to each parent gene, the junction
script, and the summary script, all with the default thresholds. These tests record
what that stage gets right and where it fails, so that later changes can be measured.

How the stage works, in the words used below:

* A pair supports a junction as *overlapping* when one mate's alignment covers 10
  transcript bases on each side of it. It supports it as *non-overlapping* when the
  mates map as a proper pair 215 to 485 bases apart on the transcript and the junction
  lies between them.
* A non-overlapping pair is *strong* when the script expects the mates to be at least
  1,000 bases apart on the genome, which it works out by adding the introns of every
  junction the pair spans. An overlapping pair is always strong.
* A junction is *called* when at least ``READ_SUPPORT`` pairs support it and at least
  one of them is strong.
* The *parent filter* drops every read whose name has any genome alignment inside the
  span of the transcript's gene, before any of the above.

Truth is per pair and per junction. A pair truly spans a junction when its fragment
holds at least 10 transcript bases of a copy on each side of the place where the two
exons are joined without their intron, on the haplotype the pair came from. Bases of the
fragment outside the copy do not count.

The tests rerun seeds 11 and 13. The numbers for seeds 11 to 15 at 30x are in
``docs/dev/benchmarks/short_read_simulation/``, written by the script next to that
directory with bwa 0.7.17-r1188 and samtools 1.16.1, the versions the workflow pins.
bwa 0.7.19-r1273 gave the same counts. In short:

* With the parent filter, as the workflow runs: for parents with no copy in the
  reference, none of the 74 junctions of copies absent from the reference is called,
  and none of their 1,576 truly spanning pairs is reported. All 43 junctions of copies
  in the reference are called. So are the 20 junctions of parents that have one copy in
  the reference and a second copy absent from it, with 296 of the 304 pairs of the
  absent copy reported. Three pairs are reported that do not span, and no junction is
  called wrongly.
* Without it: 72 of the 74 are called, with 1,567 of the 1,576 pairs. 349 pairs are
  reported that do not span, all for junctions with an intron of 67 to 213 bases. 348
  of them are parent pairs with that intron inside the fragment, and 1 is such a pair
  from the intron-bearing duplication. In 344 bwa clipped a mate within 4 bases of the
  junction. 343 are not strong. The other 6 get one junction called wrongly, in the way
  the last test here describes.

The simulated genome is random sequence. It has no repeats and no gene families, so
these numbers say nothing about what the filter removes in a real genome.
"""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest
from short_read_stage import (
    ABSENT_FROM_REFERENCE,
    IN_REFERENCE,
    JUNCTION_COLUMNS,
    READ_SUPPORT,
    called,
    is_strong,
    junction_tally,
    junctions_of,
    not_spanning_tally,
    pair_name,
    spanning_pairs,
    strong,
    supporting,
    truly_spanning,
)

from retrodetector.simulate import JunctionSite

SEED = 11
CLIPPED_MATE_SEED = 13  # the intron deletion lies next to a short intron
PUBLISHED = Path(__file__).resolve().parents[1] / "docs/dev/benchmarks/short_read_simulation"


def published_rows(name: str) -> list[dict[str, str]]:
    lines = [
        line for line in (PUBLISHED / name).read_text().splitlines() if not line.startswith("#")
    ]
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]


@pytest.mark.parametrize(
    ("left", "right", "spans"),
    [
        # a copy that starts five bases before the junction: the fragment reaches 25 bases
        # past the start of the copy, into the genome around it
        ((100, 104), (105, 140), False),
        ((95, 104), (105, 140), True),
        # the same in a copy that lies reversed on the genome
        ((141, 145), (105, 140), False),
        ((141, 150), (105, 140), True),
    ],
)
def test_bases_outside_the_copy_do_not_count_toward_spanning(left, right, spans):
    site = JunctionSite("event01", "tx001", 1, 1, "chr1", left, right)
    simulation = SimpleNamespace(junction_sites=(site,), transcripts=[])
    mate = SimpleNamespace(
        source="genome", haplotype=1, contig="chr1", fragment=(80, 170), junctions=()
    )
    _by_mate, by_fragment = spanning_pairs(simulation, {"pair": (mate, mate)})
    assert by_fragment == ({("tx001", 1): {"event01": {"pair"}}} if spans else {})


@pytest.mark.parametrize("seed", [SEED, CLIPPED_MATE_SEED])
@pytest.mark.parametrize("parent_filter", [True, False])
def test_the_published_tables_hold_these_runs(short_read_run, seed, parent_filter):
    """The tables in docs/dev/benchmarks are five seeds. Two of them are rerun here."""
    run = short_read_run(seed, parent_filter=parent_filter)
    setting = "yes" if parent_filter else "no"
    published = {
        row["group"]: {column: int(row[column]) for column in JUNCTION_COLUMNS}
        for row in published_rows("junctions.tsv")
        if (row["seed"], row["parent_filter"]) == (str(seed), setting)
    }
    measured = {
        group: {column: counts[column] for column in JUNCTION_COLUMNS}
        for group, counts in junction_tally(run).items()
    }
    assert measured == published
    published_pairs = {
        (row["strength"], row["intron_in_fragment"], row["clip"], int(row["intron_length"])): int(
            row["pairs"]
        )
        for row in published_rows("pairs_not_spanning.tsv")
        if (row["seed"], row["parent_filter"]) == (str(seed), setting)
    }
    assert dict(not_spanning_tally(run)) == published_pairs


def test_the_published_totals_are_the_sums_of_the_seeds():
    for name, keys in (
        ("junctions.tsv", ("parent_filter", "group")),
        ("pairs_not_spanning.tsv", ("parent_filter", "strength", "intron_in_fragment", "clip")),
    ):
        sums: dict = {}
        totals: dict = {}
        for row in published_rows(name):
            key = tuple(row[column] for column in keys)
            target = totals if row["seed"] == "total" else sums
            counts = target.setdefault(key, {})
            for column, value in row.items():
                if column not in ("seed", "intron_length", *keys):
                    counts[column] = counts.get(column, 0) + int(value)
        assert sums == totals and sums


@pytest.mark.parametrize("parent_filter", [True, False])
def test_the_summary_script_counts_the_junctions_this_file_calls(short_read_run, parent_filter):
    run = short_read_run(SEED, parent_filter=parent_filter)
    counted = {}
    for transcript in run.transcripts.values():
        passing = sum(
            called(run, (transcript.transcript_id, junction.index))
            for junction in transcript.junctions
        )
        if passing:
            counted[transcript.transcript_id] = passing
    assert counted == run.passing


@pytest.mark.parametrize("label", IN_REFERENCE)
def test_a_copy_in_the_reference_is_supported_by_the_pairs_that_span_it(short_read_run, label):
    run = short_read_run(SEED)
    for where in junctions_of(run, label):
        spanning = truly_spanning(run, where)
        assert supporting(run, where) <= spanning
        assert len(spanning - supporting(run, where)) <= 1
        assert called(run, where)


@pytest.mark.parametrize("label", ABSENT_FROM_REFERENCE)
def test_the_parent_filter_removes_every_pair_of_a_copy_when_the_reference_has_none(
    short_read_run, label
):
    """The reference has no copy of this parent, so the pairs map to the parent's exons.

    The filter goes by read name and by any alignment in the gene's span. It removes
    all of them, including the pairs that map there clipped at an exon end or with
    their mates in different exons, which is what a retrocopy looks like in short reads.
    """
    run = short_read_run(SEED)
    transcript_id = run.events[label].transcript_id
    for where in junctions_of(run, label):
        spanning = truly_spanning(run, where)
        assert len(spanning) >= READ_SUPPORT
        assert supporting(run, where) == set()
        assert spanning <= run.parent_reads[transcript_id]


@pytest.mark.xfail(
    strict=True,
    reason="The parent filter removes every pair whose name has any genome alignment in "
    "the parent's span. When the reference has no copy of the parent, the pairs of a copy "
    "all map there.",
)
def test_a_copy_absent_from_the_reference_is_called(short_read_run):
    run = short_read_run(SEED)
    assert all(called(run, where) for where in junctions_of(run, "nonref_hom_full"))


def test_a_copy_absent_from_the_reference_is_seen_when_the_reference_has_another(short_read_run):
    """Its pairs map to the copy the reference does have, which lies outside the gene.

    So "the filter removes every copy absent from the reference" holds only for parents
    with no copy in the reference. The call names the parent. It does not tell the two
    copies apart, and it would be made from the reference copy alone.
    """
    run = short_read_run(SEED)
    extra = run.events["two_copies_nonref"]
    (where,) = junctions_of(run, "two_copies_nonref")
    from_extra = truly_spanning(run, where, extra.event_id)
    assert len(from_extra) >= READ_SUPPORT
    assert len(from_extra & supporting(run, where)) >= 0.9 * len(from_extra)
    assert called(run, where)
    in_reference = truly_spanning(run, where, run.events["two_copies_ref"].event_id)
    assert len(in_reference & supporting(run, where)) >= READ_SUPPORT


@pytest.mark.parametrize("label", ABSENT_FROM_REFERENCE)
def test_without_the_parent_filter_the_pairs_of_those_copies_are_reported(short_read_run, label):
    run = short_read_run(SEED, parent_filter=False)
    for where in junctions_of(run, label):
        spanning = truly_spanning(run, where)
        assert len(spanning & supporting(run, where)) >= 0.9 * len(spanning)
        assert called(run, where)


def test_without_the_filter_the_copies_in_the_reference_are_still_called(short_read_run):
    run = short_read_run(SEED, parent_filter=False)
    for label in IN_REFERENCE:
        assert all(called(run, where) for where in junctions_of(run, label))


def test_without_the_filter_parent_pairs_support_junctions_across_short_introns(short_read_run):
    """A parent pair that holds a short intron is counted like a pair of a copy.

    On the transcript the mates lie closer together by the length of the intron, which
    still falls in the accepted range when the intron is short. One mate usually reads
    into the intron and is clipped there by bwa. The script goes by where the two
    alignments start and end, and reports non-overlapping support. Here it is never
    strong, because the distance expected on the genome is the ordinary fragment
    length. So these pairs add to a junction's count and cannot get a junction called
    on their own.
    """
    run = short_read_run(SEED, parent_filter=False)
    wrong = {}
    for where, names in run.reported.items():
        not_spanning = {name for name in names if pair_name(name) not in truly_spanning(run, where)}
        if not_spanning:
            wrong[where] = not_spanning
    assert wrong
    for (transcript_id, index), names in wrong.items():
        intron = run.transcripts[transcript_id].junctions[index - 1]
        assert intron.intron_end - intron.intron_start + 1 < 215
        for name in names:
            kinds = run.reported[(transcript_id, index)][name]
            assert {kind for kind, _ in kinds} == {"non-overlapping"}
            assert not is_strong(kinds)
    # with the filter, the same simulation has none of them
    filtered = short_read_run(SEED)
    assert all(supporting(filtered, where) <= truly_spanning(filtered, where) for where in wrong)
    # and no junction is called that no pair truly spans
    assert all(truly_spanning(run, where) for where in run.reported if called(run, where))


@pytest.mark.parametrize("parent_filter", [True, False])
def test_an_intron_bearing_duplication_is_not_called(short_read_run, parent_filter):
    run = short_read_run(SEED, parent_filter=parent_filter)
    duplicated = run.transcripts[run.events["control_dna_duplication"].transcript_id]
    assert not any(
        called(run, (duplicated.transcript_id, junction.index)) for junction in duplicated.junctions
    )


def test_an_intron_deleted_at_the_parent_is_hidden_by_the_filter_and_called_without_it(
    short_read_run,
):
    """The junction evidence is real, and it is not a retrocopy. Nothing here tells them apart."""
    (where,) = junctions_of(short_read_run(SEED), "control_intron_deletion")
    assert supporting(short_read_run(SEED), where) == set()
    unfiltered = short_read_run(SEED, parent_filter=False)
    assert truly_spanning(unfiltered, where) <= supporting(unfiltered, where)
    assert called(unfiltered, where)


def test_a_mate_clipped_at_a_junction_still_counts_as_a_pair_that_spans_it(short_read_run):
    """A pair is counted for a junction that one of its own mates shows to be intact.

    In this simulation an intron is deleted on one haplotype, and the next junction of
    the gene has an intron of 67 bases that every copy keeps. A pair from the haplotype
    with the deletion can have one mate across the deleted intron and the other mate
    across the short one. The second mate holds the short intron, so bwa clips it at
    the exon end. The script looks only at where the two alignments start and end,
    finds the short junction between them, and reports non-overlapping support.

    The pair is also counted as strong for the short junction. The expected distance on
    the genome adds the introns of every junction the pair spans, and here that includes
    the deleted intron of the junction next to it.

    The parent filter hides this, because these pairs map to the parent. A copy in the
    reference that keeps a short intron would show the same thing with the filter on.
    That case is not simulated.
    """
    run = short_read_run(CLIPPED_MATE_SEED, parent_filter=False)
    deletion = run.events["control_intron_deletion"]
    ((transcript_id, deleted),) = junctions_of(run, "control_intron_deletion")
    kept = (transcript_id, deleted - 1)
    intron = run.transcripts[transcript_id].junctions[kept[1] - 1]
    assert intron.intron_end - intron.intron_start + 1 == 67
    assert truly_spanning(run, kept) == set()
    assert called(run, kept)
    strong_pairs = {pair_name(name) for name in strong(run, kept)}
    assert strong_pairs
    # every strong pair has a mate across the deleted intron, which is where the
    # expected distance comes from
    across_the_deletion = run.mate_spanning[(transcript_id, deleted)][deletion.event_id]
    assert strong_pairs <= across_the_deletion
    assert all(
        kind == "non-overlapping"
        for name in strong(run, kept)
        for kind, _ in run.reported[kept][name]
    )
    assert supporting(short_read_run(CLIPPED_MATE_SEED), kept) == set()
