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
covers at least 10 transcript bases on each side of the place where the two exons are
joined without their intron, on the haplotype the pair came from.

Measured with bwa 0.7.17-r1188 and samtools 1.16.1, the versions the workflow pins, on
seeds 11 to 15 at 30x. bwa 0.7.19-r1273 gave the same counts:

* With the parent filter, as the workflow runs: none of the 74 junctions of copies
  absent from the reference is called, and none of their 1,576 truly spanning pairs is
  reported. All 63 junctions of copies present in the reference are called, with 2,334
  of 2,347 pairs. Three pairs are reported that do not span, and no junction is called
  wrongly.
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

import pytest
from conftest import READ_SUPPORT, STRONG_GENOME_TLEN, STRONG_SUPPORT

SEED = 11
CLIPPED_MATE_SEED = 13  # the intron deletion lies next to a short intron
IN_REFERENCE = ("ref_full_forward", "ref_full_reverse")
ABSENT_FROM_REFERENCE = (
    "nonref_hom_full",
    "nonref_het_full",
    "nonref_het_5prime_truncated",
    "nonref_het_3prime_truncated",
    "nonref_het_near_parent",
)


def junctions_of(run, label: str) -> list[tuple[str, int]]:
    event = run.events[label]
    return [(event.transcript_id, junction.index) for junction in event.retained_junctions]


def truly_spanning(run, where: tuple[str, int], origin: str | None = None) -> set[str]:
    """Pairs whose fragment covers the junction on both sides, from one origin or any."""
    origins = run.spanning.get(where, {})
    if origin is not None:
        return origins.get(origin, set())
    return set().union(*origins.values())


def pair_name(reported_name: str) -> str:
    """The script reports an alternative alignment as ``<read name>_<transcript>``."""
    return reported_name.split("_")[0]


def supporting(run, where: tuple[str, int]) -> set[str]:
    return {pair_name(name) for name in run.reported.get(where, {})}


def is_strong(kinds: set[tuple[str, str]]) -> bool:
    return any(
        kind == "overlapping" or int(genome_tlen) >= STRONG_GENOME_TLEN
        for kind, genome_tlen in kinds
    )


def strong(run, where: tuple[str, int]) -> set[str]:
    return {name for name, kinds in run.reported.get(where, {}).items() if is_strong(kinds)}


def called(run, where: tuple[str, int]) -> bool:
    """The rule of the summary script, for one junction."""
    names = run.reported.get(where, {})
    return len(names) >= READ_SUPPORT and len(strong(run, where)) >= STRONG_SUPPORT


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
def test_the_parent_filter_removes_every_pair_of_a_copy_absent_from_the_reference(
    short_read_run, label
):
    """The reference has no copy, so the pairs of the copy map to the parent's exons.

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
    "the parent's span, and the pairs of a copy that the reference lacks all map there.",
)
def test_a_copy_absent_from_the_reference_is_called(short_read_run):
    run = short_read_run(SEED)
    assert all(called(run, where) for where in junctions_of(run, "nonref_hom_full"))


def test_a_copy_absent_from_the_reference_is_seen_when_the_reference_has_another(short_read_run):
    """Its pairs map to the copy the reference does have, which lies outside the gene."""
    run = short_read_run(SEED)
    extra = run.events["two_copies_nonref"]
    (where,) = junctions_of(run, "two_copies_nonref")
    from_extra = truly_spanning(run, where, extra.event_id)
    assert len(from_extra) >= READ_SUPPORT
    assert len(from_extra & supporting(run, where)) >= 0.9 * len(from_extra)
    assert called(run, where)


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
