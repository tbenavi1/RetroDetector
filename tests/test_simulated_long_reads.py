"""The long-read junction stage, measured against simulated truth.

Reads are simulated from a genome with known retrocopies, aligned with minimap2, and
passed through the workflow's long-read junction script with its default thresholds
(10 bases of overhang, at most 10 inserted bases). These tests record what that stage
gets right and where it is fooled, so that later changes can be measured.
"""

from __future__ import annotations

import pytest

CLEAN_SEED = 11  # a simulation in which the defect below does not occur
ARTIFACT_SEED = 14  # one in which it does
RETROCOPIES = (
    "ref_full_forward",
    "ref_full_reverse",
    "nonref_hom_full",
    "nonref_het_full",
    "nonref_het_5prime_truncated",
    "nonref_het_3prime_truncated",
    "nonref_het_near_parent",
    "two_copies_ref",
    "two_copies_nonref",
)


def supporters(run, transcript_id: str, position: int, event_id: str | None = None) -> set[str]:
    names = run.support.get((transcript_id, position), set())
    if event_id is None:
        return names
    return {name for name in names if event_id in run.reads[name].events}


def reads_without_an_event_of_the_gene(run) -> dict[tuple[str, int], int]:
    """Junctions with supporting genomic reads that carry no event of that gene."""
    gene_events: dict[str, set[str]] = {}
    for event in run.simulation.events:
        gene_events.setdefault(event.transcript_id, set()).add(event.event_id)
    found = {}
    for (transcript_id, position), names in run.support.items():
        count = sum(
            not (set(run.reads[name].events) & gene_events.get(transcript_id, set()))
            for name in names
        )
        if count:
            found[(transcript_id, position)] = count
    return found


@pytest.mark.parametrize("label", RETROCOPIES)
def test_every_retained_junction_of_a_retrocopy_is_supported(long_read_run, label):
    """Reference-present or not, either strand, full or truncated, near the parent or far."""
    run = long_read_run(CLEAN_SEED)
    event = run.events[label]
    assert event.retained_junctions
    for junction in event.retained_junctions:
        carrying = supporters(run, event.transcript_id, junction.position, event.event_id)
        assert carrying, (label, junction)
        # a copy on both haplotypes is covered about twice as deeply as one on a single one
        if len(event.haplotypes) == 2:
            assert len(carrying) >= 5, (label, junction)


@pytest.mark.parametrize("label", ["nonref_het_5prime_truncated", "nonref_het_3prime_truncated"])
def test_junctions_outside_a_truncated_copy_are_not_supported(long_read_run, label):
    run = long_read_run(CLEAN_SEED)
    event = run.events[label]
    kept = {junction.position for junction in event.retained_junctions}
    lost = [j for j in run.transcripts[event.transcript_id].junctions if j.position not in kept]
    assert lost
    for junction in lost:
        assert supporters(run, event.transcript_id, junction.position) == set()


def test_parents_alone_give_no_support_in_a_clean_simulation(long_read_run):
    run = long_read_run(CLEAN_SEED)
    with_events = {event.transcript_id for event in run.simulation.events}
    assert len(run.transcripts) - len(with_events) >= 10
    assert {transcript_id for transcript_id, _ in run.support} <= with_events
    assert reads_without_an_event_of_the_gene(run) == {}


def test_two_copies_of_one_parent_both_contribute(long_read_run):
    run = long_read_run(CLEAN_SEED)
    reference_copy, other_copy = run.events["two_copies_ref"], run.events["two_copies_nonref"]
    assert reference_copy.transcript_id == other_copy.transcript_id
    for junction in reference_copy.retained_junctions:
        names = supporters(run, reference_copy.transcript_id, junction.position)
        from_reference = supporters(
            run, reference_copy.transcript_id, junction.position, reference_copy.event_id
        )
        from_other = supporters(
            run, other_copy.transcript_id, junction.position, other_copy.event_id
        )
        # the junction signal alone cannot tell how many copies there are, or where
        assert from_reference and from_other and names == from_reference | from_other


def test_an_intron_bearing_duplication_gives_no_support(long_read_run):
    run = long_read_run(CLEAN_SEED)
    event = run.events["control_dna_duplication"]
    assert sum(event.event_id in read.events for read in run.reads.values()) >= 5
    for junction in run.transcripts[event.transcript_id].junctions:
        assert supporters(run, event.transcript_id, junction.position) == set()


def test_an_intron_deleted_at_the_parent_looks_like_a_retrocopy_junction(long_read_run):
    """Known limit of the junction signal: it shows a missing intron, not where it is.

    One haplotype has lost one intron of the parent gene in place. Reads across it
    support that junction exactly as a retrocopy would. Telling the two apart needs the
    location of the reads in the genome, which is the job of the placement stage.
    """
    run = long_read_run(CLEAN_SEED)
    event = run.events["control_intron_deletion"]
    (deleted,) = event.retained_junctions
    assert len(supporters(run, event.transcript_id, deleted.position, event.event_id)) >= 3
    for junction in run.transcripts[event.transcript_id].junctions:
        if junction.position != deleted.position:
            assert supporters(run, event.transcript_id, junction.position) == set()


def test_spliced_contamination_gives_support_without_any_retrocopy(long_read_run):
    """Known limit: cDNA in a genomic library is spliced sequence, like a retrocopy.

    With 2% of reads coming from spliced transcripts, genes with no event gain junction
    support. Every such read comes from the contamination.
    """
    run = long_read_run(CLEAN_SEED, cdna_fraction=0.02)
    with_events = {event.transcript_id for event in run.simulation.events}
    falsely_supported = {t for t, _ in run.support if t not in with_events}
    assert len(falsely_supported) >= 5
    for (transcript_id, _position), names in run.support.items():
        if transcript_id in falsely_supported:
            assert {run.reads[name].source for name in names} == {"cdna"}


@pytest.mark.xfail(
    strict=True,
    reason="parent reads count when the aligner extends an exon a few bases past a junction",
)
def test_reads_from_the_parent_gene_do_not_support_its_junctions(long_read_run):
    """Known defect of the 10-base overhang rule, found with this harness.

    A read from the parent gene still contains the intron. minimap2 aligns the exon on
    one side of it and can extend that alignment about ten bases past the junction, with
    a small insertion or deletion, because the first bases of the intron happen to
    resemble the next exon. The alignment then covers 10 bases on both sides with fewer
    than 10 inserted bases, so it counts. Every parent read does the same, so the
    junction reaches any read-support threshold with no retrocopy present.

    With minimap2 2.31 it happens at two junctions of this simulation, one of them in a
    gene that has no event at all. The test is strict: it will fail once the rule is
    tightened (Phase 3 of docs/dev/PLAN.md), and the marker should then be removed.
    """
    run = long_read_run(ARTIFACT_SEED)
    assert reads_without_an_event_of_the_gene(run) == {}


def test_the_parent_read_artifact_is_as_described(long_read_run):
    """Pins down the defect above, so that a change in its size is noticed."""
    run = long_read_run(ARTIFACT_SEED)
    artifacts = reads_without_an_event_of_the_gene(run)
    with_events = {event.transcript_id for event in run.simulation.events}
    assert artifacts
    assert any(transcript_id not in with_events for transcript_id, _ in artifacts)
    # one junction collects more reads than the workflow's default threshold of 10
    assert max(artifacts.values()) > 10
    # each of these reads comes from the genome, at the parent gene itself
    for (transcript_id, position), _count in artifacts.items():
        transcript = run.transcripts[transcript_id]
        for name in run.support[(transcript_id, position)]:
            read = run.reads[name]
            if set(read.events):
                continue
            assert read.source == "genome" and read.contig == transcript.contig
