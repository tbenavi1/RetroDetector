"""Tests for the simulation harness: the simulated data must match its own truth."""

from __future__ import annotations

import gzip
import json
import random
from dataclasses import replace

import pytest

import retrodetector.simulate as simulate_module
from retrodetector.annotation import prepare_annotation
from retrodetector.cli import main
from retrodetector.simulate import (
    Scenario,
    SimulationError,
    build_simulation,
    reverse_complement,
    simulate_long_reads,
    simulate_short_reads,
    write_simulation,
)

SMALL = Scenario(seed=7, long_depth=6, short_depth=4)
LABELS = {
    "ref_full_forward",
    "ref_full_reverse",
    "nonref_hom_full",
    "nonref_het_full",
    "nonref_het_5prime_truncated",
    "nonref_het_3prime_truncated",
    "nonref_het_near_parent",
    "two_copies_ref",
    "two_copies_nonref",
    "control_dna_duplication",
    "control_intron_deletion",
}


@pytest.fixture(scope="module")
def simulation():
    return build_simulation(SMALL)


def by_label(simulation) -> dict:
    return {event.label: event for event in simulation.events}


def expected_insert(simulation, event) -> bytes:
    transcript = next(t for t in simulation.transcripts if t.transcript_id == event.transcript_id)
    if event.kind == "dna_duplication":
        return simulation.reference[transcript.contig][transcript.start - 1 : transcript.end]
    spliced = simulation.spliced(transcript)
    insert = spliced[event.transcript_start - 1 : event.transcript_end] + b"A" * event.poly_a
    return insert if event.orientation == "+" else reverse_complement(insert)


def test_the_panel_has_one_event_of_each_kind(simulation):
    events = by_label(simulation)
    assert set(events) == LABELS
    assert len({event.event_id for event in simulation.events}) == len(LABELS)
    assert events["two_copies_ref"].gene_id == events["two_copies_nonref"].gene_id
    parents = [event.gene_id for event in simulation.events]
    assert len(set(parents)) == len(LABELS) - 1  # every other event has its own parent
    assert events["nonref_het_near_parent"].distance_to_parent == SMALL.near_parent_distance
    assert {e.haplotypes for e in simulation.events if e.label.startswith("nonref_het")} == {
        (0,),
        (1,),
    }
    assert {label for label, event in events.items() if event.in_reference} == {
        "ref_full_forward",
        "ref_full_reverse",
        "two_copies_ref",
    }


def test_truncated_copies_keep_some_junctions_and_lose_others(simulation):
    events = by_label(simulation)
    transcripts = {t.transcript_id: t for t in simulation.transcripts}
    for label in ("nonref_het_5prime_truncated", "nonref_het_3prime_truncated"):
        event = events[label]
        all_junctions = [j.index for j in transcripts[event.transcript_id].junctions]
        kept = [j.index for j in event.retained_junctions]
        assert 0 < len(kept) < len(all_junctions)
        assert all(j.left_flank >= 20 and j.right_flank >= 20 for j in event.retained_junctions)
        if "5prime" in label:
            assert kept == all_junctions[-len(kept) :] and event.poly_a == SMALL.poly_a
        else:
            assert kept == all_junctions[: len(kept)] and event.poly_a == 0
    full = events["nonref_hom_full"]
    assert [j.index for j in full.retained_junctions] == [
        j.index for j in transcripts[full.transcript_id].junctions
    ]


def test_the_reference_and_annotation_agree(simulation, tmp_path):
    """Every simulated intron has standard ends, so the annotation matches the genome."""
    write_simulation(SMALL, tmp_path / "sim")
    summary = prepare_annotation(
        tmp_path / "sim/reference.fa", tmp_path / "sim/annotation.gtf", tmp_path / "ref"
    )
    assert summary.transcripts == summary.multi_exon_transcripts == SMALL.genes
    assert summary.skipped == {}
    assert summary.splice_sites["GT-AG"] == summary.distinct_introns == summary.junctions


def test_every_copy_is_where_the_truth_says(simulation):
    tsd = SMALL.target_site_duplication
    for event in simulation.events:
        if event.kind == "intron_deletion":
            continue
        insert = expected_insert(simulation, event)
        assert event.length == len(insert)
        assert set(event.haplotype_intervals) == set(event.haplotypes)
        for haplotype, (start, end) in event.haplotype_intervals.items():
            sequence = simulation.haplotypes[haplotype][event.contig]
            assert sequence[start - 1 : end] == insert, event.label
            # the bases before the copy are repeated after it
            assert sequence[end : end + tsd] == sequence[start - 1 - tsd : start - 1], event.label
        if event.in_reference:
            reference = simulation.reference[event.contig]
            assert reference[event.position - 1 : event.reference_end] == insert
        else:
            reference = simulation.reference[event.contig]
            assert insert not in reference or event.kind == "dna_duplication"


def test_haplotypes_differ_from_the_reference_only_by_their_events(simulation):
    tsd = SMALL.target_site_duplication
    for haplotype in (0, 1):
        for contig, reference in simulation.reference.items():
            expected = len(reference)
            for event in simulation.events:
                if event.contig != contig or event.in_reference:
                    continue
                if haplotype in event.haplotypes:
                    expected += (
                        -event.length if event.kind == "intron_deletion" else event.length + tsd
                    )
            assert len(simulation.haplotypes[haplotype][contig]) == expected
    # with every event removed again, each haplotype is the reference
    for haplotype in (0, 1):
        for contig, sequence in simulation.haplotypes[haplotype].items():
            restored = bytearray(sequence)
            edits = [
                e
                for e in simulation.events
                if e.contig == contig and not e.in_reference and haplotype in e.haplotypes
            ]
            for event in sorted(edits, key=lambda e: -e.haplotype_intervals[haplotype][0]):
                start, end = event.haplotype_intervals[haplotype]
                if event.kind == "intron_deletion":
                    intron = simulation.reference[contig][event.position : event.reference_end]
                    restored[start:start] = intron
                else:
                    del restored[start - 1 : end + tsd]
            assert bytes(restored) == simulation.reference[contig]


def test_parent_genes_are_intact_except_for_the_deleted_intron(simulation):
    deletion = by_label(simulation)["control_intron_deletion"]
    for transcript in simulation.transcripts:
        gene = simulation.reference[transcript.contig][transcript.start - 1 : transcript.end]
        for haplotype in (0, 1):
            present = gene in simulation.haplotypes[haplotype][transcript.contig]
            deleted_here = (
                transcript.gene_id == deletion.gene_id and haplotype in deletion.haplotypes
            )
            assert present != deleted_here, (transcript.gene_id, haplotype)
    # on the haplotype with the deletion, the two exons are joined exactly
    (haplotype,) = deletion.haplotypes
    left, right = deletion.haplotype_intervals[haplotype]
    sequence = simulation.haplotypes[haplotype][deletion.contig]
    reference = simulation.reference[deletion.contig]
    assert sequence[left - 20 : left] == reference[deletion.position - 20 : deletion.position]
    assert (
        sequence[right - 1 : right + 19]
        == reference[deletion.reference_end : deletion.reference_end + 20]
    )
    assert right == left + 1


def test_error_free_reads_equal_their_origin(simulation):
    exact = replace(SMALL, long_error_rate=0.0, short_error_rate=0.0, cdna_fraction=0.05)
    exact_simulation = build_simulation(exact)
    transcripts = {t.transcript_id: t for t in exact_simulation.transcripts}
    long_reads = list(simulate_long_reads(exact_simulation))
    assert {read.source for read in long_reads} == {"genome", "cdna"}
    for read in long_reads:
        if read.source == "cdna":
            origin = exact_simulation.spliced(transcripts[read.contig])
        else:
            origin = exact_simulation.haplotypes[read.haplotype][read.contig]
        origin = origin[read.start - 1 : read.end]
        assert read.sequence == (origin if read.strand == "+" else reverse_complement(origin))
    length = exact.short_read_length
    pairs = list(simulate_short_reads(exact_simulation))
    assert {first.source for first, _ in pairs} == {"genome", "cdna"}
    for first, second in pairs:
        assert first.name == second.name and len(first.sequence) == len(second.sequence) == length
        if first.source == "cdna":
            origin = exact_simulation.spliced(transcripts[first.contig])
        else:
            origin = exact_simulation.haplotypes[first.haplotype][first.contig]
        fragment = origin[first.start - 1 : first.end]
        if first.strand == "-":
            fragment = reverse_complement(fragment)
        assert first.sequence == fragment[:length]
        assert second.sequence == reverse_complement(fragment[-length:])
    genomic = sum(read.source == "genome" for read in long_reads)
    assert sum(read.source == "cdna" for read in long_reads) == round(0.05 * genomic)


def test_reads_are_labeled_with_the_events_they_overlap(simulation):
    reads = list(simulate_long_reads(simulation))
    events = {event.event_id: event for event in simulation.events}
    labeled = 0
    for read in reads:
        expected = {
            event.event_id
            for event in simulation.events
            if event.contig == read.contig
            and read.haplotype in event.haplotype_intervals
            and event.haplotype_intervals[read.haplotype][0] <= read.end
            and event.haplotype_intervals[read.haplotype][1] >= read.start
        }
        assert set(read.events) == expected
        labeled += bool(expected)
        for event_id in read.events:
            assert read.haplotype in events[event_id].haplotype_intervals
    assert labeled > 20
    # a heterozygous event is only ever seen on the haplotype that carries it
    het = by_label(simulation)["nonref_het_full"]
    carriers = {read.haplotype for read in reads if het.event_id in read.events}
    assert carriers == set(het.haplotypes)


def test_depth_is_close_to_the_request(simulation):
    genome = sum(len(sequence) for sequence in simulation.reference.values())
    long_bases = sum(read.end - read.start + 1 for read in simulate_long_reads(simulation))
    assert long_bases / genome == pytest.approx(SMALL.long_depth, rel=0.1)
    short_bases = sum(2 * SMALL.short_read_length for _ in simulate_short_reads(simulation))
    assert short_bases / genome == pytest.approx(SMALL.short_depth, rel=0.05)


def test_error_rate_is_close_to_the_request():
    rng = random.Random(3)
    sequence = bytes(rng.choices(b"ACGT", k=100))
    assert simulate_module._with_errors(sequence, 0.0, rng) is sequence
    # Every kind of change alters the sequence, so a read is untouched only if no base
    # was chosen: with 100 bases at 1%, that is 0.99 ** 100 = 36.6% of reads.
    results = [simulate_module._with_errors(sequence, 0.01, rng) for _ in range(20_000)]
    untouched = sum(result == sequence for result in results) / len(results)
    assert untouched == pytest.approx(0.99**100, abs=0.015)
    # insertions and deletions are equally likely, so the mean length does not drift
    mean_length = sum(len(result) for result in results) / len(results)
    assert mean_length == pytest.approx(100, abs=0.03)
    lengths = {len(result) for result in results}
    assert min(lengths) < 100 < max(lengths)


def test_equal_scenarios_give_identical_files(tmp_path):
    scenario = replace(SMALL, long_depth=2, short_depth=1, cdna_fraction=0.02)
    write_simulation(scenario, tmp_path / "a")
    write_simulation(scenario, tmp_path / "b")
    write_simulation(replace(scenario, seed=8), tmp_path / "c")
    names = sorted(path.name for path in (tmp_path / "a").iterdir())
    assert names == [
        "annotation.gtf",
        "reads.long.fastq.gz",
        "reads.short_R1.fastq.gz",
        "reads.short_R2.fastq.gz",
        "reference.fa",
        "sample.haplotype1.fa",
        "sample.haplotype2.fa",
        "truth.events.tsv",
        "truth.json",
        "truth.reads.long.tsv.gz",
        "truth.reads.short.tsv.gz",
    ]
    for name in names:
        assert (tmp_path / "a" / name).read_bytes() == (tmp_path / "b" / name).read_bytes(), name
    assert (tmp_path / "a/reference.fa").read_bytes() != (tmp_path / "c/reference.fa").read_bytes()
    # changing only the read depth leaves the genome and the events unchanged
    write_simulation(replace(scenario, long_depth=3), tmp_path / "d")
    for name in ("reference.fa", "sample.haplotype1.fa", "truth.events.tsv"):
        assert (tmp_path / "a" / name).read_bytes() == (tmp_path / "d" / name).read_bytes()


def test_written_files_match_the_simulation(tmp_path):
    scenario = replace(SMALL, long_depth=2, short_depth=1)
    simulation = write_simulation(scenario, tmp_path / "sim")
    manifest = json.loads((tmp_path / "sim/truth.json").read_text())
    assert manifest["scenario"]["seed"] == 7
    assert [event["label"] for event in manifest["events"]] == [e.label for e in simulation.events]
    rows = (tmp_path / "sim/truth.events.tsv").read_text().splitlines()
    assert len(rows) == 1 + len(LABELS)
    assert rows[0].split("\t")[:3] == ["event_id", "label", "kind"]
    with gzip.open(tmp_path / "sim/reads.long.fastq.gz", "rt") as handle:
        fastq = handle.read().splitlines()
    with gzip.open(tmp_path / "sim/truth.reads.long.tsv.gz", "rt") as handle:
        truth = handle.read().splitlines()
    assert len(fastq) == 4 * manifest["long_reads"] == 4 * (len(truth) - 1)
    assert fastq[0] == "@" + truth[1].split("\t")[0]
    assert len(fastq[1]) == len(fastq[3])
    with gzip.open(tmp_path / "sim/reads.short_R1.fastq.gz", "rt") as first:
        with gzip.open(tmp_path / "sim/reads.short_R2.fastq.gz", "rt") as second:
            first_names = first.read().splitlines()[0::4]
            assert first_names == second.read().splitlines()[0::4]
    assert len(first_names) == manifest["short_read_pairs"]


def test_a_simulation_directory_appears_only_when_complete(tmp_path, monkeypatch):
    occupied = tmp_path / "occupied"
    occupied.mkdir()
    (occupied / "notes.txt").write_text("mine")
    with pytest.raises(SimulationError, match="already exists and is not an empty directory"):
        write_simulation(SMALL, occupied)
    assert [path.name for path in occupied.iterdir()] == ["notes.txt"]

    def failing_reads(simulation):
        raise OSError("disk full")
        yield

    monkeypatch.setattr(simulate_module, "simulate_short_reads", failing_reads)
    with pytest.raises(OSError, match="disk full"):
        write_simulation(SMALL, tmp_path / "new")
    assert sorted(path.name for path in tmp_path.iterdir()) == ["occupied"]
    monkeypatch.undo()
    empty = tmp_path / "empty"
    empty.mkdir()
    write_simulation(replace(SMALL, long_depth=1, short_depth=1), empty)
    assert (empty / "truth.json").exists()


def test_scenarios_that_cannot_be_built_are_errors():
    with pytest.raises(SimulationError, match="too short"):
        build_simulation(replace(SMALL, contig_length=20_000))
    with pytest.raises(SimulationError, match="Use more genes"):
        build_simulation(replace(SMALL, genes=6))
    with pytest.raises(SimulationError, match="long_error_rate"):
        build_simulation(replace(SMALL, long_error_rate=1.0))
    with pytest.raises(SimulationError, match="short_depth"):
        build_simulation(replace(SMALL, short_depth=-1))


def test_command_line(tmp_path, capsys):
    arguments = [
        "simulate",
        "--outdir",
        str(tmp_path / "sim"),
        "--seed",
        "3",
        "--long-depth",
        "2",
        "--short-depth",
        "1",
    ]
    assert main(arguments) == 0
    assert "11 events" in capsys.readouterr().err
    assert (tmp_path / "sim/truth.events.tsv").exists()
    assert json.loads((tmp_path / "sim/truth.json").read_text())["scenario"]["seed"] == 3
    assert main(arguments) == 2
    assert "already exists" in capsys.readouterr().err
