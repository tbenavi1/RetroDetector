"""Tests for the simulation harness: the simulated data must match its own truth."""

from __future__ import annotations

import csv
import gzip
import json
import os
import random
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import conftest
import pytest

import retrodetector.simulate as simulate_module
from retrodetector.annotation import prepare_annotation
from retrodetector.cli import main
from retrodetector.outputs import OutputError
from retrodetector.simulate import (
    Scenario,
    SimulationError,
    apply_copy_edits,
    build_simulation,
    diverged_label,
    reverse_complement,
    simulate_long_reads,
    simulate_short_reads,
    write_simulation,
)

SMALL = Scenario(seed=7, long_depth=6, short_depth=4)
# the head of dev before the edits of a diverged copy were kept
BEFORE_THE_EDITS = "e829cf8e07652a1b24fecb873537ab7771920126"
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
        (1,),
        (2,),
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
    assert (tmp_path / "ref/annotation/annotation.multiexon.fa").exists()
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
    for haplotype in (1, 2):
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
    for haplotype in (1, 2):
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
        for haplotype in (1, 2):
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
        assert (first.mate, second.mate) == (1, 2)
        assert first.fragment == second.fragment and {first.strand, second.strand} == {"+", "-"}
        for mate in (first, second):
            if mate.source == "cdna":
                origin = exact_simulation.spliced(transcripts[mate.contig])
            else:
                origin = exact_simulation.haplotypes[mate.haplotype][mate.contig]
            # each mate is described by its own bases, not by the fragment
            own = origin[mate.start - 1 : mate.end]
            assert mate.sequence == (own if mate.strand == "+" else reverse_complement(own))
            assert mate.fragment[0] <= mate.start <= mate.end <= mate.fragment[1]
        forward = first if first.strand == "+" else second
        assert forward.start == first.fragment[0]
    genomic = sum(read.source == "genome" for read in long_reads)
    assert sum(read.source == "cdna" for read in long_reads) == round(0.05 * genomic)


def test_reads_are_labeled_with_the_events_they_touch(simulation):
    reads = list(simulate_long_reads(simulation))
    events = {event.event_id: event for event in simulation.events}
    labeled = 0
    for read in reads:
        expected = set()
        for event in simulation.events:
            if event.contig != read.contig or read.haplotype not in event.haplotype_intervals:
                continue
            first, last = event.haplotype_intervals[read.haplotype]
            if event.kind == "intron_deletion":
                # there is no inserted base to touch, so both sides must be read
                touched = read.start <= first and read.end >= last
            else:
                touched = first <= read.end and last >= read.start
            if touched:
                expected.add(event.event_id)
        assert set(read.events) == expected
        labeled += bool(expected)
        for event_id in read.events:
            assert read.haplotype in events[event_id].haplotype_intervals
    assert labeled > 20
    # a heterozygous event is only ever seen on the haplotype that carries it
    het = by_label(simulation)["nonref_het_full"]
    carriers = {read.haplotype for read in reads if het.event_id in read.events}
    assert carriers == set(het.haplotypes)


def test_junction_sites_hold_the_exons_on_either_side(simulation):
    """Each site is checked against the sequence, not against the code that placed it."""
    transcripts = {t.transcript_id: t for t in simulation.transcripts}
    events = {event.event_id: event for event in simulation.events}
    expected_sites = sum(
        len(event.retained_junctions) * len(event.haplotypes) for event in simulation.events
    )
    assert len(simulation.junction_sites) == expected_sites > 20
    for site in simulation.junction_sites:
        event, transcript = events[site.event_id], transcripts[site.transcript_id]
        spliced = simulation.spliced(transcript)
        position = transcript.junctions[site.index - 1].position
        sequence = simulation.haplotypes[site.haplotype][site.contig]
        before = sequence[site.left[0] - 1 : site.left[1]]
        after = sequence[site.right[0] - 1 : site.right[1]]
        if event.kind == "intron_deletion":
            reads_like_transcript = transcript.strand == "+"
        else:
            reads_like_transcript = event.orientation == "+"
        if reads_like_transcript:
            assert site.left[1] + 1 == site.right[0]
        else:
            assert site.right[1] + 1 == site.left[0]
            before, after = reverse_complement(before), reverse_complement(after)
        assert len(before) >= 20 and len(after) >= 20
        assert before == spliced[position - len(before) : position], (event.label, site)
        assert after == spliced[position : position + len(after)], (event.label, site)
    assert by_label(simulation)["control_dna_duplication"].event_id not in {
        site.event_id for site in simulation.junction_sites
    }


def test_touching_a_copy_is_not_the_same_as_spanning_its_junction(simulation):
    spanned = simulate_module._junctions_spanned
    touched = simulate_module._events_touched
    event = by_label(simulation)["nonref_het_full"]
    (haplotype,) = event.haplotypes
    sites = [s for s in simulation.junction_sites if s.event_id == event.event_id]
    first, last = event.haplotype_intervals[haplotype]
    # a read that ends on the first base of the copy touches it and spans nothing
    assert touched(simulation, haplotype, event.contig, first - 500, first) == (event.event_id,)
    assert spanned(simulation, haplotype, event.contig, first - 500, first) == ()
    for site in sites:
        low, high = sorted((site.left, site.right))
        # up to the last base before the junction: one side only
        assert spanned(simulation, haplotype, event.contig, low[0], low[1]) == ()
        assert spanned(simulation, haplotype, event.contig, high[0], high[1]) == ()
        (one,) = (
            j
            for j in spanned(simulation, haplotype, event.contig, low[1] - 8, high[0] + 4)
            if j.index == site.index
        )
        assert {one.left, one.right} == {9, 5} and one.origin == event.event_id
        assert (one.left == 9) == (site.left == low)
    # the whole copy spans every retained junction, with the flanks of the truth manifest
    whole = spanned(simulation, haplotype, event.contig, first, last)
    assert [(j.index, j.left, j.right) for j in sorted(whole, key=lambda j: j.index)] == [
        (j.index, j.left_flank, j.right_flank) for j in event.retained_junctions
    ]
    # the other haplotype does not carry this copy at all
    other = 3 - haplotype
    assert spanned(simulation, other, event.contig, first, last) == ()

    deletion = by_label(simulation)["control_intron_deletion"]
    (haplotype,) = deletion.haplotypes
    left, right = deletion.haplotype_intervals[haplotype]
    for start, end in ((left - 300, left), (right, right + 300)):
        # reads that end at the lost intron, or start after it, do not show its loss
        assert touched(simulation, haplotype, deletion.contig, start, end) == ()
        assert spanned(simulation, haplotype, deletion.contig, start, end) == ()
    assert touched(simulation, haplotype, deletion.contig, left - 30, right + 11) == (
        deletion.event_id,
    )
    (one,) = spanned(simulation, haplotype, deletion.contig, left - 30, right + 11)
    assert {one.left, one.right} == {31, 12}


def replace_simulation(simulation, **changes):
    """The same genome and events with other read settings."""
    return replace(simulation, scenario=replace(simulation.scenario, **changes))


def test_reads_list_the_junctions_they_span(simulation):
    reads = list(simulate_long_reads(replace_simulation(simulation, cdna_fraction=0.05)))
    transcripts = {t.transcript_id: t for t in simulation.transcripts}
    sites = {(s.event_id, s.index, s.haplotype): s for s in simulation.junction_sites}
    genomic = cdna = 0
    for read in reads:
        if read.source == "cdna":
            transcript = transcripts[read.contig]
            assert [(j.origin, j.index, j.left, j.right) for j in read.junctions] == [
                ("cdna", j.index, j.position, transcript.length - j.position)
                for j in transcript.junctions
            ]
            cdna += 1
            continue
        for junction in read.junctions:
            site = sites[(junction.origin, junction.index, read.haplotype)]
            assert junction.origin in read.events
            assert junction.left == min(read.end, site.left[1]) - max(read.start, site.left[0]) + 1
            assert junction.left > 0 and junction.right > 0
            genomic += 1
        if not read.events:
            # a read of a parent gene keeps its introns, so it spans no junction
            assert read.junctions == ()
    assert genomic > 50 and cdna > 5


def test_a_mate_is_labeled_by_its_own_bases(simulation):
    """An event in the unsequenced middle of a fragment belongs to neither mate."""
    wide = replace_simulation(simulation, short_fragment_length=(700, 30), short_depth=30)
    length = SMALL.short_read_length
    in_the_middle = one_mate_only = 0
    for first, second in simulate_short_reads(wide):
        if first.source != "genome":
            continue
        start, end = first.fragment
        for event in simulation.events:
            if event.contig != first.contig or first.haplotype not in event.haplotype_intervals:
                continue
            low, high = event.haplotype_intervals[first.haplotype]
            if event.kind == "intron_deletion" or not (low <= end and high >= start):
                continue
            labels = (event.event_id in first.events, event.event_id in second.events)
            if low > start + length - 1 and high < end - length + 1:
                assert labels == (False, False)
                in_the_middle += 1
            one_mate_only += labels[0] != labels[1]
        for mate in (first, second):
            for junction in mate.junctions:
                assert junction.left + junction.right <= length
    assert in_the_middle >= 1 and one_mate_only > 20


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
        "truth.copy_edits.tsv",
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


def read_table(path) -> list[dict]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_the_public_files_agree_on_haplotypes_and_junctions(tmp_path):
    """Joining the files on event ID and haplotype number must work as written."""
    scenario = replace(SMALL, long_depth=10, short_depth=6, cdna_fraction=0.02)
    simulation = write_simulation(scenario, tmp_path / "sim")
    events = {row["event_id"]: row for row in read_table(tmp_path / "sim/truth.events.tsv")}
    manifest = json.loads((tmp_path / "sim/truth.json").read_text())
    by_haplotype = {1: 0, 2: 0}
    for record in manifest["events"]:
        row = events[record["event_id"]]
        assert [int(h) for h in row["haplotypes"].split(",")] == record["haplotypes"]
        assert set(record["haplotypes"]) <= {1, 2}
        assert set(record["haplotype_intervals"]) == {str(h) for h in record["haplotypes"]}
        for haplotype in (1, 2):
            interval = record["haplotype_intervals"].get(str(haplotype))
            written = row[f"haplotype{haplotype}_interval"]
            assert written == ("." if interval is None else f"{interval[0]}-{interval[1]}")
            if interval and record["kind"] != "intron_deletion":
                # the interval indexes the FASTA file with the same number in its name
                fasta = (tmp_path / f"sim/sample.haplotype{haplotype}.fa").read_text()
                contigs = dict(
                    (block.split("\n", 1)[0], block.split("\n", 1)[1].replace("\n", ""))
                    for block in fasta.split(">")[1:]
                )
                copy = contigs[record["contig"]][interval[0] - 1 : interval[1]]
                event = next(e for e in simulation.events if e.event_id == record["event_id"])
                assert copy.encode() == expected_insert(simulation, event)
        if len(record["haplotypes"]) == 1:
            by_haplotype[record["haplotypes"][0]] += 1
    assert min(by_haplotype.values()) >= 2  # heterozygous events on each haplotype

    for name, paired in (("long", False), ("short", True)):
        rows = read_table(tmp_path / f"sim/truth.reads.{name}.tsv.gz")
        assert list(rows[0]) == list(simulate_module.READ_TRUTH_COLUMNS)
        assert {row["mate"] for row in rows} == ({"1", "2"} if paired else {"."})
        assert {row["haplotype"] for row in rows} == {"1", "2", "."}
        carriers: dict[str, set[str]] = {}
        for row in rows:
            assert (row["haplotype"] == ".") == (row["source"] == "cdna")
            assert int(row["fragment_start"]) <= int(row["start"]) <= int(row["end"])
            assert int(row["end"]) <= int(row["fragment_end"])
            if not paired:
                assert (row["fragment_start"], row["fragment_end"]) == (row["start"], row["end"])
            for event_id in filter(None, row["events"].strip(".").split(",")):
                carriers.setdefault(event_id, set()).add(row["haplotype"])
            for entry in filter(None, row["junctions"].strip(".").split(",")):
                origin, transcript_id, index, left, right = entry.split(":")
                assert int(left) > 0 and int(right) > 0
                if origin == "cdna":
                    assert row["source"] == "cdna" and transcript_id == row["contig"]
                else:
                    assert events[origin]["transcript_id"] == transcript_id
                    assert index in events[origin]["retained_junctions"].split(",")
                    assert row["haplotype"] in events[origin]["haplotypes"].split(",")
        # every event is seen on exactly the haplotypes that the event table gives it
        for event_id, row in events.items():
            assert carriers[event_id] == set(row["haplotypes"].split(",")), (name, event_id)


def test_a_simulation_directory_appears_only_when_complete(tmp_path, monkeypatch):
    occupied = tmp_path / "occupied"
    occupied.mkdir()
    (occupied / "notes.txt").write_text("mine")
    with pytest.raises(OutputError, match="already exists and is not an empty directory"):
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


def test_diverged_copies_are_added_and_leave_the_panel_alone(simulation):
    """Copies that differ from their parent, for testing what a mapping setting loses."""
    identities = (0.95, 0.8)
    diverged = build_simulation(replace(SMALL, diverged_copies=identities))
    # the events of the panel are where they were, with the same parents
    assert [replace(event, haplotype_intervals={}) for event in diverged.events[:11]] == [
        replace(event, haplotype_intervals={}) for event in simulation.events
    ]
    assert all(event.identity == 1 for event in simulation.events)
    transcripts = {t.transcript_id: t for t in diverged.transcripts}
    used = {event.transcript_id for event in simulation.events}
    for value, event in zip(identities, diverged.events[11:], strict=True):
        assert event.label == diverged_label(value)
        assert (event.kind, event.in_reference, event.haplotypes) == ("retrocopy", True, (1, 2))
        assert event.transcript_id not in used  # a parent of its own
        used.add(event.transcript_id)
        transcript = transcripts[event.transcript_id]
        assert len(event.retained_junctions) == len(transcript.junctions)
        spliced = diverged.spliced(transcript)
        # the copy in the reference, read in the orientation of the transcript
        copy = diverged.reference[event.contig][event.position - 1 : event.reference_end]
        if event.orientation == "-":
            copy = reverse_complement(copy)
        copy = copy[: len(spliced)]  # without the poly-A tail
        same = sum(a == b for a, b in zip(copy, spliced, strict=True))
        assert same / len(spliced) == pytest.approx(event.identity)
        assert abs(event.identity - value) < 0.04
        # substitutions only, so every junction lies where it does in an exact copy
        for haplotype in (1, 2):
            first, last = event.haplotype_intervals[haplotype]
            assert last - first + 1 == len(spliced) + event.poly_a
    assert diverged_label(0.825) == "ref_diverged_82.5"


def test_diverged_copies_can_have_insertions_and_deletions(simulation):
    identities = (0.95, 0.8)
    plain = build_simulation(replace(SMALL, diverged_copies=identities))
    diverged = build_simulation(replace(SMALL, diverged_copies=identities, diverged_indels=0.3))
    # the panel does not move, and without the option nothing is inserted or deleted
    assert [event.position for event in diverged.events[:11]] == [
        event.position for event in simulation.events
    ]
    assert all(event.inserted_bases == event.deleted_bases == 0 for event in plain.events)
    transcripts = {t.transcript_id: t for t in diverged.transcripts}
    for value, event in zip(identities, diverged.events[11:], strict=True):
        transcript = transcripts[event.transcript_id]
        assert event.inserted_bases > 0 and event.deleted_bases > 0 and event.substitutions > 0
        # the copy is as long as the transcript, plus what was inserted, minus what was deleted
        copied = transcript.length + event.inserted_bases - event.deleted_bases
        assert event.length == copied + event.poly_a
        # identity counts every substituted, inserted, and deleted base as a difference
        equal = transcript.length - event.substitutions - event.deleted_bases
        differing = event.substitutions + event.inserted_bases + event.deleted_bases
        assert event.identity == pytest.approx(equal / (equal + differing))
        assert abs(event.identity - value) < 0.04
        # the flanks are bases of the copy, so they add up to its length at every junction
        for junction in event.retained_junctions:
            assert junction.left_flank + junction.right_flank == copied
        flanks = [junction.left_flank for junction in event.retained_junctions]
        assert flanks == sorted(flanks) and len(set(flanks)) == len(flanks)
        # and they differ from the transcript's own, by no more than what changed
        shifts = [junction.left_flank - junction.position for junction in event.retained_junctions]
        assert any(shifts)
        assert all(-event.deleted_bases <= shift <= event.inserted_bases for shift in shifts)
    # the junction sites of the truth follow the flanks
    for site in diverged.junction_sites:
        assert site.left[1] - site.left[0] >= 0 and site.right[1] - site.right[0] >= 0
        assert min(site.left[1], site.right[1]) + 1 == max(site.left[0], site.right[0])


@pytest.mark.parametrize(
    ("identity", "share"),
    [(0.5, 1.0), (0.5, 0.4), (0.75, 0.4), (0.75, 0.2), (0.8, 1.0), (0.9, 0.0), (0.95, 0.2)],
)
def test_the_identity_asked_for_is_the_one_expected(identity, share):
    """Found by the review agent: a deletion of 2 or 3 bases takes up bases of the source
    that then get no draw of their own, and the first formula left that out. At an
    identity of 0.5 with insertions and deletions only, it gave 0.545."""
    rng = random.Random(f"calibration/{identity}/{share}")
    source = bytes(rng.choices(b"ACGT", k=300_000))
    changed, produced, (substitutions, inserted, deleted) = simulate_module._diverge(
        source, identity, share, rng
    )
    equal = len(source) - substitutions - deleted
    differing = substitutions + inserted + deleted
    assert equal / (equal + differing) == pytest.approx(identity, abs=0.004)
    assert len(changed) == len(source) + inserted - deleted == produced[-1]
    if 0 < share < 1:
        # the share counts changes, and an insertion or deletion is 5/3 bases long
        events = substitutions + (inserted + deleted) / (5 / 3)
        assert (inserted + deleted) / (5 / 3) / events == pytest.approx(share, abs=0.01)
        assert inserted == pytest.approx(deleted, rel=0.05)


def rebuilt(source: bytes, edits) -> bytes:
    """A copy from the part of the transcript that it copies and its edits, whose
    positions count from the first base of ``source`` as 1."""
    copy = bytearray()
    at = 0  # bases of the source that are used up
    for edit in edits:
        first = edit.transcript_position
        if edit.operation == "insertion":
            copy += source[at:first]
            at = first
            assert len(copy) + 1 == edit.copy_position and edit.transcript_bases == "."
            copy += edit.copy_bases.encode()
        else:
            copy += source[at : first - 1]
            assert source[first - 1 : first - 1 + edit.length].decode() == edit.transcript_bases
            at = first - 1 + edit.length
            if edit.operation == "substitution":
                assert len(copy) + 1 == edit.copy_position and edit.length == 1
                assert edit.copy_bases != edit.transcript_bases
                copy += edit.copy_bases.encode()
            else:
                assert edit.operation == "deletion" and edit.copy_bases == "."
                assert len(copy) == edit.copy_position
        assert len(edit.copy_bases.strip(".") or edit.transcript_bases) == edit.length
    return bytes(copy + source[at:])


@pytest.mark.parametrize("share", [0.0, 0.2, 1.0])
@pytest.mark.parametrize("seed", [7, 11])
def test_the_edits_of_a_diverged_copy_rebuild_it(seed, share):
    """Asked for by the review agent, 12 December 2026: where the differences of a copy
    lie, by place and kind. The record is whole when the copy can be made again from
    the transcript and the edits, and it is in the reference that the reads come from."""
    scenario = replace(
        SMALL, seed=seed, long_depth=0, short_depth=0, diverged_copies=(0.95, 0.9, 0.85)
    )
    simulation = build_simulation(replace(scenario, diverged_indels=share))
    transcripts = {transcript.transcript_id: transcript for transcript in simulation.transcripts}
    diverged = [event for event in simulation.events if event.label.startswith("ref_diverged")]
    assert len(diverged) == 3
    for event in simulation.events:
        transcript = transcripts[event.transcript_id]
        if event not in diverged:
            assert event.copy_edits == () and event.identity == 1.0
            if event.kind == "retrocopy":
                whole = transcript.spliced_sequence(bytes(simulation.reference[transcript.contig]))
                part = whole[event.transcript_start - 1 : event.transcript_end]
                assert apply_copy_edits(whole, event) == part
            continue
        contig = bytes(simulation.reference[event.contig])
        spliced = transcript.spliced_sequence(bytes(simulation.reference[transcript.contig]))
        source = spliced[event.transcript_start - 1 : event.transcript_end]
        edits = event.copy_edits
        # in the order of the transcript, and no two at one base but for an insertion
        # after a base that is itself kept
        places = [edit.transcript_position for edit in edits]
        assert places == sorted(places) and len(edits) > 10
        assert all(event.transcript_start <= place <= event.transcript_end for place in places)
        by_kind = {
            kind: sum(edit.length for edit in edits if edit.operation == kind)
            for kind in ("substitution", "insertion", "deletion")
        }
        changes = (event.substitutions, event.inserted_bases, event.deleted_bases)
        assert tuple(by_kind.values()) == changes
        if share == 0:
            assert by_kind["insertion"] == by_kind["deletion"] == 0
        elif share == 1:
            assert by_kind["substitution"] == 0 and by_kind["insertion"] > 0
        # the copy, made again, is the copy of the reference
        shifted = [
            replace(edit, transcript_position=edit.transcript_position - event.transcript_start + 1)
            for edit in edits
        ]
        copy = rebuilt(source, shifted)
        assert copy == apply_copy_edits(spliced, event)
        copy += b"A" * event.poly_a
        assert len(copy) == event.length
        if event.orientation == "-":
            copy = reverse_complement(copy)
        assert contig[event.position - 1 : event.reference_end] == copy
        # next to a junction: the bases of the copy before it are the copied bases up to
        # its last base, less those deleted there, with those inserted up to and after
        # that base. Inserted bases that follow the last base before a junction lie
        # between the two bases that meet at it, and count with the left side.
        for junction in event.retained_junctions:
            before = junction.position
            left = before - event.transcript_start + 1
            for edit in edits:
                if edit.operation == "insertion" and edit.transcript_position <= before:
                    left += edit.length
                elif edit.operation == "deletion":
                    last = edit.transcript_position + edit.length - 1
                    left -= max(0, min(last, before) - edit.transcript_position + 1)
            assert left == junction.left_flank
            assert junction.left_flank + junction.right_flank == event.length - event.poly_a


def test_the_edits_are_written_and_the_other_files_are_as_they_were(tmp_path):
    scenario = replace(SMALL, long_depth=1, short_depth=1)
    plain = write_simulation(scenario, tmp_path / "plain")
    assert all(event.copy_edits == () for event in plain.events)
    head = "event_id\tlabel\ttranscript_id\toperation\ttranscript_position\tcopy_position\t"
    head += "length\ttranscript_bases\tcopy_bases\n"
    assert (tmp_path / "plain/truth.copy_edits.tsv").read_text() == head
    diverged = replace(scenario, diverged_copies=(0.9,), diverged_indels=0.3)
    simulation = write_simulation(diverged, tmp_path / "diverged")
    rows = read_table(tmp_path / "diverged/truth.copy_edits.tsv")
    (event,) = [event for event in simulation.events if event.copy_edits]
    assert len(rows) == len(event.copy_edits) > 20
    assert {(row["event_id"], row["label"]) for row in rows} == {(event.event_id, event.label)}
    assert {row["transcript_id"] for row in rows} == {event.transcript_id}
    for row, edit in zip(rows, event.copy_edits, strict=True):
        assert row["operation"] == edit.operation
        assert int(row["transcript_position"]) == edit.transcript_position
        assert int(row["copy_position"]) == edit.copy_position
        assert (int(row["length"]), row["transcript_bases"], row["copy_bases"]) == (
            edit.length,
            edit.transcript_bases,
            edit.copy_bases,
        )
    assert {row["operation"] for row in rows} == {"substitution", "insertion", "deletion"}
    manifest = json.loads((tmp_path / "diverged/truth.json").read_text())
    (written,) = [item for item in manifest["events"] if item["copy_edits"]]
    assert written["event_id"] == event.event_id
    assert written["copy_edits"][0] == {
        name: getattr(event.copy_edits[0], name)
        for name in ("operation", "transcript_position", "copy_position", "length")
    } | {
        "transcript_bases": event.copy_edits[0].transcript_bases,
        "copy_bases": event.copy_edits[0].copy_bases,
    }
    # the diverged copy comes last and draws from a stream of its own, so the genome
    # before it and the events of the panel are those of the sample without it
    for before, after in zip(plain.events, simulation.events, strict=False):
        assert before == after


def test_a_deletion_at_the_first_copied_base_is_at_zero_on_the_copy(tmp_path):
    """The one coordinate of the files that is 0, which ``simulation.rst`` names."""
    found = None
    for seed in range(200):
        edits: list = []
        source = b"ACGTACGTACGTACGTACGT"
        copy, _produced, _changes = simulate_module._diverge(
            source, 0.5, 1.0, random.Random(seed), edits
        )
        if edits and (edits[0].operation, edits[0].transcript_position) == ("deletion", 1):
            found = (edits, copy, source)
            break
    assert found is not None
    edits, copy, source = found
    assert edits[0].copy_position == 0 and edits[0].copy_bases == "."
    assert edits[0].transcript_bases == source[: edits[0].length].decode()
    assert rebuilt(source, edits) == copy
    guide = (Path(__file__).resolve().parents[1] / "docs/source/simulation.rst").read_text()
    for said in (
        "``truth.copy_edits.tsv``",
        "differences of each copy as ``copy_edits``",
        "**It is 0 for a deletion that\n  begins at the first copied base,**",
        "Only its header\n       when no copy has diverged",
        "the base that inserted bases follow",
        "by ``event_id``",
    ):
        assert said in guide, said


def test_keeping_the_edits_draws_nothing(tmp_path):
    """The genome, the events, and the reads are those of the commit before the edits
    were kept, when the clone has it."""
    conftest.needs_commit(BEFORE_THE_EDITS)
    repo = Path(__file__).resolve().parents[1]
    archive = subprocess.run(
        ["git", "archive", BEFORE_THE_EDITS, "src/retrodetector"],
        cwd=repo,
        check=True,
        capture_output=True,
    )
    subprocess.run(["tar", "-x", "-C", str(tmp_path)], input=archive.stdout, check=True)
    program = """
import hashlib, sys
from dataclasses import replace
from retrodetector.simulate import Scenario, build_simulation, simulate_long_reads
from retrodetector.simulate import simulate_short_reads
for share in (0.0, 0.2):
    scenario = Scenario(seed=11, long_depth=1, short_depth=2, diverged_copies=(0.95, 0.9, 0.85))
    simulation = build_simulation(replace(scenario, diverged_indels=share))
    digest = hashlib.sha256()
    for name in sorted(simulation.reference):
        digest.update(name.encode() + bytes(simulation.reference[name]))
    for haplotype in (1, 2):
        for name in sorted(simulation.haplotypes[haplotype]):
            digest.update(bytes(simulation.haplotypes[haplotype][name]))
    for event in simulation.events:
        fields = (event.event_id, event.label, event.contig, event.position, event.reference_end)
        fields += (event.identity, event.substitutions, event.inserted_bases, event.deleted_bases)
        fields += tuple((j.index, j.left_flank, j.right_flank) for j in event.retained_junctions)
        digest.update(repr(fields).encode())
    for read in simulate_long_reads(simulation):
        digest.update(read.name.encode() + read.sequence)
    for pair in simulate_short_reads(simulation):
        for read in pair:
            digest.update(read.name.encode() + read.sequence)
    print(share, len(simulation.events), digest.hexdigest())
"""

    def run(source: Path) -> str:
        done = subprocess.run(
            [sys.executable, "-c", program],
            env={**os.environ, "PYTHONPATH": str(source)},
            capture_output=True,
            text=True,
        )
        assert done.returncode == 0, done.stderr
        return done.stdout

    before, now = run(tmp_path / "src"), run(repo / "src")
    assert before == now and len(before.splitlines()) == 2
    assert before.splitlines()[0] != before.splitlines()[1]
    assert "copy_edits" not in (tmp_path / "src/retrodetector/simulate.py").read_text()


def test_the_share_of_insertions_and_deletions_is_checked():
    for share in (-0.1, 1.5):
        with pytest.raises(SimulationError, match="diverged_indels"):
            build_simulation(replace(SMALL, diverged_copies=(0.9,), diverged_indels=share))


@pytest.mark.parametrize("values", [(0.4,), (1.2,), (float("nan"),), (0.9, 0.9)])
def test_diverged_copies_that_cannot_be_built_are_errors(values):
    with pytest.raises(SimulationError, match="diverged_copies"):
        build_simulation(replace(SMALL, diverged_copies=values))


def test_diverged_copies_that_would_share_a_name_are_an_error():
    """Two values that differ and are written alike would give two events one label."""
    assert diverged_label(0.8500001) == diverged_label(0.8500002) == "ref_diverged_85"
    with pytest.raises(SimulationError, match="named ref_diverged_85"):
        build_simulation(replace(SMALL, diverged_copies=(0.8500001, 0.8500002)))
    # values that are written differently are fine, however close
    close = build_simulation(replace(SMALL, diverged_copies=(0.85, 0.8501)))
    assert {event.label for event in close.events} >= {"ref_diverged_85", "ref_diverged_85.01"}


def test_paralogs_are_added_and_leave_everything_else_alone(simulation):
    """A second gene with the exons of another at an identity, on a contig of its own."""
    asked = (("nonref_hom_full", 0.95), ("none", 0.9))
    with_paralogs = build_simulation(replace(SMALL, paralogs=asked))
    assert with_paralogs.events == simulation.events
    assert set(with_paralogs.reference) == {*simulation.reference, "chrP"}
    for name, sequence in simulation.reference.items():
        assert with_paralogs.reference[name] == sequence
        assert with_paralogs.haplotypes[1][name] == simulation.haplotypes[1][name]
    # the paralogs are on both haplotypes, as the reference has them
    assert with_paralogs.haplotypes[1]["chrP"] == with_paralogs.reference["chrP"]
    assert with_paralogs.haplotypes[2]["chrP"] == with_paralogs.reference["chrP"]
    assert with_paralogs.transcripts[: len(simulation.transcripts)] == simulation.transcripts
    transcripts = {t.transcript_id: t for t in with_paralogs.transcripts}
    with_event = {event.transcript_id for event in simulation.events}
    events = {event.label: event for event in simulation.events}
    assert [paralog.of_event for paralog in with_paralogs.paralogs] == ["nonref_hom_full", "none"]
    for (label, identity), paralog in zip(asked, with_paralogs.paralogs, strict=True):
        gene, made = transcripts[paralog.of_transcript_id], transcripts[paralog.transcript_id]
        assert (made.contig, made.strand, made.gene_id) == ("chrP", gene.strand, paralog.gene_id)
        if label == "none":
            assert gene.transcript_id not in with_event
        else:
            assert gene.transcript_id == events[label].transcript_id
        # the same exons and introns by length, and the exons at the identity asked for
        assert [end - start for start, end in made.exons] == [
            end - start for start, end in gene.exons
        ]
        assert [j.intron_length for j in made.junctions] == [
            j.intron_length for j in gene.junctions
        ]
        ours, theirs = with_paralogs.spliced(made), with_paralogs.spliced(gene)
        same = sum(a == b for a, b in zip(ours, theirs, strict=True)) / len(ours)
        assert same == pytest.approx(paralog.identity) and abs(same - identity) < 0.04
        assert paralog.identity_requested == identity and paralog.intron_shift == 0
        # introns of its own, with the splice sites of a gene on that strand
        reference = with_paralogs.reference["chrP"]
        for (_, exon_end), (next_start, _) in zip(made.exons, made.exons[1:], strict=False):
            intron = reference[exon_end : next_start - 1]
            assert (intron[:2], intron[-2:]) == (
                (b"GT", b"AG") if made.strand == "+" else (b"CT", b"AC")
            )
    assert simulation.paralogs == ()


@pytest.mark.parametrize("shift", [14, -9])
def test_the_introns_of_a_paralog_can_lie_a_few_bases_on(shift):
    plain = build_simulation(replace(SMALL, paralogs=(("nonref_hom_full", 0.97),)))
    moved = build_simulation(
        replace(SMALL, paralogs=(("nonref_hom_full", 0.97),), paralog_intron_shift=shift)
    )
    one, other = plain.transcripts[-1], moved.transcripts[-1]
    # the same exon bases in the same order, cut at other places
    assert plain.spliced(one) == moved.spliced(other)
    assert [j.position for j in other.junctions] == [j.position + shift for j in one.junctions]
    assert [j.intron_length for j in other.junctions] == [j.intron_length for j in one.junctions]
    assert moved.paralogs[0].intron_shift == shift


def test_paralogs_that_cannot_be_built_are_errors():
    def build(**changes):
        return build_simulation(replace(SMALL, **changes))

    with pytest.raises(SimulationError, match="which the panel does not have"):
        build(paralogs=(("nobody", 0.9),))
    with pytest.raises(SimulationError, match="would get two paralogs"):
        build(paralogs=(("nonref_hom_full", 0.9), ("nonref_hom_full", 0.8)))
    # the two copies of one parent are two labels and one gene
    with pytest.raises(SimulationError, match="would get two paralogs"):
        build(paralogs=(("two_copies_ref", 0.9), ("two_copies_nonref", 0.9)))
    for identity in (0.2, 1.5, float("nan")):
        with pytest.raises(SimulationError, match="from 0.5 to 1"):
            build(paralogs=(("none", identity),))
    with pytest.raises(SimulationError, match="no gene without an event is left"):
        build(paralogs=(("none", 0.9),) * 30)
    with pytest.raises(SimulationError, match="fewer than 30 bases"):
        build(paralogs=(("nonref_hom_full", 0.9),), paralog_intron_shift=500)


def test_paralogs_on_the_command_line(tmp_path, capsys):
    arguments = ["simulate", "-o", str(tmp_path / "sim"), "--long-depth", "0", "--short-depth", "0"]
    more = [
        "--paralog",
        "nonref_hom_full:0.95",
        "--paralog",
        "none:0.9",
        "--paralog-intron-shift",
        "12",
    ]
    assert main([*arguments, *more]) == 0
    capsys.readouterr()
    manifest = json.loads((tmp_path / "sim/truth.json").read_text())
    assert manifest["scenario"]["paralogs"] == [["nonref_hom_full", 0.95], ["none", 0.9]]
    assert manifest["scenario"]["paralog_intron_shift"] == 12
    assert [paralog["gene_id"] for paralog in manifest["paralogs"]] == ["genep01", "genep02"]
    assert manifest["genes"] == 26
    gtf = (tmp_path / "sim/annotation.gtf").read_text()
    assert 'gene_id "genep01"' in gtf and "chrP\t" in gtf
    assert main([*arguments[:2], str(tmp_path / "bad"), *arguments[3:], "--paralog", "0.9"]) == 2
    assert "give LABEL:IDENTITY" in capsys.readouterr().err
    # without the option the manifest has no such list
    assert main([*arguments[:2], str(tmp_path / "plain"), *arguments[3:]]) == 0
    assert "paralogs" not in json.loads((tmp_path / "plain/truth.json").read_text())


def test_diverged_copies_on_the_command_line(tmp_path, capsys):
    arguments = ["simulate", "-o", str(tmp_path / "sim"), "--long-depth", "0", "--short-depth", "0"]
    assert main([*arguments, "--diverged-copies", "0.9", "0.8"]) == 0
    assert "13 events" in capsys.readouterr().err
    rows = read_table(tmp_path / "sim/truth.events.tsv")
    assert [row["label"] for row in rows[11:]] == ["ref_diverged_90", "ref_diverged_80"]
    assert [row["identity"] for row in rows[:11]] == ["1.0000"] * 11
    assert all(0.75 < float(row["identity"]) < 0.95 for row in rows[11:])
    assert {row["inserted_bases"] for row in rows} == {"0"}
    manifest = json.loads((tmp_path / "sim/truth.json").read_text())
    assert manifest["scenario"]["diverged_copies"] == [0.9, 0.8]
    assert (
        main(
            [*arguments[:2], str(tmp_path / "indels"), *arguments[3:]]
            + ["--diverged-copies", "0.9", "--diverged-indels", "0.25"]
        )
        == 0
    )
    (row,) = read_table(tmp_path / "indels/truth.events.tsv")[11:]
    assert int(row["inserted_bases"]) > 0 and int(row["deleted_bases"]) > 0


def test_scenarios_that_cannot_be_built_are_errors():
    with pytest.raises(SimulationError, match="too short"):
        build_simulation(replace(SMALL, contig_length=20_000))
    with pytest.raises(SimulationError, match="Use more genes"):
        build_simulation(replace(SMALL, genes=6))
    with pytest.raises(SimulationError, match="long_error_rate"):
        build_simulation(replace(SMALL, long_error_rate=1.0))
    with pytest.raises(SimulationError, match="short_depth"):
        build_simulation(replace(SMALL, short_depth=-1))
    for name, value in (
        ("long_depth", float("nan")),
        ("short_depth", float("inf")),
        ("cdna_fraction", float("inf")),
        ("long_error_rate", float("nan")),
        ("short_error_rate", float("inf")),
    ):
        with pytest.raises(SimulationError, match=name):
            build_simulation(replace(SMALL, **{name: value}))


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
    for option, value in (("--long-depth", "nan"), ("--cdna-fraction", "inf")):
        refused = ["simulate", "--outdir", str(tmp_path / "bad"), option, value]
        assert main(refused) == 2
        assert "finite number" in capsys.readouterr().err
        assert not (tmp_path / "bad").exists()
