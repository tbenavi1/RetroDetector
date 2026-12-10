"""The long-read junction stage, measured against simulated truth.

Reads are simulated from a genome with known retrocopies, aligned with minimap2, and
passed through the workflow's long-read junction script with its default thresholds
(10 bases of overhang, at most 10 inserted bases). These tests record what that stage
gets right and where it is fooled, so that later changes can be measured.

Two things are kept apart throughout:

* a *supporting read* is one read the stage reports for a junction
* a junction is *called* when it has at least ``READ_SUPPORT`` supporting reads

Truth is per read and per junction. A read truly spans a junction when its own bases
cover at least 10 transcript bases on each side of the place where the two exons are
joined without their intron, on the haplotype the read came from. Merely touching a
retrocopy does not count.

The numbers in the comments were measured with minimap2 2.31 (mappy), seed and depth as
given. Another minimap2 version can move them.
"""

from __future__ import annotations

import csv
import importlib.util
from collections import Counter
from pathlib import Path

import pytest
from conftest import (
    COPY_COLUMNS,
    READ_SUPPORT,
    copy_tally,
    junction_support,
    long_read_junctions,
    sam_lines_from_minimap2,
    simulate_long,
)

from retrodetector.genome_evidence import write_genome_evidence
from retrodetector.junction_evidence import write_junction_evidence
from retrodetector.simulate import diverged_label

CLEAN_SEED = 11  # a simulation in which the parent-read defect below does not occur
ARTIFACT_SEED = 14  # one in which it does
ARTIFACT_DATA = Path(__file__).parent / "data/parent_read_artifact"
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


def truly_spanning(run, transcript_id: str, index: int, origin: str | None = None) -> set[str]:
    """Reads that cover the junction on both sides, from one origin or from any."""
    origins = run.spanning.get((transcript_id, index), {})
    if origin is not None:
        return origins.get(origin, set())
    return set().union(*origins.values())


def reported(run, transcript_id: str, index: int) -> set[str]:
    return run.reported.get((transcript_id, index), set())


def reported_without_spanning(run) -> dict[tuple[str, int], set[str]]:
    """Supporting reads that do not span the junction they are reported for."""
    found = {}
    for (transcript_id, index), names in run.reported.items():
        wrong = names - truly_spanning(run, transcript_id, index)
        if wrong:
            found[(transcript_id, index)] = wrong
    return found


def overlaps_the_parental_boundary(run, read, transcript_id: str, index: int) -> bool:
    """Whether a read contains an exon end of this junction with its intron still there."""
    transcript = run.transcripts[transcript_id]
    junction = transcript.junctions[index - 1]
    if read.source != "genome" or read.contig != transcript.contig:
        return False

    def on_haplotype(position: int) -> int | None:
        return run.simulation.haplotype_position(read.haplotype, read.contig, position)

    # the last exon base and the first intron base, at each end of the intron
    for exon_base, intron_base in (
        (junction.intron_start - 1, junction.intron_start),
        (junction.intron_end + 1, junction.intron_end),
    ):
        pair = (on_haplotype(exon_base), on_haplotype(intron_base))
        if None in pair:
            return False  # this haplotype has lost the intron
        if read.start <= min(pair) and read.end >= max(pair):
            return True
    return False


@pytest.mark.parametrize("label", RETROCOPIES)
def test_supporting_reads_are_exactly_the_reads_that_span_the_junction(long_read_run, label):
    """Reference-present or not, either strand, full or truncated, near the parent or far.

    Measured at 30x: 12 to 25 reads per junction for a copy on one haplotype, and 26 to
    45 for a copy on both.
    """
    run = long_read_run(CLEAN_SEED)
    event = run.events[label]
    assert event.retained_junctions
    for junction in event.retained_junctions:
        from_this_copy = truly_spanning(run, event.transcript_id, junction.index, event.event_id)
        assert from_this_copy, (label, junction)
        # every read that spans the junction in this copy is reported
        assert from_this_copy <= reported(run, event.transcript_id, junction.index)
        # and nothing else is, except reads spanning it in another copy of the same gene
        assert reported(run, event.transcript_id, junction.index) == truly_spanning(
            run, event.transcript_id, junction.index
        )
        for name in from_this_copy:
            assert run.reads[name].haplotype in event.haplotypes


def test_copies_on_both_haplotypes_are_called_at_this_depth(long_read_run):
    """Calling needs READ_SUPPORT reads. Support alone does not mean a junction is called.

    Copies on one haplotype are not asserted here. Across seeds 11 to 15 at 30x their
    junctions had 8 to 25 supporting reads, so some fall below the threshold of 10.
    """
    run = long_read_run(CLEAN_SEED)
    for label in RETROCOPIES:
        event = run.events[label]
        if len(event.haplotypes) == 2:
            for junction in event.retained_junctions:
                count = len(reported(run, event.transcript_id, junction.index))
                assert count >= READ_SUPPORT, (label, junction.index, count)


@pytest.mark.parametrize("label", ["nonref_het_5prime_truncated", "nonref_het_3prime_truncated"])
def test_junctions_outside_a_truncated_copy_are_not_supported(long_read_run, label):
    run = long_read_run(CLEAN_SEED)
    event = run.events[label]
    kept = {junction.index for junction in event.retained_junctions}
    lost = [j for j in run.transcripts[event.transcript_id].junctions if j.index not in kept]
    assert lost
    for junction in lost:
        assert truly_spanning(run, event.transcript_id, junction.index) == set()
        assert reported(run, event.transcript_id, junction.index) == set()


def test_parents_alone_give_no_support_in_a_clean_simulation(long_read_run):
    run = long_read_run(CLEAN_SEED)
    with_events = {event.transcript_id for event in run.simulation.events}
    assert len(run.transcripts) - len(with_events) >= 10
    assert {transcript_id for transcript_id, _ in run.reported} <= with_events
    assert reported_without_spanning(run) == {}


def test_two_copies_of_one_parent_both_contribute(long_read_run):
    run = long_read_run(CLEAN_SEED)
    reference_copy, other_copy = run.events["two_copies_ref"], run.events["two_copies_nonref"]
    assert reference_copy.transcript_id == other_copy.transcript_id
    transcript_id = reference_copy.transcript_id
    for junction in reference_copy.retained_junctions:
        from_reference = truly_spanning(run, transcript_id, junction.index, reference_copy.event_id)
        from_other = truly_spanning(run, transcript_id, junction.index, other_copy.event_id)
        assert from_reference and from_other and not from_reference & from_other
        # the junction signal alone cannot tell how many copies there are, or where
        assert reported(run, transcript_id, junction.index) == from_reference | from_other


def test_an_intron_bearing_duplication_gives_no_support(long_read_run):
    run = long_read_run(CLEAN_SEED)
    event = run.events["control_dna_duplication"]
    assert sum(event.event_id in read.events for read in run.reads.values()) >= 5
    for junction in run.transcripts[event.transcript_id].junctions:
        assert truly_spanning(run, event.transcript_id, junction.index) == set()
        assert reported(run, event.transcript_id, junction.index) == set()


def test_an_intron_deleted_at_the_parent_looks_like_a_retrocopy_junction(long_read_run):
    """Known limit of the junction signal: it shows a missing intron, not where it is.

    One haplotype has lost one intron of the parent gene in place. Reads across it
    support that junction exactly as a retrocopy would. Telling the two apart needs the
    location of the reads in the genome, which is the job of the placement stage.

    Not every spanning read is reported: 7 of 14 here, and 7 of 9, 12 of 12, 18 of 18,
    and 13 of 16 with seeds 12 to 15. Such a read also holds other exons of the parent
    with their introns. For each of the 14 reads here, minimap2 returned one aligned
    segment on this transcript, and for the 7 missed reads it was a segment that does
    not contain the junction.
    """
    run = long_read_run(CLEAN_SEED)
    event = run.events["control_intron_deletion"]
    (deleted,) = event.retained_junctions
    spanning = truly_spanning(run, event.transcript_id, deleted.index, event.event_id)
    found = reported(run, event.transcript_id, deleted.index)
    assert len(found) >= 3 and found <= spanning
    for junction in run.transcripts[event.transcript_id].junctions:
        if junction.index != deleted.index:
            assert reported(run, event.transcript_id, junction.index) == set()


def test_spliced_contamination_gives_support_without_any_retrocopy(long_read_run):
    """Known limit: cDNA in a genomic library is spliced sequence, like a retrocopy.

    With 2% of reads coming from spliced transcripts, genes with no event gain junction
    support. Every such read comes from the contamination and does span the junction.
    """
    run = long_read_run(CLEAN_SEED, cdna_fraction=0.02)
    with_events = {event.transcript_id for event in run.simulation.events}
    falsely_supported = {t for t, _ in run.reported if t not in with_events}
    assert len(falsely_supported) >= 5
    for (transcript_id, index), names in run.reported.items():
        if transcript_id in falsely_supported:
            assert names <= truly_spanning(run, transcript_id, index, "cdna")
            assert {run.reads[name].source for name in names} == {"cdna"}


def test_reads_from_the_parent_gene_support_its_junction_in_a_live_run(long_read_run):
    """The defect described below, reproduced from simulation to junction stage.

    Measured with minimap2 2.31, seed 14, 30x. Junction 4 of tx017, a gene with no
    event: 23 supporting reads, none of which spans it. Junction 3 of tx009, a gene with
    a reference-present copy: 44 supporting reads, of which 34 span the junction in the
    copy and 10 do not. All 33 reads that do not span contain the exon end at the parent
    gene with its intron.
    """
    run = long_read_run(ARTIFACT_SEED)
    if run.mappy_version != "2.31":
        pytest.skip(f"measured with minimap2 2.31, this is {run.mappy_version}")
    wrong = reported_without_spanning(run)
    assert {where: len(names) for where, names in wrong.items()} == {
        ("tx017", 4): 23,
        ("tx009", 3): 10,
    }
    for (transcript_id, index), names in wrong.items():
        for name in names:
            assert overlaps_the_parental_boundary(run, run.reads[name], transcript_id, index)
    # one junction of a gene with no event is called: same junction, above the threshold
    with_events = {event.transcript_id for event in run.simulation.events}
    assert "tx017" not in with_events
    assert len(reported(run, "tx017", 4)) == 23 > READ_SUPPORT
    assert truly_spanning(run, "tx017", 4) == set()


@pytest.mark.parametrize("genome_preset", ["map-ont", "map-hifi"])
def test_the_genome_alignment_tells_reads_of_the_gene_from_reads_of_a_copy(
    long_read_run, tmp_path, genome_preset
):
    """The same run as above, with each supporting read looked up in the genome.

    The junction stage counts 33 reads for two junctions they do not span. The genome
    alignment of every one of them runs straight on through the intron, and no read
    that spans a junction does. Measured with minimap2 2.31, for both presets.
    """
    import mappy

    run = long_read_run(ARTIFACT_SEED)
    if run.mappy_version != "2.31":
        pytest.skip(f"measured with minimap2 2.31, this is {run.mappy_version}")
    junctions = run.root / "ref/annotation/annotation.junctions.tsv"
    write_junction_evidence(run.sam_lines, junctions, tmp_path, "tx")
    aligner = mappy.Aligner(str(run.root / "sim/reference.fa"), preset=genome_preset)
    genome = sam_lines_from_minimap2(aligner, run.reads.values())
    evidence = tmp_path / "tx/tx.junction_evidence.tsv"
    summary = write_genome_evidence(genome, junctions, evidence, tmp_path, "genome")
    categories: dict[tuple[str, int], dict[str, set[str]]] = {}
    with open(tmp_path / "genome/genome.genome_evidence.tsv", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            where = (row["transcript_id"], int(row["junction_index"]))
            categories.setdefault(where, {}).setdefault(row["read_name"], set()).add(
                row["category"]
            )
    # the stage looked at the reads that the junction stage reports, and at no others
    assert {where: set(names) for where, names in categories.items()} == run.reported
    held = {
        where: {name for name, found in names.items() if found == {"parent_with_intron"}}
        for where, names in categories.items()
    }
    # every read that does not span its junction holds the intron, and no other read does
    assert {where: names for where, names in held.items() if names} == reported_without_spanning(
        run
    )
    assert len(held[("tx017", 4)]) == 23 and len(held[("tx009", 3)]) == 10
    with open(tmp_path / "genome/genome.genome_support.tsv", newline="") as handle:
        support = {
            (row["transcript_id"], int(row["junction_index"])): row
            for row in csv.DictReader(handle, delimiter="\t")
        }
    gene = support[("tx017", 4)]
    assert (gene["molecules"], gene["supporting_molecules"]) == ("23", "0")
    assert (gene["met_min_support_before"], gene["meets_min_support"]) == ("yes", "no")
    copy = support[("tx009", 3)]
    assert (copy["molecules"], copy["supporting_molecules"]) == ("44", "34")
    assert (copy["met_min_support_before"], copy["meets_min_support"]) == ("yes", "yes")
    assert summary.junctions_no_longer_meeting_min_support == 1
    # reads of copies that the reference lacks were placed at the gene, without the intron,
    # or the copy was not aligned at all. Reads of copies that it has lie elsewhere.
    seen = Counter(
        category
        for where, names in categories.items()
        for name, found in names.items()
        if name in truly_spanning(run, *where)
        for category in found
    )
    assert seen["parent_with_intron"] == 0
    assert seen["elsewhere"] > 0 and seen["parent_without_intron"] > 0


def test_the_hifi_preset_does_not_extend_past_the_junction(long_read_run):
    """The same reads, aligned with map-hifi instead of map-ont.

    Measured with minimap2 2.31 at 30x. With map-ont, seeds 13, 14, and 15 give 78
    supporting reads that do not span their junction, at 6 junctions. With map-hifi
    there are none, in any of seeds 11 to 15. map-hifi charges more for mismatches and
    gaps relative to a match, so a gapped extension of ten bases does not pay. The cost
    is small: of 3,693 spanning reads in the five simulations, 32 are not reported with
    map-hifi and 12 with map-ont.
    """
    run = long_read_run(ARTIFACT_SEED, preset="map-hifi")
    if run.mappy_version != "2.31":
        pytest.skip(f"measured with minimap2 2.31, this is {run.mappy_version}")
    assert reported_without_spanning(run) == {}
    assert reported(run, "tx017", 4) == set()
    # the copies are still found
    for label in RETROCOPIES:
        event = run.events[label]
        for junction in event.retained_junctions:
            spanning = truly_spanning(run, event.transcript_id, junction.index, event.event_id)
            found = reported(run, event.transcript_id, junction.index) & spanning
            assert len(found) >= 0.8 * len(spanning) > 0, (label, junction.index)


DIVERGED = (0.99, 0.95, 0.9, 0.85, 0.8, 0.75)  # as in docs/dev/benchmarks/diverged_copies.py
BENCHMARKS = Path(__file__).resolve().parents[1] / "docs/dev/benchmarks"
PUBLISHED_COPIES = BENCHMARKS / "diverged_copies/copies.tsv"


def load_benchmark(name: str):
    spec = importlib.util.spec_from_file_location(name, BENCHMARKS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def published_copies() -> list[dict[str, str]]:
    lines = [line for line in PUBLISHED_COPIES.read_text().splitlines() if line[0] != "#"]
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]


def test_the_hifi_preset_loses_a_copy_that_has_diverged_from_its_parent(long_read_run):
    """What the stricter preset costs, which exact copies cannot show.

    HPC run 003 mapped real fly HiFi reads with both presets. map-hifi kept 20 of the 96
    genes of the legacy final table. For the 370 junctions with a distant cluster that
    lost all support, the reads matched the parent transcript at a median of 0.82 of
    aligned bases, with insertions and deletions not counted, and most had no map-hifi
    alignment to the transcript at all. Those junctions are candidates for diverged
    copies, not confirmed ones.

    Here six more copies differ from their parents by substitutions, from about 99% down
    to 75% identity. The table for seeds 11 to 15 is in docs/dev/benchmarks, and this
    test reruns seed 11. In the five seeds together, map-hifi reports 383 of 658 spanning
    reads of the copies at 85%, and none of the 577 at 80%. map-ont reports 629 and 436.

    The simulated copies have no insertions or deletions, so the identity at which a
    real copy is lost can differ.
    """
    runs = {
        preset: long_read_run(CLEAN_SEED, preset=preset, diverged_copies=DIVERGED)
        for preset in ("map-ont", "map-hifi")
    }
    if runs["map-ont"].mappy_version != "2.31":
        pytest.skip(f"measured with minimap2 2.31, this is {runs['map-ont'].mappy_version}")
    measured = {
        (preset, diverged_label(identity)): copy_tally(run, diverged_label(identity))
        for preset, run in runs.items()
        for identity in DIVERGED
    }
    # map-ont finds the copies down to 80% identity, and map-hifi down to 85%
    for identity in (0.99, 0.95, 0.9, 0.85, 0.8):
        tally = measured[("map-ont", diverged_label(identity))]
        assert tally["junctions_called"] == tally["junctions"] > 0
        assert tally["spanning_reads_reported"] >= 0.9 * tally["spanning_reads"]
    for identity in (0.99, 0.95, 0.9, 0.85):
        tally = measured[("map-hifi", diverged_label(identity))]
        assert tally["junctions_called"] == tally["junctions"]
    # at 80% map-hifi reports no read at all, and at 75% neither preset does
    for key in (("map-hifi", "ref_diverged_80"), ("map-hifi", "ref_diverged_75")):
        assert measured[key]["spanning_reads"] >= READ_SUPPORT
        assert measured[key]["spanning_reads_reported"] == 0
    assert measured[("map-ont", "ref_diverged_75")]["spanning_reads_reported"] == 0
    # the two runs have the same reads, so the difference is in the alignment alone
    assert runs["map-ont"].spanning == runs["map-hifi"].spanning
    # and the published table holds this seed
    published = {
        (row["preset"], row["label"]): {column: int(row[column]) for column in COPY_COLUMNS}
        for row in published_copies()
        if row["seed"] == str(CLEAN_SEED)
    }
    assert {key: published[key] for key in measured} == measured
    for preset, run in runs.items():
        for label in ("ref_full_forward", "ref_full_reverse"):
            assert published[(preset, label)] == copy_tally(run, label)


def test_the_published_copy_totals_are_the_sums_of_the_seeds():
    sums: dict = {}
    totals: dict = {}
    for row in published_copies():
        target = totals if row["seed"] == "total" else sums
        counts = target.setdefault((row["preset"], row["identity_requested"]), {})
        for column in COPY_COLUMNS:
            counts[column] = counts.get(column, 0) + int(row[column])
    assert sums == totals and len(sums) == 14


def published_settings() -> list[dict[str, str]]:
    path = BENCHMARKS / "transcript_mapping_settings/reads.tsv"
    lines = [line for line in path.read_text().splitlines() if line[0] != "#"]
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]


def test_small_seeds_keep_diverged_copies_and_a_gap_penalty_keeps_parent_reads_out(tmp_path):
    """Three of the published mapping settings, rerun for the seed with the artifact.

    The copies here differ from their parents by substitutions and by short insertions
    and deletions (a fifth of the changes). With the seeds of map-ont, reads of the
    copies at 75% identity are lost. With -k 11 -w 3 nearly all are kept, and reads of a
    parent gene are still reported for a junction they do not span. A higher gap-open
    penalty, -O 6,24, removes those reads and keeps the copies.

    These are simulations of random sequence. The settings have not been run on real
    reads.
    """
    mappy = pytest.importorskip("mappy", reason="needs minimap2's Python module")
    if mappy.__version__ != "2.31":
        pytest.skip(f"measured with minimap2 2.31, this is {mappy.__version__}")
    benchmark = load_benchmark("transcript_mapping_settings")
    share = 0.2
    base = simulate_long(
        tmp_path, ARTIFACT_SEED, diverged_copies=benchmark.IDENTITIES, diverged_indels=share
    )
    names = ("-x map-ont", "-x map-ont -k 11 -w 3", "-x map-ont -k 11 -w 3 -O 6,24")
    measured = {}
    for number, name in enumerate(names):
        preset, mapping = benchmark.SETTINGS[name]
        run = long_read_junctions(base, preset, mapping, tmp_path / f"setting{number}")
        for group, counts in benchmark.tally(run).items():
            measured[(name, group)] = benchmark.line(("", "", name, group), counts).split("\t")[4:]
    published = {
        (row["setting"], row["group"]): [row[column] for column in benchmark.COLUMNS[4:]]
        for row in published_settings()
        if (row["seed"], row["indel_share"]) == (str(ARTIFACT_SEED), f"{share:g}")
    }
    assert measured == {key: published[key] for key in measured}

    def kept(name: str, group: str) -> float:
        spanning, reported_reads = (int(value) for value in measured[(name, group)][:2])
        return reported_reads / spanning

    default, small, penalized = names
    assert kept(default, "diverged_75") < 0.5 < 0.9 < kept(small, "diverged_75")
    assert kept(penalized, "diverged_75") > 0.9 and kept(penalized, "diverged_80") > 0.9
    wrong = {name: int(measured[(name, "all_junctions")][2]) for name in names}
    assert wrong[default] > 0 and wrong[small] > 0 and wrong[penalized] == 0


def test_the_published_setting_totals_are_the_sums_of_the_seeds():
    sums: dict = {}
    totals: dict = {}
    for row in published_settings():
        target = totals if row["seed"] == "total" else sums
        counts = target.setdefault((row["indel_share"], row["setting"], row["group"]), [0] * 4)
        for index, column in enumerate(list(row)[4:]):
            counts[index] += 0 if row[column] == "." else int(row[column])
    assert sums == totals and len(sums) == 3 * 11 * 8


PARENT_READS = BENCHMARKS / "parent_reads"


def published_rules() -> list[dict[str, str]]:
    lines = (PARENT_READS / "rules.tsv").read_text().splitlines()
    return list(csv.DictReader((line for line in lines if line[0] != "#"), delimiter="\t"))


def test_the_published_rules_for_parent_reads():
    """What docs/dev/benchmarks/parent_reads/README.md says of the simulated reads."""
    rows = published_rules()
    counts = [name for name in rows[0] if name not in ("scenario", "seed", "rule")]
    sums: dict = {}
    totals: dict = {}
    for row in rows:
        target = totals if row["seed"] == "total" else sums
        found = target.setdefault((row["scenario"], row["rule"]), Counter())
        found.update({name: int(row[name]) for name in counts})
    assert sums == totals and len(totals) == 2 * 6
    for scenario, spanning, counted in (
        ("exact_copies", 6726, 6713),
        ("diverged_copies", 12221, 11404),
    ):
        present = totals[(scenario, "present")]
        assert (present["spanning"], present["spanning_counted"]) == (spanning, counted)
        assert present["not_spanning_counted"] == 120
        assert present["junctions_whose_call_needs_them"] == 3
        # 16 bases on each side still let two such junctions be called
        assert totals[(scenario, "reach_16")]["junctions_whose_call_needs_them"] == 2
        assert totals[(scenario, "reach_25")]["not_spanning_counted"] == 0
        assert totals[(scenario, "reach_25")]["spanning_counted"] < counted
        for preset in ("map-ont", "map-hifi"):
            genome = totals[(scenario, f"genome_evidence, {preset}")]
            # every read of a parent is left out, and every read of a copy is kept
            assert genome["not_spanning_counted"] == 0
            assert genome["spanning_counted"] == counted
            assert (
                genome["junctions_called_from_spanning"]
                == present["junctions_called_from_spanning"]
            )


def test_the_published_reach_rules_on_the_reads_of_run_003():
    """What the same README says of real reads: a longer reach does not solve it."""
    lines = (PARENT_READS / "run003_reach_rules.tsv").read_text().splitlines()
    rows = {
        row["rule"]: row
        for row in csv.DictReader((line for line in lines if line[0] != "#"), delimiter="\t")
    }
    called = {
        name: (
            int(row["intron_present_junctions_called"]),
            int(row["mapped_elsewhere_junctions_called"]),
        )
        for name, row in rows.items()
    }
    assert called["reach_10"] == (867, 574)
    assert called["reach_16"] == (273, 558)
    assert called["reach_25"] == (164, 540)
    assert called["reach_50"] == (137, 508)
    # a read that ends beside a junction is rare among real reads
    for reach in (16, 20, 25, 30, 40, 50):
        assert called[f"reach_{reach}_unless_the_read_ends"] == called[f"reach_{reach}"]
    # the evidence table is the one that run 003 recorded
    recorded = (BENCHMARKS.parent / "run-reports/003/not-copied.tsv").read_text()
    assert lines[1].split("sha256 ")[1] in recorded


def load_saved_artifact() -> tuple[list[str], dict[str, dict]]:
    lines = (ARTIFACT_DATA / "alignments.sam").read_text().splitlines(keepends=True)
    header, *rows = (ARTIFACT_DATA / "reads.tsv").read_text().splitlines()
    columns = header.split("\t")
    origins = {row.split("\t")[0]: dict(zip(columns, row.split("\t"), strict=True)) for row in rows}
    return lines, origins


def test_the_saved_parent_reads_are_as_recorded(tmp_path):
    """The alignments behind the defect, saved so that this does not depend on minimap2.

    ``data/parent_read_artifact`` holds the alignments of the 23 reads above to tx017,
    the junction table, and where each read came from. See the README there.
    """
    lines, origins = load_saved_artifact()
    support = junction_support(lines, ARTIFACT_DATA / "junctions.tsv", tmp_path)
    assert set(support) == {("tx017", 819)}
    assert support[("tx017", 819)] == set(origins) and len(origins) == 23 > READ_SUPPORT
    for origin in origins.values():
        # a read from the genome at the parent gene, on a haplotype that has the intron,
        # that contains the exon end and spans no junction of any event
        assert origin["source"] == "genome" and origin["junctions"] == "."
        assert origin["contig"] == origin["parent_contig"]
        boundary = sorted((int(origin["exon_base"]), int(origin["intron_base"])))
        assert int(origin["start"]) <= boundary[0] and int(origin["end"]) >= boundary[1]


@pytest.mark.xfail(
    strict=True,
    reason="parent reads count when the aligner extends an exon a few bases past a junction",
)
def test_reads_from_the_parent_gene_do_not_support_its_junctions(tmp_path):
    """Known defect of the 10-base overhang rule, found with this harness.

    A read from the parent gene still contains the intron. minimap2 aligns the exon on
    one side of it and can extend that alignment about ten bases past the junction, with
    a small insertion or deletion, because the first bases of the intron happen to
    resemble the next exon. The alignment then covers 10 bases on both sides with fewer
    than 10 inserted bases, so it counts. When this happens at a junction it happens
    for many reads of the parent, so the junction can be called with no retrocopy there.

    The test uses saved alignments, so it does not change with the minimap2 version. It
    is strict, and it is of the workflow's own script, which is kept as it was. The fix
    does not change this rule: ``retrodetector genome-evidence`` looks the same reads up
    in their genome alignments and leaves out those that hold the intron
    (tests/test_genome_evidence.py has the test of that on these 23 reads). The marker
    goes when the workflow calls that stage.
    """
    lines, _origins = load_saved_artifact()
    assert junction_support(lines, ARTIFACT_DATA / "junctions.tsv", tmp_path) == {}
