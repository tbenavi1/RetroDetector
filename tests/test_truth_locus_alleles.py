"""The locus script: what another assembly holds at the places of one assembly.

``docs/dev/truth-sets/locus_alleles.py`` takes the places where one assembly has a
junction without its intron, and says for another assembly whether it holds the place
too, is empty there, holds the introns, or cannot be judged. The tests run it on the
simulated reference and haplotypes, and on small constructed tables and alignments.
"""

from __future__ import annotations

import importlib.util
import itertools
import json
import sys
from collections import Counter
from types import SimpleNamespace

import assembly_truth
import pytest
from assembly_truth import (
    ASSEMBLIES,
    LOCUS_SCRIPT,
    alleles_at,
    expected_alleles,
    junction_rows,
    places_of,
    read_rows,
    run_locus_script,
)

from retrodetector.annotation import prepare_annotation
from retrodetector.simulate import Scenario, write_simulation

spec = importlib.util.spec_from_file_location("locus_alleles", LOCUS_SCRIPT)
locus_alleles = importlib.util.module_from_spec(spec)
spec.loader.exec_module(locus_alleles)

benchmark_path = LOCUS_SCRIPT.parents[1] / "benchmarks/locus_matching.py"
spec = importlib.util.spec_from_file_location("locus_matching", benchmark_path)
benchmark = importlib.util.module_from_spec(spec)
sys.modules["locus_matching"] = benchmark
spec.loader.exec_module(benchmark)

SEED = 11
DIVERGED = (0.99, 0.95, 0.9, 0.85, 0.8, 0.75)
PUBLISHED = benchmark_path.parent / "locus_matching"


@pytest.fixture(scope="module")
def loci(tmp_path_factory):
    """Seed 11 with diverged copies: places of the three assemblies, and every comparison."""
    pytest.importorskip("mappy", reason="needs minimap2's Python module")
    root = tmp_path_factory.mktemp("loci")
    scenario = Scenario(seed=SEED, long_depth=0, short_depth=0, diverged_copies=DIVERGED)
    simulation = write_simulation(scenario, root / "sim")
    prepare_annotation(root / "sim/reference.fa", root / "sim/annotation.gtf", root / "ref")
    places = {}
    for assembly in ASSEMBLIES:
        junction_rows(simulation, root, assembly)
        places[assembly] = places_of(root, assembly)
    alleles = {}
    expected = {}
    for source, other in itertools.permutations(ASSEMBLIES, 2):
        alleles[(source, other)] = alleles_at(root, source, other)
        expected[(source, other)] = expected_alleles(simulation, source, other, places[source])
    return SimpleNamespace(
        root=root, simulation=simulation, places=places, alleles=alleles, expected=expected
    )


def allele_of(loci, source: str, other: str, label: str) -> dict:
    """The row of the place that holds an event, in one comparison."""
    (row,) = (
        row
        for row in loci.alleles[(source, other)]
        if loci.expected[(source, other)][row["place_id"]][0] == label
    )
    return row


# ---- the simulation


def test_every_place_is_one_event_and_no_state_is_wrong(loci):
    """The script is given assemblies and alignments. The simulation's truth is opened here."""
    outcomes = Counter()
    for pair, rows in loci.alleles.items():
        assert len(rows) == len(loci.places[pair[0]])
        for row in rows:
            label, wanted = loci.expected[pair][row["place_id"]]
            assert label != "?", row["place_id"]
            # what the script states is right, and otherwise it says that it cannot tell
            assert row["state"] in (wanted, "unknown"), (pair, row["place_id"], label)
            outcomes[(wanted, row["state"])] += 1
    assert outcomes == {
        ("occupied", "occupied"): 48,
        ("occupied", "unknown"): 8,
        ("empty", "empty"): 10,
        ("empty", "unknown"): 2,
        ("with_introns", "with_introns"): 2,
    }
    for pair in loci.alleles:
        summary = json.loads((loci.root / f"{pair[0]}_at_{pair[1]}.summary.json").read_text())
        states = Counter(row["state"] for row in loci.alleles[pair])
        assert summary["places"] == len(loci.alleles[pair])
        assert {state: n for state, n in summary["states"].items() if n} == dict(states)


def test_a_lost_intron_is_told_from_a_copy_elsewhere(loci):
    """Both are junctions without their intron. The flanks say where they are."""
    lost = allele_of(loci, "haplotype1", "reference", "control_intron_deletion")
    assert (lost["state"], lost["at_annotated_gene"]) == ("with_introns", "yes")
    # the place is the two exons that now lie side by side, and the reference holds
    # the annotated intron between them
    assert int(lost["other_span"]) - int(lost["source_span"]) == int(lost["introns"])
    assert int(lost["junctions_with_introns_in_alignment"]) > 0
    # the other haplotype has the intron as well
    assert allele_of(loci, "haplotype1", "haplotype2", lost_label := "control_intron_deletion")[
        "state"
    ] == ("with_introns")
    # every other place of that haplotype, as far as it can be judged, is no gene
    for row in loci.alleles[("haplotype1", "reference")]:
        label = loci.expected[("haplotype1", "reference")][row["place_id"]][0]
        if label != lost_label and row["state"] != "unknown":
            assert row["at_annotated_gene"] == "no", label
            assert int(row["junctions_with_introns_in_alignment"]) == 0
    # without the annotation the column is not filled
    assert {row["at_annotated_gene"] for row in loci.alleles[("haplotype1", "haplotype2")]} == {"."}


def test_two_copies_of_one_parent_are_two_loci(loci):
    in_reference = allele_of(loci, "haplotype1", "reference", "two_copies_ref")
    only_here = allele_of(loci, "haplotype1", "reference", "two_copies_nonref")
    assert in_reference["members"] == only_here["members"]
    assert in_reference["contig"] != only_here["contig"]
    assert (in_reference["state"], only_here["state"]) == ("occupied", "empty")
    # the occupied one is the place that the reference has for the same transcript
    (reference_place,) = (
        place
        for place in loci.places["reference"]
        if place["place_id"] in in_reference["other_places"].split(";")
    )
    assert reference_place["members"] == in_reference["members"]
    assert only_here["other_places"] == "."
    # and from the reference, its one copy is found in both haplotypes
    for other in ("haplotype1", "haplotype2"):
        assert allele_of(loci, "reference", other, "two_copies_ref")["state"] == "occupied"


def test_a_copy_on_one_haplotype_is_an_empty_site_on_the_other(loci):
    for label in ("nonref_het_full", "nonref_het_3prime_truncated"):
        for other in ("reference", "haplotype2"):
            row = allele_of(loci, "haplotype1", other, label)
            assert row["state"] == "empty", (label, other)
            # the other assembly lacks the place, and a tail and a duplicated target site
            more = int(row["source_span"]) - int(row["other_span"])
            assert int(row["length"]) - 130 <= more <= int(row["length"]) + 200
    # a copy on both haplotypes is occupied between them and empty in the reference
    assert allele_of(loci, "haplotype1", "haplotype2", "nonref_hom_full")["state"] == "occupied"
    assert allele_of(loci, "haplotype1", "reference", "nonref_hom_full")["state"] == "empty"


def test_a_place_without_a_usable_flank_is_unknown(loci):
    """Not found is not the same as absent: these places are in the other assembly."""
    # a copy 312 bases from the start of its contig has no left flank
    row = allele_of(loci, "haplotype2", "reference", "nonref_het_5prime_truncated")
    assert (row["state"], row["reason"]) == ("unknown", "left_flank_at_contig_end")
    assert row["other_contig"] == row["other_span"] == "."
    # another insertion lies in the flank of this copy in the haplotypes, close to it
    row = allele_of(loci, "reference", "haplotype1", "ref_diverged_85")
    assert (row["state"], row["reason"]) == ("unknown", "left_flank_not_placed")


def fasta(path) -> dict[str, str]:
    return dict(locus_alleles.fasta_records(str(path)))


def write_fasta(path, records: dict[str, str]) -> None:
    path.write_text("".join(f">{name}\n{sequence}\n" for name, sequence in records.items()))


def test_the_other_assembly_decides_what_can_be_said(loci, tmp_path):
    """The same place, against the reference with a part cut off or written twice."""
    place = allele_of(loci, "haplotype1", "reference", "two_copies_nonref")
    assert place["state"] == "empty"
    reference = fasta(loci.root / "sim/reference.fa")
    contig, end = place["other_contig"], int(place["other_end"])

    def state(records: dict[str, str]) -> tuple[str, str]:
        write_fasta(tmp_path / "other.fa", records)
        rows = alleles_at(loci.root, "haplotype1", "reference", other_fasta=tmp_path / "other.fa")
        (row,) = (row for row in rows if row["place_id"] == place["place_id"])
        return row["state"], row["reason"]

    # the contig ends 100 bases after the site: the right flank is not there
    cut = {**reference, contig: reference[contig][: end + 100]}
    assert state(cut) == ("unknown", "right_flank_not_placed")
    # the sequence after the site is there a second time, on a contig of its own
    twice = {**reference, "extra": reference[contig][end : end + 700]}
    assert state(twice) == ("unknown", "right_flank_not_unique")
    # 400 more bases at the site: neither the place nor an empty site
    filled = {**reference, contig: reference[contig][:end] + "ACGT" * 100 + reference[contig][end:]}
    assert state(filled) == ("unresolved", "size_differs")
    # and the reference as it is
    assert state(reference) == ("empty", ".")


def test_an_intron_lost_at_a_gene_with_one_intron(loci, tmp_path, monkeypatch):
    """The alignment alone cannot tell this from a copy: it shows one junction without
    its intron and no other junction. The flanks lie at the gene."""
    simulation = loci.simulation
    busy = {event.transcript_id for event in simulation.events}
    transcript = next(
        t for t in simulation.transcripts if len(t.junctions) == 1 and t.transcript_id not in busy
    )
    (junction,) = transcript.junctions
    reference = fasta(loci.root / "sim/reference.fa")
    sequence = reference[transcript.contig]
    edited = {
        **reference,
        transcript.contig: sequence[: junction.intron_start - 1] + sequence[junction.intron_end :],
    }
    write_fasta(loci.root / "sim/edited.fa", edited)
    monkeypatch.setitem(assembly_truth.ASSEMBLIES, "edited", "edited.fa")
    junction_rows(simulation, loci.root, "edited")
    places = places_of(loci.root, "edited")
    (place,) = (p for p in places if p["members"] == f"{transcript.transcript_id}:1")
    assert int(place["junctions_with_introns_in_alignment"]) == 0
    (row,) = (
        row
        for row in alleles_at(loci.root, "edited", "reference")
        if row["place_id"] == place["place_id"]
    )
    assert (row["state"], row["at_annotated_gene"]) == ("with_introns", "yes")
    intron = junction.intron_end - junction.intron_start + 1
    assert int(row["other_span"]) - int(row["source_span"]) == intron == int(row["introns"])


# ---- the published tables


def published(name: str) -> list[dict[str, str]]:
    return read_rows(PUBLISHED / name)


def test_the_published_table_holds_this_seed(loci):
    measured = Counter()
    for pair, rows in loci.alleles.items():
        for row in rows:
            wanted = loci.expected[pair][row["place_id"]][1]
            measured[(*pair, wanted, row["state"], row["reason"])] += 1
    table = {
        tuple(row[c] for c in ("source", "other", "expected", "reported", "reason")): int(
            row["places"]
        )
        for row in published("places.tsv")
        if row["seed"] == str(SEED) and row["indel_share"] == "0"
    }
    assert dict(measured) == table


@pytest.mark.parametrize("name", ["places.tsv", "held_out_seeds.tsv"])
def test_the_published_totals_and_what_they_say(name):
    sums: Counter = Counter()
    totals: Counter = Counter()
    for row in published(name):
        key = (row["indel_share"], row["expected"], row["reported"], row["reason"])
        (totals if row["seed"] == "total" else sums)[key] += int(row["places"])
    assert sums == totals and totals
    by_outcome: Counter = Counter()
    for (_share, expected, reported, _reason), places in totals.items():
        by_outcome[(expected, reported)] += places
    # every place is one event, and no state that the script states is wrong
    for expected, reported in by_outcome:
        assert expected != "?"
        assert reported in (expected, "unknown", "unresolved"), (expected, reported)
    for state in ("occupied", "empty", "with_introns"):
        assert by_outcome[(state, state)] > 0


# ---- small constructed cases


def place_row(**changes) -> dict:
    """A place of 500 bases at c:1001-1500, with flanks of 500 bases 150 bases away."""
    row = {
        "place_id": "A:c:1001-1500",
        "assembly": "A",
        "contig": "c",
        "start": 1001,
        "end": 1500,
        "length": 500,
        "strands": "+",
        "gene_ids": "g",
        "members": "t:1,2",
        "junctions": 2,
        "introns": 700,
        "junctions_with_introns_in_alignment": 0,
        "at_annotated_locus": ".",
        "left_flank": "ok",
        "left_flank_start": 351,
        "left_flank_end": 850,
        "right_flank": "ok",
        "right_flank_start": 1651,
        "right_flank_end": 2150,
    }
    return {**row, **changes}


def write_places(path, rows: list[dict]) -> None:
    lines = ["\t".join(locus_alleles.PLACE_COLUMNS)]
    lines += ["\t".join(str(row[c]) for c in locus_alleles.PLACE_COLUMNS) for row in rows]
    path.write_text("\n".join(lines) + "\n")


def sam(side: str, contig: str, position: int, cigar: str = "500=", flag: int = 0) -> str:
    return f"A:c:1001-1500|{side}\t{flag}\t{contig}\t{position}\t60\t{cigar}\t*\t0\t0\t*\t*\n"


HOME = sam("left", "c", 351) + sam("right", "c", 1651)


def compared(tmp_path, other: str, own: str = HOME, place: dict | None = None, options=()):
    write_places(tmp_path / "A.places.tsv", [place or place_row()])
    (tmp_path / "own.sam").write_text(own)
    (tmp_path / "other.sam").write_text(other)
    done = run_locus_script(
        "compare",
        tmp_path / "A.places.tsv",
        tmp_path / "own.sam",
        tmp_path / "other.sam",
        tmp_path / "out",
        *options,
    )
    assert done.returncode == 0, done.stderr
    (row,) = read_rows(tmp_path / "out.alleles.tsv")
    return row


# The left flank ends at base 10850 of the other assembly in every case, and the right
# one starts where the case says. In the source there are 800 bases between the flanks.
@pytest.mark.parametrize(
    ("right_start", "state", "reason"),
    [
        (11651, "occupied", "."),  # 800 bases between the flanks, as in the source
        (11671, "occupied", "."),  # 20 more, within the tolerance of 30
        (11151, "empty", "."),  # 300: the 500 bases of the place are not there
        (11001, "empty", "."),  # 150: nor are 150 bases of a tail and a target site
        (11251, "empty", "."),  # 400: the alignment ran 100 bases past the copy
        (10921, "unresolved", "size_differs"),  # 70: more is missing than a tail explains
        (11451, "unresolved", "size_differs"),  # 600: neither there nor gone
        (12351, "with_introns", "."),  # 1,500: the place and its 700 bases of introns
        (12451, "with_introns", "."),  # 100 more, within 20% of the introns
        (12651, "unresolved", "size_differs"),
        (10801, "unresolved", "flanks_out_of_order"),
    ],
)
def test_the_state_follows_from_the_bases_between_the_flanks(tmp_path, right_start, state, reason):
    row = compared(tmp_path, sam("left", "d", 10351) + sam("right", "d", right_start))
    assert (row["state"], row["reason"]) == (state, reason)
    assert (row["source_span"], row["other_span"]) == ("800", str(right_start - 10851))
    assert (row["other_contig"], row["other_strand"]) == ("d", "+")


def test_flanks_on_the_reverse_strand(tmp_path):
    # the right flank comes first on the other assembly, and both are reversed
    other = sam("right", "d", 20001, flag=16) + sam("left", "d", 21301, flag=16)
    row = compared(tmp_path, other)
    assert (row["state"], row["other_strand"], row["other_span"]) == ("occupied", "-", "800")
    assert (row["other_start"], row["other_end"]) == ("20501", "21300")
    # 500 bases fewer between them
    other = sam("right", "d", 20001, flag=16) + sam("left", "d", 20801, flag=16)
    assert compared(tmp_path, other)["state"] == "empty"
    # reversed, the end of the flank toward the place is the first thing in the CIGAR
    other = sam("right", "d", 20001, flag=16) + sam("left", "d", 21301, "30S470=", flag=16)
    assert compared(tmp_path, other)["reason"] == "left_flank_not_placed"
    other = sam("right", "d", 20001, flag=16) + sam("left", "d", 21301, "470=30S", flag=16)
    assert compared(tmp_path, other)["state"] == "occupied"


@pytest.mark.parametrize(
    ("other", "state", "reason"),
    [
        (
            sam("left", "d", 10351) + sam("right", "e", 11651),
            "unresolved",
            "flanks_on_different_contigs",
        ),
        (
            sam("left", "d", 10351) + sam("right", "d", 11651, flag=16),
            "unresolved",
            "flanks_on_different_strands",
        ),
        (sam("right", "d", 11651), "unknown", "left_flank_not_placed"),
        (sam("left", "d", 10351), "unknown", "right_flank_not_placed"),
        # two placements of the whole flank
        (
            sam("left", "d", 10351) + sam("left", "e", 5001, flag=256) + sam("right", "d", 11651),
            "unknown",
            "left_flank_not_unique",
        ),
        # a second alignment of half of the flank, at 86% identity
        (
            sam("left", "d", 10351)
            + sam("left", "e", 5001, "150S300=50X", flag=256)
            + sam("right", "d", 11651),
            "unknown",
            "left_flank_not_unique",
        ),
        # a second alignment of a fifth of it is no second placement
        (
            sam("left", "d", 10351)
            + sam("left", "e", 5001, "400S100=", flag=256)
            + sam("right", "d", 11651),
            "occupied",
            ".",
        ),
        # 88% identity is not placed
        (
            sam("left", "d", 10351, "440=60X") + sam("right", "d", 11651),
            "unknown",
            "left_flank_not_placed",
        ),
        # the far end of a flank may be left out, as where another insertion lies in it
        (
            sam("left", "d", 10601, "250S250=") + sam("right", "d", 11651, "250=250S"),
            "occupied",
            ".",
        ),
        # and fewer than 200 aligned bases are too few
        (
            sam("left", "d", 10661, "310S190=") + sam("right", "d", 11651),
            "unknown",
            "left_flank_not_placed",
        ),
        # the end toward the place must be aligned, to within 20 bases
        (
            sam("left", "d", 10351, "470=30S") + sam("right", "d", 11651),
            "unknown",
            "left_flank_not_placed",
        ),
    ],
)
def test_what_is_asked_of_the_two_flanks(tmp_path, other, state, reason):
    row = compared(tmp_path, other)
    assert (row["state"], row["reason"]) == (state, reason)


def test_bases_left_out_toward_the_place_are_counted_in_the_source(tmp_path):
    # the last 20 bases of the left flank are not aligned. The 800 bases between the
    # flanks and those 20 are between the aligned bases in the source, and 820 in the other.
    other = sam("left", "d", 10351, "480=20S") + sam("right", "d", 11651)
    row = compared(tmp_path, other)
    assert (row["state"], row["source_span"], row["other_span"]) == ("occupied", "820", "820")


def test_a_flank_must_lie_once_in_its_own_assembly(tmp_path):
    there = sam("left", "d", 10351) + sam("right", "d", 11651)
    # the left flank has a second placement in the source, as inside a copy or a repeat
    own = HOME + sam("left", "c", 90001, flag=256)
    assert compared(tmp_path, there, own=own)["reason"] == "left_flank_not_unique_in_source"
    # the right flank is placed once, and not where it was taken from
    own = sam("left", "c", 351) + sam("right", "c", 90001)
    assert compared(tmp_path, there, own=own)["reason"] == "right_flank_not_unique_in_source"
    own = sam("left", "c", 351)
    row = compared(tmp_path, there, own=own)
    assert (row["state"], row["reason"]) == ("unknown", "right_flank_not_placed_in_source")


def test_flanks_that_were_not_written_and_short_places(tmp_path):
    row = compared(
        tmp_path,
        sam("right", "d", 11651),
        own=sam("right", "c", 1651),
        place=place_row(left_flank="contig_end"),
    )
    assert (row["state"], row["reason"]) == ("unknown", "left_flank_at_contig_end")
    row = compared(
        tmp_path,
        sam("left", "d", 10351),
        own=sam("left", "c", 351),
        place=place_row(right_flank="gap"),
    )
    assert (row["state"], row["reason"]) == ("unknown", "right_flank_with_gap")
    # a place of 40 bases: with 40 bases fewer the site could be empty or the place
    # somewhat shorter, so "empty" is not said
    short = place_row(end=1040, length=40, right_flank_start=1191, right_flank_end=1690)
    own = sam("left", "c", 351) + sam("right", "c", 1191)
    row = compared(
        tmp_path, sam("left", "d", 10351) + sam("right", "d", 11151), own=own, place=short
    )
    assert (row["source_span"], row["other_span"]) == ("340", "300")
    assert (row["state"], row["reason"]) == ("unresolved", "size_differs")


def test_places_of_the_other_assembly_and_the_annotation(tmp_path):
    other_place = place_row(
        place_id="B:d:11001-11500", assembly="B", contig="d", start=11001, end=11500
    )
    write_places(tmp_path / "B.places.tsv", [other_place])
    (tmp_path / "annotation.tsv").write_text(
        "transcript_id\tcontig\tintron_start\tintron_end\n"
        "t\td\t11100\t11200\nt\td\t11300\t11400\nu\td\t500\t600\n"
    )
    options = (
        "--other-places",
        tmp_path / "B.places.tsv",
        "--annotation",
        tmp_path / "annotation.tsv",
    )
    row = compared(tmp_path, sam("left", "d", 10351) + sam("right", "d", 11651), options=options)
    assert (row["state"], row["other_places"], row["at_annotated_gene"]) == (
        "occupied",
        "B:d:11001-11500",
        "yes",
    )
    # an empty site with a place of the other assembly in it is not called empty
    row = compared(tmp_path, sam("left", "d", 10351) + sam("right", "d", 11151), options=options)
    assert (row["state"], row["reason"]) == ("unresolved", "place_in_other_at_empty_site")
    # elsewhere on the contig there is no place and no gene
    row = compared(tmp_path, sam("left", "d", 30351) + sam("right", "d", 31651), options=options)
    assert (row["state"], row["other_places"], row["at_annotated_gene"]) == ("occupied", ".", "no")
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert summary["states"]["occupied"] == 1 and summary["settings"]["min_placed"] == 200


def test_input_that_does_not_fit_is_refused(tmp_path):
    write_places(tmp_path / "A.places.tsv", [place_row()])
    (tmp_path / "own.sam").write_text(HOME)
    arguments = [
        "compare",
        tmp_path / "A.places.tsv",
        tmp_path / "own.sam",
        tmp_path / "other.sam",
        tmp_path / "out",
    ]
    # alignments without = and X
    (tmp_path / "other.sam").write_text(sam("left", "d", 10351, "500M"))
    done = run_locus_script(*arguments)
    assert done.returncode != 0 and "--eqx" in done.stderr
    # alignments of something that is no flank of these places
    (tmp_path / "other.sam").write_text(sam("left", "d", 10351).replace("A:c:1001", "A:c:7"))
    done = run_locus_script(*arguments)
    assert done.returncode != 0 and "not flanks" in done.stderr
    (tmp_path / "other.sam").write_text(sam("left", "d", 10351))
    done = run_locus_script(*arguments, "--min-identity", "1.5")
    assert done.returncode != 0 and "--min-identity" in done.stderr


JUNCTION_COLUMNS = (
    "gene_id transcript_id junction_index intron_length contig strand left_position "
    "right_position state block_start block_end alignment_intron_like at_annotated_locus"
).split()


def junction_table(path, rows: list[tuple]) -> None:
    lines = ["\t".join(JUNCTION_COLUMNS)]
    lines += ["\t".join(map(str, row)) for row in rows]
    path.write_text("\n".join(lines) + "\n")


def test_places_and_their_flanks(tmp_path):
    rows = [
        # a copy with two junctions, seen by two transcripts of the gene
        ("g", "t1", 1, 300, "c", "+", 2100, 2101, "no_intron", 2001, 2400, 0, "no"),
        ("g", "t1", 2, 400, "c", "+", 2250, 2251, "no_intron", 2001, 2400, 0, "no"),
        ("g", "t2", 1, 300, "c", "+", 2100, 2101, "no_intron", 2051, 2450, 0, "no"),
        # a junction with its intron is no place
        ("g", "t1", 1, 300, "c", "+", 5000, 5301, "intron_like", 4900, 5400, 2, "yes"),
        # an intron lost at a gene, 100 bases from the start of the contig
        ("h", "u", 3, 90, "c", "-", 180, 181, "no_intron", 101, 260, 4, "yes"),
        # a copy next to a gap in the assembly
        ("h", "u", 1, 90, "d", "+", 1500, 1501, "no_intron", 1401, 1600, 0, "no"),
    ]
    junction_table(tmp_path / "A.junctions.tsv", rows)
    contig_c = "ACGT" * 2000
    contig_d = "ACGT" * 450 + "N" * 10 + "ACGT" * 450
    write_fasta(tmp_path / "A.fa", {"c": contig_c, "d": contig_d})
    done = run_locus_script(
        "places", tmp_path / "A.junctions.tsv", tmp_path / "A.fa", tmp_path / "A"
    )
    assert done.returncode == 0, done.stderr
    places = {row["place_id"]: row for row in read_rows(tmp_path / "A.places.tsv")}
    assert list(places) == ["A:c:101-260", "A:c:2001-2450", "A:d:1401-1600"]
    copy = places["A:c:2001-2450"]
    assert (copy["members"], copy["junctions"], copy["introns"]) == ("t1:1,2;t2:1", "2", "700")
    assert (copy["length"], copy["junctions_with_introns_in_alignment"]) == ("450", "0")
    # 500 bases, 150 bases away from the place on each side
    assert (copy["left_flank"], copy["left_flank_start"], copy["left_flank_end"]) == (
        "ok",
        "1351",
        "1850",
    )
    assert (copy["right_flank"], copy["right_flank_start"], copy["right_flank_end"]) == (
        "ok",
        "2601",
        "3100",
    )
    lost = places["A:c:101-260"]
    assert (lost["junctions_with_introns_in_alignment"], lost["at_annotated_locus"]) == ("4", "yes")
    assert (lost["left_flank"], lost["right_flank"]) == ("contig_end", "ok")
    beside_gap = places["A:d:1401-1600"]
    assert (beside_gap["left_flank"], beside_gap["right_flank"]) == ("ok", "gap")
    flanks = fasta(tmp_path / "A.flanks.fa")
    assert sorted(flanks) == [
        "A:c:101-260|right",
        "A:c:2001-2450|left",
        "A:c:2001-2450|right",
        "A:d:1401-1600|left",
    ]
    assert flanks["A:c:2001-2450|left"] == contig_c[1350:1850]
    # a table that belongs to another assembly
    write_fasta(tmp_path / "B.fa", {"c": contig_c})
    done = run_locus_script(
        "places", tmp_path / "A.junctions.tsv", tmp_path / "B.fa", tmp_path / "B"
    )
    assert done.returncode != 0 and "no contig d" in done.stderr
