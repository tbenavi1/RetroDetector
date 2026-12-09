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
import random
import sys
from collections import Counter
from types import SimpleNamespace

import assembly_truth
import pytest
from assembly_truth import (
    ASSEMBLIES,
    LOCUS_SCRIPT,
    alleles_at,
    destination,
    expected_alleles,
    flank_alignments,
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
            label, wanted, where = loci.expected[pair][row["place_id"]]
            assert label != "?", row["place_id"]
            # what the script states is right, and otherwise it says that it cannot tell
            assert row["state"] in (wanted, "unknown"), (pair, row["place_id"], label)
            # and the stretch of the other assembly that it names is where the event
            # lies there, or where it would lie
            if row["state"] == wanted:
                assert destination(row, where) == "right", (pair, row["place_id"], label)
            outcomes[(wanted, row["state"])] += 1
    assert outcomes == {
        ("occupied", "occupied"): 44,
        ("occupied", "unknown"): 12,
        ("empty", "empty"): 10,
        ("empty", "unknown"): 2,
        ("with_introns", "with_introns"): 2,
    }
    for pair in loci.alleles:
        summary = json.loads((loci.root / f"{pair[0]}_at_{pair[1]}.summary.json").read_text())
        states = Counter(row["state"] for row in loci.alleles[pair])
        assert summary["places"] == len(loci.alleles[pair])
        assert {state: n for state, n in summary["states"].items() if n} == dict(states)


def test_the_scorer_checks_where_the_other_assembly_is_looked_at(loci):
    """A state can be right at the wrong place. Every other place of the same comparison
    with the same state is a decoy: its stretch must not pass for this one."""
    decoys = 0
    for pair, rows in loci.alleles.items():
        stated = [row for row in rows if row["state"] in ("occupied", "empty", "with_introns")]
        for row, decoy in itertools.permutations(stated, 2):
            if row["state"] != decoy["state"]:
                continue
            where = loci.expected[pair][row["place_id"]][2]
            moved = {**row, **{c: decoy[c] for c in ("other_contig", "other_start", "other_end")}}
            assert destination(moved, where) == "wrong", (pair, row["place_id"])
            decoys += 1
    assert decoys > 300
    # the two copies of one parent are the closest decoys: the same transcript and junctions
    pair = ("haplotype1", "haplotype2")
    first = allele_of(loci, *pair, "two_copies_ref")
    second = allele_of(loci, *pair, "ref_diverged_99")
    assert first["state"] == second["state"] == "occupied"
    where = loci.expected[pair][first["place_id"]][2]
    assert destination(first, where) == "right"
    # the right interval on another contig, and the right contig a little further on
    assert destination({**first, "other_contig": second["other_contig"]}, where) == "wrong"
    shifted = {**first, "other_start": int(first["other_end"]) + 1, "other_end": 10**6}
    assert destination(shifted, where) == "wrong"
    # and the right stretch on the other strand
    assert destination({**first, "other_strand": "-"}, where) == "wrong"
    # nothing reported, nothing checked
    unknown = next(row for row in loci.alleles[pair] if row["state"] == "unknown")
    assert destination(unknown, where) == "."


def test_the_sequence_and_the_junction_rows_bear_the_states_out(loci):
    for rows in loci.alleles.values():
        for row in rows:
            without = row["other_junctions_without_intron"]
            with_introns = row["other_junctions_with_intron"]
            if row["state"] == "occupied":
                assert "occupied" in row["size_fits"].split(",")
                assert float(row["shared_sequence"]) >= 0.5
                assert (int(without) > 0, with_introns) == (True, "0")
            elif row["state"] == "empty":
                assert row["size_fits"] == "empty"
                assert float(row["shared_without_overhang"]) <= 0.1
                assert (without, with_introns, row["other_places"]) == ("0", "0", ".")
            elif row["state"] == "with_introns":
                assert "with_introns" in row["size_fits"].split(",")
                assert (without, int(with_introns) > 0) == ("0", True)
            else:
                assert row["state"] == "unknown"
    # a copy whose alignment runs on past its end: those bases are at the empty site too
    row = allele_of(loci, "haplotype1", "reference", "nonref_het_3prime_truncated")
    assert (row["state"], row["shared_sequence"], row["shared_without_overhang"]) == (
        "empty",
        "0.14",
        "0.00",
    )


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
    """The same place, against the reference with a part cut off, written twice, or lost."""
    place = allele_of(loci, "haplotype1", "reference", "two_copies_nonref")
    assert place["state"] == "empty"
    reference = fasta(loci.root / "sim/reference.fa")
    contig, start, end = place["other_contig"], int(place["other_start"]), int(place["other_end"])
    (tmp_path / "no_rows.tsv").write_text(
        (loci.root / "truth.reference.junctions.tsv").read_text().splitlines()[0] + "\n"
    )

    def state(records: dict[str, str], row: dict = place, rows=None) -> tuple[str, str]:
        write_fasta(tmp_path / "other.fa", records)
        rows = alleles_at(
            loci.root,
            "haplotype1",
            "reference",
            other_fasta=tmp_path / "other.fa",
            other_junctions=rows,
        )
        (row,) = (r for r in rows if r["place_id"] == row["place_id"])
        return row["state"], row["reason"]

    def changed(first: int, last: int, sequence: str) -> dict[str, str]:
        """The reference with bases first..last of the contig replaced."""
        return {
            **reference,
            contig: reference[contig][: first - 1] + sequence + reference[contig][last:],
        }

    # the contig ends 100 bases after the site: the right flank is not there
    cut = {**reference, contig: reference[contig][: end + 100]}
    assert state(cut) == ("unknown", "right_flank_not_placed")
    # the sequence after the site is there a second time, on a contig of its own
    twice = {**reference, "extra": reference[contig][end : end + 700]}
    assert state(twice) == ("unknown", "right_flank_not_unique")
    # 400 more bases at the site: neither the place nor an empty site
    assert state(changed(end + 1, end, "ACGT" * 100)) == ("unresolved", "size_differs")
    # the bases of the site are not known: as many Ns as the site has bases
    assert state(changed(start, end, "N" * (end - start + 1))) == ("unknown", "gap_between_flanks")
    # and the reference as it is
    assert state(reference) == ("empty", ".")

    # the other copy of the same parent, which the reference holds
    copy = allele_of(loci, "haplotype1", "reference", "two_copies_ref")
    assert copy["state"] == "occupied"
    contig, start, end = copy["other_contig"], int(copy["other_start"]), int(copy["other_end"])
    # other bases in its place, as many: the size says "occupied" and nothing else does
    filler = "".join(random.Random(3).choice("ACGT") for _ in range(end - start - 299))
    replaced = changed(start + 150, end - 150, filler)
    assert state(replaced, copy, tmp_path / "no_rows.tsv") == (
        "unresolved",
        "other_sequence_of_the_same_size",
    )
    # with the junction rows of the reference as it was, the sequence still objects
    assert state(replaced, copy) == ("unresolved", "junctions_in_other_and_sequence_differs")
    # a gap inside the copy
    assert state(changed(start + 200, start + 209, "N" * 10), copy) == (
        "unknown",
        "gap_between_flanks",
    )


def test_an_intron_lost_at_a_gene_with_one_intron(loci, tmp_path, monkeypatch):
    """The alignment alone cannot tell this from a copy: it shows one junction without
    its intron and no other junction. The flanks lie at the gene."""
    simulation = loci.simulation
    busy = {event.transcript_id for event in simulation.events}
    genes = [
        t for t in simulation.transcripts if len(t.junctions) == 1 and t.transcript_id not in busy
    ]
    reference = fasta(loci.root / "sim/reference.fa")
    monkeypatch.setitem(assembly_truth.ASSEMBLIES, "edited", "edited.fa")
    outcomes = Counter()
    for transcript in genes:
        (junction,) = transcript.junctions
        sequence = reference[transcript.contig]
        without = sequence[: junction.intron_start - 1] + sequence[junction.intron_end :]
        write_fasta(loci.root / "sim/edited.fa", {**reference, transcript.contig: without})
        (loci.root / "edited.on_edited.sam").unlink(missing_ok=True)
        junction_rows(simulation, loci.root, "edited")
        places = places_of(loci.root, "edited")
        (place,) = (p for p in places if p["members"] == f"{transcript.transcript_id}:1")
        assert int(place["junctions_with_introns_in_alignment"]) == 0
        (row,) = (
            row
            for row in alleles_at(loci.root, "edited", "reference")
            if row["place_id"] == place["place_id"]
        )
        outcomes[(row["state"], row["reason"], row["at_annotated_gene"])] += 1
        if row["state"] == "unknown":
            continue
        intron = junction.intron_end - junction.intron_start + 1
        assert int(row["other_span"]) - int(row["source_span"]) == intron == int(row["introns"])
    # one of these genes has a flank that lies a second time in the genome, in part: a
    # simulated event copied the sequence next to the gene
    assert outcomes == {
        ("with_introns", ".", "yes"): len(genes) - 1,
        ("unknown", "right_flank_not_unique_in_source", "."): 1,
    }
    assert len(genes) > 1


# ---- the published tables


def published(name: str) -> list[dict[str, str]]:
    return read_rows(PUBLISHED / name)


def test_the_published_table_holds_this_seed(loci):
    measured = Counter()
    for pair, rows in loci.alleles.items():
        for row in rows:
            _label, wanted, where = loci.expected[pair][row["place_id"]]
            key = (*pair, wanted, row["state"], row["reason"], destination(row, where))
            measured[key] += 1
    columns = ("source", "other", "expected", "reported", "reason", "destination")
    table = {
        tuple(row[c] for c in columns): int(row["places"])
        for row in published("places.tsv")
        if row["seed"] == str(SEED) and row["indel_share"] == "0"
    }
    assert dict(measured) == table


@pytest.mark.parametrize(
    ("name", "seeds"),
    [
        ("places.tsv", [*range(11, 16), *range(21, 41), *range(61, 101)]),
        ("held_out_seeds.tsv", range(101, 111)),
    ],
)
def test_the_published_totals_and_what_they_say(name, seeds):
    sums: Counter = Counter()
    totals: Counter = Counter()
    seen = set()
    for row in published(name):
        key = tuple(
            row[c] for c in ("indel_share", "expected", "reported", "reason", "destination")
        )
        (totals if row["seed"] == "total" else sums)[key] += int(row["places"])
        seen.add(row["seed"])
    assert sums == totals and totals
    assert seen == {*map(str, seeds), "total"}
    by_outcome: Counter = Counter()
    for (_share, expected, reported, _reason, found), places in totals.items():
        by_outcome[(expected, reported)] += places
        # a state is stated together with the right stretch of the other assembly,
        # and no stretch is the wrong one
        stated = reported in ("occupied", "empty", "with_introns")
        assert found == ("right" if stated else "."), (expected, reported, found)
    # every place is one event, and no state that the script states is wrong
    for expected, reported in by_outcome:
        assert expected != "?"
        assert reported in (expected, "unknown", "unresolved"), (expected, reported)
    for state in ("occupied", "empty", "with_introns"):
        assert by_outcome[(state, state)] > 0


# ---- small constructed cases
#
# Assembly A is one contig, c, of random bases. A place of ``length`` bases starts at
# base 1001. Its flanks are 500 bases each and lie 150 bases away from it. The other
# assembly is one contig, d: 10,350 random bases, the left flank, whatever the case puts
# between the flanks, the right flank, and 500 more bases. So the left flank ends at
# base 10850 of d in every case, and the place, when it is there, starts at base 11001.

RANDOM = random.Random(20261208)


def bases(length: int) -> str:
    return "".join(RANDOM.choice("ACGT") for _ in range(length))


def changed(sequence: str, positions) -> str:
    """The sequence with another base at each of the positions."""
    other = {"A": "C", "C": "G", "G": "T", "T": "A"}
    return "".join(other[b] if i in positions else b for i, b in enumerate(sequence))


def reverse(sequence: str) -> str:
    return sequence.translate(locus_alleles.COMPLEMENT)[::-1]


SOURCE = bases(5000)
START, END = bases(10350), bases(500)
LEFT, BEFORE = SOURCE[350:850], SOURCE[850:1000]
PLACE, AFTER = SOURCE[1000:1500], SOURCE[1500:1650]


def right_flank(length: int = 500) -> str:
    return SOURCE[1150 + length : 1650 + length]


def other_contig(between: str, length: int = 500) -> str:
    return START + LEFT + between + right_flank(length) + END


def place_row(length: int = 500, **changes) -> dict:
    """A place of ``length`` bases at c:1001, with flanks of 500 bases 150 bases away."""
    row = {
        "place_id": "A:c:1001-1500",
        "assembly": "A",
        "contig": "c",
        "start": 1001,
        "end": 1000 + length,
        "length": length,
        "strands": "+",
        "gene_ids": "g",
        "members": "t:1,2",
        "members_set_aside": ".",
        "set_aside": ".",
        "junctions": 2,
        "junctions_not_set_aside": 2,
        "introns": 700,
        "junctions_with_introns_in_alignment": 0,
        "at_annotated_locus": ".",
        "left_flank": "ok",
        "left_flank_start": 351,
        "left_flank_end": 850,
        "right_flank": "ok",
        "right_flank_start": 1151 + length,
        "right_flank_end": 1650 + length,
    }
    row.update(changes)
    # unless a test says otherwise, every junction lies on the strand of the place, and
    # no junction is set aside
    if "member_strands" not in changes:
        row["member_strands"] = ";".join(
            f"{name}:{','.join(row['strands'] for _ in indexes.split(','))}"
            for name, _, indexes in (m.rpartition(":") for m in row["members"].split(";"))
        )
    if "member_introns" not in changes:
        # the two junctions of the place have introns of 300 and 400 bases
        lengths = {"1": 300, "2": 400}
        row["member_introns"] = ";".join(
            f"{name}:{','.join(str(lengths.get(index, 300)) for index in indexes.split(','))}"
            for name, _, indexes in (m.rpartition(":") for m in row["members"].split(";"))
        )
    return row


def write_places(path, rows: list[dict]) -> None:
    lines = ["\t".join(locus_alleles.PLACE_COLUMNS)]
    lines += ["\t".join(str(row[c]) for c in locus_alleles.PLACE_COLUMNS) for row in rows]
    path.write_text("\n".join(lines) + "\n")


def sam(side: str, contig: str, position: int, cigar: str = "500=", flag: int = 0) -> str:
    return f"A:c:1001-1500|{side}\t{flag}\t{contig}\t{position}\t60\t{cigar}\t*\t0\t0\t*\t*\n"


def home(length: int = 500) -> str:
    """The two flanks where they were taken from."""
    return sam("left", "c", 351) + sam("right", "c", 1151 + length)


HOME = home()
OCCUPIED = BEFORE + PLACE + AFTER
# the two junctions of the place, 100 and 300 bases into it, as the junction script
# reports them for the other assembly: transcript, junction, contig, the bases on
# either side, and the state
COPY = (("t", 1, "d", 11100, 11101, "no_intron"), ("t", 2, "d", 11300, 11301, "no_intron"))
ROW_COLUMNS = ("transcript_id", "junction_index", "contig", "left_position", "right_position")


def write_rows(path, rows) -> None:
    """Rows are written on the forward strand unless they name a strand themselves."""
    lines = ["\t".join((*ROW_COLUMNS, "state", "strand"))]
    lines += ["\t".join(map(str, row if len(row) == 7 else (*row, "+"))) for row in rows]
    path.write_text("\n".join(lines) + "\n")


def compare_arguments(tmp_path) -> list:
    return [
        "compare",
        tmp_path / "A.places.tsv",
        tmp_path / "out",
        "--own-sam",
        tmp_path / "own.sam",
        "--other-sam",
        tmp_path / "other.sam",
        "--source-assembly",
        tmp_path / "A.fa",
        "--other-assembly",
        tmp_path / "B.fa",
        "--other-junctions",
        tmp_path / "B.junctions.tsv",
    ]


def compared(
    tmp_path,
    between: str = OCCUPIED,
    rows=COPY,
    other: str | None = None,
    own: str | None = None,
    place: dict | None = None,
    contigs: dict | None = None,
    source: str = SOURCE,
    options=(),
):
    """The row of the one place. ``between`` is what the other assembly holds between the
    flanks and ``rows`` its junction rows. ``other`` and ``contigs`` replace the flank
    alignments and the other assembly that follow from ``between``."""
    place = place or place_row()
    length = int(place["length"])
    write_places(tmp_path / "A.places.tsv", [place])
    write_fasta(tmp_path / "A.fa", {"c": source})
    write_fasta(tmp_path / "B.fa", contigs or {"d": other_contig(between, length)})
    write_rows(tmp_path / "B.junctions.tsv", rows)
    (tmp_path / "own.sam").write_text(home(length) if own is None else own)
    if other is None:
        other = sam("left", "d", 10351) + sam("right", "d", 10851 + len(between))
    (tmp_path / "other.sam").write_text(other)
    done = run_locus_script(*compare_arguments(tmp_path), *options)
    assert done.returncode == 0, done.stderr
    (row,) = read_rows(tmp_path / "out.alleles.tsv")
    return row


# the place with its two introns, of 300 and ``second`` bases, and the rows for them
def with_introns(second: int = 400) -> tuple[str, tuple]:
    between = BEFORE + PLACE[:100] + bases(300) + PLACE[100:300] + bases(second) + PLACE[300:]
    rows = (
        ("t", 1, "d", 11100, 11401, "intron_like"),
        ("t", 2, "d", 11600, 11601 + second, "intron_like"),
    )
    return between + AFTER, rows


@pytest.mark.parametrize(
    ("between", "rows", "fits", "state", "reason"),
    [
        # 800 bases between the flanks as in the source, and the two junctions
        (OCCUPIED, COPY, "occupied", "occupied", "."),
        # 20 more, within the tolerance of 30
        (BEFORE + PLACE + bases(20) + AFTER, COPY, "occupied", "occupied", "."),
        # 300: the 500 bases of the place are not there
        (BEFORE + AFTER, (), "empty", "empty", "."),
        # 150: nor are 150 bases of a tail and a target site
        (BEFORE[:75] + AFTER[75:], (), "empty", "empty", "."),
        # 400: the alignment ran 100 bases past the copy, and those bases are there
        (BEFORE + PLACE[:100] + AFTER, (), "empty", "empty", "."),
        (BEFORE + PLACE[400:] + AFTER, (), "empty", "empty", "."),
        # 70: more is missing than a tail explains
        (BEFORE[:35] + AFTER[115:], (), ".", "unresolved", "size_differs"),
        # 600: neither there nor gone
        (BEFORE + bases(300) + AFTER, (), ".", "unresolved", "size_differs"),
        # 1,500: the place and its 700 bases of introns
        (*with_introns(), "with_introns", "with_introns", "."),
        # 100 more, within 20% of the introns
        (*with_introns(500), "with_introns", "with_introns", "."),
        (*with_introns(700), ".", "unresolved", "introns_in_other_and_size_differs"),
    ],
)
def test_size_sequence_and_junctions_together_give_the_state(
    tmp_path, between, rows, fits, state, reason
):
    row = compared(tmp_path, between, rows)
    assert (row["size_fits"], row["state"], row["reason"]) == (fits, state, reason)
    assert (row["source_span"], row["other_span"]) == ("800", str(len(between)))
    assert (row["other_contig"], row["other_strand"]) == ("d", "+")
    assert (row["other_start"], row["other_end"]) == ("10851", str(10850 + len(between)))


def test_the_size_alone_gives_no_state(tmp_path):
    """Each of these has a size that fits a state, and is something else."""
    # the place is there, and the junction script found nothing in it
    row = compared(tmp_path, OCCUPIED, ())
    assert (row["size_fits"], row["shared_sequence"]) == ("occupied", "1.00")
    assert (row["state"], row["reason"]) == (
        "unresolved",
        "sequence_in_other_without_junction_rows",
    )
    # as many bases as the place, of another sequence
    other = BEFORE + bases(500) + AFTER
    row = compared(tmp_path, other, ())
    assert (row["size_fits"], row["shared_sequence"]) == ("occupied", "0.00")
    assert (row["state"], row["reason"]) == ("unresolved", "other_sequence_of_the_same_size")
    # and with junction rows there that the sequence does not bear out
    row = compared(tmp_path, other, COPY)
    assert row["reason"] == "junctions_in_other_and_sequence_differs"
    # the size of an empty site, with 100 bases from the middle of the place still there.
    # At an end of the place they could be bases past the end of a copy. Here they cannot.
    row = compared(tmp_path, BEFORE + PLACE[200:300] + AFTER, ())
    # 86 of the 386 words of the place that are left without 100 bases at its ends, and
    # one more when the base next to the 100 happens to be the same
    assert row["size_fits"] == "empty" and row["shared_without_overhang"] in ("0.22", "0.23")
    assert (row["state"], row["reason"]) == ("unresolved", "part_of_the_sequence_at_an_empty_site")
    # the size of the place, and a junction with its intron beside one without
    mixed = (COPY[0], ("t", 2, "d", 11300, 11361, "intron_like"))
    row = compared(tmp_path, OCCUPIED, mixed)
    assert row["reason"] == "junctions_with_and_without_introns_in_other"
    # junction rows of the same transcript elsewhere do not count
    elsewhere = (("t", 1, "d", 5100, 5101, "no_intron"), ("t", 1, "e", 11100, 11101, "no_intron"))
    row = compared(tmp_path, OCCUPIED, elsewhere)
    assert row["reason"] == "sequence_in_other_without_junction_rows"
    assert row["other_junctions_without_intron"] == "0"


def test_a_copy_of_100_bases_beside_a_deletion_is_not_an_empty_site(tmp_path):
    """The other assembly holds the copy and lacks 100 bases of the margin beside it.
    It has 100 bases fewer between the flanks, as it would without the copy."""
    place = place_row(100, members="t:1", junctions=1, introns=300)
    copy, after = SOURCE[1000:1100], SOURCE[1100:1250]
    rows = (("t", 1, "d", 10940, 10941, "no_intron"),)
    row = compared(tmp_path, BEFORE[100:] + copy + after, rows, place=place)
    assert (row["source_span"], row["other_span"], row["size_fits"]) == ("400", "300", "empty")
    # the copy lies 100 bases from where the flanks put it, and so does its junction
    assert (row["state"], row["reason"]) == (
        "unresolved",
        "junction_rows_in_other_beside_where_the_place_would_lie",
    )
    assert row["shared_sequence"] == "1.00"
    # and when the junction script has no row for it, the sequence still says so
    row = compared(tmp_path, BEFORE[100:] + copy + after, (), place=place)
    assert (row["state"], row["reason"]) == (
        "unresolved",
        "sequence_in_other_without_junction_rows",
    )
    # the same 100 bases fewer, without the copy
    row = compared(tmp_path, BEFORE + after, (), place=place)
    assert (row["size_fits"], row["state"]) == ("empty", "empty")
    assert (row["one_stretch_left_out"], row["left_out_in_source"]) == ("1.00", "1001-1100")


def test_a_diverged_copy_beside_a_deletion_is_not_an_empty_site(tmp_path):
    """Found by the review agent. The copy is there with six of its 100 bases changed,
    so that no word of 15 bases is left of it, and 100 bases of the margin are gone.
    The size is that of an empty site, and no word of the place is found."""
    place = place_row(100, members="t:1", junctions=1, introns=300)
    copy, after = SOURCE[1000:1100], SOURCE[1100:1250]
    diverged = changed(copy, (14, 29, 43, 57, 71, 85))
    assert sum(a != b for a, b in zip(copy, diverged, strict=True)) == 6
    # whichever 100 bases of the margin are gone, the bases left out are not the place
    for kept in (BEFORE[100:], BEFORE[:20] + BEFORE[120:], BEFORE[:50]):
        row = compared(tmp_path, kept + diverged + after, (), place=place)
        assert (row["size_fits"], row["shared_sequence"]) == ("empty", "0.00")
        assert float(row["one_stretch_left_out"]) > 0.9
        assert (row["state"], row["reason"]) == ("unresolved", "bases_left_out_beside_the_place")
    row = compared(tmp_path, BEFORE[:50] + diverged + after, (), place=place)
    assert row["left_out_in_source"] == "901-1000"
    # the same site without the copy, with the same differences nowhere and in the margins
    row = compared(tmp_path, BEFORE + after, (), place=place)
    assert (row["state"], row["left_out_in_source"]) == ("empty", "1001-1100")
    margins = changed(BEFORE, (30, 90)) + changed(after, (40, 120))
    row = compared(tmp_path, margins, (), place=place)
    assert (row["state"], row["one_stretch_left_out"]) == ("empty", "0.97")
    # a base more and a base fewer in the margins of the other assembly
    row = compared(
        tmp_path, BEFORE[:60] + "A" + BEFORE[60:] + after[:70] + after[71:], (), place=place
    )
    assert (row["state"], row["left_out_in_source"]) == ("empty", "1001-1100")
    # and a tail and a duplicated target site that the other assembly lacks as well
    row = compared(tmp_path, BEFORE[:138] + after[30:], (), place=place)
    assert (row["state"], row["left_out_in_source"]) == ("empty", "989-1130")


def test_a_copy_with_bases_added_beside_a_deletion_is_not_an_empty_site(tmp_path):
    """Found by the review agent. The copy has 30 more bases at its junction, and 130
    bases of the margin are gone. The junction script reports the junction there with a
    gap that is neither none nor the intron."""
    place = place_row(100, members="t:1", junctions=1, introns=300)
    copy, after = SOURCE[1000:1100], SOURCE[1100:1250]
    between = BEFORE[130:] + copy[:50] + bases(30) + copy[50:] + after
    rows = (("t", 1, "d", 10920, 10951, "other_gap"),)
    row = compared(tmp_path, between, rows, place=place)
    assert (row["source_span"], row["other_span"], row["size_fits"]) == ("400", "300", "empty")
    assert (row["state"], row["reason"]) == (
        "unresolved",
        "junction_rows_in_other_beside_where_the_place_would_lie",
    )
    # the same with a copy that has no word of 15 bases in common with the place: a row
    # of the junction script in any state speaks against an empty site
    diverged = changed(copy, (14, 29, 43, 57, 71, 85))
    between = BEFORE[130:] + diverged[:50] + bases(30) + diverged[50:] + after
    row = compared(tmp_path, between, rows, place=place)
    assert (row["shared_sequence"], row["state"], row["reason"]) == (
        "0.00",
        "unresolved",
        "junction_rows_at_an_empty_site",
    )
    # and without the row, the other assembly is not the source with one stretch left out
    row = compared(tmp_path, between, (), place=place)
    assert (row["state"], row["reason"]) == (
        "unresolved",
        "not_the_source_with_one_stretch_left_out",
    )
    assert float(row["one_stretch_left_out"]) < 0.8


def left_out(source: str, other: str, place: tuple[int, int]) -> tuple:
    found = locus_alleles.one_deletion(source, other, place)
    return round(found["share"], 4), found["start"], found["end"]


def test_the_other_assembly_as_the_source_with_one_stretch_left_out():
    source = bases(400)
    # nothing left out of the middle but 100 bases
    assert left_out(source, source[:150] + source[250:], (150, 250)) == (1.0, 150, 250)
    # the cut can lie anywhere in a repeated stretch. The one nearest to the place is taken.
    repeated = source[:150] + "ACGTACGTACGT" + source[150:250] + "ACGTACGTACGT" + source[250:]
    other = source[:150] + "ACGTACGTACGT" + source[250:]
    assert left_out(repeated, other, (162, 274)) == (1.0, 162, 274)
    assert left_out(repeated, other, (150, 262)) == (1.0, 150, 262)
    # a mismatch costs two of the bases, and nothing lies between the flanks at all
    one_changed = changed(source[:150], {7}) + source[250:]
    assert left_out(source, one_changed, (150, 250)) == (round(298 / 300, 4), 150, 250)
    assert left_out(source, "", (150, 250)) == (1.0, 0, 400)
    # unrelated sequence is explained by nothing
    assert left_out(source, bases(300), (150, 250))[0] < 0.2
    # the ways of laying the stretch that score nearly as well lie a few bases apart,
    # here and at the repeated 12 bases
    as_good = locus_alleles.one_deletion(source, source[:150] + source[250:], (150, 250))["as_good"]
    assert (150, 250) in as_good
    assert all(abs(start - 150) <= 20 and abs(end - 250) <= 20 for start, end in as_good)
    as_good = locus_alleles.one_deletion(repeated, other, (162, 262))["as_good"]
    assert {(150, 262), (162, 274)} <= set(as_good)
    assert all(130 <= start <= 182 for start, _end in as_good)
    # The same 100 bases twice, side by side, and once in the other assembly: the stretch
    # can be either of the two, and anything between
    unit = source[150:250]
    twice = source[:250] + unit + source[250:]
    found = locus_alleles.one_deletion(twice, source, (150, 250))
    assert (found["share"], found["start"], found["end"]) == (1.0, 150, 250)
    assert {(150, 250), (200, 300), (250, 350)} <= set(found["as_good"])


def tandem_places(tmp_path, retained: str) -> list[dict]:
    """Two places of 100 bases side by side that hold the same sequence, at c:1001-1100
    and c:1101-1200, and the other assembly with ``retained`` in place of both."""
    unit = SOURCE[1000:1100]
    source = SOURCE[:1100] + unit + SOURCE[1200:]
    other = START + source[350:1000] + retained + source[1200:1850] + END
    places = [
        place_row(
            100,
            place_id=f"A:c:{start}-{start + 99}",
            start=start,
            end=start + 99,
            members="t:1",
            junctions=1,
            introns=300,
            left_flank_start=start - 650,
            left_flank_end=start - 151,
            right_flank_start=start + 250,
            right_flank_end=start + 749,
        )
        for start in (1001, 1101)
    ]
    write_places(tmp_path / "A.places.tsv", places)
    write_fasta(tmp_path / "A.fa", {"c": source})
    write_fasta(tmp_path / "B.fa", {"d": other})
    write_rows(tmp_path / "B.junctions.tsv", ())
    own = there = ""
    for place in places:
        start = int(place["start"])
        for side, at in (("left", start - 650), ("right", start + 250)):
            record = sam(side, "c", at).replace("A:c:1001-1500", place["place_id"])
            own += record
            # in the other assembly everything after the retained sequence lies
            # 100 bases minus what is retained further left
            shift = 10000 if side == "left" else 10000 - 200 + len(retained)
            there += record.replace(f"\tc\t{at}\t", f"\td\t{at + shift}\t")
    (tmp_path / "own.sam").write_text(own)
    (tmp_path / "other.sam").write_text(there)
    done = run_locus_script(*compare_arguments(tmp_path))
    assert done.returncode == 0, done.stderr
    return read_rows(tmp_path / "out.alleles.tsv")


def test_one_of_two_copies_side_by_side_is_gone_and_no_one_can_say_which(tmp_path):
    """Found by the review agent. The source holds the same 100 bases twice, side by
    side. The other assembly holds them once, with six bases changed. It could be the
    first copy without the second, or the second without the first: the two give the
    very same sequence. The first copy was called empty and the second was not."""
    unit = SOURCE[1000:1100]
    rows = tandem_places(tmp_path, changed(unit, range(14, 100, 15)))
    for row in rows:
        assert (row["source_span"], row["other_span"], row["size_fits"]) == ("400", "300", "empty")
        assert row["shared_sequence"] == "0.00" and float(row["one_stretch_left_out"]) > 0.9
        assert (row["state"], row["reason"]) == (
            "unresolved",
            "the_place_or_the_same_sequence_beside_it",
        ), row["place_id"]
        first, last = map(int, row["left_out_could_start"].split("-"))
        assert first <= 1001 and last >= 1101
    # with the copy unchanged in the other assembly, the words of the place are there
    for row in tandem_places(tmp_path, unit):
        assert (row["shared_sequence"], row["state"]) == ("1.00", "unresolved")
    # with both copies gone there is nothing to tell apart: each place is absent
    for row in tandem_places(tmp_path, ""):
        assert (row["source_span"], row["other_span"]) == ("400", "200")
        assert (row["size_fits"], row["state"], row["reason"]) == ("empty", "empty", ".")


def test_a_breakpoint_that_can_be_written_in_several_ways_is_still_an_empty_site(tmp_path):
    """The other side of the rule about two copies: a copy between two copies of a short
    duplicated target site is gone with one of them, and it does not matter which."""
    site = "ACGGTCATTGCA"
    copy = SOURCE[1000:1100]
    source = SOURCE[:988] + site + copy + site + SOURCE[1112:]
    place = place_row(100, members="t:1", junctions=1, introns=300)
    between = source[850:988] + site + source[1112:1250]
    row = compared(tmp_path, between, (), place=place, source=source)
    assert (row["source_span"], row["other_span"]) == ("400", "288")
    assert (row["state"], row["one_stretch_left_out"]) == ("empty", "1.00")
    first, last = map(int, row["left_out_could_start"].split("-"))
    assert first <= 989 and last >= 1001 and last - first < 40
    # a single copy with nothing like it beside it, as before
    row = compared(tmp_path, BEFORE + SOURCE[1100:1250], (), place=place)
    assert (row["state"], row["left_out_in_source"]) == ("empty", "1001-1100")


def test_missing_sequence_between_the_flanks_is_unknown(tmp_path):
    """A gap in the other assembly is not an empty site."""
    row = compared(tmp_path, "N" * 300, ())
    assert (row["size_fits"], row["state"], row["reason"]) == (
        "empty",
        "unknown",
        "gap_between_flanks",
    )
    # one N is enough, in lower case too
    row = compared(tmp_path, BEFORE + "n" + AFTER[1:], ())
    assert (row["state"], row["reason"]) == ("unknown", "gap_between_flanks")
    assert compared(tmp_path, BEFORE + PLACE[:250] + "N" * 250 + AFTER)["state"] == "unknown"
    # the same site without a gap
    assert compared(tmp_path, BEFORE + AFTER, ())["state"] == "empty"
    # a gap between the place and a flank in the source assembly
    gapped = SOURCE[:900] + "N" + SOURCE[901:]
    row = compared(tmp_path, BEFORE + AFTER, (), source=gapped)
    assert (row["state"], row["reason"]) == ("unknown", "gap_between_flanks_in_source")


def test_flanks_on_the_reverse_strand(tmp_path):
    # the right flank comes first on the other assembly, and both are reversed
    def reversed_contig(between: str) -> dict:
        return {"d": bases(20000) + reverse(LEFT + between + right_flank()) + END}

    other = sam("right", "d", 20001, flag=16) + sam("left", "d", 21301, flag=16)
    rows = (
        ("t", 1, "d", 21051, 21050, "no_intron", "-"),
        ("t", 2, "d", 20851, 20850, "no_intron", "-"),
    )
    row = compared(tmp_path, rows=rows, other=other, contigs=reversed_contig(OCCUPIED))
    assert (row["state"], row["other_strand"], row["other_span"]) == ("occupied", "-", "800")
    assert (row["other_start"], row["other_end"]) == ("20501", "21300")
    assert row["shared_sequence"] == "1.00"
    # the junctions of the place must lie there on the strand that the flanks give
    forward_rows = tuple(row[:6] for row in rows)
    row = compared(tmp_path, rows=forward_rows, other=other, contigs=reversed_contig(OCCUPIED))
    assert (row["state"], row["other_junctions_without_intron"]) == ("unresolved", "0")
    assert row["reason"] == "junction_rows_in_other_beside_where_the_place_would_lie"
    # the same bases as they lie in the source are another sequence on this strand
    forward = {"d": bases(20000) + reverse(right_flank()) + OCCUPIED + reverse(LEFT) + END}
    row = compared(tmp_path, rows=rows, other=other, contigs=forward)
    assert (row["shared_sequence"], row["state"]) == ("0.00", "unresolved")
    # 500 bases fewer between them
    other = sam("right", "d", 20001, flag=16) + sam("left", "d", 20801, flag=16)
    row = compared(tmp_path, rows=(), other=other, contigs=reversed_contig(BEFORE + AFTER))
    assert row["state"] == "empty"
    # reversed, the end of the flank toward the place is the first thing in the CIGAR
    other = sam("right", "d", 20001, flag=16) + sam("left", "d", 21301, "30S470=", flag=16)
    row = compared(tmp_path, rows=rows, other=other, contigs=reversed_contig(OCCUPIED))
    assert row["reason"] == "left_flank_not_placed"
    other = sam("right", "d", 20001, flag=16) + sam("left", "d", 21301, "470=30S", flag=16)
    row = compared(tmp_path, rows=rows, other=other, contigs=reversed_contig(OCCUPIED))
    assert row["state"] == "occupied"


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
        (sam("left", "d", 10351) + sam("right", "d", 10801), "unresolved", "flanks_out_of_order"),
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
    row = compared(tmp_path, other=other)
    assert (row["state"], row["reason"]) == (state, reason)


def test_bases_left_out_toward_the_place_are_counted_in_the_source(tmp_path):
    # the last 20 bases of the left flank are not aligned. The 800 bases between the
    # flanks and those 20 are between the aligned bases in the source, and 820 in the other.
    other = sam("left", "d", 10351, "480=20S") + sam("right", "d", 11651)
    row = compared(tmp_path, other=other)
    assert (row["state"], row["source_span"], row["other_span"]) == ("occupied", "820", "820")


def test_a_flank_must_lie_once_in_its_own_assembly(tmp_path):
    # the left flank has a second placement in the source, as inside a copy or a repeat
    own = HOME + sam("left", "c", 90001, flag=256)
    assert compared(tmp_path, own=own)["reason"] == "left_flank_not_unique_in_source"
    # the right flank is placed once, and not where it was taken from
    own = sam("left", "c", 351) + sam("right", "c", 90001)
    assert compared(tmp_path, own=own)["reason"] == "right_flank_not_unique_in_source"
    own = sam("left", "c", 351)
    row = compared(tmp_path, own=own)
    assert (row["state"], row["reason"]) == ("unknown", "right_flank_not_placed_in_source")


def test_the_aligner_shows_a_second_copy_of_half_a_flank(tmp_path):
    """Found by the review agent. The rule against a second placement can only see what
    the aligner writes. Without ``-P``, minimap2 drops an alignment that scores under 0.8
    of the best one, and so drops a second copy of 260 of the 500 bases of a flank."""
    pytest.importorskip("mappy", reason="needs minimap2's Python module")
    write_fasta(tmp_path / "A.fa", {"c": SOURCE})
    write_fasta(
        tmp_path / "flanks.fa", {"A:c:1001-1500|left": LEFT, "A:c:1001-1500|right": right_flank()}
    )
    own = flank_alignments(tmp_path / "A.fa", tmp_path / "flanks.fa")

    def judged(second_copy: str, every_chain: bool = True) -> tuple[str, str]:
        contigs = {"d": other_contig(OCCUPIED), "e": bases(2000) + second_copy + bases(2000)}
        write_fasta(tmp_path / "other.fa", contigs)
        there = flank_alignments(tmp_path / "other.fa", tmp_path / "flanks.fa", every_chain)
        row = compared(tmp_path, other=there, own=own, contigs=contigs)
        return row["state"], row["reason"]

    assert judged("") == ("occupied", ".")
    assert judged(LEFT[120:380]) == ("unknown", "left_flank_not_unique")
    assert judged(right_flank()[:260]) == ("unknown", "right_flank_not_unique")
    # a copy of a fifth of the flank is no second placement
    assert judged(LEFT[200:300]) == ("occupied", ".")
    # as minimap2 aligns without -P, the second copy of half the flank is not written
    assert judged(LEFT[120:380], every_chain=False) == ("occupied", ".")
    # What no option shows: a second copy that the seeds of the preset do not find, or
    # whose alignment scores under 100. Here every tenth base of 300 differs, so no
    # stretch of 19 bases is shared. The place is judged as if the flank lay once.
    apart = changed(LEFT[100:400], range(0, 300, 10))
    assert judged(apart) == ("occupied", ".")


def test_flanks_that_were_not_written_and_short_places(tmp_path):
    row = compared(
        tmp_path,
        other=sam("right", "d", 11651),
        own=sam("right", "c", 1651),
        place=place_row(left_flank="contig_end"),
    )
    assert (row["state"], row["reason"]) == ("unknown", "left_flank_at_contig_end")
    assert row["size_fits"] == row["shared_sequence"] == row["other_span"] == "."
    row = compared(
        tmp_path,
        other=sam("left", "d", 10351),
        own=sam("left", "c", 351),
        place=place_row(right_flank="gap"),
    )
    assert (row["state"], row["reason"]) == ("unknown", "right_flank_with_gap")
    # a place of 40 bases: with 40 bases fewer the site could be empty or the place
    # somewhat shorter, so "empty" is not said
    row = compared(tmp_path, BEFORE + SOURCE[1040:1190], (), place=place_row(40))
    assert (row["source_span"], row["other_span"]) == ("340", "300")
    assert (row["size_fits"], row["state"], row["reason"]) == (".", "unresolved", "size_differs")
    # and a place shorter than a word of the sequence check has no sequence to compare
    row = compared(tmp_path, BEFORE + SOURCE[1000:1160], (), place=place_row(10))
    assert (row["state"], row["reason"]) == ("unresolved", "place_too_short_to_compare")


def write_annotation(path, rows) -> None:
    """Introns are on the forward strand unless they name a strand themselves."""
    columns = ("transcript_id", "junction_index", "contig", "intron_start", "intron_end")
    lines = ["\t".join((*columns, "strand"))]
    lines += ["\t".join(map(str, row if len(row) == 6 else (*row, "+"))) for row in rows]
    path.write_text("\n".join(lines) + "\n")


def test_places_of_the_other_assembly(tmp_path):
    def other_place(start: int, end: int) -> dict:
        name = f"B:d:{start}-{end}"
        return place_row(place_id=name, assembly="B", contig="d", start=start, end=end)

    write_places(tmp_path / "B.places.tsv", [other_place(11001, 11500), other_place(30001, 30500)])
    options = ("--other-places", tmp_path / "B.places.tsv")
    row = compared(tmp_path, options=options)
    assert (row["state"], row["other_places"]) == ("occupied", "B:d:11001-11500")
    # an empty site with a place of the other assembly in it is not called empty
    write_places(tmp_path / "B.places.tsv", [other_place(10900, 11000)])
    row = compared(tmp_path, BEFORE + AFTER, (), options=options)
    assert (row["state"], row["reason"]) == ("unresolved", "place_in_other_at_empty_site")
    write_places(tmp_path / "B.places.tsv", [other_place(30001, 30500)])
    row = compared(tmp_path, BEFORE + AFTER, (), options=options)
    assert (row["state"], row["other_places"]) == ("empty", ".")
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert summary["states"]["empty"] == 1 and summary["settings"]["min_placed"] == 200
    assert summary["settings"]["word"] == 15


def test_at_the_annotated_gene_means_the_annotated_intron_is_there(tmp_path):
    """The other assembly is the annotated one. A place is at the gene when a junction
    of the place lies in it with its intron, exactly where the annotation has it."""
    between, rows = with_introns()
    write_annotation(
        tmp_path / "annotation.tsv", [("t", 1, "d", 11101, 11400), ("u", 1, "d", 1, 9)]
    )
    options = ("--annotation", tmp_path / "annotation.tsv")
    row = compared(tmp_path, between, rows, options=options)
    assert (row["state"], row["at_annotated_gene"]) == ("with_introns", "yes")
    # the same introns at another place of the annotated assembly: a duplicate of the gene
    write_annotation(tmp_path / "annotation.tsv", [("t", 1, "d", 41101, 41400)])
    row = compared(tmp_path, between, rows, options=options)
    assert (row["state"], row["at_annotated_gene"]) == ("with_introns", "no")
    # a copy next to its parent gene. An intron of the gene starts in the left flank and
    # ends in the margin, 100 bases before the copy. The stretch between the flanks
    # overlaps the gene, and no junction of the gene lies in it.
    write_annotation(tmp_path / "annotation.tsv", [("t", 1, "d", 10700, 10900)])
    beside = (*COPY, ("t", 1, "d", 10699, 10901, "intron_like"))
    row = compared(tmp_path, OCCUPIED, beside, options=options)
    assert (row["state"], row["at_annotated_gene"]) == ("occupied", "no")
    assert row["other_junctions_with_intron"] == "0"
    # Found by the review agent: the whole parent gene in the margin, 60 bases before a
    # copy of 100 bases. Its intron lies between the flanks, and not where the place does.
    write_annotation(tmp_path / "annotation.tsv", [("t", 1, "d", 10911, 10940)])
    small = place_row(100, members="t:1", junctions=1, introns=30)
    whole_parent = (
        ("t", 1, "d", 10910, 10941, "intron_like"),
        ("t", 1, "d", 11050, 11051, "no_intron"),
    )
    between = BEFORE + SOURCE[1000:1100] + SOURCE[1100:1250]
    row = compared(tmp_path, between, whole_parent, place=small, options=options)
    assert (row["state"], row["at_annotated_gene"]) == ("occupied", "no")
    assert (row["other_junctions_without_intron"], row["other_junctions_with_intron"]) == ("1", "0")
    # the annotated intron on the other strand is another gene's
    between, rows = with_introns()
    write_annotation(tmp_path / "annotation.tsv", [("t", 1, "d", 11101, 11400, "-")])
    row = compared(tmp_path, between, rows, options=options)
    assert (row["state"], row["at_annotated_gene"]) == ("with_introns", "no")
    # no transcript of the place is in the annotation: not known
    write_annotation(tmp_path / "annotation.tsv", [("u", 1, "d", 11101, 11400)])
    row = compared(tmp_path, between, rows, options=options)
    assert (row["state"], row["at_annotated_gene"]) == ("with_introns", ".")
    # and without an annotation
    assert compared(tmp_path, between, rows)["at_annotated_gene"] == "."


def test_a_transcript_name_with_a_colon(tmp_path):
    """Names such as ``transcript:FBtr0070000`` are whole names. The junction numbers
    are what follows the last colon."""
    place = place_row(members="transcript:FBtr1:1,2;gene:x:rna:7:2")
    assert locus_alleles.members_of(place) == [
        ("transcript:FBtr1", "1"),
        ("transcript:FBtr1", "2"),
        ("gene:x:rna:7", "2"),
    ]
    between, rows = with_introns()
    rows = tuple(("transcript:FBtr1", *row[1:]) for row in rows)
    write_annotation(tmp_path / "annotation.tsv", [("transcript:FBtr1", 2, "d", 11601, 12000)])
    options = ("--annotation", tmp_path / "annotation.tsv")
    row = compared(tmp_path, between, rows, place=place, options=options)
    assert (row["state"], row["at_annotated_gene"]) == ("with_introns", "yes")
    assert row["other_junctions_with_intron"] == "2"
    # the rows of a transcript named by the first part alone are not this place's
    rows = tuple(("transcript", *row[1:]) for row in rows)
    row = compared(tmp_path, between, rows, place=place, options=options)
    assert (row["other_junctions_with_intron"], row["state"]) == ("0", "unresolved")


def test_input_that_does_not_fit_is_refused(tmp_path):
    compared(tmp_path)
    arguments = compare_arguments(tmp_path)
    # alignments without = and X
    (tmp_path / "other.sam").write_text(sam("left", "d", 10351, "500M"))
    done = run_locus_script(*arguments)
    assert done.returncode != 0 and "--eqx" in done.stderr
    # alignments of something that is no flank of these places
    (tmp_path / "other.sam").write_text(sam("left", "d", 10351).replace("A:c:1001", "A:c:7"))
    done = run_locus_script(*arguments)
    assert done.returncode != 0 and "not flanks" in done.stderr
    (tmp_path / "other.sam").write_text(sam("left", "d", 10351) + sam("right", "d", 11651))
    done = run_locus_script(*arguments, "--min-identity", "1.5")
    assert done.returncode != 0 and "--min-identity" in done.stderr
    done = run_locus_script(*arguments, "--max-shared-empty", "0.5")
    assert done.returncode != 0 and "--max-shared-empty" in done.stderr
    done = run_locus_script(*arguments, "--word", "0")
    assert done.returncode != 0 and "--word" in done.stderr
    # an assembly that is not the one the flanks were aligned to
    write_fasta(tmp_path / "B.fa", {"e": other_contig(OCCUPIED)})
    done = run_locus_script(*arguments)
    assert done.returncode != 0 and "no contig d" in done.stderr
    write_fasta(tmp_path / "B.fa", {"d": other_contig(OCCUPIED)[:11000]})
    done = run_locus_script(*arguments)
    assert done.returncode != 0 and "11000 bases" in done.stderr
    # every input of the comparison is needed
    done = run_locus_script(*arguments[:-2])
    assert done.returncode != 0 and "--other-junctions" in done.stderr


JUNCTION_COLUMNS = (
    "gene_id transcript_id junction_index intron_length contig strand left_position "
    "right_position state block_start block_end alignment_intron_like at_annotated_locus "
    "set_aside"
).split()


def junction_table(path, rows: list[tuple]) -> None:
    """Rows of the junction script. A row without the last value is not set aside."""
    lines = ["\t".join(JUNCTION_COLUMNS)]
    rows = [(*row, ".") if len(row) < len(JUNCTION_COLUMNS) else row for row in rows]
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


# ---- junctions that are set aside for a short exon next to them


def test_a_place_stands_on_the_junctions_that_are_not_set_aside(tmp_path):
    aside = "short_adjacent_exon"
    rows = [
        # a copy with three junctions. The second and third lie at an exon of 12 bases.
        ("g", "t1", 1, 300, "c", "+", 2100, 2101, "no_intron", 2001, 2400, 0, "no", "."),
        ("g", "t1", 2, 400, "c", "+", 2250, 2251, "no_intron", 2001, 2400, 0, "no", aside),
        ("g", "t1", 3, 200, "c", "+", 2262, 2263, "no_intron", 2001, 2400, 0, "no", aside),
        # a second transcript of the gene, of which only the short exon's junction is here
        ("g", "t2", 1, 400, "c", "+", 2250, 2251, "no_intron", 2051, 2450, 0, "no", aside),
        # the gene itself as an aligner shows it, with the 12 bases beside the exon before
        ("g", "t1", 2, 400, "c", "+", 5000, 5001, "no_intron", 4900, 5100, 1, "yes", aside),
        ("g", "t1", 3, 200, "c", "+", 5012, 5613, "other_gap", 4900, 5700, 1, "yes", aside),
    ]
    junction_table(tmp_path / "A.junctions.tsv", rows)
    write_fasta(tmp_path / "A.fa", {"c": "ACGT" * 2000})
    done = run_locus_script(
        "places", tmp_path / "A.junctions.tsv", tmp_path / "A.fa", tmp_path / "A"
    )
    assert done.returncode == 0, done.stderr
    assert "2 places, 1 of them set aside" in done.stderr
    copy, gene = read_rows(tmp_path / "A.places.tsv")
    # every junction is still named, and the copy counts through its first one
    assert (copy["members"], copy["members_set_aside"]) == ("t1:1,2,3;t2:1", "t1:2,3;t2:1")
    assert (copy["junctions"], copy["junctions_not_set_aside"], copy["set_aside"]) == (
        "3",
        "1",
        ".",
    )
    assert (copy["introns"], copy["member_introns"]) == ("900", "t1:300,400,200;t2:400")
    # the place is as long as the rows that count make it. The second transcript's
    # row reaches to 2450, and is set aside.
    assert (copy["place_id"], copy["length"]) == ("A:c:2001-2400", "400")
    assert (copy["strands"], copy["member_strands"]) == ("+", "t1:+,+,+;t2:+")
    # the place at the gene is written with its flanks, and marked
    assert (gene["place_id"], gene["members"]) == ("A:c:4900-5100", "t1:2")
    assert (gene["members_set_aside"], gene["junctions_not_set_aside"]) == ("t1:2", "0")
    assert (gene["set_aside"], gene["left_flank"]) == (aside, "ok")
    assert "A:c:4900-5100|left" in fasta(tmp_path / "A.flanks.fa")
    # a junction table of before the rule has no such column, and is refused
    lines = (tmp_path / "A.junctions.tsv").read_text().splitlines()
    (tmp_path / "old.tsv").write_text("\n".join(line.rsplit("\t", 1)[0] for line in lines) + "\n")
    done = run_locus_script("places", tmp_path / "old.tsv", tmp_path / "A.fa", tmp_path / "old")
    assert done.returncode != 0 and "set_aside" in done.stderr


def one_set_aside(**changes) -> dict:
    """The place of two junctions, of which the second lies at a short exon."""
    return place_row(members_set_aside="t:2", junctions_not_set_aside=1, **changes)


def test_a_junction_that_is_set_aside_says_nothing_about_the_other_assembly(tmp_path):
    # The other assembly holds the gene with both introns. For the second junction the
    # aligner laid the short exon beside its neighbor, and the row says "no intron".
    between, rows = with_introns()
    misplaced = (rows[0], ("t", 2, "d", 11600, 11601, "no_intron"))
    row = compared(tmp_path, between, misplaced)
    assert (row["state"], row["reason"]) == (
        "unresolved",
        "junctions_with_and_without_introns_in_other",
    )
    row = compared(tmp_path, between, misplaced, place=one_set_aside())
    assert (row["state"], row["reason"]) == ("with_introns", ".")
    assert (row["other_junctions_without_intron"], row["other_junctions_with_intron"]) == ("0", "1")
    assert (row["members_set_aside"], row["set_aside"]) == ("t:2", ".")
    # The same bases as the source, and the only row there is of the junction that is
    # set aside. Nothing says that the other assembly holds the place.
    only_second = (COPY[1],)
    row = compared(tmp_path, OCCUPIED, only_second)
    assert (row["state"], row["other_junctions_without_intron"]) == ("occupied", "1")
    row = compared(tmp_path, OCCUPIED, only_second, place=one_set_aside())
    assert (row["state"], row["reason"]) == (
        "unresolved",
        "only_junctions_that_are_set_aside_in_other",
    )
    assert row["other_junctions_without_intron"] == "0"
    # the first junction is enough, with or without a row of the second one
    for rows in (COPY, COPY[:1]):
        row = compared(tmp_path, OCCUPIED, rows, place=one_set_aside())
        assert (row["state"], row["other_junctions_without_intron"]) == ("occupied", "1")


def test_a_row_that_is_set_aside_still_keeps_a_site_from_being_called_empty(tmp_path):
    empty = BEFORE + AFTER
    assert compared(tmp_path, empty, (), place=one_set_aside())["state"] == "empty"
    # a row of the second junction between the flanks: something of the gene is there
    stray = (("t", 2, "d", 10990, 10991, "no_intron"),)
    row = compared(tmp_path, empty, stray, place=one_set_aside())
    # the reason says that only such rows stand in the way, so that it can be counted
    assert (row["state"], row["reason"]) == (
        "unresolved",
        "only_set_aside_junction_rows_at_an_empty_site",
    )
    both = (*stray, ("t", 1, "d", 10980, 10981, "other_gap"))
    row = compared(tmp_path, empty, both, place=one_set_aside())
    assert (row["state"], row["reason"]) == ("unresolved", "junction_rows_at_an_empty_site")


def test_a_place_of_which_every_junction_is_set_aside_is_compared_and_marked(tmp_path):
    aside = "short_adjacent_exon"
    place = place_row(
        members_set_aside="t:1,2",
        junctions_not_set_aside=0,
        set_aside=aside,
    )
    # it is asked about all of its junctions, as before the rule, so that the line
    # shows what the two assemblies hold
    row = compared(tmp_path, OCCUPIED, COPY, place=place)
    assert (row["state"], row["set_aside"]) == ("occupied", aside)
    assert (row["other_junctions_without_intron"], row["members_set_aside"]) == ("2", "t:1,2")
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert (summary["places"], summary["places_set_aside"]) == (1, 1)
    assert summary["states"]["occupied"] == 1
    # and it is in none of the counts that leave such places out
    assert set(summary["states_not_set_aside"].values()) == {0}
    compared(tmp_path, OCCUPIED, COPY)
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert (summary["places_set_aside"], summary["states_not_set_aside"]["occupied"]) == (0, 1)


def test_rows_that_are_set_aside_give_a_place_neither_its_ends_nor_its_strand(tmp_path):
    """Found by the review agent. A row that was set aside joined two places into one,
    and lent a place its strand, so that a row on the wrong strand in the other assembly
    was counted."""
    aside = "short_adjacent_exon"
    rows = [
        # two places of 150 bases, 150 bases apart
        ("g", "t", 1, 300, "c", "+", 1075, 1076, "no_intron", 1001, 1150, 0, "no", "."),
        ("g", "t", 4, 300, "c", "+", 1375, 1376, "no_intron", 1301, 1450, 0, "no", "."),
        # a row that is set aside, on the other strand, and overlaps both
        ("h", "u", 2, 400, "c", "-", 1200, 1201, "no_intron", 1135, 1320, 0, "no", aside),
        # and one that overlaps no place
        ("h", "u", 2, 400, "c", "-", 5200, 5201, "no_intron", 5100, 5300, 0, "no", aside),
    ]
    junction_table(tmp_path / "A.junctions.tsv", rows)
    write_fasta(tmp_path / "A.fa", {"c": "ACGT" * 2000})
    done = run_locus_script(
        "places", tmp_path / "A.junctions.tsv", tmp_path / "A.fa", tmp_path / "A"
    )
    assert done.returncode == 0, done.stderr
    first, second, alone = read_rows(tmp_path / "A.places.tsv")
    assert [first["place_id"], second["place_id"]] == ["A:c:1001-1150", "A:c:1301-1450"]
    for place, index in ((first, 1), (second, 4)):
        # the row is named with both places, and neither has its strand
        assert (place["members"], place["members_set_aside"]) == (f"t:{index};u:2", "u:2")
        assert (place["strands"], place["member_strands"]) == ("+", "t:+;u:-")
        assert (place["set_aside"], place["junctions_not_set_aside"]) == (".", "1")
        assert (place["introns"], place["member_introns"]) == ("400", "t:300;u:400")
    assert (alone["place_id"], alone["set_aside"], alone["strands"]) == (
        "A:c:5100-5300",
        aside,
        "-",
    )
    assert (alone["members"], alone["members_set_aside"]) == ("u:2", "u:2")
    assert (alone["junctions_not_set_aside"], alone["member_introns"]) == ("0", "u:400")


def test_a_row_on_the_wrong_strand_is_not_counted_whatever_else_lies_in_the_place(tmp_path):
    # the other assembly holds the first junction on the reverse strand, where the
    # place has it on the forward one, and the flanks lie forward
    reverse = (("t", 1, "d", 11100, 11101, "no_intron", "-"),)
    one = place_row(members="t:1", junctions=1, introns=300, junctions_not_set_aside=1)
    row = compared(tmp_path, OCCUPIED, reverse, place=one)
    assert (row["state"], row["other_junctions_without_intron"]) == ("unresolved", "0")
    reason = row["reason"]
    assert reason == "junction_rows_in_other_beside_where_the_place_would_lie"
    # the review agent's case: a second junction on the reverse strand in the same
    # stretch of the source, set aside. The answer must stay the same.
    mixed = place_row(
        members="t:1,2",
        member_strands="t:+,-",
        members_set_aside="t:2",
        junctions_not_set_aside=1,
    )
    row = compared(tmp_path, OCCUPIED, reverse, place=mixed)
    assert (row["state"], row["reason"]) == ("unresolved", reason)
    assert row["other_junctions_without_intron"] == "0"
    # the same without anything set aside: two junctions that count, on two strands.
    # Each is asked on its own strand.
    two = place_row(members="t:1,2", member_strands="t:+,-", strands="+-")
    row = compared(tmp_path, OCCUPIED, reverse, place=two)
    assert (row["state"], row["other_junctions_without_intron"]) == ("unresolved", "0")
    second = (("t", 2, "d", 11300, 11301, "no_intron", "-"),)
    row = compared(tmp_path, OCCUPIED, second, place=two)
    assert (row["state"], row["other_junctions_without_intron"]) == ("occupied", "1")
    # a places table whose two columns do not fit each other is refused
    write_places(tmp_path / "A.places.tsv", [place_row(members="t:1,2", member_strands="u:+,+")])
    done = run_locus_script(*compare_arguments(tmp_path))
    assert done.returncode != 0 and "do not fit each other" in done.stderr


def stretched(first: int, elsewhere: int = 0) -> str:
    """The place with ``first`` more bases at its first junction, 100 bases into it, and
    ``elsewhere`` more bases 200 bases further on."""
    return (
        BEFORE
        + PLACE[:100]
        + bases(first)
        + PLACE[100:300]
        + bases(elsewhere)
        + PLACE[300:]
        + AFTER
    )


def test_the_size_fits_through_the_transcript_that_has_the_rows(tmp_path):
    """Found by the review agent. The other assembly was 900 bases longer. A transcript
    that counts explained 100 of them, and its junction was there with its intron. Two
    junctions of another gene, both set aside, had introns of 400 and 500 bases, and
    their sum was taken for the size: the place came out ``with_introns``."""
    between = stretched(100, 800)
    rows = (("t", 1, "d", 11100, 11201, "intron_like"),)
    alone = place_row(members="t:1", member_introns="t:100", junctions=1, introns=100)
    row = compared(tmp_path, between, rows, place=alone)
    assert (row["state"], row["reason"]) == ("unresolved", "introns_in_other_and_size_differs")
    assert row["size_fits"] == "."
    with_another_gene = place_row(
        members="t:1;u:1,2",
        member_introns="t:100;u:400,500",
        members_set_aside="u:1,2",
        junctions=2,
        introns=900,
        junctions_not_set_aside=1,
    )
    row = compared(tmp_path, between, rows, place=with_another_gene)
    assert (row["state"], row["reason"]) == ("unresolved", "introns_in_other_and_size_differs")
    assert (row["size_fits"], row["other_junctions_with_intron"]) == (".", "1")
    # the control: 100 bases more, and the place is there with its intron, with and
    # without the rows of the other gene
    for place in (alone, with_another_gene):
        row = compared(tmp_path, stretched(100), rows, place=place)
        assert (row["state"], row["size_fits"]) == ("with_introns", "with_introns")


def test_an_intron_that_is_set_aside_is_tried_with_its_own_transcript_only(tmp_path):
    # the second junction of the same transcript is set aside. The other assembly can
    # hold its intron or not, and the first junction decides either way.
    first = (("t", 1, "d", 11100, 11401, "intron_like"),)
    for between in (stretched(300), stretched(300, 400)):
        row = compared(tmp_path, between, first, place=one_set_aside())
        assert (row["state"], row["reason"]) == ("with_introns", "."), len(between)
    # 400 bases more fit the intron that is set aside by itself, which is no sum that
    # this transcript can have with a junction that counts
    row = compared(tmp_path, stretched(0, 400), first, place=one_set_aside())
    assert (row["state"], row["reason"]) == ("unresolved", "introns_in_other_and_size_differs")


def test_the_introns_of_one_transcript_and_the_rows_of_another_give_no_state(tmp_path):
    # two transcripts that both count, with introns of 300 and 700 bases at their one
    # junction here. The other assembly is 700 bases longer.
    two = place_row(members="t:1;u:1", member_introns="t:300;u:700", junctions=1, introns=700)
    between = stretched(700)
    of_t = (("t", 1, "d", 11100, 11801, "intron_like"),)
    row = compared(tmp_path, between, of_t, place=two)
    assert (row["state"], row["reason"]) == (
        "unresolved",
        "introns_in_other_and_size_fits_another_transcript",
    )
    assert row["size_fits"] == "with_introns"
    of_u = (("u", 1, "d", 11100, 11801, "intron_like"),)
    row = compared(tmp_path, between, of_u, place=two)
    assert (row["state"], row["reason"]) == ("with_introns", ".")
    # a places table whose columns do not fit each other is refused
    write_places(tmp_path / "A.places.tsv", [place_row(members="t:1,2", member_introns="u:3,4")])
    done = run_locus_script(*compare_arguments(tmp_path))
    assert done.returncode != 0 and "member_introns do not fit" in done.stderr


def test_the_rows_that_were_counted_are_written_with_the_place(tmp_path):
    """A later step can use the evidence of a place as it was used here: the stretch
    in which a row counts, the strand each junction was asked for, and the rows."""
    row = compared(tmp_path)
    # the stretch between the flanks is 10851 to 11650, the margins are 150 bases, and
    # the slack is 30
    assert (row["other_counted_start"], row["other_counted_end"]) == ("10971", "11530")
    assert row["other_member_strands"] == "t:+,+"
    listed = "t:1|no_intron|11100|11101|+;t:2|no_intron|11300|11301|+"
    assert row["other_rows"] == listed
    # a row in the margin and a row on the other strand are not counted, and not listed
    more = (
        *COPY,
        ("t", 1, "d", 10900, 10901, "no_intron"),
        ("t", 2, "d", 11200, 11201, "no_intron", "-"),
    )
    assert compared(tmp_path, OCCUPIED, more)["other_rows"] == listed
    # rows in every state are listed, with the two bases next to the intron
    between, rows = with_introns()
    row = compared(tmp_path, between, (*rows, ("t", 1, "d", 11500, 11560, "other_gap")))
    assert row["other_rows"] == (
        "t:1|intron_like|11100|11401|+;t:1|other_gap|11500|11560|+;t:2|intron_like|11600|12001|+"
    )
    # the row of a junction that is set aside is not counted when the place has others
    misplaced = (rows[0], ("t", 2, "d", 11600, 11601, "no_intron"))
    row = compared(tmp_path, between, misplaced, place=one_set_aside())
    assert row["other_rows"] == "t:1|intron_like|11100|11401|+"
    assert row["other_member_strands"] == "t:+,+"
    # reversed flanks turn the strand that is asked for
    contig = {"d": bases(20000) + reverse(LEFT + OCCUPIED + right_flank()) + END}
    other = sam("right", "d", 20001, flag=16) + sam("left", "d", 21301, flag=16)
    turned = (("t", 1, "d", 21051, 21050, "no_intron", "-"),)
    row = compared(tmp_path, rows=turned, other=other, contigs=contig)
    assert (row["other_counted_start"], row["other_counted_end"]) == ("20621", "21180")
    assert (row["other_member_strands"], row["other_rows"]) == (
        "t:-,-",
        "t:1|no_intron|21051|21050|-",
    )
    # a transcript name with a colon is written whole
    place = place_row(members="transcript:FBtr1:1,2;gene:x:rna:7:2")
    rows = (("gene:x:rna:7", 2, "d", 11300, 11301, "no_intron"),)
    row = compared(tmp_path, OCCUPIED, rows, place=place)
    assert row["other_member_strands"] == "transcript:FBtr1:+,+;gene:x:rna:7:+"
    assert row["other_rows"] == "gene:x:rna:7:2|no_intron|11300|11301|+"
    # no row, and no stretch
    assert compared(tmp_path, OCCUPIED, ())["other_rows"] == "."
    row = compared(
        tmp_path,
        other=sam("right", "d", 11651),
        own=sam("right", "c", 1651),
        place=place_row(left_flank="contig_end"),
    )
    for column in ("other_counted_start", "other_counted_end", "other_member_strands"):
        assert row[column] == ".", column
    assert row["other_rows"] == "."
