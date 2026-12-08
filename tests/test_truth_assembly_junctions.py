"""The truth-set script on simulated genomes, where the answer is known.

``docs/dev/truth-sets/assembly_junctions.py`` reads alignments of the spliced transcripts
to an assembly and reports, for each junction, where the assembly holds it with and
without its intron. Here the "assemblies" are the reference and the two haplotypes of a
simulated sample, with six extra copies that have diverged from their parents.
"""

from __future__ import annotations

import importlib.util
import json
import random
import subprocess
import sys
from types import SimpleNamespace

import pytest
from assembly_truth import (
    ASSEMBLIES,
    SCRIPT,
    compare,
    expected_junctions,
    junction_rows,
    match_one_to_one,
)

from retrodetector.annotation import prepare_annotation
from retrodetector.simulate import Scenario, diverged_label, write_simulation

SEED = 11
DIVERGED = (0.99, 0.95, 0.9, 0.85, 0.8, 0.75)

BENCHMARKS = SCRIPT.parents[1] / "benchmarks"
PUBLISHED = BENCHMARKS / "truth_alignment_settings/junctions.tsv"


def load(name: str, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


assembly_junctions = load("assembly_junctions", SCRIPT)
benchmark = load("truth_alignment_settings", BENCHMARKS / "truth_alignment_settings.py")


@pytest.fixture(scope="module")
def assemblies(tmp_path_factory):
    pytest.importorskip("mappy", reason="needs minimap2's Python module")
    root = tmp_path_factory.mktemp("truth")
    scenario = Scenario(seed=SEED, long_depth=0, short_depth=0, diverged_copies=DIVERGED)
    simulation = write_simulation(scenario, root / "sim")
    prepare_annotation(root / "sim/reference.fa", root / "sim/annotation.gtf", root / "ref")
    rows = {name: junction_rows(simulation, root, name) for name in ASSEMBLIES}
    return SimpleNamespace(simulation=simulation, root=root, rows=rows)


@pytest.mark.parametrize("assembly", ASSEMBLIES)
def test_every_junction_is_found_in_the_state_it_has(assemblies, assembly):
    """Copies without their introns, and the genes and the duplicated gene with them."""
    expected = expected_junctions(assemblies.simulation, assembly)
    result = compare(assemblies.rows[assembly], expected)
    assert result["missed"] == {}
    assert result["unexpected"] == []
    labels = {event.label for event in assemblies.simulation.events}
    in_this_assembly = {
        event.label
        for event in assemblies.simulation.events
        if event.in_reference or (assembly != "reference" and int(assembly[-1]) in event.haplotypes)
    }
    assert set(result["found"]) == in_this_assembly | {"parent"}
    assert in_this_assembly < labels or assembly != "reference"


def test_the_haplotypes_differ_where_the_sample_does(assemblies):
    found = {
        name: compare(rows, expected_junctions(assemblies.simulation, name))["found"]
        for name, rows in assemblies.rows.items()
    }
    # absent from the reference, on one haplotype or on both
    assert "nonref_hom_full" in found["haplotype1"] and "nonref_hom_full" in found["haplotype2"]
    assert "nonref_het_full" in found["haplotype1"] and "nonref_het_full" not in found["haplotype2"]
    assert "nonref_hom_full" not in found["reference"]
    # the intron deleted at the parent is a junction without its intron on one haplotype
    assert "control_intron_deletion" in found["haplotype1"]
    assert "control_intron_deletion" not in found["haplotype2"]
    # the duplicated gene keeps its introns, so it adds no junction without one
    duplication = assemblies.simulation.events[9]
    assert duplication.label == "control_dna_duplication"
    assert len(found["haplotype2"]["control_dna_duplication"]) > 0
    assert "control_dna_duplication" not in found["haplotype1"]


def test_a_copy_and_its_parent_are_told_apart_by_their_alignments(assemblies):
    rows = assemblies.rows["reference"]
    events = {event.label: event for event in assemblies.simulation.events}
    for identity in DIVERGED:
        event = events[diverged_label(identity)]
        own = [row for row in rows if row["transcript_id"] == event.transcript_id]
        copy = [row for row in own if row["at_annotated_locus"] == "no"]
        parent = [row for row in own if row["at_annotated_locus"] == "yes"]
        assert len(copy) == len(parent) == len(event.retained_junctions)
        assert {row["state"] for row in copy} == {"no_intron"}
        assert {row["state"] for row in parent} == {"intron_like"}
        for row in copy:
            assert int(row["alignment_no_intron"]) == len(copy)
            assert int(row["alignment_intron_like"]) == 0
            # the identity of the alignment is that of the simulated copy
            assert float(row["alignment_identity"]) == pytest.approx(event.identity, abs=0.03)
        for row in parent:
            assert float(row["alignment_identity"]) == 1
            assert int(row["gap"]) == int(row["intron_length"])
    # on a haplotype the script is not told where the genes are
    assert {row["at_annotated_locus"] for row in assemblies.rows["haplotype1"]} == {"."}


def test_the_summary_counts_the_rows(assemblies):
    for assembly, rows in assemblies.rows.items():
        summary = json.loads((assemblies.root / f"truth.{assembly}.summary.json").read_text())
        assert summary["rows"] == len(rows) == sum(summary["rows_by_state"].values())
        assert summary["annotated_assembly"] is (assembly == "reference")
        assert summary["transcripts_in_the_junction_table"] == 24


def published_settings() -> list[dict[str, str]]:
    lines = [line for line in PUBLISHED.read_text().splitlines() if not line.startswith("#")]
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]


def test_the_published_settings_table_holds_this_seed(assemblies):
    """The default seeds of the splice preset miss diverged copies. Smaller ones do not."""
    measured = {}
    for setting, mapping in benchmark.SETTINGS.items():
        counts = benchmark.tally(assemblies.simulation, assemblies.root, mapping)
        for group, values in counts.items():
            measured[(setting, group)] = (values["expected"], values["found"])
    published = {
        (row["setting"], row["group"]): (int(row["expected"]), int(row["found"]))
        for row in published_settings()
        if row["seed"] == str(SEED)
    }
    assert measured == published
    # in this seed the default misses junctions of diverged copies, and k11 w3 misses none
    missed = {
        setting: sum(
            expected - found for (name, _), (expected, found) in measured.items() if name == setting
        )
        for setting in benchmark.SETTINGS
    }
    assert missed["k15_w5_default"] > 0 and missed["k11_w3"] == 0


def test_the_published_settings_totals_are_the_sums_of_the_seeds():
    sums: dict = {}
    totals: dict = {}
    for row in published_settings():
        target = totals if row["seed"] == "total" else sums
        counts = target.setdefault((row["setting"], row["group"]), [0, 0, 0])
        counts[0] += int(row["expected"])
        counts[1] += int(row["found"])
        counts[2] += 0 if row["unexpected_rows"] == "." else int(row["unexpected_rows"])
    assert sums == totals and len(sums) == 40
    # nothing is reported that the simulation does not hold, at any setting
    assert all(counts[2] == 0 for counts in totals.values())
    # with k11 and w3 everything is found, in all five seeds
    assert all(c[0] == c[1] for (setting, _), c in totals.items() if setting == "k11_w3")


def test_rows_and_expected_junctions_are_matched_one_to_one():
    """Found by the review agent: one row counted for two expected junctions."""

    def row(position: int, state: str = "no_intron") -> dict:
        return {
            "transcript_id": "t",
            "junction_index": "1",
            "contig": "c",
            "left_position": str(position),
            "right_position": str(position + 1),
            "state": state,
        }

    # one row between two expected junctions is one found and one missed
    result = compare([row(101)], ({("t", 1, "c", 100): "a", ("t", 1, "c", 103): "b"}, {}))
    assert sorted(map(len, result["found"].values())) == [1]
    assert sorted(map(len, result["missed"].values())) == [1]
    assert result["unexpected"] == []
    # two rows for two expected junctions, in either order
    result = compare([row(104), row(101)], ({("t", 1, "c", 100): "a", ("t", 1, "c", 103): "b"}, {}))
    assert result["missed"] == {} and result["unexpected"] == []
    # two rows at one expected junction are one found and one unexpected
    result = compare([row(99), row(101)], ({("t", 1, "c", 100): "a"}, {}))
    assert result["found"] == {"a": [("t", 1, "c", 100)]}
    assert len(result["unexpected"]) == 1
    # a row in the other state, or farther away than the tolerance, matches nothing
    result = compare([row(100, "intron_like"), row(104)], ({("t", 1, "c", 100): "a"}, {}))
    assert result["missed"] == {"a": [("t", 1, "c", 100)]}
    assert len(result["unexpected"]) == 2


@pytest.mark.parametrize("positions", [(98, 102), (102, 98), (97, 101), (101, 97)])
def test_a_near_pair_is_not_made_at_the_price_of_another_pair(positions):
    """Found by the review agent, with expected junctions at 100 and 104 and 3 bases allowed.

    Making the nearest pairs first gave one found, one missed, and one unexpected row
    for (102, 98), where it depended on the order of the rows, and for (97, 101), where
    the nearest pair is 100 with 101 and that leaves 104 without a partner.
    """

    def row(position: int) -> dict:
        return {
            "transcript_id": "t",
            "junction_index": "1",
            "contig": "c",
            "left_position": str(position),
            "right_position": str(position + 1),
            "state": "no_intron",
        }

    expected = ({("t", 1, "c", 100): "a", ("t", 1, "c", 104): "b"}, {})
    result = compare([row(position) for position in positions], expected)
    assert result["found"] == {"a": [("t", 1, "c", 100)], "b": [("t", 1, "c", 104)]}
    assert result["missed"] == {} and result["unexpected"] == []


def best_by_trying_everything(wanted, observed, limits):
    """(pairs of each kind..., minus the sum of distances) of the best pairing."""

    def kind_of(distance):
        return next((k for k, limit in enumerate(limits) if distance <= limit), None)

    def pairings(i, free):
        if i == len(wanted):
            yield ()
            return
        yield from pairings(i + 1, free)
        for j in sorted(free):
            if kind_of(abs(wanted[i] - observed[j])) is not None:
                for rest in pairings(i + 1, free - {j}):
                    yield ((i, j), *rest)

    def value(pairs):
        distances = [abs(wanted[i] - observed[j]) for i, j in pairs]
        kinds = [kind_of(distance) for distance in distances]
        return (*(kinds.count(k) for k in range(len(limits))), -sum(distances))

    return max(value(pairs) for pairs in pairings(0, frozenset(range(len(observed)))))


@pytest.mark.parametrize("limits", [(3,), (3, 10)])
def test_the_matching_is_the_best_one(limits):
    rng = random.Random(f"matching/{limits}")
    for _ in range(400):
        wanted = [rng.randrange(40) for _ in range(rng.randrange(5))]
        observed = [rng.randrange(40) for _ in range(rng.randrange(5))]
        pairs = match_one_to_one(wanted, observed, limits)
        # every position is used once at most, and every pair is of the kind it claims
        assert len({i for i, _j, _k in pairs}) == len({j for _i, j, _k in pairs}) == len(pairs)
        distances = [abs(wanted[i] - observed[j]) for i, j, _kind in pairs]
        for distance, (_i, _j, kind) in zip(distances, pairs, strict=True):
            assert distance <= limits[kind] and (kind == 0 or distance > limits[kind - 1])
        kinds = [kind for _i, _j, kind in pairs]
        found = (*(kinds.count(k) for k in range(len(limits))), -sum(distances))
        assert found == best_by_trying_everything(wanted, observed, limits)
        # the same pairs whatever the order of the input
        turned = match_one_to_one(wanted[::-1], observed[::-1], limits)
        positions = sorted((wanted[i], observed[j], kind) for i, j, kind in pairs)
        assert positions == sorted((wanted[::-1][i], observed[::-1][j], k) for i, j, k in turned)
    # a pair within 3 bases and a pair 4 to 10 bases apart are better than two of the
    # second kind, although those keep the order of the positions
    assert sorted(match_one_to_one([10, 11], [2, 7], (3, 10))) == [(0, 1, 0), (1, 0, 1)]


# ---- the alignment arithmetic, on hand-written alignments

OPTIONS = SimpleNamespace(flank=30, min_aligned=20, max_gap=10)


def junction(position: int, intron: int = 500, index: int = 1) -> dict:
    return {
        "gene_id": "g",
        "transcript_id": "t",
        "junction_index": index,
        "junction_position": position,
        "intron_length": intron,
    }


def rows_for(cigar: str, position: int, reverse: bool, junctions: list[dict]) -> list[dict]:
    stretches, length = assembly_junctions.segments(cigar, position, reverse)
    return assembly_junctions.junction_rows(stretches, length, junctions, OPTIONS)


def test_a_forward_alignment_with_and_without_the_intron():
    # 100 transcript bases, junction after base 40, aligned from assembly base 1001
    (row,) = rows_for("100=", 1001, False, [junction(40)])
    assert (row["left_position"], row["right_position"], row["gap"]) == (1040, 1041, 0)
    assert (row["state"], row["left_aligned"], row["left_matches"]) == ("no_intron", 30, 30)
    (row,) = rows_for("40=500N60=", 1001, False, [junction(40)])
    assert (row["left_position"], row["right_position"], row["gap"]) == (1040, 1541, 500)
    assert row["state"] == "intron_like"
    # a gap that is neither small nor like the intron
    (row,) = rows_for("40=90N60=", 1001, False, [junction(40)])
    assert (row["gap"], row["state"]) == (90, "other_gap")


def test_a_reverse_alignment_is_read_in_transcript_order():
    # the transcript lies reversed: its base 1 is the last aligned base
    (row,) = rows_for("60=500N40=", 1001, True, [junction(40)])
    # transcript bases 1..40 are the last 40 assembly bases, 1561..1600, in reverse
    assert (row["left_position"], row["right_position"]) == (1561, 1060)
    assert (row["gap"], row["state"]) == (500, "intron_like")
    (row,) = rows_for("5S95=", 1001, True, [junction(40)])
    # five clipped bases are transcript bases 96..100, and base 95 lies at 1001
    assert (row["left_position"], row["right_position"], row["gap"]) == (1056, 1055, 0)


def test_mismatches_small_gaps_and_left_out_bases_at_the_junction():
    # 3 mismatches in the left flank, a 4-base deletion right at the junction
    (row,) = rows_for("30=3X7=4D60=", 1001, False, [junction(40)])
    assert (row["gap"], row["state"]) == (4, "no_intron")
    assert (row["left_aligned"], row["left_matches"]) == (30, 27)
    # 6 transcript bases after the junction are not aligned (an insertion in the transcript)
    (row,) = rows_for("40=6I54=", 1001, False, [junction(40)])
    assert (row["gap"], row["unaligned"], row["right_aligned"]) == (0, 6, 24)
    # without = and X the match columns cannot be filled
    (row,) = rows_for("100M", 1001, False, [junction(40)])
    assert (row["left_matches"], row["right_matches"]) == (".", ".")


def test_a_junction_needs_aligned_bases_on_both_sides():
    assert rows_for("40=60S", 1001, False, [junction(40)]) == []
    assert rows_for("40=500N15=45S", 1001, False, [junction(40)]) == []
    assert len(rows_for("40=500N20=40S", 1001, False, [junction(40)])) == 1
    # near a transcript end the flank is as long as the transcript allows
    (row,) = rows_for("12=500N88=", 1001, False, [junction(12)])
    assert (row["left_aligned"], row["state"]) == (12, "intron_like")


def test_an_exon_that_is_left_out_shows_neither_of_its_junctions():
    """Found by the review agent: exons of 50, 5, and 50 bases, the middle one not aligned."""
    junctions = [junction(50, 500, 1), junction(55, 300, 2)]
    # the 5 bases of the middle exon are left out, and the outer exons lie side by side.
    # Both flanks of both junctions are aligned across the short exon, and neither
    # junction is shown: the exon between them is not there.
    assert rows_for("50=5I50=", 1001, False, junctions) == []
    assert rows_for("50=5I50=", 1001, True, junctions) == []
    # the control: the short exon is there, with its introns and without them
    first, second = rows_for("50=500N5=300N50=", 1001, False, junctions)
    assert (first["state"], second["state"]) == ("intron_like", "intron_like")
    first, second = rows_for("105=", 1001, False, junctions)
    assert (first["state"], second["state"]) == ("no_intron", "no_intron")
    assert (first["left_position"], second["left_position"]) == (1050, 1055)
    # 4 of the 5 bases are enough, as 20 of 30 are for a whole flank, and 3 are not
    assert len(rows_for("50=1I54=", 1001, False, junctions)) == 2
    assert rows_for("50=2I53=", 1001, False, junctions) == []


def test_an_intron_no_longer_than_the_allowed_gap_is_marked():
    (with_it, without) = (
        rows_for(cigar, 1001, False, [junction(40, intron=8)])[0] for cigar in ("40=8N60=", "100=")
    )
    assert with_it["junction_informative"] == without["junction_informative"] == "no"
    assert with_it["state"] == without["state"] == "no_intron"


def run_script(tmp_path, junction_lines: str, sam: str, *options):
    table = tmp_path / "junctions.tsv"
    table.write_text(junction_lines)
    return subprocess.run(
        [sys.executable, str(SCRIPT), str(table), str(tmp_path / "out"), *options],
        input=sam,
        capture_output=True,
        text=True,
    )


HEADER = (
    "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
    "intron_start\tintron_end\tintron_length\n"
)
ONE_JUNCTION = HEADER + "g\tt\t1\t40\tchr1\t+\t1041\t1540\t500\n"


def sam_record(name: str, flag: int, position: int, cigar: str) -> str:
    return f"{name}\t{flag}\tchr1\t{position}\t60\t{cigar}\t*\t0\t0\t*\t*\n"


def test_input_that_does_not_fit_is_refused(tmp_path):
    good = sam_record("t", 0, 1001, "40=500N60=")
    done = run_script(tmp_path, ONE_JUNCTION, good + sam_record("t", 256, 5001, "100="))
    assert done.returncode == 0
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert summary["rows_by_state"] == {"intron_like": 1, "no_intron": 1}
    # the same place reported by two alignments is written once
    done = run_script(tmp_path, ONE_JUNCTION, good + good)
    assert json.loads((tmp_path / "out.summary.json").read_text())["rows"] == 1
    # a transcript that is shorter than its junction position
    done = run_script(tmp_path, ONE_JUNCTION, sam_record("t", 0, 1001, "30="))
    assert done.returncode != 0 and "belong together" in done.stderr
    done = run_script(tmp_path, ONE_JUNCTION, "")
    assert done.returncode != 0 and "no SAM records" in done.stderr
    done = run_script(tmp_path, "gene_id\ttranscript_id\n", good)
    assert done.returncode != 0 and "lacks the columns" in done.stderr
    done = run_script(tmp_path, ONE_JUNCTION, sam_record("t", 0, 1001, "40=oops"))
    assert done.returncode != 0 and "CIGAR" in done.stderr
    done = run_script(tmp_path, ONE_JUNCTION, good, "--min-aligned", "40")
    assert done.returncode != 0 and "--min-aligned" in done.stderr
