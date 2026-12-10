"""The truth-set script on simulated genomes, where the answer is known.

``docs/dev/truth-sets/assembly_junctions.py`` reads alignments of the spliced transcripts
to an assembly and reports, for each junction, where the assembly holds it with and
without its intron. Here the "assemblies" are the reference and the two haplotypes of a
simulated sample, with six extra copies that have diverged from their parents.
"""

from __future__ import annotations

import csv
import importlib.util
import json
import random
import subprocess
import sys
from collections import Counter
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
PUBLISHED = BENCHMARKS / "truth_alignment_settings"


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


def published_settings(name: str = "junctions.tsv") -> list[dict[str, str]]:
    lines = [line for line in (PUBLISHED / name).read_text().splitlines() if line[0] != "#"]
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]


THRESHOLDS = ("min_aligned", "max_gap", "min_flank_identity")


def counts_of(row: dict[str, str]) -> tuple:
    """(expected, found, found nearby, unexpected rows, unresolved rows) of a published row."""
    whole = tuple(
        row[column] if row[column] == "." else int(row[column])
        for column in ("unexpected_rows", "unresolved_rows")
    )
    return (int(row["expected"]), int(row["found"]), int(row["found_nearby"]), *whole)


def measured_counts(simulation, root, chosen_only: bool = False) -> dict:
    """What the benchmark measures on one simulation, keyed like the published rows."""
    measured = {}
    for setting, mapping in benchmark.SETTINGS.items():
        grid = benchmark.thresholds_of(setting, chosen_only)
        if not grid:
            continue
        alignments = benchmark.align(simulation, root, mapping)
        for thresholds in grid:
            counts = benchmark.tally(simulation, root, alignments, thresholds)
            for group, values in counts.items():
                whole = (
                    (values["unexpected_rows"], values["unresolved_rows"])
                    if group == "with_intron"
                    else (".", ".")
                )
                key = (setting, *(f"{value:g}" for value in thresholds), group)
                measured[key] = (
                    values["expected"],
                    values["found"],
                    values["found_nearby"],
                    *whole,
                )
    return measured


def published_counts(name: str, seed: int, indel_share: str) -> dict:
    return {
        (row["setting"], *(row[column] for column in THRESHOLDS), row["group"]): counts_of(row)
        for row in published_settings(name)
        if row["seed"] == str(seed) and row["indel_share"] == indel_share
    }


def test_the_published_settings_table_holds_this_seed(assemblies):
    """Small seeds find the diverged copies, and the thresholds decide what is kept."""
    measured = measured_counts(assemblies.simulation, assemblies.root)
    assert measured == published_counts("junctions.tsv", SEED, "0")
    # in this seed the default seeds of the splice preset miss junctions of diverged
    # copies, and the smallest seeds miss none
    missed = Counter()
    for (setting, *thresholds, _group), (expected, found, *_) in measured.items():
        if thresholds == ["20", "10", "0.6"]:
            missed[setting] += expected - found
    assert missed["k15_w5"] > 0 and missed["k9_w3"] == 0
    # an alignment can run on past the end of the truncated copy, into sequence that
    # only resembles the transcript. With 10 aligned bases asked for and no identity
    # asked of a flank, that is reported as a junction the copy does not hold.
    options = ("--min-aligned", "10", "--min-flank-identity", "0")
    rows = junction_rows(
        assemblies.simulation, assemblies.root, "haplotype1", options=options, name="loose"
    )
    expected = expected_junctions(assemblies.simulation, "haplotype1")
    assert len(compare(rows, expected)["unexpected"]) == 1
    assert measured[("k9_w3", "10", "10", "0.6", "with_intron")][2] == 0


@pytest.mark.parametrize(("name", "seed"), [("later_seeds.tsv", 27), ("held_out_seeds.tsv", 78)])
def test_the_tables_of_later_seeds_hold_one_of_their_seeds(tmp_path, name, seed):
    pytest.importorskip("mappy", reason="needs minimap2's Python module")
    scenario = Scenario(
        seed=seed, long_depth=0, short_depth=0, diverged_copies=DIVERGED, diverged_indels=0.2
    )
    simulation = write_simulation(scenario, tmp_path / "sim")
    prepare_annotation(
        tmp_path / "sim/reference.fa", tmp_path / "sim/annotation.gtf", tmp_path / "ref"
    )
    measured = measured_counts(simulation, tmp_path, chosen_only=True)
    assert measured == published_counts(name, seed, "0.2") and len(measured) == 8


def published_totals(name: str = "junctions.tsv") -> dict:
    """(indel share, setting, thresholds) to found, expected, and other rows, by kind."""
    totals: dict = {}
    for row in published_settings(name):
        if row["seed"] != "total":
            continue
        key = (row["indel_share"], row["setting"], *(row[column] for column in THRESHOLDS))
        counts = totals.setdefault(key, Counter())
        kind = "diverged" if row["group"].startswith("diverged_") else row["group"]
        expected, found, nearby, unexpected, unresolved = counts_of(row)
        counts[f"{kind}_expected"] += expected
        counts[f"{kind}_found"] += found
        counts[f"{kind}_nearby"] += nearby
        counts["nearby"] += nearby
        counts[f"{row['group']}_missed"] += expected - found - nearby
        if row["group"] == "with_intron":
            counts["unexpected"] += unexpected
            counts["unresolved"] += unresolved
    return totals


@pytest.mark.parametrize(
    ("name", "rows"),
    [
        # 3 indel shares, 3 settings at one set of thresholds and 2 at twelve, and 8 groups
        ("junctions.tsv", 3 * (3 + 2 * 12) * 8),
        ("later_seeds.tsv", 3 * 8),
        ("held_out_seeds.tsv", 3 * 8),
    ],
)
def test_the_published_totals_are_the_sums_of_the_seeds(name, rows):
    sums: dict = {}
    totals: dict = {}
    for row in published_settings(name):
        target = totals if row["seed"] == "total" else sums
        key = (row["indel_share"], row["setting"], *(row[c] for c in THRESHOLDS), row["group"])
        counts = target.setdefault(key, [0, 0, 0, 0, 0])
        for number, value in enumerate(counts_of(row)):
            counts[number] += 0 if value == "." else value
    assert sums == totals and len(sums) == rows


SHARES = ("0", "0.2", "0.4")


def test_the_published_settings_support_the_recommended_ones():
    totals = published_totals()
    kinds = ("diverged", "exact_copies", "with_intron")
    # k9 and w3 with 20 aligned bases, a gap of up to 10, and an identity of 0.6:
    # everything, and nothing else. One junction of a copy at 80% lies 4 bases to the
    # side in each of the three assemblies.
    for share in SHARES:
        counts = totals[(share, "k9_w3", "20", "10", "0.6")]
        for kind in kinds:
            assert counts[f"{kind}_found"] + counts[f"{kind}_nearby"] == counts[f"{kind}_expected"]
            assert counts[f"{kind}_expected"] > 0
        assert counts["unexpected"] == counts["unresolved"] == 0
        assert counts["nearby"] == (3 if share == "0.2" else 0)
        # on these five seeds k11 and w3 does as well
        assert totals[(share, "k11_w3", "20", "10", "0.6")] == counts
    # with no gap allowed, copies with insertions and deletions are left unresolved
    strict = totals[("0.4", "k9_w3", "20", "0", "0.6")]
    assert strict["diverged_found"] < 0.6 * strict["diverged_expected"]
    assert strict["unresolved"] > 50
    # 30 aligned bases, the whole flank, loses most diverged junctions once there are indels
    whole = totals[("0.4", "k9_w3", "30", "10", "0.6")]
    assert whole["diverged_found"] < whole["diverged_expected"] / 2
    # an identity of 0.7 loses junctions of the most diverged copies. On these seeds an
    # identity of 0.5, or none, finds no more than 0.6 does.
    for share in SHARES:
        high = totals[(share, "k9_w3", "20", "10", "0.7")]
        assert high["diverged_80_missed"] > 0 and high["diverged_75_missed"] > 0
        assert high["diverged_99_missed"] == high["diverged_95_missed"] == 0
        for lower in ("0.5", "0"):
            assert (
                totals[(share, "k9_w3", "20", "10", lower)]
                == totals[(share, "k9_w3", "20", "10", "0.6")]
            )
    # the default seeds of the splice preset miss diverged junctions at every share of indels
    for share in SHARES:
        default = totals[(share, "k15_w5", "20", "10", "0.6")]
        assert default["diverged_found"] + default["diverged_nearby"] < default["diverged_expected"]
        assert default["exact_copies_found"] == default["exact_copies_expected"]


def test_the_seeds_that_were_not_used_for_any_choice():
    """Seeds 71 to 80: nothing wrong is reported, and the misses are at 80% and 75%."""
    totals = published_totals("held_out_seeds.tsv")
    assert len(totals) == 3
    missed = {}
    for (share, *_), counts in totals.items():
        assert counts["unexpected"] == counts["unresolved"] == counts["nearby"] == 0
        assert counts["exact_copies_found"] == counts["exact_copies_expected"] == 490
        assert counts["with_intron_found"] == counts["with_intron_expected"] == 2495
        for identity in (99, 95, 90, 85):
            assert counts[f"diverged_{identity}_missed"] == 0
        missed[share] = (counts["diverged_80_missed"], counts["diverged_75_missed"])
    # junctions of the copies at 80% and at 75% that are not found
    assert missed == {"0": (0, 9), "0.2": (0, 9), "0.4": (3, 3)}
    # seeds 21 to 70, which were run while the script was still being changed
    later = published_totals("later_seeds.tsv")
    assert sum(counts["unexpected"] for counts in later.values()) == 0
    assert sum(counts["unresolved"] for counts in later.values()) == 0
    assert sum(counts["nearby"] for counts in later.values()) == 9
    for counts in later.values():
        assert counts["exact_copies_found"] == counts["exact_copies_expected"]
        assert counts["with_intron_expected"] - counts["with_intron_found"] == 1
        for identity in (99, 95, 90):
            assert counts[f"diverged_{identity}_missed"] == 0


# ---- what the design asks of the script before it is run on real assemblies


def test_a_lost_intron_at_the_parent_is_not_an_ectopic_copy(assemblies):
    """Both are junctions without their intron. The rest of the alignment tells them apart."""
    events = {event.label: event for event in assemblies.simulation.events}
    control = events["control_intron_deletion"]
    rows = [row for row in assemblies.rows["haplotype1"] if row["state"] == "no_intron"]
    at_parent = [row for row in rows if int(row["alignment_intron_like"]) > 0]
    # the one junction of the control, in an alignment that holds the gene's other introns
    assert [(row["transcript_id"], int(row["junction_index"])) for row in at_parent] == [
        (control.transcript_id, control.retained_junctions[0].index)
    ]
    assert int(at_parent[0]["alignment_no_intron"]) == 1
    # every other junction without its intron lies in an alignment that holds no intron
    copies = {
        event.transcript_id for event in assemblies.simulation.events if event.kind == "retrocopy"
    }
    elsewhere = [row for row in rows if int(row["alignment_intron_like"]) == 0]
    assert {row["transcript_id"] for row in elsewhere} <= copies
    assert len(elsewhere) == len(rows) - 1


def test_a_truncated_copy_holds_only_its_own_junctions(assemblies):
    events = {event.label: event for event in assemblies.simulation.events}
    transcripts = {t.transcript_id: t for t in assemblies.simulation.transcripts}
    for label in ("nonref_het_5prime_truncated", "nonref_het_3prime_truncated"):
        event = events[label]
        (haplotype,) = event.haplotypes
        held = {junction.index for junction in event.retained_junctions}
        every = {junction.index for junction in transcripts[event.transcript_id].junctions}
        assert held < every
        places = per_junction(assemblies.root, f"haplotype{haplotype}")
        for index in every:
            row = places[(event.transcript_id, index)]
            assert int(row["places_no_intron"]) == (index in held)
            assert int(row["places_intron_like"]) == 1
        # the other haplotype has the gene and no copy
        other = per_junction(assemblies.root, f"haplotype{3 - haplotype}")
        assert all(int(other[(event.transcript_id, i)]["places_no_intron"]) == 0 for i in every)


def test_two_copies_of_one_parent_are_two_places(assemblies):
    events = {event.label: event for event in assemblies.simulation.events}
    first, second = events["two_copies_ref"], events["two_copies_nonref"]
    assert first.transcript_id == second.transcript_id
    key = (first.transcript_id, first.retained_junctions[0].index)
    assert int(per_junction(assemblies.root, "reference")[key]["places_no_intron"]) == 1
    assert int(per_junction(assemblies.root, "haplotype1")[key]["places_no_intron"]) == 2
    assert int(per_junction(assemblies.root, "haplotype2")[key]["places_no_intron"]) == 1
    rows = [
        row
        for row in assemblies.rows["haplotype1"]
        if (row["transcript_id"], int(row["junction_index"])) == key and row["state"] == "no_intron"
    ]
    assert {row["contig"] for row in rows} == {first.contig, second.contig}
    assert first.contig != second.contig


def per_junction(root, assembly: str) -> dict[tuple, dict]:
    with open(root / f"truth.{assembly}.per_junction.tsv", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
    return {(row["transcript_id"], int(row["junction_index"])): row for row in rows}


def test_every_junction_has_a_line_and_no_place_is_not_a_negative(assemblies, tmp_path):
    for assembly, rows in assemblies.rows.items():
        table = per_junction(assemblies.root, assembly)
        summary = json.loads((assemblies.root / f"truth.{assembly}.summary.json").read_text())
        every = sum(len(t.junctions) for t in assemblies.simulation.transcripts)
        assert len(table) == summary["junctions"] == every
        assert summary["junctions_without_a_row"] == 0
        for state in ("no_intron", "intron_like", "other_gap"):
            assert sum(int(row[f"places_{state}"]) for row in table.values()) == sum(
                row["state"] == state for row in rows
            )
        with_a_copy = sum(int(row["places_no_intron"]) > 0 for row in table.values())
        assert summary["junctions_with_a_place_without_the_intron"] == with_a_copy
    # an assembly that holds one side of a junction only: no row, and a line of zeros
    # that says the junction was not assessed, with a count of such junctions
    two = ONE_JUNCTION + "g\tt\t2\t70\tchr1\t+\t1571\t1870\t300\n"
    done = run_script(tmp_path, two, sam_record("t", 0, 1001, "40=500N30=30S"))
    assert done.returncode == 0
    lines = (tmp_path / "out.per_junction.tsv").read_text().splitlines()
    # then the lengths of the two exons, and that neither is short
    exons = ["no", "no", "."]
    assert lines[1].split("\t")[2:] == ["1", "500", "yes", "0", "1", "0", "0", "40", "30", *exons]
    assert lines[2].split("\t")[2:] == ["2", "300", "yes", "0", "0", "0", "0", "30", "30", *exons]
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert (summary["junctions"], summary["junctions_without_a_row"]) == (2, 1)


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
    # a row in the other state, or more than 10 bases away, matches nothing
    result = compare([row(100, "intron_like"), row(111)], ({("t", 1, "c", 100): "a"}, {}))
    assert result["missed"] == {"a": [("t", 1, "c", 100)]}
    assert len(result["unexpected"]) == 2
    # 4 to 10 bases away, the junction is found to the side, which is counted apart
    result = compare([row(104)], ({("t", 1, "c", 100): "a"}, {}))
    assert result["nearby"] == {"a": [("t", 1, "c", 100)]}
    assert result["found"] == result["missed"] == {} and result["unexpected"] == []
    # a row within 3 bases is taken first, and a second row nearby is then unexpected
    result = compare([row(106), row(101)], ({("t", 1, "c", 100): "a"}, {}))
    assert result["found"] == {"a": [("t", 1, "c", 100)]} and result["nearby"] == {}
    assert result["unexpected"] == [("no_intron", "t", 1, "c", 106)]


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
    assert result["missed"] == result["nearby"] == {} and result["unexpected"] == []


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

DEFAULTS = {
    "flank": 30,
    "min_aligned": 20,
    "max_gap": 10,
    "max_shift": 10,
    "min_flank_identity": 0.6,
    "short_exon": 22,
    "short_terminal_exon": 20,
}


def junction(position: int, intron: int = 500, index: int = 1) -> dict:
    return {
        "gene_id": "g",
        "transcript_id": "t",
        "junction_index": index,
        "junction_position": position,
        "intron_length": intron,
    }


def rows_for(
    cigar: str, position: int, reverse: bool, junctions: list[dict], **changes
) -> list[dict]:
    options = SimpleNamespace(**{**DEFAULTS, **changes})
    stretches, length = assembly_junctions.segments(cigar, position, reverse)
    return assembly_junctions.junction_rows(stretches, length, junctions, options)[0]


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
    assert (row["left_aligned"], row["left_matches"], row["left_edits"]) == (30, 27, 3)
    assert row["right_edits"] == 0  # the gap at the junction is not an edit of a flank
    # 6 transcript bases after the junction are not aligned (an insertion in the transcript)
    (row,) = rows_for("40=6I54=", 1001, False, [junction(40)])
    assert (row["gap"], row["unaligned"], row["right_aligned"]) == (0, 6, 24)
    assert (row["left_edits"], row["right_edits"]) == (0, 6)
    # without = and X the match and edit columns cannot be filled
    (row,) = rows_for("100M", 1001, False, [junction(40)])
    assert (row["left_matches"], row["right_matches"]) == (".", ".")
    assert (row["left_edits"], row["right_edits"]) == (".", ".")


def test_edits_in_a_flank_count_insertions_and_deletions():
    # left flank, transcript bases 11..40: 2 mismatches, 3 assembly bases skipped, and
    # 2 transcript bases left out. Right flank: clean.
    (row,) = rows_for("15=2X5=3D6=2I10=60=", 1001, False, [junction(40)])
    assert (row["left_aligned"], row["left_matches"], row["left_edits"]) == (28, 26, 7)
    assert (row["right_matches"], row["right_edits"], row["state"]) == (30, 0, "no_intron")
    # a transcript that lies reversed on the assembly has its CIGAR written backward.
    # Left and right are in transcript order, so the counts are the same.
    (row,) = rows_for("60=10=2I6=3D5=2X15=", 1001, True, [junction(40)])
    assert (row["left_aligned"], row["left_matches"], row["left_edits"]) == (28, 26, 7)
    assert (row["right_matches"], row["right_edits"], row["state"]) == (30, 0, "no_intron")


def test_a_flank_that_reaches_across_a_short_exon():
    # exons of 40, 12, and 48 bases, with introns of 500 and 300 bases, all present
    junctions = [junction(40, 500, 1), junction(52, 300, 2)]
    first, second = rows_for("40=500N12=300N48=", 1001, False, junctions)
    assert (first["left_exon_length"], first["right_exon_length"]) == (40, 12)
    assert (second["left_exon_length"], second["right_exon_length"]) == (12, 48)
    # the right flank of the first junction covers the short exon and 18 bases beyond the
    # second junction. The intron between them is not an edit of that flank.
    assert (first["right_aligned"], first["right_matches"], first["right_edits"]) == (30, 30, 0)
    assert (first["state"], second["state"]) == ("intron_like", "intron_like")


def test_an_intron_that_the_aligner_placed_beside_the_junction():
    # the intron of 500 bases lies 3 transcript bases before the junction, and the two
    # bases after it are mismatches: 37 bases, the intron, base 38, bases 39 and 40
    (row,) = rows_for("37=500N1=2X60=", 1001, False, [junction(40)])
    assert (row["gap"], row["gap_shift"], row["state"]) == (500, -3, "intron_like")
    # the positions are those of the junction with the gap moved to it
    assert (row["left_position"], row["right_position"]) == (1040, 1541)
    # the intron is not an edit of the flank, and the two mismatches are
    assert (row["left_aligned"], row["left_edits"], row["right_edits"]) == (30, 2, 0)
    # the same alignment of a transcript that lies reversed: its bases 1 to 60 come last,
    # and the intron lies 3 bases after the junction
    (row,) = rows_for("37=500N1=2X60=", 1001, True, [junction(60)])
    assert (row["gap"], row["gap_shift"], row["state"]) == (500, 3, "intron_like")
    # farther to the side than --max-shift, the skip is no gap of this junction. The
    # flank ends at it, and 3 aligned bases are too few.
    assert rows_for("37=500N1=2X60=", 1001, False, [junction(40)], max_shift=2) == []
    # a skip of up to --max-gap bases beside the junction is an edit of the flank
    (row,) = rows_for("37=8N3=60=", 1001, False, [junction(40)])
    assert (row["gap"], row["gap_shift"], row["state"]) == (0, 0, "no_intron")
    assert row["left_edits"] == 8


def test_an_intron_that_the_aligner_split_in_two():
    # 60 and 440 bases, with two aligned bases in between, both before the junction
    (row,) = rows_for("34=60N2=440N1=3X60=", 1001, False, [junction(40)])
    assert (row["gap"], row["state"]) == (500, "intron_like")
    assert row["gap_shift"] == -4  # that of the larger piece
    assert (row["left_position"], row["right_position"]) == (1040, 1541)
    # one piece at the junction and one after it
    (row,) = rows_for("40=440N3=60N57=", 1001, False, [junction(40)])
    assert (row["gap"], row["gap_shift"], row["state"]) == (500, 3, "intron_like")
    assert (row["left_position"], row["right_position"]) == (1040, 1541)


def test_a_flank_ends_where_the_alignment_jumps_to_another_place():
    # 20 bases after the junction, the alignment goes on 8,000 bases away. Those bases
    # lie at another place, and are neither aligned bases of this junction nor edits.
    (row,) = rows_for("60=8000N40=", 1001, False, [junction(40)])
    assert (row["state"], row["right_aligned"], row["right_edits"]) == ("no_intron", 20, 0)
    assert (row["left_aligned"], row["gap"], row["gap_shift"]) == (30, 0, 0)
    # with fewer than --min-aligned bases before the jump there is no row
    assert rows_for("55=8000N45=", 1001, False, [junction(40)]) == []
    # the same on the left side
    (row,) = rows_for("20=8000N80=", 1001, False, [junction(40)])
    assert (row["state"], row["left_aligned"], row["left_edits"]) == ("no_intron", 20, 0)
    # 23 bases before the junction that only resemble the transcript, between two jumps:
    # 13 of them match, which is more than half of the 23 and less than half of the 30
    # bases of a whole flank. Found in a seed that was held out: an alignment of a
    # truncated copy went on, 10,000 bases away, in 49 such bases.
    assert rows_for("17=8000N13=10X60=", 1001, False, [junction(40)]) == []
    (row,) = rows_for("17=8000N20=3X60=", 1001, False, [junction(40)])
    assert (row["left_aligned"], row["left_matches"], row["left_edits"]) == (23, 20, 3)


def test_a_flank_needs_a_minimum_identity():
    # 12 of the 30 bases before the junction are mismatches: an identity of 0.6
    assert len(rows_for("28=12X60=", 1001, False, [junction(40)])) == 1
    assert rows_for("27=13X60=", 1001, False, [junction(40)]) == []
    assert len(rows_for("27=13X60=", 1001, False, [junction(40)], min_flank_identity=0.5)) == 1
    # skipped assembly bases count: 25 matches with 5 + 6 edits are 0.69, and 20
    # matches with 10 + 8 edits are 0.53
    assert len(rows_for("25=5X6D10=50=", 1001, False, [junction(40)])) == 1
    assert rows_for("20=10X8D10=50=", 1001, False, [junction(40)]) == []
    stretches, length = assembly_junctions.segments("24=16X60=", 1001, False)
    options = SimpleNamespace(**DEFAULTS)
    assert assembly_junctions.junction_rows(stretches, length, [junction(40)], options) == ([], 1)
    # without = and X the identity is not known, and the row is kept
    assert len(rows_for("100M", 1001, False, [junction(40)], min_flank_identity=1.0)) == 1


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


def left_out_of(cigar: str, junctions: list[dict], reverse: bool = False) -> list[dict]:
    stretches, length = assembly_junctions.segments(cigar, 1001, reverse)
    left_out: list[dict] = []
    options = SimpleNamespace(**DEFAULTS)
    with_list = assembly_junctions.junction_rows(stretches, length, junctions, options, left_out)
    # the list changes nothing about what is returned
    assert with_list == assembly_junctions.junction_rows(stretches, length, junctions, options)
    return left_out


def test_a_junction_without_a_row_says_which_requirement_it_did_not_meet():
    """For a diagnosis of why an alignment gave no row. Each junction of the transcript
    has a row or one entry, with the first requirement that was not met."""
    # no aligned base after the junction
    (entry,) = left_out_of("40=60S", [junction(40)])
    assert entry == {"junction_index": 1, "requirement": "not_covered"}
    # 15 aligned bases after it, where 20 are asked for
    (entry,) = left_out_of("40=500N15=45S", [junction(40)])
    assert (entry["requirement"], entry["left_aligned"], entry["right_aligned"]) == (
        "flank_not_aligned",
        30,
        15,
    )
    assert (entry["left_position"], entry["right_position"]) == (1040, 1541)
    # the exon of 5 bases between two junctions is left out
    junctions = [junction(50, 500, 1), junction(55, 300, 2)]
    found = left_out_of("50=5I50=", junctions)
    assert [(entry["junction_index"], entry["requirement"]) for entry in found] == [
        (1, "exon_not_aligned"),
        (2, "exon_not_aligned"),
    ]
    # 13 of the 30 bases before the junction are mismatches
    (entry,) = left_out_of("27=13X60=", [junction(40)])
    assert entry["requirement"] == "flank_identity"
    assert (round(entry["left_identity"], 4), entry["right_identity"]) == (0.5667, 1.0)
    assert (entry["left_position"], entry["right_position"]) == (1040, 1041)
    # on the reverse strand the positions are those of the transcript's bases
    (entry,) = left_out_of("60=13X27=", [junction(40)], reverse=True)
    assert (entry["requirement"], entry["left_position"], entry["right_position"]) == (
        "flank_identity",
        1061,
        1060,
    )
    # Found by the review agent: a gap of 400 bases that the aligner put three bases
    # after the junction is the junction's own gap, and a row has its two positions
    # with the gap moved to the junction. An entry has the same two positions, whichever
    # requirement was not met. The first version gave those from before the move.
    (entry,) = left_out_of("27=13X3=400N57=", [junction(40)])
    assert (entry["requirement"], entry["left_position"], entry["right_position"]) == (
        "flank_identity",
        1040,
        1441,
    )
    assert (entry["gap"], entry["gap_shift"]) == (400, 3)
    (row,) = rows_for("43=400N57=", 1001, False, [junction(40)])
    assert (row["left_position"], row["right_position"]) == (1040, 1441)
    assert (row["gap"], row["gap_shift"], row["state"]) == (400, 3, "intron_like")
    (entry,) = left_out_of("25S15=3=400N57=", [junction(40)])
    assert (entry["requirement"], entry["left_position"], entry["right_position"]) == (
        "flank_not_aligned",
        1015,
        1416,
    )
    assert (entry["gap"], entry["gap_shift"]) == (400, 3)
    # a junction with a row has no entry, and the two together are every junction
    found = left_out_of("50=500N5=300N20=30S", [*junctions, junction(90, 400, 3)])
    assert [(entry["junction_index"], entry["requirement"]) for entry in found] == [
        (3, "not_covered")
    ]
    assert left_out_of("100=", [junction(40)]) == []


def test_an_intron_no_longer_than_the_allowed_gap_shows_nothing():
    (with_it, without) = (
        rows_for(cigar, 1001, False, [junction(40, intron=8)])[0] for cigar in ("40=8N60=", "100=")
    )
    assert with_it["junction_informative"] == without["junction_informative"] == "no"
    # the gap is small with the intron and without it, so neither row says "no intron"
    assert with_it["state"] == without["state"] == "uninformative"
    assert (with_it["gap"], without["gap"]) == (8, 0)
    # one base longer than the allowance, and the intron can be told
    (with_it, without) = (
        rows_for(cigar, 1001, False, [junction(40, intron=11)])[0]
        for cigar in ("40=11N60=", "100=")
    )
    assert (with_it["state"], without["state"]) == ("intron_like", "no_intron")
    assert with_it["junction_informative"] == without["junction_informative"] == "yes"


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
    done = run_script(tmp_path, ONE_JUNCTION, good, "--min-flank-identity", "2")
    assert done.returncode != 0 and "--min-flank-identity" in done.stderr
    done = run_script(tmp_path, ONE_JUNCTION, good, "--max-shift", "-1")
    assert done.returncode != 0 and "--max-shift" in done.stderr
    # a place that is left out for the identity of a flank is counted
    done = run_script(tmp_path, ONE_JUNCTION, good + sam_record("t", 256, 5001, "24=16X60="))
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert summary["rows"] == 1 and summary["places_left_out_for_the_identity_of_a_flank"] == 1
    assert (summary["max_shift"], summary["min_flank_identity"]) == (10, 0.6)


def test_a_tiny_intron_is_set_apart_in_all_three_outputs(tmp_path):
    """Found by the review agent: an intact intron of 6 bases was counted as missing."""
    table = (
        HEADER
        + "g\tt\t1\t50\tchr1\t+\t1051\t1056\t6\n"
        + "g\tt\t2\t100\tchr1\t+\t1107\t1606\t500\n"
    )
    # the gene itself, with both introns, and a copy elsewhere without them
    sam = sam_record("t", 0, 1001, "50=6N50=500N50=") + sam_record("t", 256, 9001, "150=")
    done = run_script(tmp_path, table, sam)
    assert done.returncode == 0
    with open(tmp_path / "out.junctions.tsv", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    states = [(row["junction_index"], row["alignment_start"], row["state"]) for row in rows]
    assert states == [
        ("1", "1001", "uninformative"),
        ("2", "1001", "intron_like"),
        ("1", "9001", "uninformative"),
        ("2", "9001", "no_intron"),
    ]
    assert [row["junction_informative"] for row in rows] == ["no", "yes", "no", "yes"]
    # the counts of the alignment leave the tiny intron out of "no intron" too
    assert {row["alignment_no_intron"] for row in rows[:2]} == {"0"}
    assert {row["alignment_no_intron"] for row in rows[2:]} == {"1"}
    assert {row["alignment_uninformative"] for row in rows} == {"1"}
    lines = (tmp_path / "out.per_junction.tsv").read_text().splitlines()
    assert lines[0].split("\t")[4:] == [
        "junction_informative",
        "places_no_intron",
        "places_intron_like",
        "places_other_gap",
        "places_uninformative",
        "left_exon_length",
        "right_exon_length",
        "left_exon_short",
        "right_exon_short",
        "set_aside",
    ]
    assert lines[1].split("\t")[2:9] == ["1", "6", "no", "0", "0", "0", "2"]
    assert lines[2].split("\t")[2:9] == ["2", "500", "yes", "1", "1", "0", "0"]
    # a short intron is not a short exon: nothing here is set aside
    assert {tuple(line.split("\t")[9:]) for line in lines[1:]} == {("50", "50", "no", "no", ".")}
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert summary["rows_by_state"] == {"intron_like": 1, "no_intron": 1, "uninformative": 2}
    assert summary["junctions"] == 2 and summary["junctions_uninformative"] == 1
    assert summary["junctions_with_a_place_without_the_intron"] == 1
    assert summary["junctions_without_a_row"] == 0


def script_rows(tmp_path, table: str, sam: str, *options) -> list[dict[str, str]]:
    done = run_script(tmp_path, table, sam, *options)
    assert done.returncode == 0, done.stderr
    with open(tmp_path / "out.junctions.tsv", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


TWO_JUNCTIONS = (
    HEADER + "g\tt\t1\t50\tchr1\t+\t1051\t1150\t100\n" + "g\tt\t2\t150\tchr1\t+\t1251\t1350\t100\n"
)


def test_each_row_is_at_the_annotated_locus_for_itself(tmp_path):
    """Found by the review agent: one alignment held the first junction at the gene and
    the second one, without its intron, 9,000 bases away. Both rows were said to lie at
    the annotated locus, because the alignment as a whole overlaps the gene."""
    sam = sam_record("t", 0, 1001, "50=100N50=9000N100=")
    rows = script_rows(tmp_path, TWO_JUNCTIONS, sam, "--annotated-assembly")
    found = [
        (row["junction_index"], row["state"], row["block_start"], row["at_annotated_locus"])
        for row in rows
    ]
    assert found == [("1", "intron_like", "1001", "yes"), ("2", "no_intron", "10201", "no")]
    assert (rows[1]["left_position"], rows[1]["block_end"]) == ("10250", "10300")
    # the gene itself, and a copy on the same contig
    sam = sam_record("t", 0, 1001, "50=100N100=100N50=") + sam_record("t", 256, 5001, "200=")
    rows = script_rows(tmp_path, TWO_JUNCTIONS, sam, "--annotated-assembly")
    assert [row["at_annotated_locus"] for row in rows] == ["yes", "yes", "no", "no"]
    # an alignment on the other strand at the same coordinates is not the gene
    rows = script_rows(
        tmp_path,
        TWO_JUNCTIONS,
        sam_record("t", 16, 1001, "50=100N100=100N50="),
        "--annotated-assembly",
    )
    assert [(row["state"], row["at_annotated_locus"]) for row in rows] == [
        ("intron_like", "no"),
        ("intron_like", "no"),
    ]
    # nor is one on another contig
    other = sam_record("t", 0, 1001, "50=100N100=100N50=").replace("chr1", "chr2")
    rows = script_rows(tmp_path, TWO_JUNCTIONS, other, "--annotated-assembly")
    assert {row["at_annotated_locus"] for row in rows} == {"no"}
    # an intron lost at the gene lies at the annotated locus
    rows = script_rows(
        tmp_path, TWO_JUNCTIONS, sam_record("t", 0, 1001, "150=100N50="), "--annotated-assembly"
    )
    assert [(row["state"], row["at_annotated_locus"]) for row in rows] == [
        ("no_intron", "yes"),
        ("intron_like", "yes"),
    ]
    # and without the option nothing is said
    rows = script_rows(tmp_path, TWO_JUNCTIONS, sam_record("t", 0, 1001, "150=100N50="))
    assert {row["at_annotated_locus"] for row in rows} == {"."}


def test_the_identity_that_the_threshold_was_applied_to_is_in_the_table(tmp_path):
    """Found by the review agent: the edits of a flank leave out the bases beyond a jump,
    so a flank that the filter saw at 20 of 30 looked like one without a difference."""
    # the left flank is transcript bases 11 to 40. The alignment jumps 500 bases after
    # base 20, so 10 of the 30 bases lie at another place.
    sam = sam_record("t", 0, 1001, "20=500N80=")
    (row,) = script_rows(tmp_path, ONE_JUNCTION, sam)
    assert (row["left_matches"], row["left_edits"]) == ("20", "0")
    assert (row["left_identity"], row["right_identity"]) == ("0.6667", "1.0000")
    # without = and X there is no identity
    sam = sam_record("t", 0, 1001, "100M")
    (row,) = script_rows(tmp_path, ONE_JUNCTION, sam)
    assert (row["left_identity"], row["right_identity"]) == (".", ".")
    # mismatches and a skipped base in the flank
    sam = sam_record("t", 0, 1001, "30=3X7=2D60=")
    (row,) = script_rows(tmp_path, ONE_JUNCTION, sam)
    assert (row["left_matches"], row["left_edits"], row["left_identity"]) == ("27", "3", "0.9000")


ONE_INTRON = HEADER + "g\tt\t1\t50\tchr1\t+\t1051\t1150\t100\n"


@pytest.mark.parametrize("gene_first", [True, False])
def test_the_same_positions_on_the_other_strand_are_another_row(tmp_path, gene_first):
    """Found by the review agent. An alignment on the reverse strand had the same first
    position and the same gap as the gene, and whichever record came second was dropped
    as a row already seen. The control then depended on the order of the records."""
    gene = sam_record("t", 0, 1001, "50=100N50=")
    reverse = sam_record("t", 272, 900, "50=100N1X49=")
    sam = gene + reverse if gene_first else reverse + gene
    rows = script_rows(tmp_path, ONE_INTRON, sam, "--annotated-assembly")
    found = {
        (row["strand"], row["left_position"], row["right_position"], row["at_annotated_locus"])
        for row in rows
    }
    assert found == {("+", "1050", "1151", "yes"), ("-", "1050", "949", "no")}
    assert len(rows) == 2 and {row["state"] for row in rows} == {"intron_like"}
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert summary["rows_by_state"] == {"intron_like": 2}


@pytest.mark.parametrize("direct_first", [True, False])
def test_of_two_alignments_of_one_junction_the_kept_row_does_not_depend_on_order(
    tmp_path, direct_first
):
    """Found by the review agent. Both alignments put the junction at the same two
    bases. In one the intron lies at the junction, in the other two bases beside it,
    and the script moved it back. The row that was kept was the one that came first."""
    direct = sam_record("t", 0, 1001, "50=100N50=")
    moved = sam_record("t", 256, 1001, "50=2X100N48=")
    sam = direct + moved if direct_first else moved + direct
    (row,) = script_rows(tmp_path, ONE_INTRON, sam, "--annotated-assembly")
    assert (row["left_position"], row["right_position"]) == ("1050", "1151")
    assert row["gap_shift"] == "0"
    assert (row["left_identity"], row["right_identity"]) == ("1.0000", "1.0000")
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert summary["rows_already_seen_in_another_alignment"] == 1
    # two shifted ones: the better flanks stay, whichever comes first
    worse = sam_record("t", 256, 1001, "45=3X2=2X100N48=")
    sam = moved + worse if direct_first else worse + moved
    (row,) = script_rows(tmp_path, ONE_INTRON, sam, "--annotated-assembly")
    assert (row["gap_shift"], row["left_identity"]) == ("2", "1.0000")
    # and two records that differ in nothing: one row, with the same values
    sam = direct + direct.replace("\t0\t", "\t256\t", 1)
    (row,) = script_rows(tmp_path, ONE_INTRON, sam, "--annotated-assembly")
    assert row["gap_shift"] == "0"


# ---- junctions next to a short exon


def around_an_exon(length: int, reverse: bool, kind: str) -> list[dict]:
    """Rows for exons of 60, ``length``, and 60 bases with introns of 500 and 300 bases.

    ``kind`` says what the alignment is: the gene with both introns, a copy without
    them, or what an aligner makes of the gene when it cannot place the middle exon by
    itself and lays its bases directly after the first exon.
    """
    junctions = [junction(60, 500, 1), junction(60 + length, 300, 2)]
    pieces = {
        "gene": ["60=", "500N", f"{length}=", "300N", "60="],
        "copy": [f"{120 + length}="],
        "misplaced": [f"{60 + length}=", "800N", "60="],
    }[kind]
    # a transcript that lies reversed on the assembly has its CIGAR written backward
    cigar = "".join(reversed(pieces) if reverse else pieces)
    return rows_for(cigar, 1001, reverse, junctions)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize(("length", "short"), [(21, True), (22, False), (23, False)])
def test_a_junction_next_to_an_internal_exon_of_fewer_than_22_bases_is_set_aside(
    length, short, reverse
):
    expected = {
        "gene": ("intron_like", "intron_like"),
        "copy": ("no_intron", "no_intron"),
        # the error that the rule is for: the first junction looks like one that has
        # lost its intron, at the gene itself
        "misplaced": ("no_intron", "other_gap"),
    }
    for kind, states in expected.items():
        first, second = around_an_exon(length, reverse, kind)
        # the state is what the alignment shows, set aside or not
        assert (first["state"], second["state"]) == states, kind
        assert (first["left_exon_length"], first["right_exon_length"]) == (60, length)
        # left and right are in transcript order, on either strand
        assert (first["left_exon_short"], first["right_exon_short"]) == (
            "no",
            "internal" if short else "no",
        )
        assert (second["left_exon_short"], second["right_exon_short"]) == (
            "internal" if short else "no",
            "no",
        )
        wanted = "short_adjacent_exon" if short else "."
        assert (first["set_aside"], second["set_aside"]) == (wanted, wanted), kind


@pytest.mark.parametrize("reverse", [False, True])
def test_only_the_junctions_of_the_short_exon_are_set_aside(reverse):
    # exons of 60, 12, 60, and 60 bases. A copy holds all three junctions, and the
    # third one, between two exons of 60 bases, stands for it.
    junctions = [junction(60, 500, 1), junction(72, 300, 2), junction(132, 400, 3)]
    rows = rows_for("192=", 1001, reverse, junctions)
    assert [row["state"] for row in rows] == ["no_intron"] * 3
    assert [row["set_aside"] for row in rows] == ["short_adjacent_exon"] * 2 + ["."]
    # the gene, with its three introns: set aside all the same, since the rule asks
    # the annotation and not the alignment
    pieces = ["60=", "500N", "12=", "300N", "60=", "400N", "60="]
    rows = rows_for("".join(reversed(pieces) if reverse else pieces), 1001, reverse, junctions)
    assert [row["state"] for row in rows] == ["intron_like"] * 3
    assert [row["set_aside"] for row in rows] == ["short_adjacent_exon"] * 2 + ["."]


@pytest.mark.parametrize("reverse", [False, True])
def test_a_short_first_or_last_exon_is_a_terminal_one(reverse):
    # exons of 12, 60, and 60 bases, then of 60, 60, and 12
    first, second = rows_for("132=", 1001, reverse, [junction(12, 500, 1), junction(72, 300, 2)])
    assert (first["left_exon_short"], first["right_exon_short"]) == ("terminal", "no")
    assert (first["set_aside"], second["set_aside"]) == ("short_adjacent_exon", ".")
    first, second = rows_for("132=", 1001, reverse, [junction(60, 500, 1), junction(120, 300, 2)])
    assert (second["left_exon_short"], second["right_exon_short"]) == ("no", "terminal")
    assert (first["set_aside"], second["set_aside"]) == (".", "short_adjacent_exon")
    # a transcript of two exons: each is the first or the last one
    (row,) = rows_for("72=", 1001, reverse, [junction(12, 500, 1)])
    assert (row["left_exon_short"], row["right_exon_short"]) == ("terminal", "no")
    # two short exons side by side, the first of them at the start of the transcript
    first, second = rows_for("84=", 1001, reverse, [junction(12, 500, 1), junction(24, 300, 2)])
    assert (first["left_exon_short"], first["right_exon_short"]) == ("terminal", "internal")
    assert (second["left_exon_short"], second["right_exon_short"]) == ("internal", "no")


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize(("length", "short"), [(19, True), (20, False), (21, False)])
def test_a_terminal_exon_is_short_below_20_bases(length, short, reverse):
    # exons of ``length``, 60, and 60 bases, then of 60, 60, and ``length``: an exon of 20
    # or 21 bases at an end of the transcript sets nothing aside, where the same exon
    # between two others would
    wanted = "short_adjacent_exon" if short else "."
    kind = "terminal" if short else "no"
    junctions = [junction(length, 500, 1), junction(length + 60, 300, 2)]
    first, second = rows_for(f"{length + 120}=", 1001, reverse, junctions)
    assert (first["left_exon_short"], first["right_exon_short"]) == (kind, "no")
    assert (first["set_aside"], second["set_aside"]) == (wanted, ".")
    junctions = [junction(60, 500, 1), junction(120, 300, 2)]
    first, second = rows_for(f"{length + 120}=", 1001, reverse, junctions)
    assert (second["left_exon_short"], second["right_exon_short"]) == ("no", kind)
    assert (first["set_aside"], second["set_aside"]) == (".", wanted)
    # a transcript of two exons has two terminal exons and no internal one
    (row,) = rows_for(f"{length + 21}=", 1001, reverse, [junction(length, 500, 1)])
    assert (row["left_exon_short"], row["right_exon_short"]) == (kind, "no")
    assert row["set_aside"] == wanted


def test_each_exon_of_a_junction_is_asked_by_its_own_kind():
    # exons of 21, 21, and 60 bases. The first is terminal and not short at 21. The
    # second is internal and short at 21, which sets both of its junctions aside.
    first, second = rows_for("102=", 1001, False, [junction(21, 500, 1), junction(42, 300, 2)])
    assert (first["left_exon_short"], first["right_exon_short"]) == ("no", "internal")
    assert (second["left_exon_short"], second["right_exon_short"]) == ("internal", "no")
    assert (first["set_aside"], second["set_aside"]) == ("short_adjacent_exon",) * 2
    # exons of 60, 21, and 21: the last one is terminal, and the middle one decides
    first, second = rows_for("102=", 1001, False, [junction(60, 500, 1), junction(81, 300, 2)])
    assert (second["left_exon_short"], second["right_exon_short"]) == ("internal", "no")
    assert (first["set_aside"], second["set_aside"]) == ("short_adjacent_exon",) * 2


def test_the_length_that_counts_as_short_is_an_option():
    junctions = [junction(60, 500, 1), junction(81, 300, 2)]
    for short_exon, wanted in ((20, "."), (21, "."), (22, "short_adjacent_exon"), (0, ".")):
        rows = rows_for("141=", 1001, False, junctions, short_exon=short_exon)
        assert {row["set_aside"] for row in rows} == {wanted}, short_exon
    # the length for a terminal exon is an option of its own: exons of 21, 60, and 60
    junctions = [junction(21, 500, 1), junction(81, 300, 2)]
    for terminal, wanted in ((20, "."), (21, "."), (22, "short_adjacent_exon"), (0, ".")):
        first, second = rows_for("141=", 1001, False, junctions, short_terminal_exon=terminal)
        assert (first["set_aside"], second["set_aside"]) == (wanted, "."), terminal


@pytest.mark.parametrize("short_exon", [30, 24, 22, 20, 15, 1, 0])
def test_settings_that_name_one_length_hold_it_for_every_exon(short_exon):
    # a run from before the two kinds were told apart has no length for a terminal exon,
    # and used the one it names for every exon, above 20 as well as below
    old = SimpleNamespace(short_exon=short_exon)
    assert assembly_junctions.short_limits(old) == (short_exon, short_exon)
    assert assembly_junctions.short_limits(
        SimpleNamespace(short_exon=short_exon, short_terminal_exon=None)
    ) == (short_exon, short_exon)
    # and a length that is given is taken as given, also above the one for an internal exon
    given = SimpleNamespace(short_exon=short_exon, short_terminal_exon=25)
    assert assembly_junctions.short_limits(given) == (short_exon, 25)


def test_with_20_for_every_exon_the_rule_is_the_one_of_run_005():
    # exons of 60, 20, and 60 bases, and of 20, 60, and 60: with --short-exon 20 neither
    # sets anything aside, and an exon of 19 bases does in both places
    old = {key: value for key, value in DEFAULTS.items() if key != "short_terminal_exon"}
    for length, wanted in ((20, "."), (21, "."), (19, "short_adjacent_exon")):
        options = SimpleNamespace(**{**old, "short_exon": 20})
        for junctions in (
            [junction(60, 500, 1), junction(60 + length, 300, 2)],
            [junction(length, 500, 1), junction(60 + length, 300, 2)],
        ):
            stretches, total = assembly_junctions.segments(f"{120 + length}=", 1001, False)
            rows = assembly_junctions.junction_rows(stretches, total, junctions, options)[0]
            assert rows[0]["set_aside"] == wanted, (length, junctions)
    # with 0 nothing is set aside, however short the exon
    rows = rows_for("121=", 1001, False, [junction(60, 500, 1), junction(61, 300, 2)], short_exon=0)
    assert [row["set_aside"] for row in rows] == [".", "."]
    assert [row["right_exon_short"] for row in rows] == ["no", "no"]


SHORT_EXON = (
    HEADER
    + "g\tt\t1\t60\tchr1\t+\t1061\t1560\t500\n"
    + "g\tt\t2\t72\tchr1\t+\t1573\t1872\t300\n"
    + "g\tt\t3\t132\tchr1\t+\t1933\t2332\t400\n"
    # a transcript that no alignment shows
    + "h\tu\t1\t50\tchr1\t+\t5051\t5550\t500\n"
    + "h\tu\t2\t58\tchr1\t+\t5559\t5858\t300\n"
)


def with_exon_lengths(table: str, lengths: dict[tuple, tuple]) -> str:
    """The junction table with the two columns that prepare-annotation writes now."""
    header, *lines = table.splitlines()
    out = [header + "\tleft_exon_length\tright_exon_length"]
    for line in lines:
        fields = line.split("\t")
        out.append("\t".join([line, *map(str, lengths[(fields[1], fields[2])])]))
    return "\n".join(out) + "\n"


EXON_LENGTHS = {
    ("t", "1"): (60, 12),
    ("t", "2"): (12, 60),
    ("t", "3"): (60, 60),
    ("u", "1"): (50, 8),
    ("u", "2"): (8, 70),
}


def summary_of(tmp_path) -> dict:
    return json.loads((tmp_path / "out.summary.json").read_text())


@pytest.mark.parametrize("new_table", [False, True])
def test_the_three_outputs_count_with_and_without_what_is_set_aside(tmp_path, new_table):
    # the gene as an aligner shows it when it lays the 12 bases beside the first exon,
    # and a copy without any intron
    gene = sam_record("t", 0, 1001, "72=800N60=400N60=")
    copy = sam_record("t", 256, 9001, "192=")
    table = with_exon_lengths(SHORT_EXON, EXON_LENGTHS) if new_table else SHORT_EXON
    rows = script_rows(tmp_path, table, gene + copy, "--annotated-assembly")
    found = [
        (row["junction_index"], row["at_annotated_locus"], row["state"], row["set_aside"])
        for row in rows
    ]
    assert found == [
        ("1", "yes", "no_intron", "short_adjacent_exon"),
        ("2", "yes", "other_gap", "short_adjacent_exon"),
        ("3", "yes", "intron_like", "."),
        ("1", "no", "no_intron", "short_adjacent_exon"),
        ("2", "no", "no_intron", "short_adjacent_exon"),
        ("3", "no", "no_intron", "."),
    ]
    # the counts of an alignment: by state with every row, then what is set aside
    at_gene, in_copy = rows[0], rows[3]
    assert (at_gene["alignment_no_intron"], at_gene["alignment_set_aside"]) == ("1", "2")
    assert at_gene["alignment_no_intron_not_set_aside"] == "0"
    assert (in_copy["alignment_no_intron"], in_copy["alignment_set_aside"]) == ("3", "2")
    assert in_copy["alignment_no_intron_not_set_aside"] == "1"
    with open(tmp_path / "out.per_junction.tsv", newline="") as handle:
        table_rows = {
            (row["transcript_id"], row["junction_index"]): row
            for row in csv.DictReader(handle, delimiter="\t")
        }
    exons = ("left_exon_length", "right_exon_length", "left_exon_short", "right_exon_short")
    assert [table_rows[("t", str(index))]["places_no_intron"] for index in (1, 2, 3)] == [
        "2",
        "1",
        "1",
    ]
    assert [table_rows[("t", str(index))]["set_aside"] for index in (1, 2, 3)] == [
        "short_adjacent_exon",
        "short_adjacent_exon",
        ".",
    ]
    assert tuple(table_rows[("t", "2")][column] for column in exons) == (
        "12",
        "60",
        "internal",
        "no",
    )
    # the transcript without an alignment. Its first two exons are known from the
    # junction positions. The length of its last one is in the table of
    # prepare-annotation, and an older table does not say it.
    first, second = table_rows[("u", "1")], table_rows[("u", "2")]
    assert tuple(first[column] for column in exons) == ("50", "8", "no", "internal")
    assert first["set_aside"] == second["set_aside"] == "short_adjacent_exon"
    assert tuple(second[column] for column in exons) == (
        ("8", "70", "internal", "no") if new_table else ("8", ".", "internal", ".")
    )
    # the exon before it is short, so it is set aside whatever the last exon is
    assert summary_of(tmp_path)["junctions_set_aside_unknown"] == 0
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert (summary["short_exon"], summary["short_terminal_exon"]) == (22, 20)
    assert (summary["junctions"], summary["junctions_set_aside"]) == (5, 4)
    assert (summary["rows"], summary["rows_set_aside"]) == (6, 4)
    assert summary["rows_by_state"] == {"intron_like": 1, "no_intron": 4, "other_gap": 1}
    assert summary["rows_by_state_not_set_aside"] == {"intron_like": 1, "no_intron": 1}
    assert summary["junctions_with_a_place_without_the_intron"] == 3
    assert summary["junctions_with_a_place_without_the_intron_not_set_aside"] == 1
    # nothing is set aside when the option says so, and the rows are otherwise the same
    plain = script_rows(tmp_path, table, gene + copy, "--annotated-assembly", "--short-exon", "0")
    assert {row["set_aside"] for row in plain} == {"."}
    same = [column for column in rows[0] if "set_aside" not in column and "short" not in column]
    assert [[row[column] for column in same] for row in plain] == [
        [row[column] for column in same] for row in rows
    ]


def test_alignments_of_other_transcripts_than_the_table_was_written_for_are_refused(tmp_path):
    table = with_exon_lengths(SHORT_EXON, EXON_LENGTHS)
    # 192 bases in the table, and an alignment of a sequence of 190
    done = run_script(tmp_path, table, sam_record("t", 0, 9001, "190="))
    assert done.returncode != 0
    assert "190 bases here and 192 in the junction table" in done.stderr
    done = run_script(tmp_path, table, sam_record("t", 0, 9001, "190=2S"))
    assert done.returncode == 0, done.stderr
    done = run_script(tmp_path, table, sam_record("t", 0, 9001, "192="), "--short-exon", "-1")
    assert done.returncode != 0 and "--short-exon" in done.stderr
    done = run_script(
        tmp_path, table, sam_record("t", 0, 9001, "192="), "--short-terminal-exon", "-1"
    )
    assert done.returncode != 0 and "--short-terminal-exon" in done.stderr


@pytest.mark.parametrize(
    ("given", "wanted"),
    [
        ((), (22, 20)),
        (("--short-exon", "20"), (20, 20)),
        (("--short-exon", "24"), (24, 24)),
        (("--short-exon", "22"), (22, 22)),
        (("--short-exon", "0"), (0, 0)),
        (("--short-exon", "24", "--short-terminal-exon", "20"), (24, 20)),
        (("--short-terminal-exon", "25"), (22, 25)),
        (("--short-exon", "0", "--short-terminal-exon", "12"), (0, 12)),
    ],
)
def test_the_summary_names_both_lengths_as_they_were_used(tmp_path, given, wanted):
    table = with_exon_lengths(SHORT_EXON, EXON_LENGTHS)
    done = run_script(tmp_path, table, sam_record("t", 0, 9001, "192="), *given)
    assert done.returncode == 0, done.stderr
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert (summary["short_exon"], summary["short_terminal_exon"]) == wanted


# exons of 21, 60, and 60 bases in t, and of 60, 21, and 60 in u
TERMINAL_OR_INTERNAL = with_exon_lengths(
    HEADER
    + "g\tt\t1\t21\tchr1\t+\t1022\t1521\t500\n"
    + "g\tt\t2\t81\tchr1\t+\t1582\t1881\t300\n"
    + "h\tu\t1\t60\tchr1\t+\t5061\t5560\t500\n"
    + "h\tu\t2\t81\tchr1\t+\t5582\t5881\t300\n",
    {("t", "1"): (21, 60), ("t", "2"): (60, 60), ("u", "1"): (60, 21), ("u", "2"): (21, 60)},
)


@pytest.mark.parametrize(
    ("given", "terminal_aside", "internal_aside"),
    [
        # the defaults: a terminal exon of 21 bases counts, an internal one does not
        ((), False, True),
        # one length, as before the two kinds were told apart: it holds for every exon
        (("--short-exon", "24"), True, True),
        (("--short-exon", "22"), True, True),
        (("--short-exon", "20"), False, False),
        (("--short-exon", "0"), False, False),
        (("--short-exon", "24", "--short-terminal-exon", "24"), True, True),
        (("--short-exon", "24", "--short-terminal-exon", "20"), False, True),
        (("--short-terminal-exon", "22"), True, True),
        (("--short-terminal-exon", "0"), False, True),
    ],
)
def test_a_command_line_of_before_keeps_its_meaning(
    tmp_path, given, terminal_aside, internal_aside
):
    sam = sam_record("t", 0, 9001, "141=") + sam_record("u", 0, 12001, "141=")
    rows = script_rows(tmp_path, TERMINAL_OR_INTERNAL, sam, *given)
    aside = {(row["transcript_id"], row["junction_index"]): row["set_aside"] != "." for row in rows}
    assert aside == {
        ("t", "1"): terminal_aside,
        ("t", "2"): False,
        ("u", "1"): internal_aside,
        ("u", "2"): internal_aside,
    }


def per_junction_row(tmp_path) -> dict[str, str]:
    with open(tmp_path / "out.per_junction.tsv", newline="") as handle:
        (row,) = csv.DictReader(handle, delimiter="\t")
    return row


@pytest.mark.parametrize("new_table", [False, True])
def test_whether_a_junction_is_set_aside_does_not_depend_on_an_alignment(tmp_path, new_table):
    """Found by the review agent. With a table that lacks the exon lengths, a transcript
    of 50 and 9 bases was set aside where it was aligned, and not where it was not."""
    table = HEADER + "g\tt\t1\t50\tchr1\t+\t1051\t1550\t500\n"
    if new_table:
        table = with_exon_lengths(table, {("t", "1"): (50, 9)})
    short = {
        "left_exon_length": "50",
        "right_exon_length": "9",
        "left_exon_short": "no",
        "right_exon_short": "terminal",
        "set_aside": "short_adjacent_exon",
    }
    unmapped = "t\t4\t*\t0\t0\t*\t*\t0\t0\t" + "ACGT" * 14 + "ACG\t*\n"
    for sam in (sam_record("t", 0, 9001, "59="), unmapped):
        assert run_script(tmp_path, table, sam).returncode == 0
        row = per_junction_row(tmp_path)
        assert {column: row[column] for column in short} == short
        summary = json.loads((tmp_path / "out.summary.json").read_text())
        assert (summary["junctions_set_aside"], summary["junctions_set_aside_unknown"]) == (1, 0)
    # a record that holds neither an alignment nor the sequence. The table of
    # prepare-annotation still says how long the exons are. An older table cannot, and
    # the junction is then counted as not known, and not as one that counts.
    assert run_script(tmp_path, table, "t\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n").returncode == 0
    row = per_junction_row(tmp_path)
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    if new_table:
        assert {column: row[column] for column in short} == short
        assert (summary["junctions_set_aside"], summary["junctions_set_aside_unknown"]) == (1, 0)
    else:
        assert (row["right_exon_length"], row["right_exon_short"]) == (".", ".")
        assert row["set_aside"] == "unknown"
        assert (summary["junctions_set_aside"], summary["junctions_set_aside_unknown"]) == (0, 1)
        # With a limit of 0 no exon is short, whatever its length. The length is still
        # shown as not known, and whether the junction counts is known.
        nothing = "t\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n"
        assert run_script(tmp_path, table, nothing, "--short-exon", "0").returncode == 0
        row = per_junction_row(tmp_path)
        assert (row["right_exon_length"], row["right_exon_short"], row["set_aside"]) == (
            ".",
            "no",
            ".",
        )
        summary = json.loads((tmp_path / "out.summary.json").read_text())
        assert (summary["junctions_set_aside"], summary["junctions_set_aside_unknown"]) == (0, 0)
    # the sequence of a record without an alignment is checked against the table too
    if new_table:
        done = run_script(tmp_path, table, unmapped.replace("ACGT" * 14, "ACGT" * 13))
        assert done.returncode != 0 and "55 bases here and 59 in the junction table" in done.stderr
