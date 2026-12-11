"""Short read pairs through the two evidence stages of the package, against the truth.

The published tables of ``docs/dev/benchmarks/short_read_genome_evidence`` are checked
three ways: one of their samples is made again here, the legacy rows are set beside the
table of ``docs/dev/benchmarks/short_read_simulation``, which counts the same runs of
the legacy stage with other code, and the numbers that the documents quote are read
from them.
"""

import importlib.util
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "docs/dev/benchmarks/short_read_genome_evidence.py"
FOLDER = REPO / "docs/dev/benchmarks/short_read_genome_evidence"
# the table and the read lengths it was made with
PUBLISHED = {"rules.tsv": "150 76", "rules_45.tsv": "45"}
LEGACY_TABLE = REPO / "docs/dev/benchmarks/short_read_simulation/junctions.tsv"
SEED = 11
PROBES = [50, 20, 10, 5, 0]
KEYS = ("read_length", "seed", "group", "rule")


def load():
    spec = importlib.util.spec_from_file_location(SCRIPT.stem, SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def rows_of(path: Path) -> list[dict[str, str]]:
    lines = [line for line in path.read_text().splitlines() if not line.startswith("#")]
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]


def published_rows() -> list[dict[str, str]]:
    return [row for name in PUBLISHED for row in rows_of(FOLDER / name)]


def published(read_length: int, seed: str) -> dict[tuple[str, str], dict[str, int]]:
    return {
        (row["group"], row["rule"]): {
            name: int(value) for name, value in row.items() if name not in KEYS
        }
        for row in published_rows()
        if row["read_length"] == str(read_length) and row["seed"] == seed
    }


@pytest.mark.parametrize("name", PUBLISHED)
def test_the_published_tables_were_made_with_the_probes_that_are_tested(name):
    head = (FOLDER / name).read_text().splitlines()[0]
    assert head.endswith(
        f"--seeds 11 12 13 14 15 --read-lengths {PUBLISHED[name]} --probes "
        + " ".join(map(str, PROBES))
    )
    assert {row["read_length"] for row in rows_of(FOLDER / name)} == set(PUBLISHED[name].split())


def test_the_published_totals_are_the_sums_of_the_seeds():
    sums: dict = {}
    totals: dict = {}
    for row in published_rows():
        key = (row["read_length"], row["group"], row["rule"])
        target = totals if row["seed"] == "total" else sums
        counts = target.setdefault(key, Counter())
        counts.update({name: int(value) for name, value in row.items() if name not in KEYS})
    assert sums == totals and sums


def test_the_published_table_holds_this_run(short_read_mapped, short_read_run):
    """One sample of the table, made again with the code of the script."""
    module = load()
    mapped = short_read_mapped(SEED)
    assert mapped.simulation.scenario.short_read_length == 150
    counted = module.counted_pairs(
        mapped, PROBES, legacy=lambda _mapped, parent_filter: short_read_run(SEED, parent_filter)
    )
    measured = {
        key: {name: counts[name] for name in module.COLUMNS}
        for key, counts in module.tally(mapped, counted).items()
    }
    assert measured == published(150, str(SEED))


@pytest.mark.parametrize("parent_filter", [True, False])
def test_the_legacy_rows_agree_with_the_table_of_the_legacy_stage(parent_filter):
    """Two scripts count the same runs of the legacy stage, at 150 bases.

    The legacy stage calls a junction by its own rule, 10 reported pairs of which one is
    strong, and this table must not give it a call that it does not make.
    """
    module = load()
    other = {
        row["group"]: row
        for row in rows_of(LEGACY_TABLE)
        if row["seed"] == "total" and row["parent_filter"] == ("yes" if parent_filter else "no")
    }
    ours = published(150, "total")
    assert set(other) == {group for group, _rule in ours}
    for group, row in other.items():
        here = ours[(group, module.LEGACY[parent_filter])]
        assert here["junctions"] == int(row["junctions"])
        assert here["junctions_called"] == int(row["junctions_called"])
        by_fragment = here["spanning_counted"] + here["spanning_by_no_mate_counted"]
        assert by_fragment == int(row["spanning_pairs_reported"])
        assert here["not_spanning_counted"] == int(row["reported_pairs_not_spanning"])


def test_a_call_is_the_stage_s_own():
    """Ten counted pairs are no call. The call is what the stage itself says."""
    module = load()
    where = ("t1", 1)
    names = {f"pair{number}" for number in range(10)}
    mapped = SimpleNamespace(mate_spanning={where: {"copy": names}}, spanning={where: {}})
    mapped.spanning[where] = {"copy": names}
    rules = ("junction_evidence", "genome_evidence, probe 5", *module.LEGACY.values())
    counted = {rule: {where: names} for rule in rules}
    counted["calls"] = {
        # ten molecules at an intron of eight bases: the package counts and does not call
        "junction_evidence": set(),
        "genome_evidence, probe 5": {where},
        module.LEGACY[True]: set(),
        module.LEGACY[False]: {where},
    }
    counted["groups"] = {where: "no_copy"}
    found = module.tally(mapped, counted)
    assert found[("no_copy", "junction_evidence")]["junctions_called"] == 0
    assert found[("no_copy", "junction_evidence")]["spanning_counted"] == 10
    assert found[("no_copy", "genome_evidence, probe 5")]["junctions_called"] == 1
    assert found[("no_copy", module.LEGACY[True])]["junctions_called"] == 0
    assert found[("no_copy", module.LEGACY[False])]["junctions_called"] == 1
    assert found[("no_copy", module.LEGACY[True])]["spanning_counted"] == 10


def test_the_call_of_the_package_is_read_from_its_support_table(tmp_path):
    """Ten molecules across an intron of eight bases, which the package sets aside.

    The review of pull request 31 showed this case: the stage writes ten supporting
    molecules and ``meets_min_support=no``, and a benchmark that counts to ten itself
    would call the junction.
    """
    from retrodetector.junction_evidence import write_junction_evidence

    module = load()
    junctions = tmp_path / "junctions.tsv"
    junctions.write_text(
        "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
        "intron_length\ng\tshort\t1\t40\tc\t+\t8\ng\tlong\t1\t40\tc\t+\t11\n"
    )
    records = ["@SQ\tSN:short\tLN:400\n", "@SQ\tSN:long\tLN:400\n"]
    for transcript in ("short", "long"):
        for number in range(10):
            records.append(
                f"{transcript}{number}\t0\t{transcript}\t{11 + number}\t60\t45M\t*\t0\t0\t"
                f"{'A' * 45}\t*\n"
            )
    write_junction_evidence(records, junctions, tmp_path, "tx")
    support = tmp_path / "tx/tx.junction_support.tsv"
    molecules = {row["transcript_id"]: row["supporting_molecules"] for row in rows_of(support)}
    assert molecules == {"short": "10", "long": "10"}
    assert module.called_in(support, "meets_min_support") == {("long", 1)}


def total(read_length: int, group: str, rule: str) -> dict[str, int]:
    return published(read_length, "total")[(group, rule)]


@pytest.mark.parametrize(
    ("read_length", "callable_by_a_mate", "spanning", "resolved", "legacy"),
    [
        # read length, junctions of absent copies with 10 pairs that span by a mate, those
        # pairs, (junctions, pairs) resolved at probes of 50 and of 5, and (junctions
        # called, pairs with the junction between the mates) of the legacy stage without
        # its filter
        (150, 69, 1234, ((11, 443), (39, 848)), (72, 333)),
        (76, 57, 995, ((0, 0), (1, 292)), (74, 1608)),
        (45, 45, 834, ((0, 0), (0, 0)), (74, 3227)),
    ],
)
def test_the_numbers_that_the_documents_quote(
    read_length, callable_by_a_mate, spanning, resolved, legacy
):
    """README.md of the benchmark, genome_evidence.rst, simulation.rst, and PLAN.md."""
    absent = "absent_no_reference_copy"

    def of(rule: str, group: str = absent) -> dict[str, int]:
        return total(read_length, group, rule)

    def called_and_counted(rule: str) -> tuple[int, int]:
        return of(rule)["junctions_called"], of(rule)["spanning_counted"]

    assert of("junction_evidence")["junctions"] == 74
    assert of("junction_evidence")["junctions_with_10_spanning"] == callable_by_a_mate
    assert of("junction_evidence")["spanning"] == spanning
    # the package without a parent filter: every pair that spans, at every probe. Until
    # 11 December 2026 a probe of 0 left out 32%, 28%, and 14% of them, since two read
    # bases right at the junction passed for a held intron. A probe of 0 now shows
    # nothing of the intron, so it leaves out no pair, of a copy or of a gene.
    for rule in ("junction_evidence", *(f"genome_evidence, probe {n}" for n in (50, 20, 10, 5, 0))):
        assert called_and_counted(rule) == (callable_by_a_mate, spanning)
    assert of("genome_evidence, probe 0, resolved")["spanning_counted"] <= spanning
    # probes of 5, 10, and 20 resolve the same junctions of copies that the reference lacks
    for probe in (10, 20):
        junctions_resolved = of(f"genome_evidence, probe {probe}, resolved")["junctions_called"]
        assert junctions_resolved == resolved[1][0]
    assert called_and_counted("genome_evidence, probe 50, resolved") == resolved[0]
    assert called_and_counted("genome_evidence, probe 5, resolved") == resolved[1]
    # the package counts no pair for a junction that no mate of it spans, in any group
    for (_group, rule), counts in published(read_length, "total").items():
        if not rule.startswith("legacy"):
            assert counts["spanning_by_no_mate_counted"] == 0
            assert counts["not_spanning_counted"] == 0
    # the legacy stage: nothing called with its filter, and without it also pairs with
    # the junction between the mates, and one junction of the 285 that have no copy
    module = load()
    filtered = of(module.LEGACY[True])
    assert filtered["junctions_called"] == 0
    kept = (filtered["spanning_counted"], filtered["spanning_by_no_mate_counted"])
    assert kept == {150: (0, 0), 76: (0, 0), 45: (115, 1)}[read_length]
    unfiltered = of(module.LEGACY[False])
    assert (unfiltered["junctions_called"], unfiltered["spanning_by_no_mate_counted"]) == legacy
    no_copy = of(module.LEGACY[False], "no_copy")
    assert (no_copy["junctions"], no_copy["junctions_called"]) == (285, 1)
    assert no_copy["not_spanning_counted"] == {150: 232, 76: 453, 45: 732}[read_length]


def test_the_probe_changes_what_is_resolved_for_a_copy_in_the_reference():
    resolved = [
        total(76, "in_reference", f"genome_evidence, probe {probe}, resolved")["spanning_counted"]
        for probe in (5, 10, 20)
    ]
    assert resolved == [959, 922, 582]
    assert total(76, "in_reference", "junction_evidence")["spanning"] == 959


def test_the_shortest_read_that_the_default_probe_can_judge():
    """Two read bases 50 out from adjacent junction bases need a read of 102."""
    from retrodetector.genome_evidence import probes

    assert probes(51, 52, 50, 102) is not None
    assert probes(51, 52, 50, 101) is None
    assert probes(50, 51, 50, 101) is None


def test_one_pair_of_2_158_is_not_counted_at_45_bases():
    counted = sum(
        counts["spanning_counted"]
        for (_group, rule), counts in published(45, "total").items()
        if rule == "junction_evidence"
    )
    spanning = sum(
        counts["spanning"]
        for (_group, rule), counts in published(45, "total").items()
        if rule == "junction_evidence"
    )
    assert (counted, spanning) == (2157, 2158)
    for read_length, pairs in ((150, 3133), (76, 2637)):
        rows = published(read_length, "total")
        assert (
            sum(c["spanning_counted"] for (_g, r), c in rows.items() if r == "junction_evidence")
            == pairs
        )
        assert (
            sum(c["spanning"] for (_g, r), c in rows.items() if r == "junction_evidence") == pairs
        )


def test_the_legacy_filter_still_calls_a_junction_when_the_reference_has_another_copy():
    module = load()
    for read_length in (150, 76, 45):
        shared = total(read_length, "shared_parent", module.LEGACY[True])
        assert (shared["junctions"], shared["junctions_called"]) == (20, 20)
