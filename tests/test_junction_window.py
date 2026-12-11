"""The published table of the junction window benchmark, and one sample of it."""

import importlib.util
import tempfile
from collections import Counter
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "docs/dev/benchmarks/junction_window.py"
TABLE = REPO / "docs/dev/benchmarks/junction_window/windows.tsv"
KEYS = ("scenario", "seed", "copies", "overhang")


def load():
    spec = importlib.util.spec_from_file_location(SCRIPT.stem, SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def rows() -> list[dict[str, str]]:
    lines = [line for line in TABLE.read_text().splitlines() if not line.startswith("#")]
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]


def total(scenario: str, copies: str, overhang: int) -> dict[str, int]:
    (row,) = [
        row
        for row in rows()
        if (row["scenario"], row["seed"], row["copies"], row["overhang"])
        == (scenario, "total", copies, str(overhang))
    ]
    return {name: int(value) for name, value in row.items() if name not in KEYS}


def test_the_table_was_made_as_its_head_says_and_the_totals_are_sums():
    assert TABLE.read_text().splitlines()[0].endswith("--seeds 11 12 13 14 15 16 17 18 19 20")
    sums: dict = {}
    for row in rows():
        if row["seed"] != "total":
            key = (row["scenario"], row["copies"], row["overhang"])
            sums.setdefault(key, Counter()).update(
                {name: int(value) for name, value in row.items() if name not in KEYS}
            )
    # exact, the control, and the detector's count, and six identities in one scenario
    assert len(sums) == 3 * 4 + 9 * 4
    for (scenario, copies, overhang), counts in sums.items():
        assert counts == total(scenario, copies, int(overhang))


def test_the_numbers_that_the_readme_quotes():
    widths = (10, 25, 50, 100)
    exact = {overhang: total("exact_copies", "exact", overhang) for overhang in widths}
    assert [exact[w]["not_spanning_counted"] for w in widths] == [120, 0, 0, 0]
    assert [exact[w]["spanning_the_window"] for w in widths] == [6579, 6499, 6386, 5935]
    assert [exact[w]["counted"] for w in widths] == [6579, 6499, 6386, 5934]
    assert [exact[w]["junctions_called"] for w in widths] == [288, 287, 286, 269]
    assert {exact[w]["junctions_with_10_spanning"] for w in widths} == {288}
    assert {exact[w]["spanning"] for w in widths} == {6579}
    pooled = {overhang: total("exact_copies", "every_junction", overhang) for overhang in widths}
    assert [pooled[w]["junctions_called"] for w in widths] == [271, 268, 268, 249]
    assert {pooled[w]["junctions_with_10_spanning"] for w in widths} == {269}
    # at 10 the detector counts every read that spans but 13 of the control, and the 120
    assert pooled[10]["counted"] == 6726 - 13 + 120 and pooled[10]["spanning"] == 6726
    control = {w: total("exact_copies", "control_intron_deletion", w) for w in widths}
    assert [control[w]["counted"] for w in widths] == [134, 133, 130, 99]
    assert [control[w]["junctions_called"] for w in widths] == [7, 7, 7, 5]
    assert {(control[w]["spanning"], control[w]["junctions_with_10_spanning"]) for w in widths} == {
        (147, 8)
    }
    quoted = {
        "0.9": (615, 22, [594, 590, 581, 540], [21, 21, 21, 20]),
        "0.8": (821, 27, [615, 610, 604, 551], [23, 23, 23, 21]),
        "0.75": (1052, 35, [485, 483, 478, 263], [21, 21, 21, 11]),
    }
    for copies, (spanning, junctions, counted, called) in quoted.items():
        found = [total("diverged_copies", copies, overhang) for overhang in widths]
        assert {row["spanning"] for row in found} == {spanning}
        assert {row["junctions_with_10_spanning"] for row in found} == {junctions}
        assert [row["counted"] for row in found] == counted
        assert [row["junctions_called"] for row in found] == called
    # the two examples of the README: a read can be counted without holding the window
    # by the simulator, and can hold it without being counted
    by_seed = {
        (row["seed"], row["copies"], row["overhang"]): row
        for row in rows()
        if row["scenario"] == "diverged_copies"
    }
    one = by_seed[("11", "0.9", "50")]
    assert (one["counted"], one["spanning_the_window"]) == ("172", "171")
    other = by_seed[("15", "0.85", "50")]
    assert (other["counted"], other["spanning_the_window"]) == ("72", "73")
    for row in rows():
        assert int(row["counted_of_the_window"]) <= int(row["spanning_the_window"])
        assert int(row["counted_of_the_window"]) <= int(row["counted"])


def test_an_intron_deletion_is_no_copy():
    """The case of the review: one intron deletion and two retrocopies with junctions."""
    from types import SimpleNamespace

    module = load()
    junction = (SimpleNamespace(index=1),)
    events = {
        "control_intron_deletion": SimpleNamespace(
            label="control_intron_deletion", kind="intron_deletion", retained_junctions=junction
        ),
        "nonref_hom_full": SimpleNamespace(
            label="nonref_hom_full", kind="retrocopy", retained_junctions=junction
        ),
        "ref_diverged_90": SimpleNamespace(
            label="ref_diverged_90", kind="retrocopy", retained_junctions=junction
        ),
        "control_dna_duplication": SimpleNamespace(
            label="control_dna_duplication", kind="dna_duplication", retained_junctions=()
        ),
    }
    run = SimpleNamespace(
        events=events, simulation=SimpleNamespace(scenario=SimpleNamespace(diverged_copies=(0.9,)))
    )
    kinds = {kind: [event.label for event in found] for kind, found in module.kinds_of(run).items()}
    assert kinds == {
        "control_intron_deletion": ["control_intron_deletion"],
        "exact": ["nonref_hom_full"],
        "0.9": ["ref_diverged_90"],
    }
    odd = SimpleNamespace(label="x", kind="something_else", retained_junctions=junction)
    with pytest.raises(SystemExit, match="no group here"):
        module.kind_of(odd, {})


def test_one_sample_comes_out_as_published():
    pytest.importorskip("mappy")
    module = load()
    with tempfile.TemporaryDirectory() as root:
        found = module.one_sample(Path(root), 11, {})
    for (copies, overhang), counts in found.items():
        (row,) = [
            row
            for row in rows()
            if (row["scenario"], row["seed"], row["copies"], row["overhang"])
            == ("exact_copies", "11", copies, str(overhang))
        ]
        assert {name: counts[name] for name in (*module.COUNTS, "not_spanning_counted")} == {
            name: int(value) for name, value in row.items() if name not in KEYS
        }
