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
    assert len(sums) == 4 + 7 * 4
    for (scenario, copies, overhang), counts in sums.items():
        assert counts == total(scenario, copies, int(overhang))


def test_the_numbers_that_the_readme_quotes():
    exact = {overhang: total("exact_copies", "exact", overhang) for overhang in (10, 25, 50, 100)}
    assert [exact[w]["not_spanning_counted"] for w in exact] == [120, 0, 0, 0]
    assert [exact[w]["spanning_the_window"] for w in exact] == [6726, 6644, 6527, 6045]
    assert [exact[w]["counted"] for w in exact] == [6713, 6632, 6516, 6033]
    assert [exact[w]["junctions_called"] for w in exact] == [295, 294, 293, 274]
    assert {exact[w]["junctions_with_10_spanning"] for w in exact} == {296}
    quoted = {
        "0.9": (615, 22, [594, 590, 581, 540], [21, 21, 21, 20]),
        "0.8": (821, 27, [615, 610, 604, 551], [23, 23, 23, 21]),
        "0.75": (1052, 35, [485, 483, 478, 263], [21, 21, 21, 11]),
    }
    for copies, (spanning, junctions, counted, called) in quoted.items():
        found = [total("diverged_copies", copies, overhang) for overhang in (10, 25, 50, 100)]
        assert {row["spanning"] for row in found} == {spanning}
        assert {row["junctions_with_10_spanning"] for row in found} == {junctions}
        assert [row["counted"] for row in found] == counted
        assert [row["junctions_called"] for row in found] == called
    # a read counted with a wider window is a read that holds the window
    for row in rows():
        assert int(row["counted_of_the_window"]) <= int(row["spanning_the_window"])
        assert int(row["counted_of_the_window"]) <= int(row["counted"])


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
