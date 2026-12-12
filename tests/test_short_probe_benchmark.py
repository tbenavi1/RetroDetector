"""The published comparison of the genome stage before and after the change of its
rule for a held intron, and one sample of it."""

import csv
import importlib.util
import subprocess
from collections import Counter
from pathlib import Path

import conftest
import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "docs/dev/benchmarks/short_probe.py"
FOLDER = REPO / "docs/dev/benchmarks/short_probe"
BEFORE = "c260bc5"  # the last commit with the rule as it was
COMMANDS = {
    "long_reads.tsv": "long --seeds 11 12 13 14 15 16 17 18 19 20",
    "diverged_pairs.tsv": "pairs --seeds 11 12 13 14 --read-lengths 150 76",
}


def load():
    spec = importlib.util.spec_from_file_location(SCRIPT.stem, SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def published(name: str) -> list[dict[str, str]]:
    with open(FOLDER / name, newline="") as handle:
        head = handle.readline()
        assert head == f"# docs/dev/benchmarks/short_probe.py {COMMANDS[name]}\n"
        return list(csv.DictReader(handle, delimiter="\t"))


def rows(table, **where) -> int:
    return sum(
        int(row["rows"])
        for row in table
        if all(row[column] == str(value) for column, value in where.items())
    )


@pytest.mark.parametrize(
    ("name", "at_a_probe_of_5_or_more"), list(zip(COMMANDS, (27332, 89643), strict=True))
)
def test_no_row_changes_at_a_probe_of_5_or_more(name, at_a_probe_of_5_or_more):
    table = published(name)
    assert tuple(table[0]) == load().COLUMNS
    further = [row for row in table if row["probe"] != "0"]
    assert sum(int(row["rows"]) for row in further) == at_a_probe_of_5_or_more
    assert all(row["category_before"] == row["category_after"] for row in further)
    # every probe sees the same rows of a kind of reads, whatever it makes of them
    by_probe = Counter()
    for row in table:
        by_probe[(row["read_length"], row["annotation"], row["probe"])] += int(row["rows"])
    for length, annotation, _probe in by_probe:
        same = {n for key, n in by_probe.items() if key[:2] == (length, annotation)}
        assert len(same) == 1


def test_the_long_reads_that_the_documents_quote():
    """README.md of the folder and PLAN.md."""
    table = published("long_reads.tsv")
    gene, copy = {"spans": "does_not_span"}, {"spans": "spans"}
    for probe in (5, 10, 20, 50):
        assert rows(table, probe=probe, **copy) == 6713
        left_out = {"category_before": "parent_with_intron", "category_after": "parent_with_intron"}
        # every read of a parent gene is left out, before and after
        assert rows(table, probe=probe, **gene) == rows(table, probe=probe, **gene, **left_out)
        assert rows(table, probe=probe, **gene) == 120
        assert rows(table, probe=probe, **copy, **left_out) == (4 if probe == 5 else 0)
    # a probe of 0 left out 409 rows of reads of copies, and now leaves out none of them.
    # Before the floor of five bases one was still left out, at a distance of 1.
    before = {"probe": 0, "category_before": "parent_with_intron"}
    assert rows(table, **before, **copy) == 409
    assert rows(table, **before, **copy, category_after="unclear") == 409
    assert round(100 * 409 / 6713) == 6
    # and it no longer leaves out the reads of a parent gene
    assert rows(table, **before, **gene, category_after="unclear") == 120
    assert rows(table, probe=0, category_after="parent_with_intron") == 0


def test_the_pairs_that_the_documents_quote():
    table = published("diverged_pairs.tsv")
    changed = [row for row in table if row["category_before"] != row["category_after"]]
    assert {(row["probe"], row["category_before"], row["category_after"]) for row in changed} == {
        ("0", "parent_with_intron", "unclear")
    }
    assert sum(int(row["rows"]) for row in changed) == 2738
    assert sum(int(row["rows"]) for row in changed if row["spans"] == "spans") == 2368
    assert rows(table, probe=0, category_after="parent_with_intron") == 0
    assert rows(table, read_length=150) - rows(table, read_length=150, probe=0) == 49542
    assert rows(table, read_length=76) - rows(table, read_length=76, probe=0) == 40101


def test_the_rule_before_must_be_the_rule_before():
    with pytest.raises(SystemExit, match="already has the changed rule"):
        load().rule_before(REPO)


def test_one_sample_of_the_long_reads_made_again(tmp_path):
    """Seed 11 with the rule of the commit before the change, when the clone has it."""
    pytest.importorskip("mappy")
    conftest.needs_commit(BEFORE)
    archive = subprocess.run(
        ["git", "archive", BEFORE, "src/retrodetector"], cwd=REPO, check=True, capture_output=True
    )
    subprocess.run(["tar", "-x", "-C", str(tmp_path)], input=archive.stdout, check=True)
    module = load()
    counts = module.long_reads(module.rule_before(tmp_path), [11])
    assert sum(counts.values()) % len(module.LONG_PROBES) == 0
    for key, n in counts.items():
        probe, was, now = key[3], key[5], key[6]
        assert was == now or (probe == 0 and (was, now) == ("parent_with_intron", "unclear")), (
            key,
            n,
        )
    by_probe = Counter()
    for key, n in counts.items():
        by_probe[key[3]] += n
    assert set(by_probe) == set(module.LONG_PROBES) and len(set(by_probe.values())) == 1
    assert by_probe[0] > 0


def test_a_missing_commit_is_skipped_and_fails_when_it_is_required(monkeypatch):
    """The review agent, 11 December 2026: both jobs of continuous integration passed
    while they skipped every test that runs the code of the commit before."""
    monkeypatch.delenv(conftest.REQUIRE_BASELINE, raising=False)
    with pytest.raises(pytest.skip.Exception, match="does not hold commit"):
        conftest.needs_commit("0" * 40)
    monkeypatch.setenv(conftest.REQUIRE_BASELINE, "1")
    with pytest.raises(pytest.fail.Exception, match="is set, and this clone does not hold"):
        conftest.needs_commit("0" * 40)
    conftest.needs_commit("HEAD")
    # continuous integration fetches the whole history and requires the commit
    text = (REPO / ".github/workflows/ci.yml").read_text()
    assert "fetch-depth: 0" in text and f'{conftest.REQUIRE_BASELINE}: "1"' in text
    # and runs the tests in as many processes as the runner has cores, with the plugin
    # that the development dependencies name
    assert "run: python -m pytest -q -rs -n auto\n" in text
    assert '"pytest-xdist>=3"' in (REPO / "pyproject.toml").read_text()
