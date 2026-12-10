"""The table of rules for short exons counts a rule as the junction script applies it."""

import csv
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "docs/dev/benchmarks/short_exon_rules.py"
TABLES = SCRIPT.parent / "short_exon_rules"

# Transcript t has exons of 21, 21, 60, and 19 bases, and transcript u of 21 and 60.
# So t.1 and t.2 lie at an internal exon of 21 bases, t.3 at a terminal one of 19, and
# u.1 at a terminal one of 21.
PER_JUNCTION = (
    "transcript_id\tjunction_index\tleft_exon_length\tright_exon_length\n"
    "t\t1\t21\t21\n"
    "t\t2\t21\t60\n"
    "t\t3\t60\t19\n"
    "u\t1\t21\t60\n"
)
# every junction that is not listed is exact
CONTROL = (
    "transcript_id\tjunction_index\toutcome\nt\t1\tno_intron_at_gene\nu\t1\tother_gap_at_gene\n"
)
# t.2 is exact by one row and has a second row without its intron at the gene
ROWS = (
    "transcript_id\tjunction_index\tstate\tat_annotated_locus\n"
    "t\t1\tno_intron\tyes\n"
    "t\t2\tintron_like\tyes\n"
    "t\t2\tno_intron\tyes\n"
    "t\t3\tintron_like\tyes\n"
    "u\t1\tother_gap\tyes\n"
    "u\t1\tno_intron\tno\n"
)


def run(tmp_path, *arguments, rows=ROWS, per_junction=PER_JUNCTION):
    for name, text in (("pj.tsv", per_junction), ("control.tsv", CONTROL), ("rows.tsv", rows)):
        (tmp_path / name).write_text(text)
    command = [sys.executable, str(SCRIPT), "pj.tsv", "control.tsv", "rows.tsv", "--out", "out.tsv"]
    return subprocess.run([*command, *arguments], cwd=tmp_path, capture_output=True, text=True)


def table(path: Path) -> dict[tuple[str, str], dict[str, str]]:
    lines = [line for line in path.read_text().splitlines() if not line.startswith("#")]
    rows = csv.DictReader(lines, delimiter="\t")
    return {(row["short_exon"], row["short_terminal_exon"]): row for row in rows}


def counts(row: dict[str, str], where: str) -> tuple[int, ...]:
    names = ("junctions", "not_right", "no_intron_at_gene", "any_no_intron_at_gene")
    return tuple(int(row[f"{where}_{name}"]) for name in names)


def test_each_exon_is_asked_by_its_own_kind(tmp_path):
    done = run(tmp_path)
    assert done.returncode == 0, done.stderr
    rules = table(tmp_path / "out.tsv")
    assert list(rules) == [("20", "20"), ("22", "22"), ("22", "20"), ("24", "20")]
    # 20 for every exon: the terminal exon of 19 bases sets t.3 aside, and nothing else
    assert counts(rules[("20", "20")], "set_aside") == (1, 0, 0, 0)
    assert counts(rules[("20", "20")], "counted") == (3, 2, 1, 2)
    # 22 for every exon: all four
    assert counts(rules[("22", "22")], "set_aside") == (4, 2, 1, 2)
    assert counts(rules[("22", "22")], "counted") == (0, 0, 0, 0)
    # 22 and 20: the terminal exon of 21 bases counts, so u.1 stays
    assert counts(rules[("22", "20")], "set_aside") == (3, 1, 1, 2)
    assert counts(rules[("22", "20")], "counted") == (1, 1, 0, 0)
    for row in rules.values():
        assert (row["junctions"], row["uninformative"], row["set_aside_unknown"]) == ("4", "0", "0")
    # the checksums of the three inputs are in the table
    head = (tmp_path / "out.tsv").read_text().splitlines()[:4]
    assert [line.split("\t")[0] for line in head[1:]] == [
        "# pj.tsv",
        "# control.tsv",
        "# rows.tsv",
    ]


def test_a_rule_can_be_named(tmp_path):
    done = run(tmp_path, "--rule", "0:0", "--rule", "20:22")
    assert done.returncode == 0, done.stderr
    rules = table(tmp_path / "out.tsv")
    assert counts(rules[("0", "0")], "set_aside") == (0, 0, 0, 0)
    # a terminal exon of 21 bases is short at 22, and an internal one is not at 20
    assert counts(rules[("20", "22")], "set_aside") == (3, 2, 1, 1)
    assert run(tmp_path, "--rule", "22").returncode != 0
    assert run(tmp_path, "--rule", "22:-1").returncode != 0


def test_an_exon_of_unknown_length_and_rows_of_another_assembly(tmp_path):
    # an older junction table: the last exon of u is not known
    done = run(tmp_path, per_junction=PER_JUNCTION.replace("u\t1\t21\t60", "u\t1\t30\t."))
    assert done.returncode == 0, done.stderr
    row = table(tmp_path / "out.tsv")[("22", "20")]
    assert (row["set_aside_unknown"], row["set_aside_junctions"], row["counted_junctions"]) == (
        "1",
        "3",
        "0",
    )
    # rows that were not made with --annotated-assembly say nothing about the gene
    done = run(tmp_path, rows=ROWS.replace("\tyes", "\t.").replace("\tno\n", "\t.\n"))
    assert done.returncode != 0 and "at_annotated_locus" in done.stderr


@pytest.mark.parametrize(
    ("setting", "left"), [("k11_w3", ("93", "10", "23")), ("k13_w5", ("81", "9", "15"))]
)
def test_the_published_tables_of_run_005(setting, left):
    """What the rule of 22 and 20 bases leaves, as it is quoted in the README."""
    rules = table(TABLES / f"{setting}.ref.tsv")
    for rule in rules.values():
        assert rule["junctions"] == "154743"
    wanted = ("counted_not_right", "counted_no_intron_at_gene", "counted_any_no_intron_at_gene")
    split, every = rules[("22", "20")], rules[("22", "22")]
    assert tuple(split[name] for name in wanted) == left
    # the same junctions that are not right are left with 22 for every exon, at the cost
    # of 90 junctions more that are set aside, all of them right
    assert tuple(every[name] for name in wanted) == left
    assert (split["set_aside_junctions"], every["set_aside_junctions"]) == ("892", "982")
    assert split["set_aside_not_right"] == every["set_aside_not_right"]
    assert rules[("20", "20")]["set_aside_junctions"] == "664"
