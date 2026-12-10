"""The script of run specification 006, and the commands of its markdown."""

import csv
import re
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "docs/dev/run-specs/006/by_class_of_run_003.py"
SPEC = REPO / "docs/dev/run-specs/006-genome-evidence-on-run-001.md"
CATEGORIES = ("elsewhere", "parent_without_intron", "unclear", "not_aligned", "parent_with_intron")

SUPPORT = (
    "gene_id\ttranscript_id\tjunction_index\tjunction_position\tintron_length\t"
    "junction_informative\tmolecules\t" + "\t".join(CATEGORIES) + "\tsupporting_molecules\t"
    "meets_min_support\tmet_min_support_before\n"
    # reads of the gene: left out, as run 003 would have it
    "g1\ta\t1\t100\t500\tyes\t40\t0\t0\t0\t2\t38\t2\tno\tyes\n"
    # run 003 said intron_present, and most reads lie elsewhere
    "g2\tb\t1\t100\t500\tyes\t30\t25\t0\t0\t0\t5\t25\tyes\tyes\n"
    # reads of a copy: kept
    "g3\tc\t2\t200\t500\tyes\t20\t18\t1\t1\t0\t0\t20\tyes\tyes\n"
    # run 003 said mapped_elsewhere, and the reads hold the intron
    "g4\td\t1\t100\t500\tyes\t12\t3\t0\t0\t0\t9\t3\tno\tyes\n"
    # a junction that was never called, and is in the support table only
    "g5\te\t1\t100\t500\tyes\t4\t4\t0\t0\t0\t0\t4\tno\tno\n"
)
INTRONS = (
    "gene_id\ttranscript_id\tjunction_index\tmajority\n"
    "g1\ta\t1\tintron_present\n"
    "g2\tb\t1\tintron_present\n"
    "g3\tc\t2\tmapped_elsewhere\n"
    "g4\td\t1\tmapped_elsewhere\n"
)
REACH = (
    "gene_id\ttranscript_id\tjunction_index\tgroup\n"
    "g1\ta\t1\tparent_only\n"
    "g2\tb\t1\tdistant\n"
    "g3\tc\t2\tdistant\n"
    "g4\td\t1\tdistant\n"
    "g5\te\t1\tnone\n"
)


def run(tmp_path, support=SUPPORT, introns=INTRONS, reach=REACH):
    for name, text in (("support.tsv", support), ("introns.tsv", introns), ("reach.tsv", reach)):
        (tmp_path / name).write_text(text)
    command = [sys.executable, str(SCRIPT), "support.tsv", "introns.tsv", "reach.tsv", "out"]
    return subprocess.run(command, cwd=tmp_path, capture_output=True, text=True)


def table(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_the_junctions_by_the_class_of_run_003(tmp_path):
    done = run(tmp_path)
    assert done.returncode == 0, done.stderr
    lines = {
        (row["majority_in_run_003"], row["group"]): row
        for row in table(tmp_path / "out.by_class.tsv")
    }
    assert list(lines) == [
        ("intron_present", "all"),
        ("intron_present", "distant"),
        ("intron_present", "parent_only"),
        ("mapped_elsewhere", "all"),
        ("mapped_elsewhere", "distant"),
    ]
    held = lines[("intron_present", "all")]
    assert (held["junctions"], held["still_called"], held["molecules"]) == ("2", "1", "70")
    assert (held["elsewhere"], held["not_aligned"], held["parent_with_intron"]) == ("25", "2", "43")
    copies = lines[("mapped_elsewhere", "distant")]
    assert (copies["junctions"], copies["still_called"]) == ("2", "1")
    assert lines[("intron_present", "parent_only")]["still_called"] == "0"
    # the two junctions where the rules disagree, and no other
    disagree = table(tmp_path / "out.disagree.tsv")
    assert [
        (row["gene_id"], row["majority_in_run_003"], row["still_called"]) for row in disagree
    ] == [
        ("g2", "intron_present", "yes"),
        ("g4", "mapped_elsewhere", "no"),
    ]
    assert (disagree[1]["molecules"], disagree[1]["parent_with_intron"]) == ("12", "9")


def test_tables_of_other_evidence_are_refused(tmp_path):
    # a called junction of run 003 that the support table does not have
    done = run(tmp_path, support="\n".join(SUPPORT.splitlines()[:-2]) + "\n")
    assert done.returncode != 0 and "d junction 1" in done.stderr
    # one that did not meet the minimum before: another minimum, or other evidence
    done = run(tmp_path, introns=INTRONS + "g5\te\t1\tmapped_elsewhere\n")
    assert done.returncode != 0 and "did not meet the minimum support before" in done.stderr
    done = run(tmp_path, reach="\n".join(REACH.splitlines()[:2]) + "\n")
    assert done.returncode != 0 and "are not in reach.tsv" in done.stderr
    done = run(tmp_path, introns=INTRONS.replace("\tmajority", "\tclass"))
    assert done.returncode != 0 and "missing columns majority" in done.stderr


def test_the_tables_of_run_003_that_the_specification_reads_are_in_the_repository():
    report = REPO / "docs/dev/run-reports/003"
    for name in ("introns/ont_run001.junctions.tsv", "reach/ont_run001.junctions.tsv"):
        rows = table(report / name)
        assert {"transcript_id", "junction_index"} <= set(rows[0])
    majority = [row["majority"] for row in table(report / "introns/ont_run001.junctions.tsv")]
    # the numbers that the specification quotes
    assert len(majority) == 1501
    assert majority.count("intron_present") == 867
    assert majority.count("mapped_elsewhere") == 574
    assert majority.count("intron_deleted") == 45
    groups = [
        row["group"]
        for row in table(report / "reach/ont_run001.junctions.tsv")
        if row["meets_min_support"] == "yes"
    ]
    assert (groups.count("parent_only"), groups.count("distant")) == (952, 542)


@pytest.mark.parametrize("command", ["junction-evidence", "genome-evidence"])
def test_the_options_in_the_specification_exist(command):
    """Every option that the markdown gives to a retrodetector command is one it has."""
    text = SPEC.read_text()
    blocks = re.findall(r"```sh\n(.*?)```", text, flags=re.S)
    used = set()
    for block in blocks:
        joined = block.replace("\\\n", " ")
        for line in joined.splitlines():
            if f"retrodetector {command}" in line:
                used.update(re.findall(r"(--[a-z-]+)", line.split(f"retrodetector {command}")[1]))
    assert used, command
    shown = subprocess.run(
        [sys.executable, "-m", "retrodetector", command, "--help"], capture_output=True, text=True
    ).stdout
    for option in used:
        assert option in shown, option
