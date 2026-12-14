"""Run report 019, the scored run on the lines of Tan et al. 2016: the folder is whole, as
the run left it, and its result is the one that the plan and the results note state.

The run was made once and is not made again, so its report is the only record of the
result. These tests hold it: every file by the checksums of the folder, the score by
what its five files say, and the score against the tables of the freeze.
"""

import csv
import hashlib
import json
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
REPORT = REPO / "docs/dev/run-reports/019"
TRUTH = REPO / "docs/dev/truth-sets/tan-2016"
RUN_COMMIT = "467e0c30d86348699a39f6e1f24b6660c0370e37"
# The list of checksums of the folder, as pull request 71 merged it (6bff9f5). The list
# holds every other file, and this holds the list: a file that is changed with its
# line of the list written again is found (review agent, 14 December 2026).
CHECKSUMS_OF_THE_FOLDER = "158f2426dcf299aea2cb9c163f15a4372d7e557ace29a08d3b00189970604a17"
PRIMARY = "aligned_5_and_boundary_aligned"
CONDITIONS = {
    "as_now": "supporting",
    PRIMARY: f"supporting_{PRIMARY}",
    "gapless_5": "supporting_gapless_5",
}
# the most molecules at one eligible intron under the primary condition
MOST = {"T02": 18, "T03": 22, "T04": 107, "T05": 48, "T06": 20, "T07": 15, "T08": 80, "T09": 0}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def result(most: int | None, cutoff: int) -> str:
    if most is None:
        return "not_assessable"
    return "found" if most >= cutoff else "below_the_cutoff" if most else "zero"


def test_every_file_of_the_folder_is_the_one_of_its_checksums():
    assert sha256(REPORT / "files.sha256") == CHECKSUMS_OF_THE_FOLDER
    listed = {}
    for line in (REPORT / "files.sha256").read_text().splitlines():
        digest, _, name = line.partition("  ")
        listed[name.removeprefix("./")] = digest
    there = sorted(
        path.relative_to(REPORT).as_posix()
        for path in REPORT.rglob("*")
        if path.is_file() and path != REPORT / "files.sha256"
    )
    assert len(there) == 245 and sorted(listed) == there
    wrong = [name for name in there if sha256(REPORT / name) != listed[name]]
    assert wrong == []


def test_the_score_is_five_files_of_the_frozen_rule_at_the_commit_of_the_run():
    assert sorted(path.name for path in (REPORT / "score").iterdir()) == [
        "tan-2016.events.tsv",
        "tan-2016.genes.tsv",
        "tan-2016.introns.tsv",
        "tan-2016.shared.tsv",
        "tan-2016.summary.json",
    ]
    summary = json.loads((REPORT / "score/tan-2016.summary.json").read_text())
    assert (summary["rule_version"], summary["primary_condition"], summary["primary_cutoff"]) == (
        1,
        PRIMARY,
        10,
    )
    made = summary["genome_evidence_was_run_with"]
    assert made["code_revision"] == made["evidence_code_revision"] == RUN_COMMIT
    assert (made["probe"], made["junction_overhang"], made["min_support"]) == (10, 10, 10)
    assert (REPORT / "provenance/revision.txt").read_text().strip() == RUN_COMMIT
    # the pins of the freeze record: the events, the lines, and the junction table
    record = (TRUTH / "freeze-record.md").read_text()
    read_by_the_scorer = summary["sha256_of_what_was_read"]
    events = next(name for name in read_by_the_scorer if name.endswith("assay_events.tsv"))
    lines = next(name for name in read_by_the_scorer if name.endswith("preflight.lines.tsv"))
    assert read_by_the_scorer[events] == sha256(TRUTH / "assay_events.tsv")
    assert read_by_the_scorer[lines] == sha256(
        REPO / "docs/dev/run-reports/008/preflight.lines.tsv"
    )
    for pin in (
        read_by_the_scorer[events],
        read_by_the_scorer[lines],
        made["junction_table_sha256"],
    ):
        assert pin in record


def test_the_result_seven_of_the_eight_that_can_be_assessed():
    summary = json.loads((REPORT / "score/tan-2016.summary.json").read_text())
    assert (summary["events"], summary["assessable"]) == (10, 8)
    assert summary["primary_results"] == {
        "found": 7,
        "below_the_cutoff": 0,
        "zero": 1,
        "not_assessable": 2,
    }
    # the two counts beside the primary one, and the two other cutoffs: the same seven
    assert summary["found"] == dict.fromkeys(CONDITIONS, {"10": 7, "5": 7, "2": 7})
    events = {row["event"]: row for row in read(REPORT / "score/tan-2016.events.tsv")}
    assert len(events) == 10
    assert {name for name, row in events.items() if row["primary_result"] == "found"} == {
        "T02",
        "T03",
        "T04",
        "T05",
        "T06",
        "T07",
        "T08",
    }
    assert events["T09"]["primary_result"] == "zero"
    assert {events[name]["primary_result"] for name in ("T01", "T10")} == {"not_assessable"}
    assert {name: int(events[name][f"most_{PRIMARY}"]) for name in MOST} == MOST


def test_every_result_follows_from_the_candidate_introns_of_the_freeze():
    """The events table from the introns table, again: for each event, condition, and
    cutoff, the most molecules at one eligible intron and what follows from it. The
    candidate and the eligible introns are those of the events of the freeze."""
    frozen = {row["event"]: row for row in read(TRUTH / "assay_events.tsv")}
    introns = read(REPORT / "score/tan-2016.introns.tsv")
    events = read(REPORT / "score/tan-2016.events.tsv")
    assert len(introns) == 11 and [row["event"] for row in events] == sorted(frozen)

    def listed(value: str) -> list[str]:
        return [] if value in ("", ".") else value.split(";")

    checked = 0
    for event in events:
        was = frozen[event["event"]]
        assert (event["line"], event["gene_ids"]) == (was["line"], was["gene_ids"])
        of_the_event = [row for row in introns if row["event"] == event["event"]]
        assert [row["intron"] for row in of_the_event] == listed(was["candidate_introns"])
        eligible = [row for row in of_the_event if row["eligible"] == "yes"]
        assert sorted(row["intron"] for row in eligible) == sorted(listed(was["eligible_introns"]))
        for condition, column in CONDITIONS.items():
            most = max((int(row[column]) for row in eligible), default=None)
            assert event[f"most_{condition}"] == ("." if most is None else str(most))
            for cutoff in (10, 5, 2):
                assert event[f"{condition}_at_{cutoff}"] == result(most, cutoff)
                checked += 1
        assert event["primary_result"] == event[f"{PRIMARY}_at_10"]
    assert checked == 90
    # at every candidate intron the three counts are one number, and none was left out
    # by the genome stage
    for row in introns:
        assert len({row["before"], *(row[column] for column in CONDITIONS.values())}) == 1


def test_what_the_scorer_read_is_what_the_folder_and_its_inventory_hold():
    """Every file that the scorer read, by the digest that it recorded: a file of the
    folder has it, and a table that stays on the cluster has it in the inventory."""
    summary = json.loads((REPORT / "score/tan-2016.summary.json").read_text())
    stays = {row["path_under_work"]: row["sha256"] for row in read(REPORT / "left-on-cluster.tsv")}
    in_the_folder = in_the_inventory = 0
    for under_work, digest in summary["sha256_of_what_was_read"].items():
        # the scorer ran in the work directory, and named the two tables of the freeze
        # by their paths in the checkout
        if under_work.startswith("/"):
            continue
        if (REPORT / under_work).exists():
            assert sha256(REPORT / under_work) == digest, under_work
            in_the_folder += 1
        else:
            assert stays[under_work] == digest, under_work
            in_the_inventory += 1
    # for each of the nine lines five summaries in the folder and three tables that stay
    assert (in_the_folder, in_the_inventory) == (45, 27)
    copies = read(REPORT / "copy-manifest.tsv")
    assert len(copies) == 405 and {row["copy_is_the_source"] for row in copies} == {"yes"}
    assert all(row["sha256"] == row["copy_sha256"] for row in copies)


def test_the_folder_names_the_genes_of_the_ten_events_and_no_other():
    """The tables of every other gene of the nine lines stay on project storage, so that
    a later question about them can start blind."""
    panel = set()
    for row in read(TRUTH / "assay_events.tsv"):
        panel.update(row["gene_ids"].split(";"))
    assert len(panel) == 11
    named: dict[str, set[str]] = {}
    for path in REPORT.rglob("*"):
        if path.is_file():
            found = set(re.findall(r"Dmel_[A-Za-z0-9]+", path.read_text(errors="replace")))
            if found:
                named[path.relative_to(REPORT).as_posix()] = found
    assert sorted(named) == [
        "019-report.md",
        "score/tan-2016.events.tsv",
        "score/tan-2016.genes.tsv",
        "score/tan-2016.introns.tsv",
        "score/tan-2016.shared.tsv",
    ]
    assert set().union(*named.values()) == panel


def test_the_results_note_and_the_plan_state_the_result_of_the_score():
    note = (REPO / "docs/dev/truth-sets/tan-2016-result.md").read_text()
    events = {row["event"]: row for row in read(REPORT / "score/tan-2016.events.tsv")}
    for name, row in events.items():
        most = row[f"most_{PRIMARY}"]
        line = next(
            line for line in note.splitlines() if line.startswith(f"| {name} | {row['line']} |")
        )
        assert f"`{row['primary_result']}`" in line, name
        assert most == "." or f"| {most} " in line, name
    for commit in (RUN_COMMIT, "f4b58f25437ba21c6d4700536dd184456fcca8b5"):
        assert commit in note
    assert "Seven of the ten, which is seven of the eight that could be assessed" in note
    assert "It did not estimate precision" in note
    plan = (REPO / "docs/dev/PLAN.md").read_text()
    assert "seven of the ten events, which is seven of the eight that could be assessed" in plan
    assert "`docs/dev/truth-sets/tan-2016-result.md`" in plan
