"""Run report 020, the mapped reads of line 335 at the junction of T09: the folder is
whole, as the run left it, and its outcome is the one that the results note states.

The run was an exploratory analysis after the test on Tan et al. 2016, made once. These
tests hold its report: every file by the checksums of the folder, the outcome and the
comparison with run 019 as they follow from the returned tables, and the job script
against the command blocks of the specification.
"""

import csv
import hashlib
import json
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
REPORT = REPO / "docs/dev/run-reports/020"
SPEC = REPO / "docs/dev/run-specs/020-the-mapped-reads-of-line-335-at-the-junction-of-t09.md"
NOTE = REPO / "docs/dev/truth-sets/tan-2016-result.md"
RUN_COMMIT = "58da2bb9fc9361034bc12d4e85f3a9e4039329e5"
# The list of checksums of the folder, as pull request 74 merged it (d6ca415). The list
# holds every other file, and this holds the list.
CHECKSUMS_OF_THE_FOLDER = "b3e0378b70daa830b7c2ed6acc1afb698ce15d4ef49365c7d15d89b142a1e278"
RUNS = ("SRR018521", "SRR018522")
TARGET = "NT_033777.3:14880795-14880957"
COMPARATOR = "NT_033777.3:14881797-14881852"
# molecules with a record on a transcript that passes the screen of run 019, by intron
PASSING = {
    "NT_033777.3:14879761-14879831": 0,
    "NT_033777.3:14879766-14879831": 0,
    "NT_033777.3:14880044-14880163": 2,
    TARGET: 0,
    "NT_033777.3:14881536-14881595": 5,
    COMPARATOR: 11,
}
BOTH = "spliced_and_with_intron"
ENOUGH = 5


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def summary() -> dict:
    return json.loads((REPORT / "out/t09.summary.json").read_text())


def molecules(intron: str, reading: str, run: str = "all", space: str = "either") -> int:
    """The molecules of a reading at an intron, from the reading table."""
    rows = [
        row
        for row in read(REPORT / "out/t09.reading.tsv")
        if (row["space"], row["intron"], row["run"], row["reading"], row["mapping_quality"])
        == (space, intron, run, reading, "all")
    ]
    assert len(rows) == 1
    return int(rows[0]["molecules"])


def blocks() -> list[str]:
    """The shell blocks of the specification, in their order."""
    found = []
    inside = False
    for line in SPEC.read_text().splitlines():
        if line.startswith("```"):
            inside = line == "```sh"
            if inside:
                found.append("")
        elif inside:
            found[-1] += line + "\n"
    return found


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
    assert len(there) == 25 and sorted(listed) == there
    wrong = [name for name in there if sha256(REPORT / name) != listed[name]]
    assert not wrong


def test_the_run_was_of_the_commit_the_inputs_and_the_commands_of_the_specification():
    summaries = [
        summary(),
        json.loads((REPORT / "locus/t09.locus.json").read_text()),
        json.loads((REPORT / "records/transcripts.records.tsv.summary.json").read_text()),
        json.loads((REPORT / "records/genome.records.tsv.summary.json").read_text()),
        json.loads((REPORT / "out/t09.run019_introns.tsv.summary.json").read_text()),
    ]
    assert {one["code_revision"] for one in summaries} == {RUN_COMMIT}
    # the six inputs that the job checked are the six that the specification pins
    checked = [
        line.split("  ")[0]
        for line in (REPORT / "provenance/inputs.sha256").read_text().splitlines()
    ]
    its = blocks()
    assert len(its) == 6 and len(checked) == 6
    pinned = re.findall(r"^([0-9a-f]{64})  \$", its[1], flags=re.MULTILINE)
    assert checked == pinned
    log = (REPORT / "provenance/slurm/rd020-41792320.out").read_text()
    assert log.count(": OK\n") == 6 and "FAILED" not in log
    # the command blocks of the specification are the blocks of the job script, whole,
    # byte for byte, and in their order. A block of the specification that is shortened
    # later is no longer the block that ran (review agent, 15 December 2026). The
    # specification had one editorial correction after the run, and this shows that no
    # command of it changed
    flags = re.MULTILINE | re.DOTALL
    of_the_specification = re.findall(rb"^```sh\n(.*?)^```\n", SPEC.read_bytes(), flags)
    job_bytes = (REPORT / "provenance/scripts/run020.sbatch").read_bytes()
    of_the_job = re.findall(rb"^# ---- specification, [^\n]+\n(.*?)^# ---- end\n", job_bytes, flags)
    assert len(of_the_specification) == 6
    assert of_the_specification == of_the_job
    assert [block.decode() for block in of_the_specification] == its
    job = job_bytes.decode()
    assert f"RUN_COMMIT={RUN_COMMIT}" in job
    assert "41792320|rd020|COMPLETED|" in (REPORT / "provenance/sacct.tsv").read_text()


def test_the_tables_are_those_that_the_summaries_name():
    found = summary()
    assert found["locus_sha256"] == sha256(REPORT / "locus/t09.locus.json")
    for name in ("reading", "points", "screen"):
        assert found[f"{name}_table_sha256"] == sha256(REPORT / f"out/t09.{name}.tsv")
    assert len(read(REPORT / "out/t09.reading.tsv")) == 2160
    assert len(read(REPORT / "out/t09.points.tsv")) == 2700
    assert len(read(REPORT / "out/t09.screen.tsv")) == 288
    # the two tables with read names stayed on the cluster, and are the ones that were read
    left = {Path(row["path"]).name: row for row in read(REPORT / "left-on-cluster.tsv")}
    assert sorted(left) == ["genome.records.tsv", "transcripts.records.tsv"]
    for space in ("transcripts", "genome"):
        name = f"{space}.records.tsv"
        its = json.loads((REPORT / f"records/{name}.summary.json").read_text())
        assert its["records_table_sha256"] == left[name]["sha256"]
        assert its["rows_written"] + 1 == int(left[name]["lines"])
        assert left[name]["sha256"] in found["records_tables_sha256"].values()
        assert not (REPORT / "records" / name).exists()


def test_the_outcome_follows_from_the_reading_table():
    spliced = molecules(TARGET, "spliced")
    with_intron = molecules(TARGET, "with_intron")
    at_the_comparator = molecules(COMPARATOR, "spliced")
    both = molecules(TARGET, BOTH)
    assert (spliced, with_intron, at_the_comparator, both) == (1, 19, 10, 0)
    if at_the_comparator < ENOUGH:
        outcome = "unresolved_few_spliced_at_the_comparator"
    elif with_intron < ENOUGH:
        outcome = "unresolved_few_with_the_intron_at_the_assay_junction"
    elif spliced >= ENOUGH:
        outcome = "molecules_met_the_spliced_criterion"
    elif spliced or both:
        outcome = "unresolved_few_or_conflicting_spliced_readings"
    else:
        outcome = "no_record_met_the_spliced_criterion"
    found = summary()
    assert found["outcome"] == outcome == "unresolved_few_or_conflicting_spliced_readings"
    assert found["enough_molecules"] == ENOUGH
    assert found["the_result_of_run_019_is_unchanged"] is True
    by_run = {
        (TARGET, "spliced"): (1, 0),
        (TARGET, "with_intron"): (13, 6),
        (COMPARATOR, "spliced"): (4, 6),
        (COMPARATOR, "with_intron"): (11, 10),
        (TARGET, BOTH): (0, 0),
        (COMPARATOR, BOTH): (0, 0),
    }
    for (intron, reading), numbers in by_run.items():
        assert tuple(molecules(intron, reading, run) for run in RUNS) == numbers
        where = "target" if intron == TARGET else "comparator"
        name = reading if reading == BOTH else f"{reading}_alone"
        in_the_summary = found["molecules_in_either_mapping"][where]
        assert tuple(in_the_summary[run][name] for run in RUNS) == numbers
        assert in_the_summary["all"][name] == sum(numbers)
    # the one molecule is seen in both mappings
    assert molecules(TARGET, "spliced", space="transcripts") == 1
    assert molecules(TARGET, "spliced", space="genome") == 1


def test_the_screen_of_run_019_applied_again_gives_the_totals_of_run_019():
    points = read(REPORT / "out/t09.points.tsv")
    here = {}
    for row in points:
        if (row["space"], row["run"], row["point"]) == ("transcripts", "all", "junction"):
            if (row["measure"], row["bin"]) == ("screen_of_run_019", "passes"):
                here[row["intron"]] = int(row["molecules"])
                # in every one of these rows the records are three times the molecules.
                # That is a ratio of two totals: it does not show that each molecule has
                # one record on each of the three transcripts
                assert int(row["records"]) == 3 * int(row["molecules"])
    assert here == PASSING
    # an intron without a row in the table of run 019 had no molecule there
    rows = read(REPORT / "out/t09.run019_introns.tsv")
    assert {row["gene_id"] for row in rows} == {"Dmel_CG3631"}
    before = {
        f"{row['contig']}:{row['intron_start']}-{row['intron_end']}": int(row["molecules"])
        for row in rows
    }
    assert {intron: before.get(intron, 0) for intron in PASSING} == PASSING
    # no record passes at the junction of the assay, where run 019 counted no molecule
    found = summary()
    assert found["agrees_with_the_zero_of_run_019"] is True
    assert found["at_the_assay_junction_passing_the_screen_of_run_019"] == {
        "records": 0,
        "molecules": 0,
    }


def test_each_molecule_that_reads_as_spliced_is_in_one_line_of_the_screen_table():
    screen = read(REPORT / "out/t09.screen.tsv")

    def fared(intron: str, run: str = "all", reading: str = "spliced") -> dict[str, int]:
        return {
            row["in_the_screen_of_run_019"]: int(row["molecules"])
            for row in screen
            if (row["intron"], row["run"], row["reading"]) == (intron, run, reading)
            and row["molecules"] != "0"
        }

    assert fared(TARGET) == fared(TARGET, "SRR018521") == {"right_short": 1}
    assert fared(COMPARATOR) == {"a_record_passes": 9, "right_short": 1}
    for intron in PASSING:
        for run in (*RUNS, "all"):
            for reading in ("spliced", BOTH):
                assert sum(fared(intron, run, reading).values()) == molecules(intron, reading, run)


def test_no_read_name_no_read_base_and_no_other_gene_is_in_the_folder():
    for path in REPORT.rglob("*"):
        if not path.is_file():
            continue
        text = path.read_text()
        assert not re.search(r"\b[SED]RR[0-9]+[./][0-9]+", text), path
        assert set(re.findall(r"Dmel_[A-Za-z0-9]+", text)) <= {"Dmel_CG3631"}, path
        if path.suffix == ".tsv":
            assert "read_name" not in text.splitlines()[0].split("\t"), path
        if path.name != "t09.locus.json":
            assert not re.search(r"[ACGTN]{20,}", text), path


def test_the_results_note_the_plan_and_the_specification_state_what_the_run_gave():
    note = NOTE.read_text()
    for wanted in (
        "## The follow-up on T09: run 020",
        "**The outcome is `unresolved_few_or_conflicting_spliced_readings`.**",
        '"1 molecule had a spliced record and no with-intron record at the assay junction. '
        '0 additional molecules had both."',
        "| `spliced` at the intron of the assay (`S`) | 1 | 0 | 1 |",
        "| `with_intron` at the intron of the assay (`W`) | 13 | 6 | 19 |",
        "| `spliced` at the comparator (`C`) | 4 | 6 | 10 |",
        "| Both ways at the intron of the assay (`B`) | 0 | 0 | 0 |",
        "Run 019's observed zero stands. The scarcity of spliced evidence remains unexplained.",
        "It is no second scoring, and the result above is unchanged.",
        RUN_COMMIT,
    ):
        assert wanted in note, wanted
    for intron, passing in PASSING.items():
        cells = [
            line for line in note.splitlines() if line.startswith(f"| `{intron.split(':')[1]}` |")
        ]
        assert len(cells) == 1
        assert cells[0].split("|")[3].strip() == str(passing)
        assert cells[0].split("|")[4].strip() == (str(passing) if passing else "no row")
    # the note does not say what the review agent took out of my reading of the run
    assert "did not lose" not in note
    plan = (REPO / "docs/dev/PLAN.md").read_text()
    assert "**Run 020 was made once, on 14 December 2026, and its outcome is unresolved:**" in plan
    assert "(0, 0, 2, 0, 5, and 11)" in plan
    spec = SPEC.read_text()
    assert f"from commit `{RUN_COMMIT}`, as Slurm job 41792320" in spec
    assert "**One editorial correction after the run, on 15 December 2026.**" in spec
    # the clause is quoted once, where the correction names it, and is no longer in force
    assert spec.count("since every record far from a junction falls short of it") == 1
    assert "are counted for the records near the intron.\n" in spec
