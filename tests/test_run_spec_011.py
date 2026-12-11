"""Run specification 011: its check, what its markdown names, and its steps as written."""

import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import test_reading_places as places
import test_run_spec_006 as run_006

REPO = Path(__file__).resolve().parents[1]
SPEC = REPO / "docs/dev/run-specs/011-where-the-readings-of-run-006-lie.md"
SPECS = REPO / "docs/dev/run-specs"
BENCHMARKS = REPO / "docs/dev/benchmarks"
CHECK = SPECS / "011/readings_check.py"
PUBLISHED = REPO / "docs/dev/run-reports/006/reads/probe50.summary.json"


def blocks() -> dict[str, str]:
    """The shell blocks of the specification, by the letter of their step."""
    found: dict[str, str] = {}
    step = "start"
    inside = False
    for line in SPEC.read_text().splitlines():
        heading = re.match(r"### ([A-Z])\. ", line)
        if heading:
            step = heading.group(1)
        elif line.startswith("```"):
            inside = line == "```sh"
        elif inside:
            found[step] = found.get(step, "") + line + "\n"
    return found


def test_the_specification_names_what_exists():
    text = SPEC.read_text()
    known = ""
    for name in re.findall(r"\$B/(\w+\.py)", text):
        assert (BENCHMARKS / name).exists(), name
        known += (BENCHMARKS / name).read_text()
    for name in re.findall(r"\$S/(\d+/\w+\.py)", text):
        assert (SPECS / name).exists(), name
        known += (SPECS / name).read_text()
    for path in re.findall(r"`(docs/dev/[^`\s]+)`", text):
        assert (REPO / path).exists() or path == "docs/dev/run-reports/011/", path
    for path in re.findall(r"\$R6/([\w./]+\.\w+)", text):
        assert (REPO / "docs/dev/run-reports/006" / path).exists(), path
    for path in re.findall(r"\$R3/([\w./]+\.\w+)", text):
        assert (REPO / "docs/dev/run-reports/003" / path).exists(), path
    for end in ("junctions.tsv", "cross.tsv", "opposed.tsv", "for_review.tsv", "summary.json"):
        assert (REPO / f"docs/dev/run-reports/006/reads/probe50.{end}").exists()
    for end in ("rows.tsv", "introns.tsv", "summary.json"):
        assert (BENCHMARKS / "opposed_readings" / f"probe50.{end}").exists()
    for option in set(re.findall(r"(--[a-z][a-z0-9-]+)", "".join(blocks().values()))):
        assert f'"{option}"' in known, option
    assert sorted(blocks()) == ["A", "B", "C", "start"]
    # the three files of run 006 are those that it left on the cluster
    left = (REPO / "docs/dev/run-reports/006/left-on-cluster.tsv").read_text()
    paths = re.findall(r"`(/scratch/\S+run006/\S+)`", text)
    assert len(paths) == 3
    for path in paths:
        assert sum(line.startswith(path + "\t") for line in left.splitlines()) == 1, path
    (line,) = [line for line in left.splitlines() if line.startswith(paths[2] + "\t")]
    assert line.split("\t")[2] == "673273" and "673,273 lines" in text
    for name in ("fly.junctions.tsv", "fly.transcripts.tsv"):
        assert (
            name in text
            and name in (REPO / "docs/dev/run-reports/005/left-on-cluster.tsv").read_text()
        )
    # the numbers that the specification quotes of run 006
    published = json.loads(PUBLISHED.read_text())
    kinds = published["readings_by_kind"]
    by_kind = [sum(kinds[group][kind] for group in kinds) for kind in ("same", "opposed", "other")]
    assert (published["readings"], *by_kind) == (179649, 162553, 11309, 5787)
    for number in ("179,649", "162,553", "11,309", "5,787", "1,501", "3,196", "673,272"):
        assert number in text, number
    assert published["junctions"] == 1501


def test_the_specification_keeps_off_the_held_out_reads_and_the_panel():
    text = SPEC.read_text()
    assert "touches none of them" in text and "SRP000694" not in text
    assert "bai_panel_match" not in text
    assert "nobody opens `docs/dev/truth-sets/bai-panel-curation/`" in text
    assert "aligns nothing" in text and "This step compares no readings" in text


def reports(tmp_path: Path) -> dict[str, Path]:
    """The files of a small run of the comparison of run 006, laid out as the reports
    of runs 003 and 006 are, and a small annotation."""
    done = run_006.both_rules(tmp_path / "made")
    assert done.returncode == 0, done.stderr
    made = tmp_path / "made"
    (tmp_path / "r3/introns").mkdir(parents=True)
    (tmp_path / "r6/reads").mkdir(parents=True)
    (tmp_path / "r6/compare").mkdir()
    shutil.copy(made / "introns.junctions.tsv", tmp_path / "r3/introns/ont_run001.junctions.tsv")
    for end in ("junctions.tsv", "cross.tsv", "opposed.tsv", "for_review.tsv", "summary.json"):
        shutil.copy(made / f"reads.{end}", tmp_path / f"r6/reads/probe50.{end}")
    (tmp_path / "r6/compare/probe50.junctions.tsv").write_text(places.CALLS)
    (tmp_path / "transcripts.tsv").write_text(places.TRANSCRIPTS)
    (tmp_path / "junctions.tsv").write_text(places.JUNCTIONS)
    return {
        "C": REPO,
        "J": tmp_path / "junctions.tsv",
        "T": tmp_path / "transcripts.tsv",
        "E": made / "out/tx/tx.junction_evidence.tsv",
        "G": made / "genome.sam",
        "ALL": made / "out/genome/genome.genome_evidence.tsv",
    }


def run_steps(tmp_path: Path, steps: str) -> subprocess.CompletedProcess:
    settings = reports(tmp_path)
    found = blocks()
    start = found["start"]
    # the reports of runs 003 and 006 are those of the small run
    for name in ("R3", "R6"):
        (line,) = [line for line in start.splitlines() if line.startswith(f"{name}=")]
        start = start.replace(line, f"{name}={tmp_path / name.lower()}")
    text = "".join(f"{name}={value}\n" for name, value in settings.items())
    text += start + "".join(found[step] for step in steps)
    work = tmp_path / "work"
    work.mkdir()
    return subprocess.run(["bash", "-c", text], cwd=work, capture_output=True, text=True)


def test_the_steps_for_every_reading_and_every_row_run_as_written(tmp_path):
    done = run_steps(tmp_path, "BC")
    assert done.returncode == 0, done.stderr
    work = tmp_path / "work"
    check = json.loads((work / "readings/check.json").read_text())
    assert check["same"] and all(check["checks"].values())
    assert check["readings"] == 6
    assert check["by_kind_of_both_groups"] == {"same": 4, "opposed": 1, "other": 1}
    summary = json.loads((work / "readings/places.summary.json").read_text())
    assert summary["rows"] == 6
    assert summary["groups_are"] == [
        "reading",
        "examined",
        "class_in_run_003",
        "majority_in_run_003",
        "still_called",
    ]
    # the transcripts of the small run are not in the small annotation, and are counted
    assert summary["rows_not_in_the_annotation"] == 6
    rows = places.read(work / "readings/places.rows.tsv")
    assert {row["reading"] for row in rows} == {"same", "opposed", "other"}
    every = json.loads((work / "all/probe50.summary.json").read_text())
    assert every["rows"] == len(
        places.read(tmp_path / "made/out/genome/genome.genome_evidence.tsv")
    )


def test_a_comparison_that_is_not_the_published_one_ends_the_step(tmp_path):
    settings = reports(tmp_path)
    readings = tmp_path / "readings.tsv"
    command = [sys.executable, str(SPECS / "006/read_by_read.py")]
    command += [tmp_path / "r3/introns/ont_run001.junctions.tsv", settings["E"], settings["G"]]
    command += [settings["ALL"], tmp_path / "again", "--all-readings"]
    assert subprocess.run(command, capture_output=True, text=True).returncode == 0
    shutil.copy(tmp_path / "again.readings.tsv", readings)

    def check(**changed):
        summary = tmp_path / "summary.json"
        published = json.loads((tmp_path / "r6/reads/probe50.summary.json").read_text())
        published.update(changed)
        summary.write_text(json.dumps(published))
        command = [sys.executable, str(CHECK), "--readings", readings]
        command += ["--opposed", tmp_path / "r6/reads/probe50.opposed.tsv"]
        command += ["--summary", summary, "--out", tmp_path / "check.json"]
        return subprocess.run(command, capture_output=True, text=True)

    assert check().returncode == 0
    done = check(readings=7)
    assert done.returncode != 0 and "the_number_of_readings" in done.stderr
    assert not json.loads((tmp_path / "check.json").read_text())["same"]
    # a reading twice
    lines = readings.read_text().splitlines()
    readings.write_text("\n".join([*lines, lines[-1]]) + "\n")
    done = check()
    assert done.returncode != 0 and "a_read_once_for_a_junction" in done.stderr
    # an opposed reading that is another than the published one
    readings.write_text("\n".join(lines).replace("\topposed\t", "\tsame\t") + "\n")
    done = check()
    assert done.returncode != 0 and "the_opposed_readings_are_the_published_ones" in done.stderr
    # a table without the two columns of the option
    shutil.copy(tmp_path / "r6/reads/probe50.opposed.tsv", readings)
    done = check()
    assert done.returncode != 0 and "not a table of --all-readings" in done.stderr
