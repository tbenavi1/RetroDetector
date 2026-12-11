"""Run specification 011: what its markdown names, and its second step on made-up tables."""

import json
import re
import subprocess
from pathlib import Path

import test_reading_places as places

REPO = Path(__file__).resolve().parents[1]
SPEC = REPO / "docs/dev/run-specs/011-where-the-readings-of-run-006-lie.md"
BENCHMARKS = REPO / "docs/dev/benchmarks"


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
    for name in re.findall(r"\$B/(\w+\.py)", text):
        assert (BENCHMARKS / name).exists(), name
    for path in re.findall(r"`(docs/dev/[^`\s]+)`", text):
        assert (REPO / path).exists() or path == "docs/dev/run-reports/011/", path
    for path in re.findall(r"\$R6/([\w./]+)", text):
        assert (REPO / "docs/dev/run-reports/006" / path).exists(), path
    for end in ("rows.tsv", "introns.tsv", "summary.json"):
        assert (BENCHMARKS / "opposed_readings" / f"probe50.{end}").exists()
    known = (BENCHMARKS / "reading_places.py").read_text()
    for option in set(re.findall(r"(--[a-z][a-z0-9-]+)", "".join(blocks().values()))):
        assert f'"{option}"' in known, option
    assert sorted(blocks()) == ["A", "B", "start"]
    # the table of every reading is the one that run 006 left on the cluster
    left = (REPO / "docs/dev/run-reports/006/left-on-cluster.tsv").read_text()
    (path,) = re.findall(r"`(/scratch/\S+probe50\.genome_evidence\.tsv)`", text)
    (line,) = [line for line in left.splitlines() if line.startswith(path + "\t")]
    assert line.split("\t")[2] == "673273" and "673,273 lines" in text
    for name in ("fly.junctions.tsv", "fly.transcripts.tsv"):
        assert (
            name in text
            and name in (REPO / "docs/dev/run-reports/005/left-on-cluster.tsv").read_text()
        )
    # what the specification quotes of the opposed readings
    summary = json.loads((BENCHMARKS / "opposed_readings/probe50.summary.json").read_text())
    assert summary["rows"] == 11309 and "11,309" in text


def test_the_specification_keeps_off_the_held_out_reads_and_the_panel():
    text = SPEC.read_text()
    assert "touches none of them" in text and "SRP000694" not in text
    assert "bai_panel_match" not in text
    assert "nobody opens `docs/dev/truth-sets/bai-panel-curation/`" in text
    assert "aligns nothing" in text


def test_the_step_for_every_reading_runs_as_written(tmp_path):
    (tmp_path / "transcripts.tsv").write_text(places.TRANSCRIPTS)
    (tmp_path / "junctions.tsv").write_text(places.JUNCTIONS)
    rows = [
        places.row("a", "c1:1090", "c1:1150"),
        places.row("b", "c2:150", "c2:250"),
        places.row("c", "c1:150", "c1:350", category="parent_with_intron"),
    ]
    (tmp_path / "all.tsv").write_text("\n".join([places.HEADER, *rows]) + "\n")
    settings = {
        "C": REPO,
        "J": tmp_path / "junctions.tsv",
        "T": tmp_path / "transcripts.tsv",
        "ALL": tmp_path / "all.tsv",
    }
    found = blocks()
    text = "".join(f"{name}={value}\n" for name, value in settings.items())
    text += found["start"] + found["B"]
    done = subprocess.run(["bash", "-c", text], cwd=tmp_path, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    summary = json.loads((tmp_path / "all/probe50.summary.json").read_text())
    assert summary["rows"] == 3 and summary["rows_not_in_the_annotation"] == 0
    patterns = {item["pattern"] for item in summary["rows_by_category_and_pattern"]}
    assert patterns == {"other_exon+other_intron", "other_contig", "parent_exon+parent_exon"}
    assert len(places.read(tmp_path / "all/probe50.rows.tsv")) == 3
