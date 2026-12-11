"""The script of run specification 008, and what its markdown names."""

import csv
import gzip
import json
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "docs/dev/run-specs/008/fastq_mates.py"
SPEC = REPO / "docs/dev/run-specs/008-preflight-of-the-tan-2016-reads.md"
RUNS = REPO / "docs/dev/truth-sets/tan-2016/runs.tsv"


def fastq(path: Path, records: list[tuple[str, int]]) -> Path:
    with gzip.open(path, "wt") as out:
        for name, length in records:
            out.write(f"@{name}\n{'A' * length}\n+\n{'I' * length}\n")
    return path


def measure(folder: Path, run: str, first, second) -> dict:
    folder.mkdir(parents=True, exist_ok=True)
    out = folder / "mates" / f"{run}.json"
    done = subprocess.run(
        [sys.executable, str(SCRIPT), "measure", "--run", run]
        + ["--mate-1", str(fastq(folder / f"{run}_1.fastq.gz", first))]
        + ["--mate-2", str(fastq(folder / f"{run}_2.fastq.gz", second))]
        + ["--out", str(out)],
        capture_output=True,
        text=True,
    )
    assert done.returncode == 0, done.stderr
    return json.loads(out.read_text())


def pairs(run: str, count: int, length_1: int, length_2: int):
    """The two files of a run whose mates are in step, with names as the archive writes."""
    first = [(f"{run}.{number} lane:1:{number}/1", length_1) for number in range(1, count + 1)]
    second = [(f"{run}.{number} lane:1:{number}/2", length_2) for number in range(1, count + 1)]
    return first, second


def test_mates_in_step(tmp_path):
    found = measure(tmp_path, "R1", *pairs("R1", 7, 74, 74))
    assert (found["records_1"], found["records_2"]) == (7, 7)
    assert found["names_agree"] and found["in_step"]
    assert found["lengths_1"] == {"74": 7} and found["lengths_2"] == {"74": 7}
    assert found["pairs_with_mates_of_equal_length"] == 7
    assert (found["bases_1"], found["bases_2"], found["bases"]) == (518, 518, 1036)


def test_a_slash_at_the_end_of_a_name_is_not_part_of_it(tmp_path):
    first = [("r1/1", 45), ("r2/1", 45)]
    second = [("r1/2", 45), ("r2/2", 45)]
    assert measure(tmp_path, "R", first, second)["in_step"]


def test_names_that_do_not_agree(tmp_path):
    first, second = pairs("R2", 6, 45, 45)
    second[2], second[3] = second[3], second[2]
    found = measure(tmp_path, "R2", first, second)
    assert not found["names_agree"] and not found["in_step"]
    assert found["records_whose_names_differ"] == 2
    assert found["first_names_that_differ"][0] == {
        "record": 3,
        "name_1": "R2.3",
        "name_2": "R2.4",
    }


def test_files_of_unequal_length_are_not_in_step(tmp_path):
    first, second = pairs("R3", 5, 45, 64)
    found = measure(tmp_path, "R3", first, second[:4])
    assert (found["records_1"], found["records_2"]) == (5, 4)
    assert found["names_agree"] and not found["in_step"]
    # the fifth mate of the first file is still counted
    assert found["lengths_1"] == {"45": 5} and found["lengths_2"] == {"64": 4}
    assert found["pairs_with_mates_of_equal_length"] == 0


def test_a_record_that_is_no_fastq_record_is_an_error(tmp_path):
    good = fastq(tmp_path / "good.fastq.gz", [("r1", 10)])
    bad = tmp_path / "bad.fastq.gz"
    with gzip.open(bad, "wt") as out:
        out.write("@r1\nACGT\n+\nIII\n")
    done = subprocess.run(
        [sys.executable, str(SCRIPT), "measure", "--run", "x", "--mate-1", str(good)]
        + ["--mate-2", str(bad), "--out", str(tmp_path / "x.json")],
        capture_output=True,
        text=True,
    )
    assert done.returncode != 0 and "4 bases and 3 qualities" in done.stderr
    assert not (tmp_path / "x.json").exists()


def runs_table(path: Path, rows: list[tuple]) -> Path:
    """Rows of (line, run, reads, bases, use) and, if wanted, the expected lengths."""
    with open(path, "w") as out:
        out.write("line\trun_accession\tread_count\tbase_count\tuse\texpected_mate_lengths\n")
        for row in rows:
            out.write("\t".join(map(str, [*row, "."][:6])) + "\n")
    return path


def summarize(folder: Path, rows) -> tuple[dict, dict]:
    done = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "summarize",
            "--runs",
            str(runs_table(folder / "r.tsv", rows)),
        ]
        + ["--mates", str(folder / "mates"), "--out", str(folder / "preflight")],
        capture_output=True,
        text=True,
    )
    assert done.returncode == 0, done.stderr

    def table(name: str, key: str) -> dict:
        with open(folder / f"preflight.{name}.tsv", newline="") as handle:
            return {row[key]: row for row in csv.DictReader(handle, delimiter="\t")}

    return table("runs", "run_accession"), table("lines", "line")


def test_the_summary_and_the_run_that_is_used_only_if_it_passes(tmp_path):
    measure(tmp_path, "A", *pairs("A", 10, 75, 75))
    measure(tmp_path, "B", *pairs("B", 6, 75, 75))
    measure(tmp_path, "C", *pairs("C", 4, 75, 73))  # passes: 75 and 73, each end by itself
    first, second = pairs("D", 4, 75, 73)
    measure(tmp_path, "D", first, second[:3])  # not in step
    measure(tmp_path, "E", *pairs("E", 4, 74, 74))  # in step, and not the expected lengths
    measure(tmp_path, "F", *pairs("F", 4, 73, 75))  # the two ends the other way round
    first, second = pairs("G", 4, 75, 73)
    measure(tmp_path, "G", [*first[:3], ("G.4 x/1", 60)], second)  # one mate of another length
    runs, lines = summarize(
        tmp_path,
        [
            ("1", "A", 10, 1500, "yes"),
            ("1", "B", 6, 901, "yes"),  # the archive's table has one base more
            ("1", "C", 4, 592, "if_the_preflight_passes", "75;73"),
            ("2", "D", 4, 592, "if_the_preflight_passes", "75;73"),
            ("2", "E", 4, 592, "if_the_preflight_passes", "75;73"),
            ("2", "F", 4, 592, "if_the_preflight_passes", "75;73"),
            ("2", "G", 4, 592, "if_the_preflight_passes", "75;73"),
        ],
    )
    assert {name: row["used"] for name, row in runs.items()} == {
        "A": "yes",
        "B": "yes",
        "C": "yes",
        "D": "no",
        "E": "no",
        "F": "no",
        "G": "no",
    }
    assert runs["A"]["records_as_in_the_archive"] == "yes"
    assert runs["B"]["bases_as_in_the_archive"] == "no"
    assert runs["C"]["bases_as_in_the_archive"] == "yes"
    assert runs["D"]["in_step"] == "no" and runs["D"]["records_as_in_the_archive"] == "no"
    assert runs["E"]["lengths_1"] == "74:4" and runs["E"]["lengths_2"] == "74:4"
    assert runs["G"]["lengths_1"] == "60:1;75:3"
    assert lines["1"]["runs_used"] == "A;B;C"
    assert (lines["1"]["pairs"], lines["1"]["bases"]) == ("20", str(1500 + 900 + 592))
    assert lines["1"]["mate_lengths"] == "73;75"
    assert lines["1"]["depth_at_168_mb"] == "0.0"
    assert lines["2"]["runs_used"] == "." and lines["2"]["pairs"] == "0"


def test_a_run_that_must_pass_needs_its_expected_lengths(tmp_path):
    measure(tmp_path, "C", *pairs("C", 4, 75, 73))
    done = subprocess.run(
        [sys.executable, str(SCRIPT), "summarize"]
        + [
            "--runs",
            str(runs_table(tmp_path / "r.tsv", [("1", "C", 4, 592, "if_the_preflight_passes")])),
        ]
        + ["--mates", str(tmp_path / "mates"), "--out", str(tmp_path / "preflight")],
        capture_output=True,
        text=True,
    )
    assert done.returncode != 0 and "expected_mate_lengths" in done.stderr


def test_the_run_of_line_380_has_its_expected_lengths_in_the_table():
    with open(RUNS, newline="") as handle:
        rows = [row for row in csv.DictReader(handle, delimiter="\t") if row["use"] != "yes"]
    assert [(row["run_accession"], row["expected_mate_lengths"]) for row in rows] == [
        ("SRR018591", "75;73")
    ]


def test_a_run_without_a_measurement_ends_the_summary(tmp_path):
    measure(tmp_path, "A", *pairs("A", 2, 45, 45))
    done = subprocess.run(
        [sys.executable, str(SCRIPT), "summarize"]
        + [
            "--runs",
            str(
                runs_table(
                    tmp_path / "r.tsv", [("1", "A", 2, 180, "yes"), ("1", "Z", 2, 180, "yes")]
                )
            ),
        ]
        + ["--mates", str(tmp_path / "mates"), "--out", str(tmp_path / "preflight")],
        capture_output=True,
        text=True,
    )
    assert done.returncode != 0 and "no measurement for Z" in done.stderr


def test_the_specification_names_what_exists():
    text = SPEC.read_text()
    with open(RUNS, newline="") as handle:
        runs = list(csv.DictReader(handle, delimiter="\t"))
    # the columns that the commands of the specification and the script read
    assert list(runs[0])[1] == "run_accession"
    assert {"line", "read_count", "base_count", "use"} <= set(runs[0])
    assert len(runs) == 12 and "twelve" in text
    assert "docs/dev/truth-sets/tan-2016/runs.tsv" in text and "scoring rule" in text
    for option in re.findall(r"fastq_mates\.py (\w+)((?: +--[\w-]+ +\S+| *\\\n)+)", text):
        help_text = subprocess.run(
            [sys.executable, str(SCRIPT), option[0], "--help"], capture_output=True, text=True
        ).stdout
        for name in re.findall(r"--[\w-]+", option[1]):
            assert name in help_text, name
    # the fields of the archive's table, in the order that the md5 lines cut them
    fields = re.search(r"fields=([\w,]+)", text).group(1).split(",")
    assert fields.index("fastq_ftp") + 1 == 7 and fields.index("fastq_md5") + 1 == 8


def test_the_specification_forbids_alignment():
    text = SPEC.read_text()
    assert "It maps nothing and runs no step of RetroDetector on these reads." in text
    # no command of the specification calls an aligner or the package
    commands = "\n".join(re.findall(r"```sh\n(.*?)```", text, flags=re.S))
    for word in ("bwa", "minimap2", "retrodetector", "samtools", "grep"):
        assert word not in commands, word
