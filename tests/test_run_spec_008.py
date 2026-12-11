"""The script of run specification 008, and what its markdown names."""

import csv
import gzip
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "docs/dev/run-specs/008/fastq_mates.py"
SPEC = REPO / "docs/dev/run-specs/008-preflight-of-the-tan-2016-reads.md"
RUNS = REPO / "docs/dev/truth-sets/tan-2016/runs.tsv"


def command(*arguments) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), *map(str, arguments)], capture_output=True, text=True
    )


def fastq(path: Path, records: list[tuple[str, int]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as out:
        for name, length in records:
            out.write(f"@{name}\n{'A' * length}\n+\n{'I' * length}\n")
    return path


def pairs(run: str, count: int, length_1: int, length_2: int):
    """The two files of a run whose mates are in step, with names as the archive writes."""
    first = [(f"{run}.{number} lane:1:{number}/1", length_1) for number in range(1, count + 1)]
    second = [(f"{run}.{number} lane:1:{number}/2", length_2) for number in range(1, count + 1)]
    return first, second


def archive_table(folder: Path, run: str, files: dict[str, str], reads=0, bases=0) -> Path:
    """The archive's table for a run: file name -> the MD5 that the archive gives."""
    path = folder / "archive" / f"{run}.tsv"
    path.parent.mkdir(parents=True, exist_ok=True)
    # another order of columns than the specification asks for: they are read by name
    path.write_text(
        "run_accession\tfastq_md5\tfastq_ftp\tsample_accession\tlibrary_layout\tread_count\t"
        "base_count\n"
        + "\t".join(
            [
                run,
                ";".join(files.values()),
                ";".join(f"ftp.host/vol1/fastq/{name}" for name in files),
                "SAMN1",
                "PAIRED",
                str(reads),
                str(bases),
            ]
        )
        + "\n"
    )
    return path


def md5(path: Path) -> str:
    return hashlib.md5(path.read_bytes()).hexdigest()  # noqa: S324


def prepare(folder: Path, run: str, first, second, alone=None, **counts) -> dict:
    """Write the files of a run and the archive's table for them, and run ``archive``
    and ``measure``. Returns the status."""
    files = {}
    for suffix, records in (("_1", first), ("_2", second), ("", alone)):
        if records is not None:
            path = fastq(folder / "fastq" / f"{run}{suffix}.fastq.gz", records)
            files[path.name] = md5(path)
    table = archive_table(folder, run, files, **counts)
    status = folder / "status" / f"{run}.json"
    done = command(
        "archive", "--run", run, "--table", table, "--fastq", folder / "fastq", "--out", status
    )
    assert done.returncode == 0, done.stderr
    done = command("measure", "--status", status, "--out", folder / "mates" / f"{run}.json")
    assert done.returncode == 0, done.stderr
    return json.loads(status.read_text())


def measured(folder: Path, run: str) -> dict:
    return json.loads((folder / "mates" / f"{run}.json").read_text())


# ---- archive


def test_a_run_whose_files_are_the_archive_s(tmp_path):
    status = prepare(tmp_path, "R1", *pairs("R1", 7, 74, 74), alone=[("R1.9", 30)], reads=8)
    assert status["status"] == "verified" and status["run"] == "R1"
    assert sorted(status["files"]) == ["R1.fastq.gz", "R1_1.fastq.gz", "R1_2.fastq.gz"]
    assert status["reads_without_a_mate"] == {"records": 1, "bases": 30}
    assert (status["sample_accession"], status["read_count"]) == ("SAMN1", "8")


def test_what_is_not_verified_is_said_and_ends_without_an_error(tmp_path):
    first, second = pairs("R", 3, 45, 45)
    one = fastq(tmp_path / "fastq/R_1.fastq.gz", first)
    two = fastq(tmp_path / "fastq/R_2.fastq.gz", second)
    cases = {
        "checksum_differs": {"R_1.fastq.gz": md5(one), "R_2.fastq.gz": "0" * 32},
        "file_missing": {
            "R_1.fastq.gz": md5(one),
            "R_2.fastq.gz": md5(two),
            "R.fastq.gz": "1" * 32,
        },
        "not_two_mate_files": {"R.fastq.gz": md5(one)},
        "no_files_listed": {},
    }
    for wanted, files in cases.items():
        table = archive_table(tmp_path / wanted, "R", files)
        out = tmp_path / wanted / "R.json"
        done = command(
            "archive", "--run", "R", "--table", table, "--fastq", tmp_path / "fastq", "--out", out
        )
        assert done.returncode == 0 and json.loads(out.read_text())["status"] == wanted
        # and such a run is not measured
        mates = tmp_path / wanted / "mates.json"
        done = command("measure", "--status", out, "--out", mates)
        assert done.returncode == 0 and "not measured" in done.stderr and not mates.exists()
    out = tmp_path / "none.json"
    command(
        "archive",
        "--run",
        "R",
        "--table",
        tmp_path / "nothing.tsv",
        "--fastq",
        tmp_path,
        "--out",
        out,
    )
    assert json.loads(out.read_text())["status"] == "no_archive_table"
    table = archive_table(
        tmp_path / "other", "S", {"S_1.fastq.gz": "0" * 32, "S_2.fastq.gz": "0" * 32}
    )
    command("archive", "--run", "R", "--table", table, "--fastq", tmp_path, "--out", out)
    assert json.loads(out.read_text())["status"] == "another_run_in_the_table"


# ---- measure


def test_mates_in_step(tmp_path):
    prepare(tmp_path, "R1", *pairs("R1", 7, 74, 74))
    found = measured(tmp_path, "R1")
    assert (found["records_1"], found["records_2"]) == (7, 7)
    assert found["names_agree"] and found["in_step"]
    assert found["lengths_1"] == {"74": 7} and found["lengths_2"] == {"74": 7}
    assert found["pairs_with_mates_of_equal_length"] == 7
    assert (found["bases_1"], found["bases_2"], found["bases"]) == (518, 518, 1036)


def test_a_slash_at_the_end_of_a_name_is_not_part_of_it(tmp_path):
    prepare(tmp_path, "R", [("r1/1", 45), ("r2/1", 45)], [("r1/2", 45), ("r2/2", 45)])
    assert measured(tmp_path, "R")["in_step"]


def test_names_that_do_not_agree(tmp_path):
    first, second = pairs("R2", 6, 45, 45)
    second[2], second[3] = second[3], second[2]
    prepare(tmp_path, "R2", first, second)
    found = measured(tmp_path, "R2")
    assert not found["names_agree"] and not found["in_step"]
    assert found["records_whose_names_differ"] == 2
    assert found["first_names_that_differ"][0] == {"record": 3, "name_1": "R2.3", "name_2": "R2.4"}


def test_files_of_unequal_length_are_not_in_step(tmp_path):
    first, second = pairs("R3", 5, 45, 64)
    prepare(tmp_path, "R3", first, second[:4])
    found = measured(tmp_path, "R3")
    assert (found["records_1"], found["records_2"]) == (5, 4)
    assert found["names_agree"] and not found["in_step"]
    assert found["lengths_1"] == {"45": 5} and found["lengths_2"] == {"64": 4}


@pytest.mark.parametrize(
    ("text", "wanted"),
    [
        ("@r1\nACGT\n+\nIII\n", "4 bases and 3 qualities"),
        ("@r1\n\n+\n", "is cut off"),  # three lines, no bases, and no line of qualities
        ("@r1\n\n+\n\n", "has no bases"),
        ("@\nACGT\n+\nIIII\n", "with a name"),
        ("@/1\nACGT\n+\nIIII\n", "has no name"),
        ("r1\nACGT\n+\nIIII\n", "not a FASTQ record"),
        ("@r1\nACGT\n-\nIIII\n", "not a FASTQ record"),
        ("", "no record"),
    ],
)
def test_a_file_that_cannot_be_read_makes_the_run_unusable(tmp_path, text, wanted):
    good = fastq(tmp_path / "fastq/R_1.fastq.gz", [("r1", 4)])
    bad = tmp_path / "fastq/R_2.fastq.gz"
    with gzip.open(bad, "wt") as out:
        out.write(text)
    table = archive_table(
        tmp_path, "R", {good.name: md5(good), bad.name: md5(bad)}, reads=1, bases=8
    )
    status = tmp_path / "status/R.json"
    command(
        "archive", "--run", "R", "--table", table, "--fastq", tmp_path / "fastq", "--out", status
    )
    done = command("measure", "--status", status, "--out", tmp_path / "mates/R.json")
    assert done.returncode == 0 and wanted in done.stderr
    found = measured(tmp_path, "R")
    assert wanted in found["error"] and "in_step" not in found
    runs, lines = summarize(tmp_path, [("1", "R", 1, 8, "yes")])
    assert (runs["R"]["archive_status"], runs["R"]["usable"], runs["R"]["used"]) == (
        "unreadable",
        "no",
        "no",
    )
    assert runs["R"]["state"] == "technical_failure"
    assert lines["1"]["state"] == "a_planned_run_failed" and lines["1"]["bases"] == "0"


def test_a_file_replaced_after_it_was_verified_is_not_measured(tmp_path):
    """The case of the second review: verified with mates of 74 and 74 bases, and the
    files then replaced at the same paths by mates of 75 and 73. The old status is kept."""
    prepare(tmp_path, "R", *pairs("R", 1, 74, 74), reads=1, bases=148)
    first = measured(tmp_path, "R")
    assert first["md5_of_the_bytes_measured"] == first["files"]
    one, two = pairs("R", 1, 75, 73)
    fastq(tmp_path / "fastq/R_1.fastq.gz", one)
    fastq(tmp_path / "fastq/R_2.fastq.gz", two)
    done = command(
        "measure", "--status", tmp_path / "status/R.json", "--out", tmp_path / "mates/R.json"
    )
    assert done.returncode == 0 and "changed after it was verified" in done.stderr
    found = measured(tmp_path, "R")
    assert "changed after it was verified" in found["error"] and "lengths_1" not in found
    runs, lines = summarize(tmp_path, [("1", "R", 1, 148, "if_the_preflight_passes", "75;73")])
    assert (runs["R"]["used"], runs["R"]["state"]) == ("no", "did_not_pass")
    assert runs["R"]["archive_status"] == "unreadable" and lines["1"]["bases"] == "0"
    # a measurement that claims the new files without their checksum ends the summary
    del first["md5_of_the_bytes_measured"]
    (tmp_path / "mates/R.json").write_text(json.dumps(first))
    done = summary(tmp_path, [("1", "R", 1, 148, "yes")])
    assert done.returncode != 0 and "not of the bytes" in done.stderr


def test_the_checksum_of_a_file_that_is_not_compressed(tmp_path):
    sys.path.insert(0, str(SCRIPT.parent))
    try:
        import fastq_mates
    finally:
        sys.path.pop(0)
    path = tmp_path / "plain.fastq"
    path.write_text("".join(f"@r{number}\nACGT\n+\nIIII\n" for number in range(5000)))
    read: dict = {}
    assert sum(length for _name, length in fastq_mates.records(path, read)) == 20000
    assert read == {"plain.fastq": md5(path)}
    compressed = fastq(tmp_path / "c.fastq.gz", [(f"r{number}", 30) for number in range(3000)])
    read = {}
    assert len(list(fastq_mates.records(compressed, read))) == 3000
    assert read == {"c.fastq.gz": md5(compressed)}


@pytest.mark.parametrize("damage", ["not_gzip", "cut_off", "flipped"])
def test_a_damaged_gzip_file_does_not_end_the_loop(tmp_path, damage):
    """With the archive's checksum for the damaged bytes, as in the second review."""
    first, second = pairs("R", 400, 45, 45)
    good = fastq(tmp_path / "fastq/R_1.fastq.gz", first)
    bad = fastq(tmp_path / "fastq/R_2.fastq.gz", second)
    whole = bad.read_bytes()
    if damage == "not_gzip":
        bad.write_bytes(b"this is no gzip file\n" * 10)
    elif damage == "cut_off":
        bad.write_bytes(whole[: len(whole) // 2])
    else:
        middle = len(whole) // 2
        bad.write_bytes(whole[:middle] + bytes(255 - byte for byte in whole[middle:]))
    for alone in (False, True):
        # as a mate file, and as the third file, which the archive command reads
        folder = tmp_path / ("alone" if alone else "mate")
        files = {good.name: md5(good), bad.name: md5(bad)}
        if alone:
            third = tmp_path / "fastq/R.fastq.gz"
            third.write_bytes(bad.read_bytes())
            fastq(bad, second)
            files = {good.name: md5(good), bad.name: md5(bad), third.name: md5(third)}
        table = archive_table(folder, "R", files, reads=400, bases=36000)
        status = folder / "status/R.json"
        done = command(
            "archive",
            "--run",
            "R",
            "--table",
            table,
            "--fastq",
            tmp_path / "fastq",
            "--out",
            status,
        )
        assert done.returncode == 0, done.stderr
        if alone:
            found = json.loads(status.read_text())
            assert (
                found["status"] == "file_unreadable"
                and "R.fastq.gz cannot be read" in found["note"]
            )
            continue
        assert json.loads(status.read_text())["status"] == "verified"
        done = command("measure", "--status", status, "--out", folder / "mates/R.json")
        assert done.returncode == 0 and "cannot be read" in done.stderr
        assert "cannot be read" in measured(folder, "R")["error"]
        runs, lines = summarize(folder, [("1", "R", 400, 36000, "yes")])
        assert runs["R"]["state"] == "technical_failure"
        assert lines["1"]["state"] == "a_planned_run_failed"


def test_an_archive_line_with_fewer_fields_than_its_header(tmp_path):
    table = tmp_path / "archive/R.tsv"
    table.parent.mkdir()
    table.write_text("run_accession\tfastq_md5\tfastq_ftp\tread_count\tbase_count\nR\n")
    out = tmp_path / "R.json"
    done = command("archive", "--run", "R", "--table", table, "--fastq", tmp_path, "--out", out)
    assert done.returncode == 0, done.stderr
    assert json.loads(out.read_text())["status"] == "no_files_listed"
    # a line with more fields than the header
    table.write_text("run_accession\tfastq_md5\nR\tx\ty\tz\n")
    done = command("archive", "--run", "R", "--table", table, "--fastq", tmp_path, "--out", out)
    assert done.returncode == 0 and json.loads(out.read_text())["status"] == "no_files_listed"
    # a table that is not text
    table.write_bytes(b"\xff\xfe\x00run")
    done = command("archive", "--run", "R", "--table", table, "--fastq", tmp_path, "--out", out)
    assert done.returncode == 0 and json.loads(out.read_text())["status"] == "no_archive_table"
    # and whatever else goes wrong is written down too: the folder of the files is a file
    first, second = pairs("R", 2, 45, 45)
    one = fastq(tmp_path / "fastq/R_1.fastq.gz", first)
    two = fastq(tmp_path / "fastq/R_2.fastq.gz", second)
    table = archive_table(tmp_path, "R", {one.name: md5(one), two.name: md5(two)})
    (tmp_path / "fastq/R_2.fastq.gz").unlink()
    (tmp_path / "fastq/R_2.fastq.gz").mkdir()
    done = command(
        "archive", "--run", "R", "--table", table, "--fastq", tmp_path / "fastq", "--out", out
    )
    assert done.returncode == 0, done.stderr
    assert json.loads(out.read_text())["status"] == "file_unreadable"


# ---- summarize


def runs_table(path: Path, rows: list[tuple]) -> Path:
    """Rows of (line, run, reads, bases, use) and, if wanted, the expected lengths."""
    with open(path, "w") as out:
        out.write("line\trun_accession\tread_count\tbase_count\tuse\texpected_mate_lengths\n")
        for row in rows:
            out.write("\t".join(map(str, [*row, "."][:6])) + "\n")
    return path


def summary(folder: Path, rows) -> subprocess.CompletedProcess:
    return command(
        "summarize",
        "--runs",
        runs_table(folder / "r.tsv", rows),
        "--status",
        folder / "status",
        "--mates",
        folder / "mates",
        "--out",
        folder / "preflight",
    )


def summarize(folder: Path, rows) -> tuple[dict, dict]:
    done = summary(folder, rows)
    assert done.returncode == 0, done.stderr

    def table(name: str, key: str) -> dict:
        with open(folder / f"preflight.{name}.tsv", newline="") as handle:
            return {row[key]: row for row in csv.DictReader(handle, delimiter="\t")}

    return table("runs", "run_accession"), table("lines", "line")


def test_a_planned_run_whose_mates_are_not_in_step_counts_for_nothing(tmp_path):
    """The case of the review: the names of the second file in the other order, and the
    totals as in the list. The first version said used, two pairs, and twelve bases."""
    first, second = pairs("A", 2, 3, 3)
    prepare(tmp_path, "A", first, second[::-1], reads=2, bases=12)
    prepare(tmp_path, "B", *pairs("B", 4, 75, 75), reads=4, bases=600)
    runs, lines = summarize(tmp_path, [("1", "A", 2, 12, "yes"), ("1", "B", 4, 600, "yes")])
    bad = runs["A"]
    assert (bad["in_step"], bad["usable"], bad["used"]) == ("no", "no", "no")
    assert bad["state"] == "technical_failure"
    assert (bad["records_as_in_the_list"], bad["bases_as_in_the_list"]) == ("yes", "yes")
    assert runs["B"]["state"] == "ok" and runs["B"]["used"] == "yes"
    line = lines["1"]
    assert (line["runs_used"], line["runs_not_used"]) == ("B", "A:technical_failure")
    assert (line["pairs"], line["bases"]) == ("4", "600")
    assert line["state"] == "a_planned_run_failed"


def test_the_run_that_is_used_only_if_it_passes(tmp_path):
    prepare(tmp_path, "A", *pairs("A", 10, 75, 75), reads=10, bases=1500)
    prepare(tmp_path, "C", *pairs("C", 4, 75, 73))  # passes: 75 and 73, each end by itself
    first, second = pairs("D", 4, 75, 73)
    prepare(tmp_path, "D", first, second[:3])  # not in step
    prepare(tmp_path, "E", *pairs("E", 4, 74, 74))  # in step, and not the expected lengths
    prepare(tmp_path, "F", *pairs("F", 4, 73, 75))  # the two ends the other way round
    first, second = pairs("G", 4, 75, 73)
    prepare(tmp_path, "G", [*first[:3], ("G.4 x/1", 60)], second)  # one mate of another length
    # the files are right, and the archive's checksum for one is another
    first, second = pairs("H", 4, 75, 73)
    one = fastq(tmp_path / "fastq/H_1.fastq.gz", first)
    fastq(tmp_path / "fastq/H_2.fastq.gz", second)
    table = archive_table(tmp_path, "H", {"H_1.fastq.gz": md5(one), "H_2.fastq.gz": "0" * 32})
    command(
        "archive",
        "--run",
        "H",
        "--table",
        table,
        "--fastq",
        tmp_path / "fastq",
        "--out",
        tmp_path / "status/H.json",
    )
    conditional = [
        (line, run, 4, 592, "if_the_preflight_passes", "75;73")
        for line, run in (("1", "C"), ("2", "D"), ("2", "E"), ("2", "F"), ("2", "G"), ("2", "H"))
    ]
    runs, lines = summarize(tmp_path, [("1", "A", 10, 1500, "yes"), *conditional])
    assert {name: (row["used"], row["state"]) for name, row in runs.items()} == {
        "A": ("yes", "ok"),
        "C": ("yes", "passed"),
        "D": ("no", "did_not_pass"),
        "E": ("no", "did_not_pass"),
        "F": ("no", "did_not_pass"),
        "G": ("no", "did_not_pass"),
        "H": ("no", "did_not_pass"),
    }
    assert runs["H"]["archive_status"] == "checksum_differs" and runs["H"]["records_1"] == "."
    assert runs["E"]["lengths_1"] == "74:4" and runs["G"]["lengths_1"] == "60:1;75:3"
    assert lines["1"]["runs_used"] == "A;C" and lines["1"]["state"] == "ok"
    assert (lines["1"]["pairs"], lines["1"]["bases"]) == ("14", str(1500 + 592))
    assert lines["1"]["mate_lengths"] == "73;75"
    # a run that did not pass is no failure of its line, which has no usable run here
    assert lines["2"]["state"] == "no_usable_run" and lines["2"]["pairs"] == "0"
    assert lines["2"]["runs_not_used"].count("did_not_pass") == 5


def test_the_counts_beside_the_list_and_the_reads_without_a_mate(tmp_path):
    # the list counts the reads without a mate, and the archive of today says otherwise
    prepare(
        tmp_path, "A", *pairs("A", 5, 10, 10), alone=[("A.9", 7), ("A.10", 7)], reads=5, bases=100
    )
    prepare(tmp_path, "B", *pairs("B", 5, 10, 10), reads=5, bases=100)
    runs, lines = summarize(tmp_path, [("1", "A", 7, 114, "yes"), ("1", "B", 5, 101, "yes")])
    with_them = runs["A"]
    assert with_them["reads_without_a_mate"] == "2"
    assert with_them["records_as_in_the_list"] == "with_the_reads_without_a_mate"
    assert with_them["bases_as_in_the_list"] == "with_the_reads_without_a_mate"
    assert with_them["archive_now_as_in_the_list"] == "no"
    assert (
        runs["B"]["records_as_in_the_list"] == "yes" and runs["B"]["bases_as_in_the_list"] == "no"
    )
    assert runs["B"]["archive_now_as_in_the_list"] == "no"
    # the depth is of the mates only
    assert lines["1"]["bases"] == "200" and lines["1"]["pairs"] == "10"


def test_what_ends_the_summary(tmp_path):
    prepare(tmp_path, "A", *pairs("A", 2, 45, 45))
    assert (
        "no status for Z"
        in summary(tmp_path, [("1", "A", 2, 180, "yes"), ("1", "Z", 2, 180, "yes")]).stderr
    )
    # a verified run without a measurement
    (tmp_path / "mates/A.json").rename(tmp_path / "A.json")
    done = summary(tmp_path, [("1", "A", 2, 180, "yes")])
    assert done.returncode != 0 and "verified and has no measurement" in done.stderr
    # the measurement of another run under this run's name: the case of the review
    prepare(tmp_path, "B", *pairs("B", 4, 75, 73))
    (tmp_path / "mates/A.json").write_text((tmp_path / "mates/B.json").read_text())
    done = summary(tmp_path, [("1", "A", 2, 180, "if_the_preflight_passes", "75;73")])
    assert done.returncode != 0 and "measurement of 'B' and not of A" in done.stderr
    # a measurement of this run, of other files than its status has
    found = json.loads((tmp_path / "A.json").read_text())
    found["files"] = {name: "0" * 32 for name in found["files"]}
    (tmp_path / "mates/A.json").write_text(json.dumps(found))
    done = summary(tmp_path, [("1", "A", 2, 180, "yes")])
    assert done.returncode != 0 and "other files than its status" in done.stderr
    # a run that must pass, without its expected lengths
    (tmp_path / "A.json").rename(tmp_path / "mates/A.json")
    done = summary(tmp_path, [("1", "A", 2, 180, "if_the_preflight_passes")])
    assert done.returncode != 0 and "expected_mate_lengths" in done.stderr


def test_the_run_of_line_380_has_its_expected_lengths_in_the_table():
    with open(RUNS, newline="") as handle:
        rows = [row for row in csv.DictReader(handle, delimiter="\t") if row["use"] != "yes"]
    assert [(row["run_accession"], row["expected_mate_lengths"]) for row in rows] == [
        ("SRR018591", "75;73")
    ]


# ---- the specification


def test_the_specification_names_what_exists():
    text = SPEC.read_text()
    with open(RUNS, newline="") as handle:
        runs = list(csv.DictReader(handle, delimiter="\t"))
    assert list(runs[0])[1] == "run_accession"
    assert {"line", "read_count", "base_count", "use"} <= set(runs[0])
    assert len(runs) == 12 and "twelve" in text
    assert "docs/dev/truth-sets/tan-2016/runs.tsv" in text and "scoring rule" in text
    used = re.findall(r"fastq_mates\.py (\w+)((?: +--[\w-]+ +\S+| *\\\n)+)", text)
    assert {name for name, _options in used} == {"archive", "measure", "summarize"}
    for name, options in used:
        help_text = command(name, "--help").stdout
        for option in re.findall(r"--[\w-]+", options):
            assert option in help_text, (name, option)
    # the fields that the archive command reads by name
    fields = re.search(r"fields=([\w,]+)", text).group(1).split(",")
    assert {"run_accession", "fastq_ftp", "fastq_md5", "read_count", "base_count"} <= set(fields)


def test_the_specification_forbids_alignment():
    text = SPEC.read_text()
    assert "It maps nothing and runs no step of RetroDetector on these reads." in text
    commands = "\n".join(re.findall(r"```sh\n(.*?)```", text, flags=re.S))
    for word in ("bwa", "minimap2", "retrodetector", "samtools", "grep"):
        assert word not in commands, word
