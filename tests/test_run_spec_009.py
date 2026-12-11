"""The scripts of run specification 009, and what its markdown names."""

import csv
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

from retrodetector.junction_evidence import write_junction_evidence

REPO = Path(__file__).resolve().parents[1]
FOLDER = REPO / "docs/dev/run-specs/009"
RECORDS = FOLDER / "window_records.py"
BY_WINDOW = FOLDER / "by_window.py"
SPEC = REPO / "docs/dev/run-specs/009-a-wider-window-around-the-junction.md"

JUNCTIONS = (
    "gene_id\ttranscript_id\tjunction_index\tjunction_position\ng\tt\t1\t300\ng\tt\t2\t600\n"
)


def record(name: str, position: int, cigar: str, flag: int = 256) -> str:
    return f"{name}\t{flag}\tt\t{position}\t0\t{cigar}\t*\t0\t0\t*\t*\n"


def run(script: Path, *arguments, stdin: str = "") -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(script), *map(str, arguments)],
        input=stdin,
        capture_output=True,
        text=True,
    )


def read(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def base(tmp_path: Path, sam: list[str], junctions: str = JUNCTIONS) -> Path:
    table = tmp_path / "junctions.tsv"
    table.write_text(junctions)
    write_junction_evidence(sam, table, tmp_path / "evidence", "w10")
    return tmp_path / "evidence/w10/w10.junction_evidence.tsv"


SAM = [
    "@SQ\tSN:t\tLN:900\n",
    # a: straight through junction 1, 200 bases on each side
    record("a", 101, "400M"),
    # b: an insertion of 60 read bases 14 transcript bases before junction 1, as a
    # neighboring gene with an intron of its own gives. Three inserted at the junction
    record("b", 101, "186M60I14M3I200M"),
    # c: 30 bases before junction 1 and 300 after: no span at 50
    record("c", 271, "330M"),
    # d: 12 small insertions of 2 bases, every 5 bases, from 30 before junction 1
    record("d", 101, "170M" + "2I5M" * 12 + "170M"),
    # e: a deletion of 40 bases over junction 2, and both junctions covered
    record("e", 101, "480M40D280M"),
    # a record on no junction, which moves the numbers of the records
    record("f", 1, "50M"),
    # g: an insertion of 30 bases 40 after junction 1
    record("g", 101, "240M30I160M"),
]


def test_what_is_measured_for_each_window(tmp_path):
    evidence = base(tmp_path, SAM)
    done = run(RECORDS, "--evidence", evidence, "--out", tmp_path / "w/records", stdin="".join(SAM))
    assert done.returncode == 0, done.stderr
    rows = {
        (row["read_name"], row["junction_index"]): row
        for row in read(tmp_path / "w/records.rows.tsv")
    }
    assert set(rows) == {
        ("a", "1"),
        ("b", "1"),
        ("c", "1"),
        ("d", "1"),
        ("e", "1"),
        ("e", "2"),
        ("g", "1"),
    }

    def of(name: str, junction: str, overhang: int) -> dict[str, str]:
        row = rows[(name, junction)]
        return {
            key[: -len(str(overhang)) - 1]: value
            for key, value in row.items()
            if key.endswith(f"_{overhang}")
        }

    # a passes everywhere, with the whole window aligned
    for overhang in (10, 25, 50, 100):
        found = of("a", "1", overhang)
        assert (found["span"], found["passes"], found["inserted"]) == ("yes", "yes", "0")
        assert (found["aligned_left"], found["aligned_right"]) == (str(overhang),) * 2
        assert (found["largest_insertion"], found["largest_insertion_offset"]) == (".", ".")
    # b: the 60 bases lie outside the window of 10 and inside that of 25
    assert (of("b", "1", 10)["inserted"], of("b", "1", 10)["passes"]) == ("3", "yes")
    found = of("b", "1", 25)
    assert (found["inserted"], found["passes"], found["span"]) == ("63", "no", "yes")
    assert (found["largest_insertion"], found["largest_insertion_offset"]) == ("60", "-14")
    assert of("b", "1", 10)["largest_insertion_offset"] == "0"
    # c: the window is partial at 50, and that is said
    found = of("c", "1", 50)
    assert (found["span"], found["passes"]) == ("no", "no")
    assert (found["covered_left"], found["covered_right"]) == ("30", "50")
    assert (found["aligned_left"], found["aligned_right"]) == ("30", "50")
    assert of("c", "1", 25)["passes"] == "yes"
    # d: no single large insertion, and the sum goes over the allowance at 25
    assert (of("d", "1", 10)["inserted"], of("d", "1", 10)["passes"]) == ("6", "yes")
    found = of("d", "1", 25)
    assert int(found["inserted"]) > 10 and found["largest_insertion"] == "2"
    assert found["passes"] == "no"
    # e: a deletion over junction 2 covers the window and aligns nothing there
    found = of("e", "2", 10)
    assert (found["span"], found["passes"]) == ("yes", "yes")
    assert (found["aligned_left"], found["aligned_right"]) == ("0", "0")
    assert (found["covered_left"], found["covered_right"]) == ("10", "10")
    assert (of("e", "2", 50)["aligned_left"], of("e", "2", 50)["aligned_right"]) == ("30", "30")
    # g: the insertion is seen from 50 on
    assert of("g", "1", 25)["passes"] == "yes"
    found = of("g", "1", 50)
    assert (found["largest_insertion"], found["largest_insertion_offset"], found["passes"]) == (
        "30",
        "40",
        "no",
    )

    summary = {row["overhang"]: row for row in read(tmp_path / "w/records.summary.tsv")}
    assert [summary[w]["rows"] for w in ("10", "25", "50", "100")] == ["7"] * 4
    assert summary["10"]["pass"] == "7" and summary["10"]["with_span"] == "7"
    assert (summary["50"]["with_span"], summary["50"]["pass"]) == ("6", "3")
    assert summary["50"]["with_an_insertion_of_20_or_more"] == "2"
    # the rule "span alone": the lines of the evidence table, unchanged
    lines = evidence.read_text().splitlines()
    kept = (tmp_path / "w/records.span_only.w50.junction_evidence.tsv").read_text().splitlines()
    assert kept[0] == lines[0] and set(kept[1:]) < set(lines[1:]) and len(kept) == 1 + 6
    assert not (tmp_path / "w/records.span_only.w10.junction_evidence.tsv").exists()
    found = json.loads((tmp_path / "w/records.summary.json").read_text())
    assert (found["alignment_records"], found["rows"], found["records_with_a_row"]) == (7, 7, 6)


def test_the_rows_that_pass_are_the_rows_of_the_package(tmp_path):
    evidence = base(tmp_path, SAM)
    packages = []
    for overhang in (25, 50, 100):
        write_junction_evidence(
            SAM, tmp_path / "junctions.tsv", tmp_path / "evidence", f"w{overhang}", overhang
        )
        packages += [
            "--package",
            f"{overhang}={tmp_path}/evidence/w{overhang}/w{overhang}.junction_evidence.tsv",
        ]
    done = run(
        RECORDS,
        "--evidence",
        evidence,
        "--out",
        tmp_path / "w/records",
        *packages,
        stdin="".join(SAM),
    )
    assert done.returncode == 0, done.stderr
    same = json.loads((tmp_path / "w/records.summary.json").read_text())["same_rows_as_the_package"]
    assert {key: value["same"] for key, value in same.items()} == {
        "25": True,
        "50": True,
        "100": True,
    }
    assert same["50"]["rows_of_the_package"] == 3
    # a table of another overhang under the wrong name is found out
    wrong = ["--package", f"50={tmp_path}/evidence/w25/w25.junction_evidence.tsv"]
    done = run(
        RECORDS, "--evidence", evidence, "--out", tmp_path / "x/records", *wrong, stdin="".join(SAM)
    )
    assert done.returncode != 0 and "are not the rows of the package" in done.stderr
    found = json.loads((tmp_path / "x/records.summary.json").read_text())
    assert found["same_rows_as_the_package"]["50"]["only_in_the_package"] > 0


def test_on_simulated_reads_the_rows_are_those_of_the_package(tmp_path):
    pytest.importorskip("mappy")
    import conftest

    simulated = conftest.map_long_reads(tmp_path / "sample", 11)
    junctions = tmp_path / "sample/ref/annotation/annotation.junctions.tsv"
    packages = []
    for overhang in (10, 25, 50, 100):
        write_junction_evidence(
            simulated.sam_lines, junctions, tmp_path / "evidence", f"w{overhang}", overhang
        )
        if overhang != 10:
            packages += [
                "--package",
                f"{overhang}={tmp_path}/evidence/w{overhang}/w{overhang}.junction_evidence.tsv",
            ]
    evidence = tmp_path / "evidence/w10/w10.junction_evidence.tsv"
    done = run(
        RECORDS,
        "--evidence",
        evidence,
        "--out",
        tmp_path / "w/records",
        *packages,
        stdin="".join(simulated.sam_lines),
    )
    assert done.returncode == 0, done.stderr
    found = json.loads((tmp_path / "w/records.summary.json").read_text())
    same = found["same_rows_as_the_package"]
    assert all(value["same"] for value in same.values()) and len(same) == 3
    assert same["25"]["rows_of_the_package"] > same["100"]["rows_of_the_package"] > 0
    assert found["rows"] > same["25"]["rows_of_the_package"]
    # the genome stage reads the table of the rule "span alone" as an evidence table, and
    # that rule keeps at least the molecules of the package's rule for the same window
    import mappy

    from retrodetector.genome_evidence import write_genome_evidence

    aligner = mappy.Aligner(str(tmp_path / "sample/sim/reference.fa"), preset="map-ont")
    genome = conftest.sam_lines_from_minimap2(aligner, simulated.reads.values())
    tables = {
        "cli": tmp_path / "evidence/w50/w50.junction_evidence.tsv",
        "span_only": tmp_path / "w/records.span_only.w50.junction_evidence.tsv",
    }
    molecules = {}
    for name, table in tables.items():
        write_genome_evidence(
            genome, junctions, table, tmp_path / "genome", name, max_insertions=10
        )
        molecules[name] = {
            (row["transcript_id"], row["junction_index"]): int(row["supporting_molecules"])
            for row in read(tmp_path / f"genome/{name}/{name}.genome_support.tsv")
        }
    assert molecules["cli"] and set(molecules["cli"]) <= set(molecules["span_only"])
    assert all(molecules["span_only"][where] >= count for where, count in molecules["cli"].items())
    done = run(
        BY_WINDOW,
        "--classes",
        classes_of(tmp_path, tmp_path / "genome/cli/cli.genome_support.tsv"),
        "--out",
        tmp_path / "compare/windows",
        "--support",
        f"cli:10={tmp_path}/genome/cli/cli.genome_support.tsv",
        f"span_only:50={tmp_path}/genome/span_only/span_only.genome_support.tsv",
    )
    assert done.returncode == 0, done.stderr
    (everything,) = [
        row
        for row in read(tmp_path / "compare/windows.by_class.tsv")
        if row["majority_in_run_003"] == "all"
    ]
    assert int(everything["called_span_only:50"]) >= int(everything["called_cli:10"]) > 0


def classes_of(folder: Path, support: Path) -> Path:
    """A table as run 006 wrote it for its junctions, made from a support table."""
    path = folder / "classes.tsv"
    with open(path, "w") as out:
        out.write("gene_id\ttranscript_id\tjunction_index\tmajority_in_run_003\tstill_called\n")
        for row in read(support):
            out.write(
                f"{row['gene_id']}\t{row['transcript_id']}\t{row['junction_index']}\t"
                f"mapped_elsewhere\t{row['meets_min_support']}\n"
            )
    return path


def test_alignments_that_are_not_those_of_the_table_are_refused(tmp_path):
    evidence = base(tmp_path, SAM)
    moved = [SAM[0], SAM[6], *SAM[1:6], SAM[7]]
    done = run(
        RECORDS, "--evidence", evidence, "--out", tmp_path / "w/records", stdin="".join(moved)
    )
    assert done.returncode != 0 and "is not the record of the evidence table" in done.stderr
    done = run(
        RECORDS, "--evidence", evidence, "--out", tmp_path / "w/records", stdin="".join(SAM[:4])
    )
    assert done.returncode != 0 and "have no record in the input" in done.stderr
    # the draw
    draw = tmp_path / "draw.tsv"
    rows = read(evidence)
    wanted = [row for row in rows if row["read_name"] in ("g", "b")]
    draw.write_text(
        "gene_id\ttranscript_id\tjunction_index\tread_name\trecord_number\n"
        + "".join(
            f"g\t{row['transcript_id']}\t{row['junction_index']}\t{row['read_name']}\t{row['record_number']}\n"
            for row in reversed(wanted)
        )
    )
    done = run(
        RECORDS,
        "--evidence",
        evidence,
        "--out",
        tmp_path / "w/records",
        "--draw",
        draw,
        stdin="".join(SAM),
    )
    assert done.returncode == 0, done.stderr
    drawn = read(tmp_path / "w/records.draw.tsv")
    assert [(row["reading"], row["read_name"]) for row in drawn] == [("1", "g"), ("2", "b")]
    draw.write_text(draw.read_text() + "g\tt\t1\tnobody\t99\n")
    done = run(
        RECORDS,
        "--evidence",
        evidence,
        "--out",
        tmp_path / "w/records",
        "--draw",
        draw,
        stdin="".join(SAM),
    )
    assert done.returncode != 0 and "not in the evidence table" in done.stderr


# ---- by_window.py

CLASSES = (
    "gene_id\ttranscript_id\tjunction_index\tmajority_in_run_003\tgroup\tstill_called\n"
    "g1\ta\t1\tintron_present\tparent_only\tno\n"
    "g2\tb\t1\tintron_present\tparent_only\tyes\n"
    "g2\tb\t2\tintron_present\tparent_only\tyes\n"
    "g3\tc\t1\tmapped_elsewhere\tdistant\tyes\n"
    "g4\td\t1\tmapped_elsewhere\tdistant\tyes\n"
)


def support(path: Path, rows: list[tuple[str, str, int]]) -> Path:
    path.write_text(
        "transcript_id\tjunction_index\tsupporting_molecules\tmeets_min_support\n"
        + "".join(f"{t}\t{j}\t{n}\t{'yes' if n >= 10 else 'no'}\n" for t, j, n in rows)
    )
    return path


def test_the_junctions_that_keep_their_call_by_window(tmp_path):
    (tmp_path / "classes.tsv").write_text(CLASSES)
    ten = support(
        tmp_path / "10.tsv",
        [("a", "1", 2), ("b", "1", 30), ("b", "2", 12), ("c", "1", 50), ("d", "1", 11)],
    )
    # at 50: b:1 has no line at all, b:2 falls below ten, and d:1 keeps its call
    fifty = support(tmp_path / "50.tsv", [("b", "2", 4), ("c", "1", 44), ("d", "1", 10)])
    span = support(
        tmp_path / "s50.tsv", [("b", "1", 20), ("b", "2", 4), ("c", "1", 46), ("d", "1", 10)]
    )
    done = run(
        BY_WINDOW,
        "--classes",
        tmp_path / "classes.tsv",
        "--out",
        tmp_path / "o/windows",
        "--support",
        f"cli:10={ten}",
        f"cli:50={fifty}",
        f"span_only:50={span}",
    )
    assert done.returncode == 0, done.stderr
    rows = {
        (row["transcript_id"], row["junction_index"]): row
        for row in read(tmp_path / "o/windows.junctions.tsv")
    }
    assert len(rows) == 5
    lost = rows[("b", "1")]
    assert (lost["supporting_molecules_cli:50"], lost["called_cli:50"]) == ("0", "no")
    assert (lost["called_span_only:50"], lost["kept_by_run_006"]) == ("yes", "yes")
    by = {
        (row["majority_in_run_003"], row["kept_by_run_006"]): row
        for row in read(tmp_path / "o/windows.by_class.tsv")
    }
    assert set(by) == {
        ("intron_present", "no"),
        ("intron_present", "yes"),
        ("intron_present", "all"),
        ("mapped_elsewhere", "yes"),
        ("mapped_elsewhere", "all"),
        ("all", "all"),
    }
    kept = by[("intron_present", "yes")]
    assert (kept["junctions"], kept["genes"]) == ("2", "1")
    assert (kept["called_cli:10"], kept["called_cli:50"], kept["called_span_only:50"]) == (
        "2",
        "0",
        "1",
    )
    assert (kept["genes_called_cli:10"], kept["genes_called_cli:50"]) == ("1", "0")
    everything = by[("all", "all")]
    assert (everything["junctions"], everything["called_cli:10"], everything["called_cli:50"]) == (
        "5",
        "4",
        "2",
    )
    assert by[("intron_present", "no")]["called_cli:10"] == "0"


def test_tables_that_are_not_of_the_same_run_are_refused(tmp_path):
    (tmp_path / "classes.tsv").write_text(CLASSES)
    rows = [("a", "1", 2), ("b", "1", 30), ("b", "2", 12), ("c", "1", 50), ("d", "1", 11)]
    ten = support(tmp_path / "10.tsv", rows)

    def by_window(*tables: str) -> subprocess.CompletedProcess:
        return run(
            BY_WINDOW,
            "--classes",
            tmp_path / "classes.tsv",
            "--out",
            tmp_path / "o/w",
            "--support",
            *tables,
        )

    # the window of ten bases is not what run 006 said
    other = support(tmp_path / "other.tsv", [("b", "1", 30), ("c", "1", 50), ("d", "1", 11)])
    done = by_window(f"cli:10={other}")
    assert done.returncode != 0 and "does not say what run 006 said for 1 junction" in done.stderr
    # a junction that run 003 did not call is called
    more = support(tmp_path / "more.tsv", [*rows, ("z", "1", 40)])
    done = by_window(f"cli:10={ten}", f"cli:25={more}")
    assert done.returncode != 0 and "can only take rows away" in done.stderr
    assert "must have cli:10" in by_window(f"cli:25={ten}").stderr
    assert "each name once" in by_window(f"cli:10={ten}", f"cli:10={ten}").stderr
    assert "RULE:OVERHANG=TABLE" in by_window(f"ten={ten}").stderr
    # a junction that is not called and not known is no error: it was never called
    quiet = support(tmp_path / "quiet.tsv", [*rows, ("z", "1", 3)])
    assert by_window(f"cli:10={quiet}").returncode == 0


# ---- the specification


def test_the_specification_names_what_exists():
    text = SPEC.read_text()
    for name in re.findall(r"\$S/(\w+\.py)", text):
        assert (FOLDER / name).exists(), name
    for path in re.findall(r"`(docs/dev/[^`\s]+)`", text):
        # the report of this run is what the run adds
        assert (REPO / path).exists() or path == "docs/dev/run-reports/009/", path
    for option in re.findall(r"(--[a-z][a-z0-9-]+)", text):
        known = (
            RECORDS.read_text()
            + BY_WINDOW.read_text()
            + (REPO / "src/retrodetector/cli.py").read_text()
        )
        assert f'"{option}"' in known or option in ("--junctions", "--outdir"), option


def test_the_specification_keeps_off_the_held_out_reads():
    text = SPEC.read_text()
    assert "Tan et al." in text and "SRP000694" not in text
    assert "A4xISO1_F1" in text
