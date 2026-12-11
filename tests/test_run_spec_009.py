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
SAME_PANEL = FOLDER / "same_panel_result.py"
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
    # the evidence table itself is checked against the window of 10
    assert {key: value["same"] for key, value in same.items()} == dict.fromkeys(
        ("10", "25", "50", "100"), True
    )
    assert (same["50"]["rows_of_the_table"], same["10"]["rows_of_the_table"]) == (3, 7)
    assert same["10"]["table"] == str(evidence)

    def checked(table: Path, name: str) -> dict:
        done = run(
            RECORDS,
            "--evidence",
            evidence,
            "--out",
            tmp_path / name / "records",
            "--package",
            f"50={table}",
            stdin="".join(SAM),
        )
        assert done.returncode != 0 and "is not the same as the package's table" in done.stderr
        summary = json.loads((tmp_path / name / "records.summary.json").read_text())
        return summary["same_rows_as_the_package"]["50"]

    # the cases of the review. A row of the package's table twice: four rows, three distinct
    good = tmp_path / "evidence/w50/w50.junction_evidence.tsv"
    lines = good.read_text().splitlines(keepends=True)
    twice = tmp_path / "twice.tsv"
    twice.write_text("".join([*lines, lines[1]]))
    found = checked(twice, "twice")
    assert (found["rows_of_the_table"], found["rows_twice_in_the_table"]) == (4, 1)
    assert (found["rows_that_pass_here"], found["only_in_the_table"], found["only_here"]) == (
        3,
        0,
        0,
    )
    # the name of a read changed
    header = lines[0].rstrip("\n").split("\t")
    fields = lines[1].rstrip("\n").split("\t")
    renamed = tmp_path / "renamed.tsv"
    changed = list(fields)
    changed[header.index("read_name")] = "somebody_else"
    renamed.write_text("".join([lines[0], "\t".join(changed) + "\n", *lines[2:]]))
    found = checked(renamed, "renamed")
    assert (found["only_in_the_table"], found["only_here"], found["rows_twice_in_the_table"]) == (
        1,
        1,
        0,
    )
    # the inserted bases of a row are not those of the record
    other = tmp_path / "other.tsv"
    changed = list(fields)
    changed[header.index("window_inserted")] = str(int(fields[header.index("window_inserted")]) + 1)
    other.write_text("".join([lines[0], "\t".join(changed) + "\n", *lines[2:]]))
    found = checked(other, "other")
    assert found["rows_with_other_inserted_or_aligned_bases"] == 1 and found["only_here"] == 0
    # a table of another overhang under the wrong name is found out
    wrong = ["--package", f"50={tmp_path}/evidence/w25/w25.junction_evidence.tsv"]
    done = run(
        RECORDS, "--evidence", evidence, "--out", tmp_path / "x/records", *wrong, stdin="".join(SAM)
    )
    assert done.returncode != 0 and "is not the same as the package's table" in done.stderr
    found = json.loads((tmp_path / "x/records.summary.json").read_text())
    assert found["same_rows_as_the_package"]["50"]["only_in_the_table"] > 0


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
    assert all(value["same"] for value in same.values()) and set(same) == {"10", "25", "50", "100"}
    assert same["25"]["rows_of_the_table"] > same["100"]["rows_of_the_table"] > 0
    assert found["rows"] == same["10"]["rows_of_the_table"] > same["25"]["rows_of_the_table"]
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


def test_a_wider_window_can_only_take_molecules_away(tmp_path):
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

    def changed(name: str, **molecules: int) -> Path:
        return support(
            tmp_path / f"{name}.tsv", [(t, j, molecules.get(f"{t}{j}", n)) for t, j, n in rows]
        )

    # the case of the review: a known junction that run 006 dropped, with 2 molecules at
    # 10 and 10 at 50. It is among the 1,501, and it is called where it was not
    done = by_window(f"cli:10={ten}", f"cli:50={changed('gain', a1=10)}")
    assert done.returncode != 0
    assert "a junction 1 has 10 supporting molecule(s) in cli:50 and 2 in cli:10" in done.stderr
    # more molecules without a new call, 30 to 31
    done = by_window(f"cli:10={ten}", f"cli:25={changed('more', b1=31)}")
    assert done.returncode != 0 and "can only take molecules away" in done.stderr
    # between two wider windows, and not only against the window of 10
    done = by_window(
        f"cli:10={ten}", f"cli:25={changed('w25', c1=20)}", f"cli:50={changed('w50', c1=25)}"
    )
    assert done.returncode != 0 and "in cli:50 and 20 in cli:25" in done.stderr
    # a junction that the narrower window does not have at all
    more = support(tmp_path / "new.tsv", [*rows, ("z", "1", 3)])
    done = by_window(f"cli:10={ten}", f"cli:25={more}")
    assert done.returncode != 0
    assert "z junction 1 has 3 supporting molecule(s) in cli:25 and 0 in cli:10" in done.stderr
    # "span alone" starts from the window of 10 of the package
    done = by_window(f"cli:10={ten}", f"span_only:50={changed('span', d1=12)}")
    assert done.returncode != 0 and "in span_only:50 and 11 in cli:10" in done.stderr
    # the package's rule against "span alone" at the same window
    done = by_window(
        f"cli:10={ten}",
        f"cli:50={changed('cli50', c1=40)}",
        f"span_only:50={changed('span50', c1=35)}",
    )
    assert done.returncode != 0 and "can only take away from the rule 'span alone'" in done.stderr
    # and what is in order passes
    done = by_window(
        f"cli:10={ten}",
        f"cli:25={changed('ok25', c1=45)}",
        f"cli:50={changed('ok50', c1=35, b2=4)}",
        f"span_only:50={changed('oks50', c1=40, b2=4)}",
    )
    assert done.returncode == 0, done.stderr


# ---- same_panel_result.py

PANEL_ENTRIES = (
    "entry\toutcome\tparent_detected\n1\tverified\tyes\n2\tverified\tno\n3\tambiguous\tyes\n"
)
PANEL_JUNCTIONS = (
    "entry\tjunction\toutcome\tjunction_shows\tresult\tsupporting_molecules\n"
    "1\t1.1\tverified\tretrocopy\tcalled\t40\n"
    "1\t1.2\tverified\tretrocopy\tno_support\t0\n"
    "2\t2.1\tverified\tretrocopy\tno_support\t0\n"
    "2\t2.2\tverified\tintron\tcalled\t30\n"
    "3\t3.1\tambiguous\tretrocopy\tcalled\t12\n"
)


def panel(folder: Path, name: str, support_sha256: str, **changes) -> str:
    folder.mkdir(parents=True, exist_ok=True)
    summary = {
        "rule": "docs/dev/truth-sets/bai-panel-matching.md",
        "rule_version": 1,
        "mode": "support",
        "panel_digest": "9d",
        "tolerance": 10,
        "inputs_sha256": {"support": support_sha256, "junction_table": "4c"},
        "entries": 3,
        "entries_by_outcome": {"verified": 2, "ambiguous": 1},
        "retrocopy_junctions": {"all": 4, "called": 2},
        "parent_detected": {"verified": {"no": 1, "yes": 1}},
        "entries_with_mixed_junction_evidence": ["3"],
    }
    summary.update({key: value for key, value in changes.items() if key in summary})
    prefix = folder / name
    Path(f"{prefix}.summary.json").write_text(json.dumps(summary))
    Path(f"{prefix}.entries.tsv").write_text(changes.get("entries_table", PANEL_ENTRIES))
    Path(f"{prefix}.junctions.tsv").write_text(changes.get("junctions_table", PANEL_JUNCTIONS))
    return str(prefix)


def test_a_result_beside_the_panel_is_the_published_one(tmp_path):
    published = panel(tmp_path, "published", "0e")

    def check(made: str, sha256: str = "8a") -> tuple[subprocess.CompletedProcess, dict]:
        out = tmp_path / "check.json"
        done = run(
            SAME_PANEL,
            "--published",
            published,
            "--made",
            made,
            "--support-sha256",
            sha256,
            "--out",
            out,
        )
        return done, json.loads(out.read_text())

    # another support table, with its own checksum, and everything else the same
    done, found = check(panel(tmp_path, "made", "8a"))
    assert done.returncode == 0, done.stderr
    assert found["same"] and all(found["checks"].values())
    assert (found["verified_entries"], found["verified_entries_with_parent_detected"]) == (2, 1)
    assert (found["verified_junctions_that_show_the_copy"], found["of_those_called"]) == (3, 1)
    # the checksum of the support table is not the one of its manifest
    done, found = check(panel(tmp_path, "made", "8a"), "0e")
    assert done.returncode != 0 and "support_sha256_is_the_one_given" in done.stderr
    # another tolerance, another panel, and other counts
    for name, value in (
        ("tolerance", 3),
        ("panel_digest", "xx"),
        ("rule_version", 2),
        ("retrocopy_junctions", {"all": 4, "called": 1}),
        ("parent_detected", {"verified": {"no": 2}}),
    ):
        done, found = check(panel(tmp_path, "made", "8a", **{name: value}))
        assert done.returncode != 0 and name in done.stderr and not found["same"]
    # the same counts with another entry detected, and with other molecules at a junction
    swapped = PANEL_ENTRIES.replace("1\tverified\tyes", "1\tverified\tno").replace(
        "2\tverified\tno", "2\tverified\tyes"
    )
    done, found = check(panel(tmp_path, "made", "8a", entries_table=swapped))
    assert done.returncode != 0 and "every_entry" in done.stderr
    # a field of the summary that no check names, and a column that none reads
    done, found = check(panel(tmp_path, "made", "8a", entries_with_mixed_junction_evidence=[]))
    assert done.returncode != 0 and "every_other_field_of_the_summary" in done.stderr
    assert found["checks"]["every_entry"] and found["checks"]["the_entries_table_whole"]
    other = PANEL_ENTRIES.replace("1\tverified\tyes\n", "1\tverified\tyes\tno\n", 1)
    other = other.replace("parent_detected\n", "parent_detected\tmixed\n", 1)
    with_column = PANEL_ENTRIES.replace("1\tverified\tyes\n", "1\tverified\tyes\tyes\n", 1)
    with_column = with_column.replace("parent_detected\n", "parent_detected\tmixed\n", 1)
    published_with_column = panel(tmp_path / "c", "published", "0e", entries_table=with_column)
    out = tmp_path / "c.json"
    arguments = ("--support-sha256", "8a", "--out", out)
    made = panel(tmp_path / "c", "made", "8a", entries_table=other)
    done = run(SAME_PANEL, "--published", published_with_column, "--made", made, *arguments)
    assert done.returncode != 0 and "the_entries_table_whole" in done.stderr
    assert json.loads(out.read_text())["checks"]["every_entry"]
    fewer = PANEL_JUNCTIONS.replace("called\t40", "called\t10")
    done, found = check(panel(tmp_path, "made", "8a", junctions_table=fewer))
    assert done.returncode != 0 and "every_junction" in done.stderr
    assert found["checks"]["every_entry"] and found["of_those_called"] == 1


def test_the_published_result_has_the_counts_that_the_specification_expects(tmp_path):
    """The tables of run 007 against themselves: 16 of 65 entries and 41 of 146 junctions."""
    published = REPO / "docs/dev/run-reports/007/panel/detector.run003"
    summary = json.loads(Path(f"{published}.summary.json").read_text())
    out = tmp_path / "check.json"
    done = run(
        SAME_PANEL,
        "--published",
        published,
        "--made",
        published,
        "--support-sha256",
        summary["inputs_sha256"]["support"],
        "--out",
        out,
    )
    assert done.returncode == 0, done.stderr
    found = json.loads(out.read_text())
    assert (found["verified_entries"], found["verified_entries_with_parent_detected"]) == (65, 16)
    assert (found["verified_junctions_that_show_the_copy"], found["of_those_called"]) == (146, 41)
    text = SPEC.read_text()
    assert "16 of 65 verified entries" in text and "41 of 146 of their junctions" in text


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
            + SAME_PANEL.read_text()
            + (REPO / "src/retrodetector/cli.py").read_text()
        )
        assert f'"{option}"' in known or option in ("--junctions", "--outdir"), option


def test_the_specification_keeps_off_the_held_out_reads():
    text = SPEC.read_text()
    assert "Tan et al." in text and "SRP000694" not in text
    assert "A4xISO1_F1" in text
