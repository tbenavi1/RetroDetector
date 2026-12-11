"""The scripts of run specification 006, and the commands of its markdown."""

import csv
import importlib.util
import json
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest

from retrodetector.genome_evidence import write_genome_evidence
from retrodetector.junction_evidence import write_junction_evidence

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "docs/dev/run-specs/006/by_class_of_run_003.py"
READS = REPO / "docs/dev/run-specs/006/read_by_read.py"
SHOW = REPO / "docs/dev/run-specs/006/show_records.py"
RUN_003 = REPO / "docs/dev/run-specs/003/intron_in_reads.py"
SPEC = REPO / "docs/dev/run-specs/006-genome-evidence-on-run-001.md"
CATEGORIES = ("elsewhere", "parent_without_intron", "unclear", "not_aligned", "parent_with_intron")

SUPPORT = (
    "gene_id\ttranscript_id\tjunction_index\tjunction_position\tintron_length\t"
    "junction_informative\tmolecules\t" + "\t".join(CATEGORIES) + "\tsupporting_molecules\t"
    "resolved_molecules\tunresolved_molecules\tmeets_min_support\t"
    "resolved_meets_min_support\tmet_min_support_before\n"
    # reads of the gene: left out
    "g1\ta\t1\t100\t500\tyes\t40\t0\t0\t0\t2\t38\t2\t0\t2\tno\tno\tyes\n"
    # most reads hold the intron, and 25 lie elsewhere: the call is kept
    "g2\tb\t1\t100\t500\tyes\t30\t25\t0\t0\t0\t5\t25\t25\t0\tyes\tyes\tyes\n"
    # reads of a copy: kept
    "g3\tc\t2\t200\t500\tyes\t20\t18\t1\t1\t0\t0\t20\t19\t1\tyes\tyes\tyes\n"
    # kept only with reads of which nothing is known
    "g4\td\t1\t100\t500\tyes\t12\t3\t0\t4\t5\t0\t12\t3\t9\tyes\tno\tyes\n"
    # a junction that was never called, and is in the support table only
    "g5\te\t1\t100\t500\tyes\t4\t4\t0\t0\t0\t0\t4\t4\t0\tno\tno\tno\n"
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


def load(path: Path):
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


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
    assert (held["still_called_on_resolved"], held["still_called_only_with_unresolved"]) == (
        "1",
        "0",
    )
    copies = lines[("mapped_elsewhere", "distant")]
    assert (copies["junctions"], copies["still_called"]) == ("2", "2")
    # one of the two is called only with reads of which nothing is known
    assert (copies["still_called_on_resolved"], copies["still_called_only_with_unresolved"]) == (
        "1",
        "1",
    )
    assert lines[("intron_present", "parent_only")]["still_called"] == "0"
    # every called junction of run 003, and nothing is named a disagreement
    junctions = table(tmp_path / "out.junctions.tsv")
    assert [
        (row["gene_id"], row["majority_in_run_003"], row["still_called"]) for row in junctions
    ] == [
        ("g1", "intron_present", "no"),
        ("g2", "intron_present", "yes"),
        ("g3", "mapped_elsewhere", "yes"),
        ("g4", "mapped_elsewhere", "yes"),
    ]
    assert junctions[3]["still_called_only_with_unresolved"] == "yes"
    assert (junctions[3]["molecules"], junctions[3]["not_aligned"]) == ("12", "5")
    assert not (tmp_path / "out.disagree.tsv").exists()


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
    # a support table from before the stage said which molecules are resolved
    old = "\n".join("\t".join(line.split("\t")[:14]) for line in SUPPORT.splitlines()) + "\n"
    done = run(tmp_path, support=old)
    assert done.returncode != 0 and "missing columns" in done.stderr


# ---- the two rules on the same reads

JUNCTIONS = (
    "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
    "intron_start\tintron_end\tintron_length\tleft_exon_length\tright_exon_length\n"
    "g\tt\t1\t100\tchr1\t+\t1101\t1600\t500\t100\t100\n"
)


def record(name: str, flag: int, reference: str, position: int, cigar: str) -> str:
    return f"{name}\t{flag}\t{reference}\t{position}\t60\t{cigar}\t*\t0\t0\t*\t*\n"


# the transcript is read bases 101 to 300 of a copy, and 390 on of a read of the gene
TRANSCRIPT = [
    record("a_copy", 0, "t", 1, "100S200M100S"),
    record("b_parent", 0, "t", 90, "389S111M500S"),
    record("c_skip", 0, "t", 1, "200S200M200S"),
    # a read that holds the gene and, further on, a copy
    record("d_both", 0, "t", 90, "389S111M1500S"),
    record("d_both", 256, "t", 1, "1300S200M500S"),
    record("e_parent", 0, "t", 90, "389S111M500S"),
    record("f_unmapped", 0, "t", 1, "100S200M100S"),
]
GENOME = [
    record("a_copy", 0, "chr2", 5001, "400M"),
    record("b_parent", 0, "chr1", 1201, "1000M"),
    record("c_skip", 0, "chr1", 1001, "200S100M500N100M200S"),
    record("d_both", 0, "chr1", 1201, "1000M1000S"),
    record("d_both", 2048, "chr2", 5001, "1200H400M400H"),
    record("e_parent", 0, "chr1", 1201, "1000M"),
]
WANTED = {
    "a_copy": ("mapped_elsewhere", "elsewhere"),
    "b_parent": ("intron_present", "parent_with_intron"),
    "c_skip": ("intron_deleted", "parent_without_intron"),
    # run 003 went by any alignment of the read, and the stage by the part with the evidence
    "d_both": ("intron_present", "elsewhere"),
    "e_parent": ("intron_present", "parent_with_intron"),
    "f_unmapped": ("no_genome_alignment", "not_aligned"),
}


def both_rules(tmp_path, *more, max_reads=200, genome=GENOME):
    """Run 003's script and the stage on the same reads, and then the comparison."""
    tmp_path.mkdir(exist_ok=True)
    (tmp_path / "junctions.tsv").write_text(JUNCTIONS)
    (tmp_path / "genome.sam").write_text("".join(genome))
    write_junction_evidence(
        TRANSCRIPT, tmp_path / "junctions.tsv", tmp_path / "out", "tx", min_support=2
    )
    tables = [str(tmp_path / "junctions.tsv")]
    tables += [str(tmp_path / f"out/tx/tx.junction_{name}.tsv") for name in ("evidence", "support")]
    limit = ["--max-reads", str(max_reads)]
    for mode in ("names", "classify"):
        with open(tmp_path / "genome.sam") as handle:
            done = subprocess.run(
                [sys.executable, str(RUN_003), mode, *tables, str(tmp_path / "introns"), *limit],
                stdin=handle,
                capture_output=True,
                text=True,
            )
        assert done.returncode == 0, done.stderr
    write_genome_evidence(
        genome, tmp_path / "junctions.tsv", Path(tables[1]), tmp_path / "out", "genome"
    )
    command = [sys.executable, str(READS), str(tmp_path / "introns.junctions.tsv"), tables[1]]
    command += [
        str(tmp_path / "genome.sam"),
        str(tmp_path / "out/genome/genome.genome_evidence.tsv"),
    ]
    return subprocess.run(
        [*command, str(tmp_path / "reads"), *limit, *more], capture_output=True, text=True
    )


def test_the_two_rules_on_the_same_reads(tmp_path):
    done = both_rules(tmp_path)
    assert done.returncode == 0, done.stderr
    (junction,) = table(tmp_path / "reads.junctions.tsv")
    assert (junction["supporting_reads"], junction["reads_examined"]) == ("6", "6")
    assert (junction["examined"], junction["majority_in_run_003"]) == ("all_examined", "none")
    assert [junction[name] for name in CATEGORIES] == ["2", "1", "0", "1", "2"]
    assert (junction["same"], junction["opposed"], junction["other"]) == ("4", "1", "1")
    cross = {
        (row["junctions"], row["class_in_run_003"]): row
        for row in table(tmp_path / "reads.cross.tsv")
    }
    assert len(cross) == 3 * 6
    held = cross[("all_examined", "intron_present")]
    assert (held["reads"], held["parent_with_intron"], held["elsewhere"]) == ("3", "2", "1")
    assert cross[("both", "intron_present")] == {**held, "junctions": "both"}
    assert cross[("capped", "intron_present")]["reads"] == "0"
    assert cross[("both", "no_genome_alignment")]["not_aligned"] == "1"
    # the one opposed reading, with the row of the stage that gave the category
    (opposed,) = table(tmp_path / "reads.opposed.tsv")
    assert (opposed["read_name"], opposed["class_in_run_003"], opposed["category"]) == (
        "d_both",
        "intron_present",
        "elsewhere",
    )
    assert (opposed["genome_before"], opposed["records"], opposed["record_before"]) == (
        "chr2:5150",
        "1",
        "5",
    )
    assert table(tmp_path / "reads.for_review.tsv") == [opposed]
    summary = json.loads((tmp_path / "reads.summary.json").read_text())
    assert (summary["junctions_all_examined"], summary["junctions_capped"]) == (1, 0)
    assert summary["readings_by_kind"]["all_examined"] == {"same": 4, "opposed": 1, "other": 1}
    assert summary["opposed_run_003_says_intron_present"] == 1
    assert summary["opposed_new_stage_says_parent_with_intron"] == 0
    # every reading is as the two rules are known to give it
    module = load(READS)
    for name, (before, now) in WANTED.items():
        kind = "opposed" if name == "d_both" else "other" if name == "f_unmapped" else "same"
        assert module.reading(before, now) == kind
    # the records at the places that decide the row
    shown = subprocess.run(
        [sys.executable, str(SHOW), str(tmp_path / "reads.for_review.tsv")]
        + [str(tmp_path / "junctions.tsv"), str(tmp_path / "genome.sam")],
        capture_output=True,
        text=True,
    )
    assert shown.returncode == 0, shown.stderr
    assert "read d_both: intron chr1:1101-1600, read bases 1350 and 1451" in shown.stdout
    assert "record 4: flag 0, chr1:1201-2200, forward strand, 2 operations" in shown.stdout
    assert "1000M\treference 1201-2200\tread 1-1000" in shown.stdout
    assert "record 5: flag 2048, supplementary, chr2:5001-5400, forward strand" in shown.stdout
    assert "400M\treference 5001-5400\tread 1201-1600" in shown.stdout


def test_every_reading_is_written_when_asked_and_nothing_else_changes(tmp_path):
    plain = both_rules(tmp_path / "plain")
    assert plain.returncode == 0, plain.stderr
    asked = both_rules(tmp_path / "asked", "--all-readings")
    assert asked.returncode == 0, asked.stderr
    assert not (tmp_path / "plain/reads.readings.tsv").exists()
    for name in ("junctions.tsv", "cross.tsv", "opposed.tsv", "for_review.tsv", "summary.json"):
        assert (tmp_path / f"plain/reads.{name}").read_bytes() == (
            tmp_path / f"asked/reads.{name}"
        ).read_bytes()
    readings = table(tmp_path / "asked/reads.readings.tsv")
    assert Counter(row["reading"] for row in readings) == {"same": 4, "opposed": 1, "other": 1}
    assert {row["examined"] for row in readings} == {"all_examined"}
    assert {row["read_name"]: (row["class_in_run_003"], row["category"]) for row in readings} == (
        WANTED
    )
    # the opposed readings are the lines of the opposed table, with the two columns more
    (opposed,) = table(tmp_path / "asked/reads.opposed.tsv")
    (same,) = [row for row in readings if row["reading"] == "opposed"]
    assert same == {**opposed, "reading": "opposed", "examined": "all_examined"}


def test_a_junction_of_which_run_003_examined_a_part(tmp_path):
    done = both_rules(tmp_path, max_reads=3)
    assert done.returncode == 0, done.stderr
    (junction,) = table(tmp_path / "reads.junctions.tsv")
    assert (junction["supporting_reads"], junction["reads_examined"]) == ("6", "3")
    assert junction["examined"] == "capped"
    # the first three in name order
    assert [junction[name] for name in CATEGORIES] == ["1", "1", "0", "0", "1"]
    cross = {
        (row["junctions"], row["class_in_run_003"]): row
        for row in table(tmp_path / "reads.cross.tsv")
    }
    assert cross[("capped", "intron_present")]["reads"] == "1"
    assert cross[("all_examined", "intron_present")]["reads"] == "0"
    summary = json.loads((tmp_path / "reads.summary.json").read_text())
    assert (summary["junctions_all_examined"], summary["junctions_capped"]) == (0, 1)
    assert summary["readings"] == 3


def test_inputs_that_are_not_those_of_run_003_are_refused(tmp_path):
    assert both_rules(tmp_path / "a").returncode == 0
    arguments = [str(tmp_path / "a" / name) for name in ("introns.junctions.tsv",)]
    arguments += [
        str(tmp_path / "a/out/tx/tx.junction_evidence.tsv"),
        str(tmp_path / "a/genome.sam"),
    ]
    arguments += [str(tmp_path / "a/out/genome/genome.genome_evidence.tsv")]

    def again(*changed: str, limit: str = "200"):
        command = [sys.executable, str(READS), *changed, str(tmp_path / "other")]
        return subprocess.run([*command, "--max-reads", limit], capture_output=True, text=True)

    # another number of reads for a junction
    done = again(*arguments, limit="3")
    assert done.returncode != 0 and "is not that of run 003" in done.stderr
    # genome records that class a read otherwise
    (tmp_path / "fewer.sam").write_text("".join(GENOME[1:]))
    done = again(arguments[0], arguments[1], str(tmp_path / "fewer.sam"), arguments[3])
    assert done.returncode != 0 and "The genome records are not those of run 003" in done.stderr
    # a table of the stage without a row for a chosen read
    rows = Path(arguments[3]).read_text().splitlines()
    (tmp_path / "part.tsv").write_text("\n".join(rows[:-1]) + "\n")
    done = again(*arguments[:3], str(tmp_path / "part.tsv"))
    assert done.returncode != 0 and "have no row" in done.stderr
    assert not list(tmp_path.glob("other.*"))
    # results are not written over
    done = subprocess.run(
        [sys.executable, str(READS), *arguments, str(tmp_path / "a/reads")],
        capture_output=True,
        text=True,
    )
    assert done.returncode != 0 and "FileExistsError" in done.stderr


def test_the_operations_of_a_record_with_the_bases_they_cover():
    module = load(SHOW)
    found = list(module.operations("10S40M5D50M3I47M", 1001, False))
    assert found[0] == (10, "S", None, (1, 10), (1, 10))
    assert found[1] == (40, "M", (1001, 1040), (11, 50), (11, 50))
    # a deletion covers no read base and lies between two
    assert found[2] == (5, "D", (1041, 1045), None, (50, 51))
    assert found[4] == (3, "I", None, (101, 103), (101, 103))
    assert found[-1][:3] == (0, "end", (1142, 1142))
    # a record of the other strand gives the read reversed
    found = list(module.operations("10S40M5D50M3I47M", 1001, True))
    assert found[0][3] == (141, 150) and found[1][3] == (101, 140)
    assert found[2][4] == (100, 101)
    assert module.near((1041, 1045), [1000], 41) and not module.near((1041, 1045), [1000], 40)
    assert not module.near(None, [1000], 30)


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
