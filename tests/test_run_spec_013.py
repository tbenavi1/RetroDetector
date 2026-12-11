"""Run specification 013: what its markdown names, the numbers that it takes from the
reports, its script for the comparison, and its steps as written."""

import csv
import importlib.util
import json
import re
import subprocess
from pathlib import Path

import pytest
import short_read_stage as stage

REPO = Path(__file__).resolve().parents[1]
SPEC = REPO / "docs/dev/run-specs/013-the-genome-stage-after-the-short-probe-change.md"
SCRIPT = REPO / "docs/dev/run-specs/013/before_and_after.py"
BENCHMARKS = REPO / "docs/dev/benchmarks"
REPORTS = REPO / "docs/dev/run-reports"
BEFORE = "c260bc5bf72b7ce9630b32dddfce1e7551d23cd8"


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


def table(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load():
    spec = importlib.util.spec_from_file_location(SCRIPT.stem, SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_specification_names_what_exists():
    text = SPEC.read_text()
    found = blocks()
    assert sorted(found) == [*"ABCDEFGHI", "start"]
    assert set(re.findall(r"\$B/(\w+\.py)", text)) == {"between_genes.py", "aligned_at_junction.py"}
    assert set(re.findall(r"\$S/(\w+\.py)", text)) == {SCRIPT.name}
    for path in re.findall(r"`(docs/dev/[^`\s]+)`", text):
        assert (REPO / path).exists() or path == "docs/dev/run-reports/013/", path
    for path in re.findall(r"\$REP10/([\w./]+\.\w+)", text):
        assert (REPORTS / "010" / path).exists(), path
    # every option of a step is one of the program that the step runs
    sources = {
        "before_and_after.py": SCRIPT.read_text(),
        "between_genes.py": (BENCHMARKS / "between_genes.py").read_text(),
        "aligned_at_junction.py": (BENCHMARKS / "aligned_at_junction.py").read_text(),
        "retrodetector": (REPO / "src/retrodetector/cli.py").read_text(),
    }
    commands = re.split(r"\n(?=\S)", "".join(found.values()).replace("\\\n", " "))
    seen = set()
    for command in commands:
        for name, source in sources.items():
            if name in command or (
                name == "retrodetector" and re.search(r"\$(BEFORE|AFTER|run) ", command)
            ):
                for option in re.findall(r"(--[a-z][a-z0-9-]+)", command.split("|")[-1]):
                    assert f'"{option}"' in source, (name, option)
                    seen.add((name, option))
    assert {name for name, _option in seen} == set(sources)
    assert ("retrodetector", "--sample") in seen and ("retrodetector", "--probe") in seen
    # the fields of the summary that step E asks for are fields that the stage writes
    stage_source = (REPO / "src/retrodetector/genome_evidence.py").read_text()
    for field in re.findall(r'^    "(\w+)": ', found["E"], flags=re.M):
        assert re.search(rf"^    {field}: ", stage_source, flags=re.M), field
    for value in re.findall(r'^    "\w+": "(\w+)",$', found["E"], flags=re.M):
        assert value == "iso1" or f'"{value}"' in stage_source, value
    for field in ("code_revision", "evidence_code_revision", "reads_by_read_group"):
        assert field in text and re.search(rf"^    {field}: ", stage_source, flags=re.M)
    # and they are what the scoring script for Tan et al. asks of a summary
    score = (REPO / "docs/dev/truth-sets/tan-2016/score.py").read_text()
    for value in (
        "same_as_the_evidence",
        "same_as_its_summary",
        "contigs_and_lengths_in_the_header",
    ):
        assert value in found["E"] and value in score


def test_the_files_and_numbers_are_those_of_the_reports():
    text = SPEC.read_text()
    left = {
        row["path"].split("/run010/work/")[1]: row
        for row in table(REPORTS / "010/left-on-cluster.tsv")
    }
    listed = re.findall(r"^\| `([\w./]+)` \| ?([\d,]*) \| `(\w{64})` \|$", text, flags=re.M)
    assert len(listed) == 7
    for path, lines, digest in listed:
        assert left[path]["sha256"] == digest, path
        known = left[path]["lines"]
        assert lines == ("" if known == "." else f"{int(known):,}"), path
    assert "cmp genome/read_names.txt $W10/genome/read_names.txt" in text
    assert "genome/read_names.txt" in left
    # the two support tables of the genome stage of run 010 are in its report
    manifest = (REPORTS / "010/files.sha256").read_text()
    for name in ("genome_support", "genome_intron_support"):
        assert f"genome/iso1/iso1.{name}.tsv" in manifest
        assert f"$REP10/genome/iso1/iso1.{name}.tsv" in text
    summary = json.loads(
        (REPORTS / "010/genome/iso1/iso1.genome_evidence.summary.json").read_text()
    )
    rows = summary["rows_by_category"]
    order = ("elsewhere", "parent_without_intron", "unclear", "not_aligned", "parent_with_intron")
    assert "85,668, 1,147, 353, 3,414, and 9,687" in text
    assert [rows[name] for name in order] == [85668, 1147, 353, 3414, 9687]
    assert (
        summary["probe"] == 10 and "--probe 10" in blocks()["B"] and "--probe 10" in blocks()["E"]
    )
    evidence = json.loads(
        (REPORTS / "010/evidence/iso1/iso1.junction_evidence.summary.json").read_text()
    )
    assert (evidence["evidence_rows"], evidence["junctions_with_support"]) == (100269, 2402)
    assert "100,269 and 2,402 rows of data" in text
    assert summary["genome_records"] == 107090 and "107,090 of them" in text
    assert summary["junction_table"] in text
    assert "commit `b2bec05`" in text
    assert "commit: b2bec05" in (REPORTS / "010/010-report.md").read_text()
    # the long reads: the files of runs 003, 006, and 009
    of_006 = (REPORTS / "006/left-on-cluster.tsv").read_text()
    for path, lines in (
        ("evidence/ont_run001/ont_run001.junction_evidence.tsv", 673273),
        ("genome/supporting.sam", 83467),
    ):
        assert f"run006/work/{path}\t" in of_006 and f"$R6/{path}" in text.replace(
            "$EL", "$R6/" + path
        )
        (line,) = [line for line in of_006.splitlines() if f"run006/work/{path}\t" in line]
        assert int(line.split("\t")[2]) == lines and f"{lines:,} lines" in text
    of_009 = (REPORTS / "009/left-on-cluster.tsv").read_text()
    (rows9,) = re.findall(r"`(/scratch/\S+run009/\S+)`", text)
    assert rows9 + "\t" in of_009
    assert "legacy.junctions.tsv\t" in (REPORTS / "003/not-copied.tsv").read_text()
    assert "run003/work/legacy.junctions.tsv" in text
    kept = [
        row
        for row in table(REPORTS / "009/genome/cli.w10/cli.w10.genome_support.tsv")
        if row["meets_min_support"] == "yes"
    ]
    assert len(kept) == 767 and "767 junctions kept of 1,501" in text
    # the commit before the change, whole, wherever it is named whole
    assert text.count(BEFORE) == 3
    benchmark = (REPO / "tests/test_short_probe_benchmark.py").read_text()
    assert f'BEFORE = "{BEFORE[:7]}"' in benchmark


def test_the_specification_keeps_off_the_held_out_reads_and_the_panel():
    text = SPEC.read_text()
    assert "touches none of them" in text and "SRP000694" not in text
    assert "It reads no file of run 008" in text
    assert "bai_panel_match" not in text
    assert "nobody opens `docs/dev/truth-sets/bai-panel-curation/`" in text
    assert "Choose no setting from what a table of this run shows" in text
    assert "bwa" not in "".join(blocks().values())


ROWS = ("record_number", "read_group", "read_name", "mate", "transcript_id", "junction_index")
INTRONS = (
    "gene_id",
    "contig",
    "intron_start",
    "intron_end",
    "supporting_molecules",
    "resolved_molecules",
    "unclear",
    "parent_with_intron",
    "meets_min_support",
    "resolved_meets_min_support",
)


def write(path: Path, columns, lines) -> str:
    path.write_text("\t".join(columns) + "\n" + "".join("\t".join(line) + "\n" for line in lines))
    return str(path)


def a_comparison(tmp_path: Path, after_rows=None, after_introns=None) -> list[str]:
    rows = [
        ("1", "R", "a", "1", "t1", "1", "0", "parent_with_intron"),
        ("2", "R", "b", "1", "t1", "1", "0", "parent_with_intron"),
        ("3", "R", "c", "2", "t2", "1", "0", "elsewhere"),
    ]
    changed = [(*rows[0][:7], "unclear"), rows[1], rows[2]]
    introns = [
        ("g1", "chr1", "100", "200", "9", "9", "0", "2", "no", "no"),
        ("g2", "chr1", "900", "990", "12", "12", "0", "0", "yes", "yes"),
    ]
    more = [("g1", "chr1", "100", "200", "10", "9", "1", "1", "yes", "no"), introns[1]]
    columns = (*ROWS, "extra", "category")
    return [
        "--before-rows",
        write(tmp_path / "before.rows.tsv", columns, rows),
        "--after-rows",
        write(tmp_path / "after.rows.tsv", columns, changed if after_rows is None else after_rows),
        "--before-introns",
        write(tmp_path / "before.introns.tsv", INTRONS, introns),
        "--after-introns",
        write(
            tmp_path / "after.introns.tsv",
            INTRONS,
            more if after_introns is None else after_introns,
        ),
        "--out",
        str(tmp_path / "out/rule"),
    ]


def run(arguments: list[str]):
    return subprocess.run(["python", str(SCRIPT), *arguments], capture_output=True, text=True)


def test_before_and_after_counts_what_changed(tmp_path):
    done = run(a_comparison(tmp_path))
    assert done.returncode == 0, done.stderr
    assert "3 rows, 1 with another category" in done.stderr
    summary = json.loads((tmp_path / "out/rule.summary.json").read_text())
    assert summary["rows_by_change"] == {"parent_with_intron to unclear": 1}
    assert summary["columns_that_differ"] == {"category": 1}
    assert summary["introns_with_another_count_or_call"] == 1
    assert summary["call"]["genes_gained"] == ["g1"] and summary["call"]["genes_lost"] == []
    assert (summary["call"]["introns_called_before"], summary["call"]["introns_called_after"]) == (
        1,
        2,
    )
    assert summary["resolved_call"]["introns_gained"] == 0
    assert summary["resolved_call"]["genes_called_after"] == 1
    (changed,) = table(tmp_path / "out/rule.changed_rows.tsv")
    assert (changed["category_before"], changed["category"], changed["read_name"]) == (
        "parent_with_intron",
        "unclear",
        "a",
    )
    (intron,) = table(tmp_path / "out/rule.introns.tsv")
    assert tuple(intron) == load().INTRON_COLUMNS
    assert (intron["gene_id"], intron["call"], intron["resolved_call"]) == (
        "g1",
        "gained",
        "called_in_neither",
    )
    assert (intron["supporting_molecules_before"], intron["supporting_molecules_after"]) == (
        "9",
        "10",
    )
    categories = {
        (row["category_before"], row["category_after"]): row["rows"]
        for row in table(tmp_path / "out/rule.categories.tsv")
    }
    assert categories == {
        ("elsewhere", "elsewhere"): "1",
        ("parent_with_intron", "parent_with_intron"): "1",
        ("parent_with_intron", "unclear"): "1",
    }


@pytest.mark.parametrize(
    ("rows", "introns", "message"),
    [
        ([("1", "R", "a", "1", "t1", "1", "0", "unclear")], None, "goes on"),
        (
            [
                ("1", "R", "a", "1", "t1", "1", "0", "unclear"),
                ("2", "R", "x", "1", "t1", "1", "0", "unclear"),
                ("3", "R", "c", "2", "t2", "1", "0", "elsewhere"),
            ],
            None,
            "not of the same evidence",
        ),
        (
            None,
            [("g1", "chr1", "100", "200", "10", "9", "1", "1", "yes", "no")],
            "in one of the two tables only",
        ),
    ],
)
def test_before_and_after_stops_on_tables_of_other_evidence(tmp_path, rows, introns, message):
    done = run(a_comparison(tmp_path, rows, introns))
    assert done.returncode != 0 and message in done.stderr, done.stderr
    assert not (tmp_path / "out/rule.summary.json").exists()


def test_a_table_without_a_column_is_turned_down(tmp_path):
    arguments = a_comparison(tmp_path)
    write(tmp_path / "after.rows.tsv", ROWS, [("1", "R", "a", "1", "t1", "1")])
    done = run(arguments)
    assert done.returncode != 0 and "no column category" in done.stderr


@pytest.mark.skipif(bool(stage.missing_tools()), reason="needs bwa and samtools on the PATH")
def test_the_steps_run_as_written(tmp_path):
    """On one simulated sample, laid out as the work directories of the runs before."""
    has = subprocess.run(
        ["git", "cat-file", "-e", f"{BEFORE}^{{commit}}"], cwd=REPO, capture_output=True
    )
    if has.returncode:
        pytest.skip(f"this clone does not hold commit {BEFORE}")
    before = tmp_path / "before"
    subprocess.run(
        ["git", "clone", "-q", "--shared", "--no-checkout", str(REPO), str(before)], check=True
    )
    subprocess.run(["git", "-C", str(before), "checkout", "-q", "--detach", BEFORE], check=True)
    mapped = stage.map_reads(tmp_path / "sample", 11, short_read_length=76)
    junctions = mapped.root / "ref/annotation/annotation.junctions.tsv"
    old = f"env PYTHONPATH={before}/src python -m retrodetector"
    made = f"""
set -euo pipefail
mkdir -p w10/bam w10/evidence w10/genome w10/compare r6/evidence r6/genome r9 rep10/genome
samtools view -b -o w10/bam/transcripts.bam {mapped.work}/transcripts.sorted.bam
samtools view -b -o w10/bam/genome.bam {mapped.work}/genome.sorted.bam
samtools view -h w10/bam/transcripts.bam | {old} junction-evidence \
    --junctions {junctions} --outdir w10/evidence --prefix iso1
E=w10/evidence/iso1/iso1.junction_evidence.tsv
cut -f3 $E | tail -n +2 | sort -u > w10/genome/read_names.txt
samtools view -N w10/genome/read_names.txt -o w10/genome/supporting.sam w10/bam/genome.bam
{old} genome-evidence --junctions {junctions} --evidence $E \
    --sam w10/genome/supporting.sam --outdir w10/genome --prefix iso1 --probe 10
cp -r w10/genome/iso1 rep10/genome/iso1
samtools view w10/bam/transcripts.bam | python {BENCHMARKS}/between_genes.py distances \
    --evidence $E --out w10/compare/distances.tsv
samtools view -h w10/bam/transcripts.bam | {old} junction-evidence \
    --junctions {junctions} --outdir r6/evidence --prefix ont_run001
cp w10/genome/supporting.sam r6/genome/supporting.sam
{old} genome-evidence --junctions {junctions} \
    --evidence r6/evidence/ont_run001/ont_run001.junction_evidence.tsv \
    --sam r6/genome/supporting.sam --outdir r9 --prefix cli.w10 --probe 50
"""
    done = subprocess.run(["bash", "-c", made], cwd=tmp_path, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr[-3000:]
    found = blocks()
    start = found["start"]
    settings = {
        "C": REPO,
        "CB": before,
        "W10": tmp_path / "w10",
        "J": junctions,
        "REP10": tmp_path / "rep10",
        "R6": tmp_path / "r6",
        "JL": junctions,
        "ROWS9": tmp_path / "r9/cli.w10/cli.w10.genome_evidence.tsv",
    }
    text = "".join(f"{name}={value}\n" for name, value in settings.items())
    text += start + "".join(found[step] for step in "ABCDEFGHI")
    work = tmp_path / "work"
    work.mkdir()
    done = subprocess.run(["bash", "-c", text], cwd=work, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr[-3000:]
    lines = done.stdout.splitlines()
    # step A: the commit before, and which code each of the two commands runs
    assert lines[0] == BEFORE
    assert lines[2] == f"{before}/src/retrodetector/genome_evidence.py False"
    assert lines[3] == f"{REPO}/src/retrodetector/genome_evidence.py True"
    assert "the three checks passed, with one sample and one revision at both stages" in lines
    assert "the rows before the change equal those of run 009" in lines
    assert "is not as asked" not in done.stderr
    control = json.loads((work / "control/iso1/iso1.genome_evidence.summary.json").read_text())
    assert control["reference_check"] == "not_verified_no_header"
    after = json.loads((work / "genome/iso1/iso1.genome_evidence.summary.json").read_text())
    assert after["reference_check"] == "contigs_and_lengths_in_the_header"
    assert after["rows_by_category"] == control["rows_by_category"]
    for name in ("compare/rule", "long/rule"):
        summary = json.loads((work / f"{name}.summary.json").read_text())
        assert summary["rows"] == control["evidence_rows"] > 0
        assert summary["rows_whose_category_changed"] == 0
        assert summary["columns_that_differ"] == {} and summary["columns_only_after"] == []
        assert summary["call"]["introns_gained"] == summary["call"]["introns_lost"] == 0
    assert (work / "compare/between_genes.summary.json").exists()
    conditions = {row["condition"]: row for row in table(work / "short/aligned.conditions.tsv")}
    assert int(conditions["as_now"]["rows"]) == control["evidence_rows"]
