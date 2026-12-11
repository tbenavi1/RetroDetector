"""Run specification 012: what its markdown names, the numbers that it says are known
beforehand, and its steps as written."""

import csv
import json
import re
import shutil
import subprocess
from pathlib import Path

import pytest
import short_read_stage as stage
import test_aligned_at_junction as aligned

from retrodetector.genome_evidence import write_genome_evidence
from retrodetector.junction_evidence import write_junction_evidence

REPO = Path(__file__).resolve().parents[1]
SPEC = REPO / "docs/dev/run-specs/012-read-bases-aligned-at-the-junction.md"
BENCHMARKS = REPO / "docs/dev/benchmarks"
REPORTS = REPO / "docs/dev/run-reports"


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


def test_the_specification_names_what_exists():
    text = SPEC.read_text()
    script = (BENCHMARKS / "aligned_at_junction.py").read_text()
    assert set(re.findall(r"\$B/(\w+\.py)", text)) == {"aligned_at_junction.py"}
    for path in re.findall(r"`(docs/dev/[^`\s]+)`", text):
        assert (REPO / path).exists() or path == "docs/dev/run-reports/012/", path
    for path in re.findall(r"\$REP9/([\w./]+\.\w+)", text):
        assert (REPORTS / "009" / path).exists(), path
    for path in re.findall(r"\$REP6/([\w./]+\.\w+)", text):
        assert (REPORTS / "006" / path).exists(), path
    for option in set(re.findall(r"(--[a-z][a-z0-9-]+)", "".join(blocks().values()))):
        assert f'"{option}"' in script, option
    assert sorted(blocks()) == ["A", "B", "C", "D", "start"]
    # the two files of runs 006 and 009 are those that the runs left on the cluster
    for run, lines in (("006", "673273"), ("009", "673273"), ("011", "673273")):
        left = (REPORTS / run / "left-on-cluster.tsv").read_text().splitlines()
        (path,) = re.findall(rf"`(/scratch/\S+run{run}/\S+)`", text)
        (line,) = [line for line in left if line.startswith(path + "\t")]
        assert line.split("\t")[2] == lines
        if run == "011":
            # the table of run 011 is named with its checksum and its size
            assert line.split("\t")[3] in text
            assert f"{int(line.split(chr(9))[1]):,} bytes" in text
    assert text.count("673,273 lines") == 3
    # the table of run 011, whose report says what it left, and the column that the step names
    assert "run011/work/all/probe50.rows.tsv" in text
    assert "84fcecf158153dbb962e0b316f95ffffe666a2a8fee4a0a8678c608bfeec5a9e" in text
    assert "conditional on how the genome stage decides at a short probe today" in text
    assert "Five things are known beforehand" in text
    places = (BENCHMARKS / "reading_places.py").read_text()
    assert '"pattern"' in places and '"record_number"' in places
    assert "374,566 rows" in text
    # the two columns of the table of run 006 that the step names
    classes = table(REPORTS / "006/compare/probe50.junctions.tsv")
    assert {"majority_in_run_003", "still_called"} <= set(classes[0])
    # what run 010 writes, where its specification says
    of_010 = (
        REPO / "docs/dev/run-specs/010-the-short-read-stages-on-the-pairs-of-iso1.md"
    ).read_text()
    for path in re.findall(r"\$W10/([\w./]+)", text):
        folder, _, name = path.rpartition("/")
        assert name in of_010 or f"--prefix {name.split('.')[0]}" in of_010, path
    assert "bam/transcripts.bam" in of_010 and "--outdir evidence --prefix iso1" in of_010
    assert "--outdir genome --prefix iso1 --probe 10" in of_010
    summary = (REPO / "src/retrodetector/genome_evidence.py").read_text()
    for field in re.findall(r"`((?:introns|genes)_meeting_min_support\w*)`", text):
        assert f"{field}: int" in summary, field


def test_the_numbers_that_are_known_beforehand():
    """Step B says what four counts must be. They are those of the reports."""
    text = SPEC.read_text()
    (every,) = [
        row
        for row in table(REPORTS / "009/windows/records.aligned_bases.tsv")
        if (row["window"], row["majority_in_run_003"]) == ("10", "all")
    ]
    assert (every["rows_that_pass"], every["the_whole_window"], every["none"]) == (
        "673272",
        "176868",
        "235448",
    )
    for number in ("673,272", "176,868", "235,448"):
        assert number in text, number
    deleted = [
        row
        for row in table(REPORTS / "009/windows/records.aligned_bases.tsv")
        if (row["window"], row["majority_in_run_003"]) == ("10", "intron_deleted")
    ]
    assert [(row["rows_that_pass"], row["none"]) for row in deleted] == [("9795", "4757")]
    dropped = [
        row
        for row in table(REPORTS / "009/windows/records.aligned_bases.tsv")
        if (row["window"], row["majority_in_run_003"], row["kept_by_run_006"])
        == ("10", "intron_present", "no")
    ]
    assert [row["none"] for row in dropped] == ["0"]
    assert "4,757 of the 9,795 rows" in text and "none at the 734 junctions" in text
    introns = table(REPORTS / "009/genome/cli.w10/cli.w10.genome_intron_support.tsv")
    called = [row for row in introns if row["meets_min_support"] == "yes"]
    assert (len(called), len({row["gene_id"] for row in called})) == (351, 219)
    assert "`as_now` calls 351 introns, of 219 genes" in text
    junctions = table(REPORTS / "009/genome/cli.w10/cli.w10.genome_support.tsv")
    classes = table(REPORTS / "006/compare/probe50.junctions.tsv")
    by_class: dict[tuple[str, str], int] = {}
    for row in classes:
        key = (row["majority_in_run_003"], row["still_called"])
        by_class[key] = by_class.get(key, 0) + 1
    assert [by_class[key] for key in sorted(by_class)] == [10, 45, 734, 133, 574, 4, 1]
    assert "10, 45, 734, 133, 574, 4, and 1" in text
    known = {(row["gene_id"], row["transcript_id"], row["junction_index"]) for row in classes}
    assert len(junctions) - len(known) == 1695 and "1,695" in text
    called = {
        (row["gene_id"], row["transcript_id"], row["junction_index"])
        for row in junctions
        if row["meets_min_support"] == "yes"
    }
    kept = {
        (row["gene_id"], row["transcript_id"], row["junction_index"])
        for row in classes
        if row["still_called"] == "yes"
    }
    assert called == kept and len(called) == 767 and "767 together" in text


def test_the_specification_keeps_off_the_held_out_reads_and_the_panel():
    text = SPEC.read_text()
    assert "touches none of them" in text and "SRP000694" not in text
    assert "It reads no file of run 008" in text
    assert "bai_panel_match" not in text
    assert "nobody opens `docs/dev/truth-sets/bai-panel-curation/`" in text
    assert "It aligns nothing" in text
    assert "Choose no setting from what a table of this run shows" in text


needs_samtools = pytest.mark.skipif(
    bool(stage.missing_tools()), reason="needs bwa and samtools on the PATH"
)
CLASSES = (
    "gene_id\ttranscript_id\tjunction_index\tmajority_in_run_003\tstill_called\n"
    "g\tt1\t1\tintron_present\tyes\n"
    "g\tt2\t1\tmapped_elsewhere\tno\n"
)


def a_run(folder: Path, reads, evidence_prefix: str, genome_prefix: str) -> Path:
    """Both stages on made-up reads, laid out as a work directory, and the transcript
    alignments as a BAM file in the order of the records."""
    folder.mkdir(parents=True)
    junctions = folder / "junctions.tsv"
    junctions.write_text(aligned.JUNCTIONS)
    transcript = [line for on_transcript, _genome in reads for line in on_transcript]
    genome = [line for _transcript, on_genome in reads for line in on_genome]
    write_junction_evidence(transcript, junctions, folder / "evidence", evidence_prefix)
    evidence = folder / f"evidence/{evidence_prefix}/{evidence_prefix}.junction_evidence.tsv"
    write_genome_evidence(genome, junctions, evidence, folder / "genome", genome_prefix, probe=10)
    header = "".join(f"@SQ\tSN:{name}\tLN:400\n" for name in ("t1", "t2", "t3"))
    (folder / "bam").mkdir()
    subprocess.run(
        ["samtools", "view", "-b", "-o", str(folder / "bam/transcripts.bam"), "-"],
        input=header + "".join(transcript),
        text=True,
        check=True,
    )
    return evidence


@needs_samtools
def test_the_steps_run_as_written(tmp_path):
    reads = [aligned.a_read(f"held{n}", "200M") for n in range(6)]
    reads += [aligned.a_read(f"crossed{n}", aligned.KINDS["crossed"][0]) for n in range(6)]
    reads += [aligned.a_read(f"other{n}", "200M", transcript="t2", position=51) for n in range(6)]
    long_evidence = a_run(tmp_path / "long", reads, "ont_run001", "cli.w10")
    a_run(tmp_path / "w10", reads[:8], "iso1", "iso1")
    rep6, rep9 = tmp_path / "rep6", tmp_path / "rep9"
    (rep6 / "compare").mkdir(parents=True)
    (rep6 / "compare/probe50.junctions.tsv").write_text(CLASSES)
    (rep9 / "genome").mkdir(parents=True)
    shutil.copytree(tmp_path / "long/genome/cli.w10", rep9 / "genome/cli.w10")
    found = blocks()
    start = found["start"]
    for name, folder in (("REP6", rep6), ("REP9", rep9)):
        (line,) = [line for line in start.splitlines() if line.startswith(f"{name}=")]
        start = start.replace(line, f"{name}={folder}")
    settings = {
        "C": REPO,
        "TX_BAM": tmp_path / "long/bam/transcripts.bam",
        "E": long_evidence,
        "ROWS": tmp_path / "long/genome/cli.w10/cli.w10.genome_evidence.tsv",
        "PLACES": tmp_path / "places.tsv",
        "W10": tmp_path / "w10",
    }
    rows = table(settings["ROWS"])
    lines = ["record_number\ttranscript_id\tjunction_index\tpattern"]
    lines += [
        f"{row['record_number']}\t{row['transcript_id']}\t{row['junction_index']}\t"
        f"{'parent_exon+parent_exon' if row['read_name'].startswith('crossed') else 'other_contig'}"
        for row in rows
    ]
    settings["PLACES"].write_text("\n".join(lines) + "\n")
    text = "".join(f"{name}={value}\n" for name, value in settings.items())
    text += start + "".join(found[step] for step in "ABCD")
    work = tmp_path / "work"
    work.mkdir()
    done = subprocess.run(["bash", "-c", text], cwd=work, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr[-3000:]
    assert len(table(work / "long/records.tsv")) == 18
    conditions = {row["condition"]: row for row in table(work / "long/aligned.conditions.tsv")}
    assert list(conditions) == list(aligned.CONDITIONS)
    assert (conditions["as_now"]["rows"], conditions["not_crossed"]["rows_rejected"]) == ("18", "6")
    # the intron keeps its call by the molecules of the other transcript
    assert conditions["not_crossed"]["introns_called_left"] == "1"
    by_class = {
        (row["majority_in_run_003"], row["still_called"], row["condition"]): row
        for row in table(work / "long/aligned.by_class.tsv")
    }
    assert by_class[("intron_present", "yes", "as_now")]["called"] == "1"
    assert by_class[("intron_present", "yes", "not_crossed")]["called"] == "0"
    assert by_class[("mapped_elsewhere", "no", "as_now")]["junctions_with_rows"] == "0"
    assert by_class[("not_in_the_table", "not_in_the_table", "as_now")]["junctions"] == "1"
    summary = json.loads((work / "long/aligned.summary.json").read_text())
    assert summary["class_columns"] == ["majority_in_run_003", "still_called"]
    assert summary["row_class_columns"] == ["pattern"]
    by_pattern = {row["pattern"]: row for row in table(work / "long/aligned.by_row_class.tsv")}
    assert set(by_pattern) == {"parent_exon+parent_exon", "other_contig"}
    in_the_gene = by_pattern["parent_exon+parent_exon"]
    assert (in_the_gene["rows"], in_the_gene["left_boundary_aligned"]) == ("6", "0")
    assert by_pattern["other_contig"]["left_boundary_aligned"] == "12"
    # the second sample has no classes, and its eight molecules give no call
    short = {row["condition"]: row for row in table(work / "short/aligned.conditions.tsv")}
    assert (short["as_now"]["rows"], short["as_now"]["introns_called"]) == ("8", "0")
    assert short["boundary_aligned"]["molecule_introns_lost"] == "2"
    assert not (work / "short/aligned.by_class.tsv").exists()
    assert (work / "short/aligned.junctions.tsv").exists()
