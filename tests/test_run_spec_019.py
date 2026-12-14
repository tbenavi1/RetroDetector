"""Run specification 019, the scored run on the lines of Tan et al. 2016: what its
markdown names, its scripts on made-up tables, and its steps, as written, on a simulated
sample that stands in for the rehearsal. No read of the nine lines is used."""

import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import short_read_stage as stage

from retrodetector.annotation import prepare_annotation
from retrodetector.junction_evidence import code_revision
from retrodetector.simulate import Scenario, write_simulation

REPO = Path(__file__).resolve().parents[1]
FOLDER = REPO / "docs/dev/run-specs/019"
SPEC = REPO / "docs/dev/run-specs/019-the-scored-run-on-the-lines-of-tan-2016.md"
BENCHMARKS = REPO / "docs/dev/benchmarks"
TRUTH = REPO / "docs/dev/truth-sets/tan-2016"
REPORT_8 = REPO / "docs/dev/run-reports/008"
STEPS = ("A", "B", "C", "D", "E", "F", "G", "H", "I", "J")
OF_A_LINE = ("D", "E", "F", "G", "H")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def blocks() -> dict[str, str]:
    """The shell blocks of the specification, by the letter of their step. The first
    block, before step A, is under ``start``."""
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


def run(script: str, *arguments) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(FOLDER / script), *map(str, arguments)],
        capture_output=True,
        text=True,
    )


def read(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


# ---- the specification


def test_the_specification_names_what_exists():
    text = SPEC.read_text()
    found = blocks()
    assert sorted(found) == sorted([*STEPS, "start"])
    for name in re.findall(r"\$S/(\w+\.py)", text):
        assert (FOLDER / name).exists(), name
    for name in re.findall(r"\$B/(\w+\.py)", text):
        assert (BENCHMARKS / name).exists(), name
    for name in re.findall(r"\$T/([\w.-]+)", text):
        assert (TRUTH / name).exists(), name
    for path in re.findall(r"`(docs/dev/[^`\s]+)`", text):
        # the report of this run is what the run adds
        assert (REPO / path).exists() or path == "docs/dev/run-reports/019/", path
    known = "".join(
        path.read_text()
        for path in (
            *FOLDER.glob("*.py"),
            TRUTH / "score.py",
            TRUTH / "freeze_files.py",
            BENCHMARKS / "aligned_at_junction.py",
            BENCHMARKS / "between_genes.py",
            REPO / "src/retrodetector/cli.py",
        )
    )
    python = "".join(
        line + "\n"
        for line in "".join(found.values()).replace("\\\n", " ").splitlines()
        if "python " in line or "$RD " in line
    )
    for option in set(re.findall(r"(--[a-z][a-z0-9-]+)", python)):
        assert f'"{option}"' in known, option
    # every pin of the freeze record is given to the scoring script, and the revision is
    # the commit that the message of the run names, not one read from the checkout
    for pin in ("--events-sha256", "--lines-sha256", "--junctions-sha256", "--revision"):
        assert pin in found["J"], pin
    assert "--revision $RUN_COMMIT" in found["J"] and "rev-parse" not in found["J"]
    assert "--shared compare --out score" in found["J"] and "mkdir" not in found["J"]


def test_the_pins_of_the_specification_are_those_of_the_files():
    start = blocks()["start"]
    pins = dict(re.findall(r"^(\w+_SUM)=([0-9a-f]{64})$", start, flags=re.M))
    assert sorted(pins) == ["EVENTS_SUM", "GENOME_SUM", "J_SUM", "LINES_SUM", "TX_SUM"]
    assert pins["EVENTS_SUM"] == sha256(TRUTH / "assay_events.tsv")
    assert pins["LINES_SUM"] == sha256(REPORT_8 / "preflight.lines.tsv")
    readme = (TRUTH / "README.md").read_text()
    assert pins["J_SUM"] in readme and pins["TX_SUM"] in readme
    genome = (REPO / "docs/dev/run-reports/004/left-on-cluster.tsv").read_text()
    assert f"run004/work/fa/ref.fa\t145657746\t1799366\t{pins['GENOME_SUM']}" in genome
    # the freeze record gives the same five, and the table of inputs the three files
    record = (TRUTH / "freeze-record.md").read_text()
    text = SPEC.read_text()
    for name, value in pins.items():
        assert value in record, name
    for name in ("J_SUM", "TX_SUM", "GENOME_SUM"):
        assert text.count(pins[name]) == 2, name
    # the 24 files of the twelve runs of the nine lines, each once
    lines = read(REPORT_8 / "preflight.lines.tsv")
    runs = [run for line in lines for run in line["runs_used"].split(";")]
    assert len(lines) == 9 and len(runs) == len(set(runs)) == 12
    assert {line["state"] for line in lines} == {"ok"}
    left = [Path(row["path"]).name for row in read(REPORT_8 / "left-on-cluster.tsv")]
    assert sorted(left) == sorted(f"{run}_{mate}.fastq.gz" for run in runs for mate in (1, 2))
    counted = {row["run_accession"]: row for row in read(REPORT_8 / "preflight.runs.tsv")}
    assert all(counted[run]["used"] == "yes" for run in runs)
    # the two mappings of the rule, as the workflow has them
    rule = (REPO / "workflow/rules/map_reads.smk").read_text()
    assert "bwa mem -B 3 -D 0.0 -X 10.0 -h 1000 -t {threads}" in rule
    assert "bwa mem -B 3 -D 0.0 -X 10.0 -h 1000 -K 100000000 -t $THREADS -R" in blocks()["D"]
    assert 'bwa mem -K 100000000 -t $THREADS -R "$RG"' in blocks()["D"]
    assert "--probe 10" in blocks()["F"] and "--gapless 1 3 5" in blocks()["G"]


def test_the_specification_holds_the_held_out_reads_back():
    text = SPEC.read_text()
    found = blocks()
    assert "It is made once" in text and "Look no gene up" in text
    assert "bai_panel_match" not in text
    # step A ends the job on a record that is not signed for a reviewed commit, before
    # anything is read
    assert "python $T/freeze_files.py --signed" in found["A"]
    assert found["A"].index("--signed") < found["A"].index("sha256sum")
    # every job: no revision set by hand, a clean checkout at the commit of the message,
    # and the tools of run 010 with their library
    start = found["start"]
    assert start.startswith("set -euo pipefail\nunset RETRODETECTOR_REVISION\n")
    for line in (
        'test "$(git -C $C rev-parse HEAD)" = "$RUN_COMMIT"',
        'test -z "$(git -C $C status --porcelain --untracked-files=no)"',
        'test "$(sed -n 1p provenance/versions/$JOB.txt)" = "samtools 1.16.1"',
        'test "$(sed -n 2p provenance/versions/$JOB.txt)" = "Using htslib 1.21"',
        "grep -q '^Version: 0.7.17-r1188$' provenance/versions/$JOB.txt",
    ):
        assert line + "\n" in start, line
    assert "RETRODETECTOR_REVISION" not in "".join(found[step] for step in STEPS)
    versions = (REPO / "docs/dev/run-reports/010/010-report.md").read_text()
    assert "samtools 1.16.1 Using htslib 1.21" in versions and "Version: 0.7.17-r1188" in versions
    # the reads of the nine lines are named in the mapping step and nowhere before it
    for step in ("start", "B", "C"):
        assert "$READS" not in found[step].replace("READS=rehearsal/fastq", ""), step
    # the rehearsal reads development data, and points the steps at its own tables
    assert "SRR10728584" in found["C"] and "SRR0" not in found["C"] and "SRR8" not in found["C"]
    assert (
        found["C"].rstrip().endswith("LINE=rehearsal\nREADS=rehearsal/fastq\nREP8=rehearsal/tables")
    )
    # the two files of ISO1 are named by checksums that the freeze binds
    assert "$C/docs/dev/run-reports/001/provenance/inputs/downloads.sha256" in found["C"]
    # the file of a line is counted run by run, by read group
    # by the tag itself: -r would also pass a record that has no tag
    assert 'samtools view -@ $THREADS -u -d "RG:$RUN" bam/$LINE/$TARGET.bam' in found["D"]
    assert "-r $RUN" not in found["D"]
    # the tables of every gene of a line are not committed
    assert "are not committed, whatever their size" in text


def test_the_expected_mates_over_a_junction_are_those_of_the_preflight():
    """The table of the specification, computed again from the lengths that the preflight
    counted: the mates of a line that cover ten bases on each side of one junction."""
    mates: dict[str, float] = {}
    for row in read(REPORT_8 / "preflight.runs.tsv"):
        if row["used"] != "yes":
            continue
        for column in ("lengths_1", "lengths_2"):
            for part in row[column].split(";"):
                length, count = map(int, part.split(":"))
                mates[row["line"]] = mates.get(row["line"], 0) + count * max(length - 19, 0)
    text = SPEC.read_text()
    for event in read(TRUTH / "assay_events.tsv"):
        mean = mates[event["line"]] / 168_000_000
        assert re.search(rf"\| {event['event']} \| {event['line']} \| [^|]+ \| {mean:.1f} \|", text)


# ---- its scripts, on made-up tables


def counts(first: int, second: int, mapped_first: int, mapped_second: int, more: int = 0) -> dict:
    """What ``samtools flagstat -O json`` counts for the records that ``bwa mem`` wrote
    for a run: its mates, those of them that are mapped, and ``more`` supplementary
    records."""
    mapped = mapped_first + mapped_second
    return {
        "total": first + second + more,
        "primary": first + second,
        "secondary": 0,
        "supplementary": more,
        "mapped": mapped + more,
        "primary mapped": mapped,
        "paired in sequencing": first + second,
        "read1": first,
        "read2": second,
    }


def in_the_file(mapped_first: int, mapped_second: int, more: int = 0) -> dict:
    """The same for the records of a run in the file of the line, which are mapped."""
    return counts(mapped_first, mapped_second, mapped_first, mapped_second, more)


def flagstat(path: Path, passed: dict) -> None:
    path.write_text(json.dumps({"QC-passed reads": passed, "QC-failed reads": {"total": 0}}))


def mapped_line(folder: Path, **changes) -> tuple[Path, Path]:
    """A line of two runs, mapped whole and put into one file: the two tables and the
    flagstat files. Run RA has 100 pairs of which 80 and 70 mates are mapped, and run RB
    has 60 pairs of which 50 and 40 are."""
    bam = folder / "bam"
    bam.mkdir(exist_ok=True)
    lines, runs = folder / "lines.tsv", folder / "runs.tsv"
    lines.write_text("line\truns_used\tstate\n9\tRA;RB\tok\n8\tRC\tok\n")
    runs.write_text(
        "line\trun_accession\trecords_1\trecords_2\tused\n"
        "9\tRA\t100\t100\tyes\n9\tRB\t60\t60\tyes\n8\tRC\t5\t5\tyes\n"
    )
    for target, more in (("transcripts", 7), ("genome", 0)):
        flagstat(bam / f"RA.{target}.all.flagstat.json", counts(100, 100, 80, 70, more))
        flagstat(bam / f"RB.{target}.all.flagstat.json", counts(60, 60, 50, 40, more))
        flagstat(bam / f"{target}.RA.flagstat.json", in_the_file(80, 70, more))
        flagstat(bam / f"{target}.RB.flagstat.json", in_the_file(50, 40, more))
        flagstat(bam / f"{target}.flagstat.json", in_the_file(130, 110, 2 * more))
    for name, value in changes.items():
        path = bam / name
        whole = json.loads(path.read_text())
        whole["QC-passed reads"] |= value
        path.write_text(json.dumps(whole))
    return lines, runs


def reads_in(folder: Path, lines: Path, runs: Path, line: str = "9"):
    out = folder / "reads_in.tsv"
    out.unlink(missing_ok=True)
    arguments = ("--lines", lines, "--runs", runs, "--line", line)
    return run("reads_in.py", *arguments, "--bam", folder / "bam", "--out", out)


def test_every_read_of_every_run_went_into_both_mappings(tmp_path):
    lines, runs = mapped_line(tmp_path)
    done = reads_in(tmp_path, lines, runs)
    assert done.returncode == 0, done.stderr
    rows = read(tmp_path / "reads_in.tsv")
    assert [(row["run"], row["target"]) for row in rows] == [
        ("RA", "transcripts"),
        ("RA", "genome"),
        ("RB", "transcripts"),
        ("RB", "genome"),
        ("all", "transcripts"),
        ("all", "genome"),
    ]
    first = rows[0]
    assert (first["reads_1"], first["records"], first["mapped_records"]) == ("100", "207", "157")
    assert (first["records_in_the_file_of_the_line"], first["mapped_first_mates_there"]) == (
        "157",
        "80",
    )
    assert (rows[4]["records"], rows[4]["primary_mapped"], rows[4]["supplementary"]) == (
        "254",
        "240",
        "14",
    )

    def refused(words: str, **changes) -> bool:
        lines, runs = mapped_line(tmp_path, **changes)
        done = reads_in(tmp_path, lines, runs)
        written = (tmp_path / "reads_in.tsv").exists()
        return done.returncode != 0 and words in done.stderr and not written

    # a run that was cut off: fewer mates than the preflight counted
    short = {"read1": 99, "read2": 99, "primary": 198, "paired in sequencing": 198}
    assert refused("The run was not mapped whole", **{"RB.genome.all.flagstat.json": short})
    assert refused("not mapped whole", **{"RA.transcripts.all.flagstat.json": {"read2": 99}})
    assert refused("not of a pair", **{"RA.genome.all.flagstat.json": {"paired in sequencing": 0}})
    # The file of the line without its second run: nothing of RB is in it
    assert refused(
        "are not the mapped records of the run",
        **{
            "genome.RB.flagstat.json": in_the_file(0, 0),
            "genome.flagstat.json": in_the_file(80, 70),
        },
    )
    # A record of the file that is of none of the runs: without a read group, or with
    # another. The runs are there whole, and the file has one record more
    assert refused(
        "A record is of none of the runs",
        **{"transcripts.flagstat.json": in_the_file(131, 110, 14)},
    )
    # a record in a file of mapped records that is not mapped
    assert refused("mapped is 239 and not 240", **{"genome.flagstat.json": {"mapped": 239}})
    assert refused(
        "are not the mapped records of the run", **{"genome.RA.flagstat.json": {"mapped": 149}}
    )
    # a missing count, a count that failed a check, and a file that is no flagstat
    for name in ("RB.genome.all.flagstat.json", "genome.RB.flagstat.json", "genome.flagstat.json"):
        lines, runs = mapped_line(tmp_path)
        (tmp_path / "bam" / name).unlink()
        done = reads_in(tmp_path, lines, runs)
        assert done.returncode != 0 and f"{name} is missing" in done.stderr
        (tmp_path / "bam" / name).write_text("{}")
        done = reads_in(tmp_path, lines, runs)
        assert done.returncode != 0 and "not the output of samtools flagstat" in done.stderr
    lines, runs = mapped_line(tmp_path)
    path = tmp_path / "bam/RA.genome.all.flagstat.json"
    path.write_text(path.read_text().replace('{"total": 0}', '{"total": 2}'))
    done = reads_in(tmp_path, lines, runs)
    assert done.returncode != 0 and "failed a check of quality" in done.stderr
    # a run that the runs table gives to another line, or does not use
    lines, runs = mapped_line(tmp_path)
    runs.write_text(runs.read_text().replace("9\tRB\t60\t60\tyes", "8\tRB\t60\t60\tyes"))
    done = reads_in(tmp_path, lines, runs)
    assert done.returncode != 0 and "RB is not a run of line 9 that is used" in done.stderr
    lines, runs = mapped_line(tmp_path)
    assert reads_in(tmp_path, lines, runs, line="7").returncode != 0


def small_line(folder: Path, there: dict[str, dict], whole: dict) -> subprocess.CompletedProcess:
    """The review agent's line of 13 December 2026: run RA with two pairs and run RB with
    three, each with three mapped primary records, and the file of the line as given."""
    bam = folder / "bam"
    bam.mkdir(exist_ok=True)
    lines, runs = folder / "lines.tsv", folder / "runs.tsv"
    lines.write_text("line\truns_used\tstate\n9\tRA;RB\tok\n")
    runs.write_text(
        "line\trun_accession\trecords_1\trecords_2\tused\n9\tRA\t2\t2\tyes\n9\tRB\t3\t3\tyes\n"
    )
    for target in ("transcripts", "genome"):
        flagstat(bam / f"RA.{target}.all.flagstat.json", counts(2, 2, 2, 1))
        flagstat(bam / f"RB.{target}.all.flagstat.json", counts(3, 3, 1, 2))
        for name in ("RA", "RB"):
            flagstat(bam / f"{target}.{name}.flagstat.json", there[name])
        flagstat(bam / f"{target}.flagstat.json", whole)
    return reads_in(folder, lines, runs)


def test_totals_that_agree_do_not_stand_in_for_the_runs(tmp_path):
    """The file of a line is counted by run. Six mapped records in all can be the two
    runs, or one run twice, or first mates that never went in."""
    done = small_line(
        tmp_path, {"RA": in_the_file(2, 1), "RB": in_the_file(1, 2)}, in_the_file(3, 3)
    )
    assert done.returncode == 0, done.stderr
    # six mapped first mates and no second mate, where five first mates went in
    done = small_line(
        tmp_path, {"RA": in_the_file(3, 0), "RB": in_the_file(3, 0)}, in_the_file(6, 0)
    )
    assert done.returncode != 0 and "with 3 first and 0 second mates of 2 and 2" in done.stderr
    # The whole file must have what its runs have together, count for count: three first
    # and three second mates in the groups, and six and none in a count of the whole
    # file that is of another file (review agent, 13 December 2026)
    done = small_line(
        tmp_path, {"RA": in_the_file(2, 1), "RB": in_the_file(1, 2)}, in_the_file(6, 0)
    )
    assert done.returncode != 0 and "read1 is 6 and not 3, read2 is 0 and not 3" in done.stderr
    assert not (tmp_path / "reads_in.tsv").exists()
    # run RB twice in the place of run RA, which has as many mapped records
    done = small_line(
        tmp_path, {"RA": in_the_file(0, 0), "RB": in_the_file(2, 4)}, in_the_file(2, 4)
    )
    assert done.returncode != 0 and "the records of RA in the file of line 9" in done.stderr
    assert not (tmp_path / "reads_in.tsv").exists()


def one_run(folder: Path, in_the_group: dict, whole: dict) -> subprocess.CompletedProcess:
    """A line with one run of two pairs, of which three mates are mapped."""
    bam = folder / "bam"
    bam.mkdir(exist_ok=True)
    lines, runs = folder / "lines.tsv", folder / "runs.tsv"
    lines.write_text("line\truns_used\tstate\n9\tRA\tok\n")
    runs.write_text("line\trun_accession\trecords_1\trecords_2\tused\n9\tRA\t2\t2\tyes\n")
    for target in ("transcripts", "genome"):
        flagstat(bam / f"RA.{target}.all.flagstat.json", counts(2, 2, 2, 1))
        flagstat(bam / f"{target}.RA.flagstat.json", in_the_group)
        flagstat(bam / f"{target}.flagstat.json", whole)
    return reads_in(folder, lines, runs)


def test_on_a_line_with_one_run_a_record_without_its_tag_is_found(tmp_path):
    """Seven of the nine lines have one run. Three records in the group and in the whole
    file pass. With the tag of one record lost, the group has two, and the job ends."""
    done = one_run(tmp_path, in_the_file(2, 1), in_the_file(2, 1))
    assert done.returncode == 0, done.stderr
    done = one_run(tmp_path, in_the_file(2, 0), in_the_file(2, 1))
    assert done.returncode != 0 and "the records of RA in the file of line 9" in done.stderr
    assert "total is 2 and not 3" in done.stderr and not (tmp_path / "reads_in.tsv").exists()


def sam_of_two_pairs(untagged: int | None = None) -> str:
    """Two pairs of the run RA, all four mates mapped. One record can lose its tag."""
    lines = ["@HD\tVN:1.6\tSO:unsorted", "@SQ\tSN:c\tLN:1000", "@RG\tID:RA\tSM:9\tPL:ILLUMINA"]
    lines.append("@PG\tID:bwa\tPN:bwa")
    for number, (name, flag) in enumerate((("p1", 65), ("p1", 129), ("p2", 65), ("p2", 129))):
        tag = "" if number == untagged else "\tRG:Z:RA"
        place = 10 + 50 * number
        bases = f"{'A' * 20}\t{'I' * 20}"
        lines.append(f"{name}\t{flag}\tc\t{place}\t60\t20M\t=\t{place}\t0\t{bases}{tag}")
    return "\n".join(lines) + "\n"


def test_step_d_ends_on_a_record_without_a_read_group(tmp_path):
    """The second half of step D, as written and with the real tool, on a line with one
    run: the files of the run put into the file of the line and counted by read group.
    ``samtools view -r`` passes a record that has no tag, so with it a record that lost
    its tag went unseen. ``-d`` does not pass it, and the step ends."""
    needs_the_tools()
    block = blocks()["D"]
    middle = "for TARGET in transcripts genome; do\n"
    assert block.count(middle) == 1 and block.startswith("RUNS=$(awk")
    text = "set -euo pipefail\nLINE=9\nTHREADS=1\n" + f"S={FOLDER}\nREP8=tables\n"
    text += block.splitlines()[0] + "\n" + middle + block.split(middle)[1]

    def step(work: Path, untagged: int | None) -> subprocess.CompletedProcess:
        (work / "bam/9").mkdir(parents=True)
        (work / "tables").mkdir()
        (work / "tables/preflight.lines.tsv").write_text("line\truns_used\tstate\n9\tRA\tok\n")
        (work / "tables/preflight.runs.tsv").write_text(
            "line\trun_accession\trecords_1\trecords_2\tused\n9\tRA\t2\t2\tyes\n"
        )
        for target in ("transcripts", "genome"):
            # what bwa mem wrote for the run, and its mapped records as a file
            counted = subprocess.run(
                ["samtools", "flagstat", "-O", "json", "-"],
                input=sam_of_two_pairs(),
                capture_output=True,
                text=True,
            )
            (work / f"bam/9/RA.{target}.all.flagstat.json").write_text(counted.stdout)
            made = subprocess.run(
                ["samtools", "view", "-b", "-o", str(work / f"bam/9/RA.{target}.bam"), "-"],
                input=sam_of_two_pairs(untagged if target == "genome" else None),
                capture_output=True,
                text=True,
            )
            assert made.returncode == 0, made.stderr
        return subprocess.run(["bash", "-c", text], cwd=work, capture_output=True, text=True)

    (tmp_path / "tagged").mkdir()
    done = step(tmp_path / "tagged", None)
    assert done.returncode == 0, done.stderr
    rows = read(tmp_path / "tagged/bam/9/reads_in.tsv")
    assert [row["records_in_the_file_of_the_line"] for row in rows] == ["4"] * 4
    # the third record of the genome file has no tag
    (tmp_path / "untagged").mkdir()
    done = step(tmp_path / "untagged", 2)
    assert done.returncode != 0
    assert "genome.RA.flagstat.json: the records of RA in the file of line 9" in done.stderr
    assert "total is 3 and not 4" in done.stderr
    assert not (tmp_path / "untagged/bam/9/reads_in.tsv").exists()
    # what the other filter would have counted: the record without a tag as one of RA
    passed = subprocess.run(
        ["samtools", "view", "-c", "-r", "RA", str(tmp_path / "untagged/bam/9/genome.bam")],
        capture_output=True,
        text=True,
    )
    assert passed.stdout.strip() == "4"


def test_a_run_without_a_mapped_record_is_no_error(tmp_path):
    bam = tmp_path / "bam"
    bam.mkdir()
    lines, runs = tmp_path / "lines.tsv", tmp_path / "runs.tsv"
    lines.write_text("line\truns_used\tstate\n9\tRA;RB\tok\n")
    runs.write_text(
        "line\trun_accession\trecords_1\trecords_2\tused\n9\tRA\t2\t2\tyes\n9\tRB\t3\t3\tyes\n"
    )
    for target in ("transcripts", "genome"):
        flagstat(bam / f"RA.{target}.all.flagstat.json", counts(2, 2, 0, 0))
        flagstat(bam / f"RB.{target}.all.flagstat.json", counts(3, 3, 3, 2))
        flagstat(bam / f"{target}.RA.flagstat.json", in_the_file(0, 0))
        flagstat(bam / f"{target}.RB.flagstat.json", in_the_file(3, 2))
        flagstat(bam / f"{target}.flagstat.json", in_the_file(3, 2))
    done = reads_in(tmp_path, lines, runs)
    assert done.returncode == 0, done.stderr
    rows = read(tmp_path / "reads_in.tsv")
    assert [row["records_in_the_file_of_the_line"] for row in rows[:2]] == ["0", "0"]


def fastq(path: Path, names: list[str], length: int) -> None:
    with gzip.open(path, "wt") as handle:
        for name in names:
            handle.write(f"@{name}\n{'A' * length}\n+\n{'I' * length}\n")


def test_the_reads_of_the_rehearsal_as_two_runs(tmp_path):
    names = [f"read{number}" for number in range(7)]
    fastq(tmp_path / "a_1.fastq.gz", [f"{name}/1" for name in names], 75)
    fastq(tmp_path / "a_2.fastq.gz", [f"{name}/2" for name in names], 73)
    arguments = ("--r1", tmp_path / "a_1.fastq.gz", "--r2", tmp_path / "a_2.fastq.gz")
    done = run("rehearsal_reads.py", *arguments, "--pairs", 5, "--out", tmp_path / "out")
    assert done.returncode == 0, done.stderr
    (line,) = read(tmp_path / "out/tables/preflight.lines.tsv")
    assert (line["line"], line["runs_used"], line["state"]) == (
        "rehearsal",
        "REHEARSALA;REHEARSALB",
        "ok",
    )
    assert (line["pairs"], line["bases"], line["mate_lengths"]) == ("5", str(5 * 148), "73;75")
    runs = read(tmp_path / "out/tables/preflight.runs.tsv")
    assert [
        (row["run_accession"], row["records_1"], row["records_2"], row["used"]) for row in runs
    ] == [
        ("REHEARSALA", "2", "2", "yes"),
        ("REHEARSALB", "3", "3", "yes"),
    ]
    assert (runs[1]["lengths_1"], runs[1]["lengths_2"]) == ("75:3", "73:3")
    # the first two pairs and the next three, each mate in its file
    with gzip.open(tmp_path / "out/fastq/REHEARSALB_2.fastq.gz", "rt") as handle:
        assert handle.read().splitlines()[::4] == ["@read2/2", "@read3/2", "@read4/2"]
    # more pairs than there are, and mates that are not of one pair
    done = run("rehearsal_reads.py", *arguments, "--pairs", 8, "--out", tmp_path / "more")
    assert done.returncode != 0 and "do not have 8 pairs" in done.stderr
    fastq(tmp_path / "b_2.fastq.gz", [f"{name}/2" for name in reversed(names)], 73)
    done = run(
        "rehearsal_reads.py", "--r1", tmp_path / "a_1.fastq.gz", "--r2", tmp_path / "b_2.fastq.gz",
        "--pairs", 4, "--out", tmp_path / "other",
    )  # fmt: skip
    assert done.returncode != 0 and "are not of one pair" in done.stderr


# ---- the steps, as written, on a simulated sample


def once(text: str, old: str, new: str) -> str:
    assert text.count(old) == 1, old
    return text.replace(old, new)


def needs_the_tools() -> None:
    """The first block of every job asks the tools what they are, so a test that runs it
    needs them, and is skipped without them."""
    missing = stage.missing_tools()
    if missing:
        message = f"needs {' and '.join(missing)} on the PATH"
        if os.environ.get("RETRODETECTOR_REQUIRE_ALIGNERS"):
            pytest.fail(f"RETRODETECTOR_REQUIRE_ALIGNERS is set, and this {message}")
        pytest.skip(message)


def start_for_a_test(start: str) -> str:
    """The first block of every job, without what a test machine cannot meet: a clean
    checkout at the commit of the run, and the versions of the tools of run 010. What
    the tools say of themselves is still written."""
    for line in (
        'test "$(git -C $C rev-parse HEAD)" = "$RUN_COMMIT"\n',
        'test -z "$(git -C $C status --porcelain --untracked-files=no)"\n',
        'test "$(sed -n 1p provenance/versions/$JOB.txt)" = "samtools 1.16.1"\n',
        'test "$(sed -n 2p provenance/versions/$JOB.txt)" = "Using htslib 1.21"\n',
        "grep -q '^Version: 0.7.17-r1188$' provenance/versions/$JOB.txt\n",
    ):
        start = once(start, line, "")
    return start


def test_the_score_is_refused_before_a_line_is_there(tmp_path):
    """Step J as written, with the real events and lines and no table of a line: the pins
    of the two tables pass, and the first line that is missing ends it without a score."""
    needs_the_tools()
    work = tmp_path / "empty"
    (work / "provenance").mkdir(parents=True)
    (work / "provenance/revision.txt").write_text("0" * 40 + "\n")
    found = blocks()
    text = f"C={REPO}\nJOB=score\nRUN_COMMIT={'0' * 40}\n"
    text += start_for_a_test(found["start"]) + found["J"]
    done = subprocess.run(["bash", "-c", text], cwd=work, capture_output=True, text=True)
    assert done.returncode != 0
    assert "genome/303/303.genome_intron_support.tsv is missing" in done.stderr
    assert not (work / "score").exists() and not list(work.glob(".score.*"))
    assert (work / "provenance/versions/score.txt").exists()
    # another commit than the one that step A wrote down ends the job before the script
    text = text.replace(f"RUN_COMMIT={'0' * 40}", f"RUN_COMMIT={'1' * 40}")
    done = subprocess.run(["bash", "-c", text], cwd=work, capture_output=True, text=True)
    assert done.returncode != 0 and "is missing" not in done.stderr


@pytest.fixture(scope="module")
def rehearsal(tmp_path_factory):
    """Steps A to I of the specification, as written, with a simulated sample in the
    place of the reads of ISO1, of the three reference files, and of the 24 files."""
    needs_the_tools()
    root = tmp_path_factory.mktemp("spec019")
    scenario = Scenario(seed=11, long_depth=0, short_read_length=76)
    write_simulation(scenario, root / "sim")
    prepare_annotation(root / "sim/reference.fa", root / "sim/annotation.gtf", root / "ref")
    iso1 = root / "iso1"
    iso1.mkdir()
    for mate in (1, 2):
        shutil.copy(
            root / f"sim/reads.short_R{mate}.fastq.gz", iso1 / f"SRR10728584_{mate}.fastq.gz"
        )
    with gzip.open(iso1 / "SRR10728584_1.fastq.gz", "rt") as handle:
        pairs = sum(1 for _ in handle) // 4
    downloads = root / "downloads.sha256"
    downloads.write_text(
        "".join(
            f"{sha256(iso1 / name)}  {name}\n"
            for name in sorted(path.name for path in iso1.iterdir())
        )
        + f"{'0' * 64}  ncbi_dmel.genome.fna.gz\n"
    )
    # in the place of run report 008: a lines table and a manifest of four files
    report = root / "report8"
    reads = root / "reads"
    report.mkdir()
    reads.mkdir()
    (report / "preflight.lines.tsv").write_text("line\truns_used\tstate\n")
    manifest = "path\tbytes\tmd5\tsha256\n"
    for number in range(4):
        (reads / f"R{number}.fastq.gz").write_text(f"{number}\n")
        digest = sha256(reads / f"R{number}.fastq.gz")
        manifest += f"/scratch/elsewhere/R{number}.fastq.gz\t2\t.\t{digest}\n"
    (report / "left-on-cluster.tsv").write_text(manifest)
    files = {
        "TX": root / "ref/annotation/annotation.multiexon.fa",
        "J": root / "ref/annotation/annotation.junctions.tsv",
        "GENOME": root / "sim/reference.fa",
    }
    found = blocks()
    start = start_for_a_test(found["start"])
    start = once(start, "REP8=$C/docs/dev/run-reports/008\n", f"REP8={report}\n")
    for name, path in (*files.items(), ("LINES", report / "preflight.lines.tsv")):
        start = re.sub(
            rf"^{name}_SUM=[0-9a-f]{{64}}$", f"{name}_SUM={sha256(path)}", start, flags=re.M
        )
    first = found["A"]
    # The freeze of run 019 held at the commit of the run (tests/test_tan_2016_freeze.py)
    # and has done its work. The working tree of today is no longer held to it, so the
    # simulated run leaves the check of the signing out.
    first = once(
        first, "python $T/freeze_files.py --signed 2> provenance/freeze-files.check.txt\n", ""
    )
    first = once(first, "-eq 24\n", "-eq 4\n")
    third = found["C"]
    third = once(
        third, "$C/docs/dev/run-reports/001/provenance/inputs/downloads.sha256", str(downloads)
    )
    third = once(third, "--pairs 2000000", f"--pairs {pairs}")
    settings = {"C": REPO, **files, "READS": reads, "ISO1": iso1, "THREADS": 2}
    # what the summaries will name: the commit of the checkout, with its changes
    settings |= {"JOB": "rehearsal", "RUN_COMMIT": code_revision()}
    text = "".join(f"{name}={value}\n" for name, value in settings.items())
    text += start + first + found["B"] + third
    text += "".join(found[step] for step in OF_A_LINE) + found["I"]
    work = root / "work"
    work.mkdir()
    done = subprocess.run(["bash", "-c", text], cwd=work, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr[-4000:]
    return work, pairs


def test_the_steps_of_a_line_on_a_simulated_sample(rehearsal):
    work, pairs = rehearsal
    # step A wrote its checks, and every one passed
    assert (work / "provenance/inputs.check.txt").read_text().count(": OK\n") == 5
    assert (work / "provenance/reads.check.txt").read_text().count(": OK\n") == 4
    assert not (work / "provenance/freeze-files.check.txt").exists()
    assert (work / "provenance/revision.txt").read_text().strip() == code_revision()
    assert "samtools" in (work / "provenance/versions/rehearsal.txt").read_text()
    # step D: both runs mapped whole, and one file of the line with both read groups,
    # counted run by run
    rows = read(work / "bam/rehearsal/reads_in.tsv")
    assert [row["run"] for row in rows] == ["REHEARSALA"] * 2 + ["REHEARSALB"] * 2 + ["all"] * 2
    for row in rows[:4]:
        assert row["records_in_the_file_of_the_line"] == row["mapped_records"] != "0"
        there = int(row["mapped_first_mates_there"]) + int(row["mapped_second_mates_there"])
        assert there == int(row["primary_mapped"])
    for target in ("transcripts", "genome"):
        of_runs = [int(row["mapped_records"]) for row in rows[:4] if row["target"] == target]
        (whole,) = [row for row in rows[4:] if row["target"] == target]
        assert int(whole["records"]) == sum(of_runs)
    assert [row["reads_1"] for row in rows[:4]] == [str(pairs // 2)] * 2 + [
        str(pairs - pairs // 2)
    ] * 2
    header = subprocess.run(
        ["samtools", "view", "-H", str(work / "bam/rehearsal/transcripts.bam")],
        capture_output=True,
        text=True,
    ).stdout
    groups = [line for line in header.splitlines() if line.startswith("@RG")]
    assert groups == [
        "@RG\tID:REHEARSALA\tSM:rehearsal\tPL:ILLUMINA",
        "@RG\tID:REHEARSALB\tSM:rehearsal\tPL:ILLUMINA",
    ]
    assert not list((work / "bam/rehearsal").glob("*.fifo"))
    # steps E and F: both stages for the sample of the line, with reads of both runs
    summary = json.loads(
        (work / "genome/rehearsal/rehearsal.genome_evidence.summary.json").read_text()
    )
    assert (summary["sample"], summary["evidence_sample"], summary["probe"]) == (
        "rehearsal",
    ) * 2 + (10,)
    assert sorted(summary["reads_by_read_group"]) == ["REHEARSALA", "REHEARSALB"]
    assert summary["reference_check"] == "contigs_and_lengths_in_the_header"
    # step G: the two steps at the junction name what they read and wrote
    records = json.loads((work / "junction/rehearsal/rehearsal.records.summary.json").read_text())
    compared = json.loads((work / "junction/rehearsal/rehearsal.aligned.summary.json").read_text())
    assert records["evidence_table_sha256"] == summary["evidence_table_sha256"]
    assert records["records_table_sha256"] == compared["records_table_sha256"]
    assert records["records_table_sha256"] == sha256(
        work / "junction/rehearsal/rehearsal.records.tsv"
    )
    assert compared["rows_table_sha256"] == summary["rows_table_sha256"]
    assert compared["intron_support_table_sha256"] == summary["intron_support_table_sha256"]
    assert compared["introns_table_sha256"] == sha256(
        work / "junction/rehearsal/rehearsal.aligned.introns.tsv"
    )
    assert records["code_revision"] == compared["code_revision"] == summary["code_revision"]
    # step H wrote the shared support of every intron of the table, and names its tables
    shared = read(work / "compare/rehearsal/rehearsal.between_genes.introns.tsv")
    assert len(shared) == summary["introns_with_support_before"] > 0
    between = json.loads(
        (work / "compare/rehearsal/rehearsal.between_genes.summary.json").read_text()
    )
    distances = json.loads(
        (work / "compare/rehearsal/rehearsal.distances.summary.json").read_text()
    )
    assert between["distances_table_sha256"] == distances["distances_table_sha256"]
    assert between["distances_table_sha256"] == sha256(
        work / "compare/rehearsal/rehearsal.distances.tsv"
    )
    assert between["rows_table_sha256"] == summary["rows_table_sha256"]
    assert between["code_revision"] == distances["code_revision"] == summary["code_revision"]
    # step I: the scoring script reads the line, with the copies of the simulation called
    check = json.loads((work / "rehearsal/check.json").read_text())
    assert check["the_scoring_script_reads_the_line"] is True
    assert check["primary_condition"] == "aligned_5_and_boundary_aligned"
    assert check["introns_in_the_table"] == len(shared)
    reaching = check["introns_reaching"]
    assert reaching["as_now"]["10"] >= reaching["aligned_5_and_boundary_aligned"]["10"] > 0
    assert reaching["aligned_5_and_boundary_aligned"]["10"] >= reaching["gapless_5"]["10"] > 0
    assert len(check["sha256_of_what_was_read"]) == 8
    assert check["introns_with_a_molecule_at_another_gene"] >= 0


def test_a_table_of_another_run_ends_the_check_of_the_rehearsal(rehearsal, tmp_path):
    """What step I is for: the scoring script refuses the line when a table is not the
    one of its run."""
    work, _ = rehearsal
    for name in ("genome", "junction", "compare", "rehearsal"):
        shutil.copytree(work / name, tmp_path / name)
    lines = tmp_path / "rehearsal/tables/preflight.lines.tsv"
    summary = json.loads(
        (tmp_path / "genome/rehearsal/rehearsal.genome_evidence.summary.json").read_text()
    )

    def check(
        revision: str = summary["code_revision"], junctions: str = summary["junction_table_sha256"]
    ):
        return run(
            "rehearsal_check.py", "--lines", lines, "--support", tmp_path / "genome",
            "--conditions", tmp_path / "junction", "--shared", tmp_path / "compare",
            "--junctions-sha256", junctions,
            "--revision", revision, "--out", tmp_path / "check.json",
        )  # fmt: skip

    assert check().returncode == 0
    done = check(revision="0" * 40)
    assert done.returncode != 0 and "and not '0000" in done.stderr
    done = check(junctions="0" * 64)
    assert done.returncode != 0 and "the junction table of the rehearsal" in done.stderr
    # a table of conditions with one count changed
    path = tmp_path / "junction/rehearsal/rehearsal.aligned.introns.tsv"
    whole = path.read_text()
    rows = whole.splitlines()
    path.write_text("\n".join([rows[0], *rows[2:], rows[1]]) + "\n")
    done = check()
    assert done.returncode != 0 and "says that it wrote a table with" in done.stderr
    path.write_text(whole)
    # a table of shared support that kept its header and lost its rows
    between = tmp_path / "compare/rehearsal/rehearsal.between_genes.introns.tsv"
    kept = between.read_text()
    between.write_text(kept.splitlines()[0] + "\n")
    done = check()
    assert done.returncode != 0 and "says that it wrote a table with" in done.stderr
    between.write_text(kept)
    # the second run of the line is not in the lines table: its reads are of no run
    lines.write_text(lines.read_text().replace("REHEARSALA;REHEARSALB", "REHEARSALA"))
    done = check()
    assert done.returncode != 0 and "read group(s) ['REHEARSALB']" in done.stderr
