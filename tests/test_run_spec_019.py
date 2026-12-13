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
    # every pin of the freeze record is given to the scoring script
    for pin in ("--events-sha256", "--lines-sha256", "--junctions-sha256", "--revision"):
        assert pin in found["J"], pin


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
    # step A ends the job on a draft of the freeze record, before anything is read
    assert "grep '^\\*\\*Status: frozen on ' $T/freeze-record.md" in found["A"]
    assert found["A"].index("Status: frozen") < found["A"].index("sha256sum")
    # the reads of the nine lines are named in the mapping step and nowhere before it
    for step in ("start", "B", "C"):
        assert "$READS" not in found[step].replace("READS=rehearsal/fastq", ""), step
    # the rehearsal reads development data, and points the steps at its own tables
    assert "SRR10728584" in found["C"] and "SRR0" not in found["C"] and "SRR8" not in found["C"]
    assert (
        found["C"].rstrip().endswith("LINE=rehearsal\nREADS=rehearsal/fastq\nREP8=rehearsal/tables")
    )
    # the score is made once
    assert "mkdir score\n" in found["J"]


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


def flagstat(path: Path, first: int, second: int, mapped: int, more: int = 0) -> None:
    """What ``samtools flagstat -O json`` writes, with ``more`` supplementary records."""
    passed = {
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
    path.write_text(json.dumps({"QC-passed reads": passed, "QC-failed reads": {"total": 0}}))


def mapped_line(folder: Path, **changes) -> tuple[Path, Path]:
    """A line of two runs, mapped whole: the two tables and the flagstat files."""
    bam = folder / "bam"
    bam.mkdir(exist_ok=True)
    lines, runs = folder / "lines.tsv", folder / "runs.tsv"
    lines.write_text("line\truns_used\tstate\n9\tRA;RB\tok\n8\tRC\tok\n")
    runs.write_text(
        "line\trun_accession\trecords_1\trecords_2\tused\n"
        "9\tRA\t100\t100\tyes\n9\tRB\t60\t60\tyes\n8\tRC\t5\t5\tyes\n"
    )
    for target, more in (("transcripts", 7), ("genome", 0)):
        flagstat(bam / f"RA.{target}.all.flagstat.json", 100, 100, 150, more)
        flagstat(bam / f"RB.{target}.all.flagstat.json", 60, 60, 90, more)
        # the file of the line has the mapped records of both runs and no other
        together = {"total": 240 + 2 * more, "primary": 240, "secondary": 0}
        together |= {"supplementary": 2 * more, "mapped": 240 + 2 * more, "primary mapped": 240}
        together |= {"paired in sequencing": 240, "read1": 120, "read2": 120}
        (bam / f"{target}.flagstat.json").write_text(
            json.dumps({"QC-passed reads": together, "QC-failed reads": {"total": 0}})
        )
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
    assert (rows[0]["reads_1"], rows[0]["records"], rows[0]["mapped_records"]) == (
        "100",
        "207",
        "157",
    )
    assert (rows[4]["records"], rows[4]["primary_mapped"], rows[4]["supplementary"]) == (
        "254",
        "240",
        "14",
    )

    def refused(words: str, **changes) -> bool:
        lines, runs = mapped_line(tmp_path, **changes)
        done = reads_in(tmp_path, lines, runs)
        return (
            done.returncode != 0
            and words in done.stderr
            and not (tmp_path / "reads_in.tsv").exists()
        )

    # a run that was cut off: fewer mates than the preflight counted
    short = {"read1": 99, "read2": 99, "primary": 198, "paired in sequencing": 198}
    assert refused("The run was not mapped whole", **{"RB.genome.all.flagstat.json": short})
    assert refused("not mapped whole", **{"RA.transcripts.all.flagstat.json": {"read2": 99}})
    assert refused("not of a pair", **{"RA.genome.all.flagstat.json": {"paired in sequencing": 0}})
    # the file of the line without its second run, or with a run twice
    for total in (150, 330):
        changed = {"total": total, "mapped": total, "primary mapped": total}
        assert refused("each once", **{"genome.flagstat.json": changed}), total
    # a record that is not mapped in a file of mapped records
    assert refused("each once", **{"transcripts.flagstat.json": {"mapped": 253}})
    # a missing count, a count that failed a check, and a file that is no flagstat
    lines, runs = mapped_line(tmp_path)
    (tmp_path / "bam/RB.genome.all.flagstat.json").unlink()
    done = reads_in(tmp_path, lines, runs)
    assert done.returncode != 0 and "RB.genome.all.flagstat.json is missing" in done.stderr
    (tmp_path / "bam/RB.genome.all.flagstat.json").write_text("{}")
    done = reads_in(tmp_path, lines, runs)
    assert done.returncode != 0 and "not the output of samtools flagstat" in done.stderr
    lines, runs = mapped_line(tmp_path)
    path = tmp_path / "bam/RA.genome.all.flagstat.json"
    path.write_text(
        path.read_text().replace(
            '"QC-failed reads": {"total": 0}', '"QC-failed reads": {"total": 2}'
        )
    )
    done = reads_in(tmp_path, lines, runs)
    assert done.returncode != 0 and "failed a check of quality" in done.stderr
    # a run that the runs table gives to another line, or does not use
    lines, runs = mapped_line(tmp_path)
    runs.write_text(runs.read_text().replace("9\tRB\t60\t60\tyes", "8\tRB\t60\t60\tyes"))
    done = reads_in(tmp_path, lines, runs)
    assert done.returncode != 0 and "RB is not a run of line 9 that is used" in done.stderr
    lines, runs = mapped_line(tmp_path)
    assert reads_in(tmp_path, lines, runs, line="7").returncode != 0


SHARED = ("gene_id", "contig", "intron_start", "intron_end", "junction_informative", "molecules")
SHARED += ("supporting", "called", "at_another_gene", "meets_on_here_best_by_edit", "other_genes")


def test_the_shared_support_of_the_candidate_introns(tmp_path):
    events = {row["event"]: row for row in read(TRUTH / "assay_events.tsv")}
    lines = [row["line"] for row in read(REPORT_8 / "preflight.lines.tsv")]
    states = tmp_path / "lines.tsv"
    # line 306, of T07, has no usable run here
    states.write_text(
        "line\tstate\n"
        + "".join(f"{line}\t{'no_usable_run' if line == '306' else 'ok'}\n" for line in lines)
    )
    second = events["T02"]
    contig, place = second["eligible_introns"].split(";")[1].split(":")
    start, end = place.split("-")
    for line in lines:
        if line == "306":
            continue
        path = tmp_path / "compare" / line / f"{line}.between_genes.introns.tsv"
        path.parent.mkdir(parents=True)
        rows = [("Dmel_other", contig, start, end, "yes", 30, 30, "yes", 4, "yes", "Dmel_x:4")]
        if line == second["line"]:
            # the second eligible intron of T02, and the same place under another gene
            rows.append(
                (second["gene_ids"], contig, start, end, "yes", 12, 11, "yes", 3, "no", "Dmel_y:3")
            )
        path.write_text(
            "\t".join(SHARED) + "\n" + "".join("\t".join(map(str, row)) + "\n" for row in rows)
        )
    out = tmp_path / "shared.tsv"
    arguments = ("--events", TRUTH / "assay_events.tsv", "--lines", states)
    arguments += ("--shared", tmp_path / "compare", "--out", out)
    done = run("shared_at_candidates.py", *arguments)
    assert done.returncode == 0, done.stderr
    rows = read(out)
    # every candidate intron of every event once: eleven
    assert len(rows) == 11 and "11 candidate introns" in done.stderr
    assert {row["counts_are_of"] for row in rows} == {"as_now"}
    there = [row for row in rows if row["in_the_table"] == "yes"]
    assert [(row["event"], row["supporting"], row["other_genes"]) for row in there] == [
        ("T02", "11", "Dmel_y:3")
    ]
    assert (there[0]["eligible"], there[0]["meets_on_here_best_by_edit"]) == ("yes", "no")
    # a candidate without a row has zero in every count, no in every answer, and no gene
    first = next(row for row in rows if row["event"] == "T02" and row["in_the_table"] == "no")
    assert (first["supporting"], first["called"], first["other_genes"]) == ("0", "no", ".")
    assert (first["at_another_gene"], first["meets_on_here_best_by_edit"]) == ("0", "no")
    # a line without a usable run has nothing to say
    (seventh,) = [row for row in rows if row["event"] == "T07"]
    assert (seventh["in_the_table"], seventh["supporting"], seventh["called"]) == (".", ".", ".")
    # a table of a usable line that is missing, and an intron twice
    path = tmp_path / "compare" / second["line"] / f"{second['line']}.between_genes.introns.tsv"
    whole = path.read_text()
    path.write_text(whole + whole.splitlines()[-1] + "\n")
    done = run("shared_at_candidates.py", *arguments)
    assert done.returncode != 0 and "has two rows" in done.stderr
    path.unlink()
    done = run("shared_at_candidates.py", *arguments)
    assert done.returncode != 0 and "is missing, and line" in done.stderr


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


def step_j_in_an_empty_folder(tmp_path: Path) -> subprocess.CompletedProcess:
    work = tmp_path / "empty"
    (work / "provenance").mkdir(parents=True)
    revision = subprocess.run(
        ["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True
    ).stdout
    (work / "provenance/revision.txt").write_text(revision)
    found = blocks()
    text = f"C={REPO}\n" + found["start"] + found["J"]
    return subprocess.run(["bash", "-c", text], cwd=work, capture_output=True, text=True)


def test_the_score_is_refused_before_a_line_is_there(tmp_path):
    """Step J as written, with the real events and lines and no table of a line: the pins
    of the two tables pass, and the first line that is missing ends it without a score."""
    done = step_j_in_an_empty_folder(tmp_path)
    assert done.returncode != 0
    assert "genome/303/303.genome_intron_support.tsv is missing" in done.stderr
    assert not list((tmp_path / "empty/score").iterdir())
    # and a second time the folder of the score is in the way
    again = subprocess.run(
        ["bash", "-c", f"C={REPO}\n" + blocks()["start"] + blocks()["J"]],
        cwd=tmp_path / "empty",
        capture_output=True,
        text=True,
    )
    assert again.returncode != 0 and "File exists" in again.stderr


def once(text: str, old: str, new: str) -> str:
    assert text.count(old) == 1, old
    return text.replace(old, new)


@pytest.fixture(scope="module")
def rehearsal(tmp_path_factory):
    """Steps A to I of the specification, as written, with a simulated sample in the
    place of the reads of ISO1, of the three reference files, and of the 24 files."""
    missing = stage.missing_tools()
    if missing:
        message = f"needs {' and '.join(missing)} on the PATH"
        if os.environ.get("RETRODETECTOR_REQUIRE_ALIGNERS"):
            pytest.fail(f"RETRODETECTOR_REQUIRE_ALIGNERS is set, and this {message}")
        pytest.skip(message)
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
    start = found["start"]
    start = once(start, "REP8=$C/docs/dev/run-reports/008\n", f"REP8={report}\n")
    for name, path in (*files.items(), ("LINES", report / "preflight.lines.tsv")):
        start = re.sub(
            rf"^{name}_SUM=[0-9a-f]{{64}}$", f"{name}_SUM={sha256(path)}", start, flags=re.M
        )
    first = found["A"]
    # a checkout in which a file is being written is not clean, and the record is a draft
    first = once(first, 'test -z "$(git -C $C status --porcelain --untracked-files=no)"\n', "")
    first = once(
        first,
        "git -C $C rev-parse HEAD > provenance/revision.txt\n",
        "echo $REVISION > provenance/revision.txt\n",
    )
    first = once(
        first,
        "grep '^\\*\\*Status: frozen on ' $T/freeze-record.md > provenance/freeze-status.txt\n",
        "",
    )
    first = once(first, "-eq 24\n", "-eq 4\n")
    # the versions of the run are those of run 010, and a test machine can have others
    for tool in (
        'test "$(samtools --version | head -n 1)" = "samtools 1.16.1"\n',
        """test "$( (bwa 2>&1 || true) | grep '^Version')" = "Version: 0.7.17-r1188"\n""",
    ):
        first = once(first, tool, "")
    third = found["C"]
    third = once(
        third, "$C/docs/dev/run-reports/001/provenance/inputs/downloads.sha256", str(downloads)
    )
    third = once(third, "--pairs 2000000", f"--pairs {pairs}")
    settings = {"C": REPO, **files, "READS": reads, "ISO1": iso1, "THREADS": 2}
    settings["REVISION"] = code_revision()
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
    assert "as in the manifest" in (work / "provenance/freeze-files.check.txt").read_text()
    # step D: both runs mapped whole, and one file of the line with both read groups
    rows = read(work / "bam/rehearsal/reads_in.tsv")
    assert [row["run"] for row in rows] == ["REHEARSALA"] * 2 + ["REHEARSALB"] * 2 + ["all"] * 2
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
    # step H wrote the shared support of every intron of the table
    shared = read(work / "compare/rehearsal/rehearsal.between_genes.introns.tsv")
    assert len(shared) == summary["introns_with_support_before"] > 0
    # step I: the scoring script reads the line, with the copies of the simulation called
    check = json.loads((work / "rehearsal/check.json").read_text())
    assert check["the_scoring_script_reads_the_line"] is True
    assert check["primary_condition"] == "aligned_5_and_boundary_aligned"
    assert check["introns_in_the_table"] == len(shared)
    reaching = check["introns_reaching"]
    assert reaching["as_now"]["10"] >= reaching["aligned_5_and_boundary_aligned"]["10"] > 0
    assert reaching["aligned_5_and_boundary_aligned"]["10"] >= reaching["gapless_5"]["10"] > 0
    assert len(check["sha256_of_what_was_read"]) == 5


def test_a_table_of_another_run_ends_the_check_of_the_rehearsal(rehearsal, tmp_path):
    """What step I is for: the scoring script refuses the line when a table is not the
    one of its run."""
    work, _ = rehearsal
    for name in ("genome", "junction", "rehearsal"):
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
            "--conditions", tmp_path / "junction", "--junctions-sha256", junctions,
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
    # the second run of the line is not in the lines table: its reads are of no run
    lines.write_text(lines.read_text().replace("REHEARSALA;REHEARSALB", "REHEARSALA"))
    done = check()
    assert done.returncode != 0 and "read group(s) ['REHEARSALB']" in done.stderr
