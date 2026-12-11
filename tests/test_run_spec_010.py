"""Run specification 010: its script, what its markdown names, and its commands on a
simulated sample."""

import csv
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest
import short_read_stage as stage

from retrodetector.annotation import prepare_annotation
from retrodetector.simulate import Scenario, write_simulation

REPO = Path(__file__).resolve().parents[1]
FOLDER = REPO / "docs/dev/run-specs/010"
WITH_TAGS = FOLDER / "with_tags.py"
TAG_AUDIT = FOLDER / "tag_audit.py"
SPEC = REPO / "docs/dev/run-specs/010-the-short-read-stages-on-the-pairs-of-iso1.md"
BENCHMARKS = REPO / "docs/dev/benchmarks"

HEADER = "gene_id\tcontig\tintron_start\tintron_end\tmolecules\tsupporting_molecules\t"
HEADER += "meets_min_support\n"


def introns(path: Path, *rows: tuple) -> Path:
    path.write_text(HEADER + "".join("\t".join(map(str, row)) + "\n" for row in rows))
    return path


def with_tags(records: Path, tags: Path, out: Path) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(WITH_TAGS), "--records", records, "--with-tags", tags, "--out", out],
        capture_output=True,
        text=True,
    )


def read(path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_the_introns_with_and_without_the_places_of_tags(tmp_path):
    records = introns(
        tmp_path / "records.tsv",
        ("g1", "c", 100, 200, 12, 12, "yes"),
        ("g2", "c", 300, 400, 9, 9, "no"),
        ("g3", "c", 500, 600, 4, 3, "no"),
    )
    tags = introns(
        tmp_path / "tags.tsv",
        ("g1", "c", 100, 200, 12, 12, "yes"),
        ("g2", "c", 300, 400, 11, 10, "yes"),
        ("g3", "c", 500, 600, 5, 4, "no"),
        ("g4", "c", 700, 800, 15, 15, "yes"),
        ("g1", "c", 900, 950, 2, 2, "no"),
    )
    done = with_tags(records, tags, tmp_path / "out")
    assert done.returncode == 0, done.stderr
    change = {
        (row["gene_id"], row["intron_start"]): row["change"]
        for row in read(tmp_path / "out.introns.tsv")
    }
    assert change == {
        ("g1", "100"): "same",
        ("g2", "300"): "called_with_tags_only",
        ("g3", "500"): "more_molecules",
        ("g4", "700"): "new_with_tags",
        ("g1", "900"): "new_with_tags",
    }
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert summary["introns_by_change"] == {
        "same": 1,
        "more_molecules": 1,
        "called_with_tags_only": 1,
        "new_with_tags": 2,
    }
    assert (summary["introns_called_with_records"], summary["introns_called_with_tags"]) == (1, 3)
    assert summary["introns_called_with_tags_only"] == 2
    assert (summary["genes_called_with_records"], summary["genes_called_with_tags"]) == (1, 3)
    assert summary["genes_called_with_tags_only"] == 2


def test_an_added_record_cannot_take_a_molecule_away(tmp_path):
    records = introns(tmp_path / "records.tsv", ("g1", "c", 100, 200, 12, 12, "yes"))
    for row, message in (
        (("g1", "c", 100, 200, 12, 11, "yes"), "not of the same alignments"),
        (("g1", "c", 100, 200, 11, 11, "yes"), "not of the same alignments"),
        (("g1", "c", 100, 200, 12, 12, "no"), "not of the same alignments"),
        (("g9", "c", 100, 200, 12, 12, "yes"), "are not in"),
    ):
        done = with_tags(records, introns(tmp_path / "tags.tsv", row), tmp_path / "out")
        assert done.returncode != 0 and message in done.stderr
    twice = introns(tmp_path / "tags.tsv", *[("g1", "c", 100, 200, 12, 12, "yes")] * 2)
    done = with_tags(records, twice, tmp_path / "out")
    assert done.returncode != 0 and "is there twice" in done.stderr


# ---- the specification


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


def test_the_specification_names_what_exists():
    text = SPEC.read_text()
    for name in re.findall(r"\$S/(\w+\.py)", text):
        assert (FOLDER / name).exists(), name
    for name in re.findall(r"\$B/(\w+\.py)", text):
        assert (BENCHMARKS / name).exists(), name
    for path in re.findall(r"`(docs/dev/[^`\s]+)`", text):
        # the report of this run is what the run adds
        assert (REPO / path).exists() or path == "docs/dev/run-reports/010/", path
    known = "".join(
        path.read_text()
        for path in (
            WITH_TAGS,
            TAG_AUDIT,
            BENCHMARKS / "tag_places.py",
            BENCHMARKS / "between_genes.py",
            BENCHMARKS / "paralog_places.py",
            REPO / "src/retrodetector/cli.py",
        )
    )
    for option in set(re.findall(r"(--[a-z][a-z0-9-]+)", "".join(blocks().values()))):
        assert f'"{option}"' in known, option
    assert sorted(blocks()) == ["A", "B", "C", "D", "E", "F", "G", "H", "start"]
    # the three lists of the legacy workflow that step F names are in the report of run 001
    legacy = REPO / "docs/dev/run-reports/001/result-files/Summary/ncbi_dmel/ISO1/short"
    stem = "ncbi_dmel.ISO1.junctover10.insertthresh10.totalsupport10.1000.shortreads"
    for end in re.findall(r"=\$L(\.[\w.]+\.tsv)", text):
        assert (legacy / (stem + end)).exists(), end
    # the checksums of the two files that the rule for Tan et al. names
    readme = (REPO / "docs/dev/truth-sets/tan-2016/README.md").read_text()
    for checksum in re.findall(r"SHA-256 `([0-9a-f]{64})`", text):
        assert checksum in readme, checksum
    # the options of the workflow, as its rule has them
    rule = (REPO / "workflow/rules/map_reads.smk").read_text()
    assert "bwa mem -B 3 -D 0.0 -X 10.0 -h 1000 -t {threads}" in rule
    assert "bwa mem -B 3 -D 0.0 -X 10.0 -h 1000 -K 100000000 -t $THREADS" in text


def test_the_specification_keeps_off_the_held_out_reads_and_the_panel():
    text = SPEC.read_text()
    assert "touches none of them" in text and "SRP000694" not in text
    assert "run008" not in text and "run-specs/008" not in text
    assert "SRR10728584" in text
    assert "bai_panel_match" not in text
    assert "nobody opens `docs/dev/truth-sets/bai-panel-curation/`" in text


def run_steps(tmp_path: Path, steps: str, change=lambda text: text, before_c: str = "") -> Path:
    """Run the commands of the specification, as written, on a simulated sample.
    ``before_c`` is shell text that runs between step B and step C."""
    root = tmp_path / "sample"
    paralogs = (("nonref_hom_full", 0.95), ("nonref_het_full", 0.95), ("none", 0.95))
    scenario = Scenario(seed=11, long_depth=0, short_read_length=76, paralogs=paralogs)
    write_simulation(scenario, root / "sim")
    prepare_annotation(root / "sim/reference.fa", root / "sim/annotation.gtf", root / "ref")
    work = tmp_path / "work"
    work.mkdir()
    legacy = REPO / "docs/dev/run-reports/001/result-files/Summary/ncbi_dmel/ISO1/short"
    settings = {
        "C": REPO,
        "TX": root / "ref/annotation/annotation.multiexon.fa",
        "J": root / "ref/annotation/annotation.junctions.tsv",
        "GENOME": root / "sim/reference.fa",
        "R1": root / "sim/reads.short_R1.fastq.gz",
        "R2": root / "sim/reads.short_R2.fastq.gz",
        # the archived alignment of run 001 is of the same options: the new one stands in
        "OLD_TX_BAM": "bam/transcripts.bam",
        "LEGACY": legacy,
        "THREADS": 1,
    }
    found = blocks()
    text = "".join(f"{name}={value}\n" for name, value in settings.items())
    found["C"] = before_c + found["C"]
    text += change("".join(found[step] for step in ("start", *steps)))
    done = subprocess.run(["bash", "-c", text], cwd=work, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr[-3000:]
    return work


needs_aligners = pytest.mark.skipif(
    bool(stage.missing_tools()), reason="needs bwa and samtools on the PATH"
)


@needs_aligners
def test_the_commands_of_the_specification_run_on_a_simulated_sample(tmp_path):
    work = run_steps(tmp_path, "ABCDEF")
    # with the workflow's options every place of a read is a record
    audit = read(work / "tags/audit.tsv")
    assert [row["alignment"] for row in audit] == ["archive", "new"]
    for row in audit:
        assert row["same"] == "yes"
        assert row["records_with_XA"] == row["records_with_XA_counted_directly"] == "0"
        assert row["records_with_SA"] == row["records_with_SA_counted_directly"] != "0"
        assert (row["XA_places_added"], row["SA_places_without_a_record"]) == ("0", "0")
    # the archived alignment was grouped anew, and is the same records
    assert audit[0]["records"] == audit[1]["records"]
    tags = json.loads((work / "tags/new.summary.json").read_text())
    assert tags["records_with_XA"] == 0 and tags["XA_places_added"] == 0
    assert tags["SA_places"] > 0 and tags["SA_places_without_a_record"] == 0
    assert "0 + 0 secondary" in (work / "bam/transcripts.flagstat.txt").read_text()
    evidence = read(work / "evidence/iso1/iso1.junction_evidence.tsv")
    # the read group of the specification, on every row
    assert {row["read_group"] for row in evidence} == {"SRR10728584"}
    genome = json.loads((work / "genome/iso1/iso1.genome_evidence.summary.json").read_text())
    assert genome["probe"] == 10 and genome["genome_records_of_another_length"] == 0
    assert genome["introns_meeting_min_support"] > 0
    summary = json.loads((work / "compare/between_genes.summary.json").read_text())
    assert summary["introns_called"] == genome["introns_meeting_min_support"]
    # two parents have a paralog at 95%: it is called with them, and not under either rule
    assert summary["gene_pairs_with_both_called"] == 2
    kept = summary["genes_called_that_keep_an_intron_on_here_best_by_edit_and_clips"]
    assert kept == summary["genes_called"] - 2
    legacy = read(work / "compare/between_genes.legacy.tsv")
    assert [row["list"] for row in legacy] == ["all", "no_alternate", "no_non_overlapping"]
    assert [row["genes"] for row in legacy] == ["99", "56", "97"]


@needs_aligners
def test_the_step_with_the_places_of_tags_runs_when_there_are_some(tmp_path):
    """With bwa's defaults in place of the workflow's options there are places that only
    a tag has, and step G runs as it is written."""

    def defaults(text: str) -> str:
        assert text.count("-B 3 -D 0.0 -X 10.0 -h 1000 ") == 1
        return text.replace("-B 3 -D 0.0 -X 10.0 -h 1000 ", "")

    work = run_steps(tmp_path, "ABCDEFG", defaults)
    tags = json.loads((work / "tags/new.summary.json").read_text())
    assert tags["XA_places_added"] > 0
    made = read(work / "tags/new.made.tsv")
    assert len(made) == tags["XA_places_added"]
    assert {row["read_group"] for row in made} == {"SRR10728584"}
    rows = read(work / "evidence/iso1.tags/iso1.tags.junction_evidence.tsv")
    assert {row["read_group"] for row in rows} == {"SRR10728584"}
    summary = json.loads((work / "compare/with_tags.summary.json").read_text())
    assert summary["introns_called_with_tags"] >= summary["introns_called_with_records"] > 0
    changed = summary["introns_by_change"]
    assert changed["same"] > 0 and sum(changed.values()) - changed["same"] > 0
    assert sum(changed.values()) == summary["introns"]
    between = json.loads((work / "compare/between_genes.tags.summary.json").read_text())
    assert between["introns_called"] == summary["introns_called_with_tags"]


ARCHIVE = """
import sys

changed = False
for line in sys.stdin:
    fields = line.rstrip("\\n").split("\\t")
    if not changed and not line.startswith("@"):
        for index, tag in enumerate(fields):
            if tag.startswith("SA:Z:"):
                # the first place of the tag, moved to a base where no record lies
                reference, _position, rest = tag[5:].split(",", 2)
                fields[index] = f"SA:Z:{reference},1,{rest}"
                changed = True
                break
    print("\\t".join(fields))
if not changed:
    sys.exit("no record with an SA tag")
"""


@needs_aligners
def test_a_place_that_only_the_archived_alignment_lacks_a_record_for_is_reported(tmp_path):
    """The archived alignment gets the audit of places, and not a count of records
    alone: here one place of one of its SA tags has no record. The count of records
    with the tag is the same as in the new alignment, and only the audit shows it."""
    script = tmp_path / "archive.py"
    script.write_text(ARCHIVE)
    before_c = (
        f"samtools view -h bam/transcripts.bam | python {script}"
        " | samtools view -b -o archive.bam -\nOLD_TX_BAM=archive.bam\n"
    )
    work = run_steps(tmp_path, "ABC", before_c=before_c)
    archive, new = read(work / "tags/audit.tsv")
    assert (archive["alignment"], new["alignment"]) == ("archive", "new")
    assert archive["same"] == new["same"] == "yes"
    assert archive["records_with_SA"] == new["records_with_SA"]
    assert (archive["SA_places_without_a_record"], new["SA_places_without_a_record"]) == ("1", "0")
    assert (
        int(archive["SA_places_that_a_record_has"]) == int(new["SA_places_that_a_record_has"]) - 1
    )
    # step G goes by the new alignment, where nothing is only in a tag
    assert json.loads((work / "tags/new.summary.json").read_text())["XA_places_added"] == 0


def test_the_audit_table_ends_with_an_error_when_a_direct_count_differs(tmp_path):
    summary = {name: 0 for name in ("XA_places", "XA_places_that_a_record_has", "XA_places_added")}
    summary |= {name: 0 for name in ("XA_places_named_again", "SA_places_without_a_record")}
    summary |= {"records": 50, "records_with_XA": 0, "records_with_SA": 7, "SA_places": 9}
    summary |= {"SA_places_that_a_record_has": 9}
    path = tmp_path / "summary.json"
    path.write_text(json.dumps(summary))

    def audit(*alignments):
        command = [sys.executable, str(TAG_AUDIT), "--out", tmp_path / "audit.tsv"]
        for name, with_xa, with_sa in alignments:
            command += ["--alignment", name, path, with_xa, with_sa]
        return subprocess.run(command, capture_output=True, text=True)

    done = audit(("archive", "0", "7"), ("new", "0", "7"))
    assert done.returncode == 0, done.stderr
    assert [row["same"] for row in read(tmp_path / "audit.tsv")] == ["yes", "yes"]
    done = audit(("archive", "0", "8"), ("new", "0", "7"))
    assert done.returncode != 0 and "archive: the summary" in done.stderr
    # the table is written all the same, and says which
    assert [row["same"] for row in read(tmp_path / "audit.tsv")] == ["no", "yes"]
    # a failed count gives no number
    done = audit(("archive", "", "7"))
    assert done.returncode != 0 and "direct counts" in done.stderr
    path.write_text(json.dumps({"records": 50}))
    done = audit(("archive", "0", "7"))
    assert done.returncode != 0 and "no records_with_XA" in done.stderr
