"""``tag_places.py``: the places that bwa names only in a tag, as records of their own."""

import csv
import json
import subprocess
import sys
from pathlib import Path

from retrodetector.junction_evidence import write_junction_evidence

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "docs/dev/benchmarks/tag_places.py"

JUNCTIONS = (
    "gene_id\ttranscript_id\tjunction_index\tjunction_position\ng\tt\t1\t300\np\tu\t1\t300\n"
)
HEAD = ["@SQ\tSN:t\tLN:900\n", "@SQ\tSN:u\tLN:900\n"]


def record(name: str, flag: int, reference: str, position: int, cigar: str, *tags: str) -> str:
    fields = [
        name,
        str(flag),
        reference,
        str(position),
        "60",
        cigar,
        "=",
        "500",
        "250",
        "ACGT",
        "IIII",
    ]
    return "\t".join([*fields, "NM:i:0", *tags]) + "\n"


def run(lines: list[str], folder: Path) -> tuple[subprocess.CompletedProcess, list[dict], dict]:
    folder.mkdir(parents=True, exist_ok=True)
    done = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--made",
            folder / "made.tsv",
            "--summary",
            folder / "s.json",
        ],
        input="".join(lines),
        capture_output=True,
        text=True,
    )
    made, summary = [], {}
    if done.returncode == 0:
        with open(folder / "made.tsv", newline="") as handle:
            made = list(csv.DictReader(handle, delimiter="\t"))
        summary = json.loads((folder / "s.json").read_text())
    return done, made, summary


def test_a_place_that_only_a_tag_has_becomes_a_record(tmp_path):
    lines = [
        *HEAD,
        # a: first mate on t, properly paired, with its other place on u in a tag
        record("a", 99, "t", 251, "76M", "XA:Z:u,-251,76M,2;"),
        record("a", 147, "t", 400, "76M"),
        # b: the other place is a supplementary record as well, and the SA tag names it
        record("b", 65, "t", 251, "76M", "SA:Z:u,251,+,76M,0,1;"),
        record("b", 2113, "u", 251, "76M", "SA:Z:t,251,+,76M,60,0;"),
        # c: a tag that names a place which a record has already, with a hard clip
        record("c", 0, "t", 251, "60M16S", "XA:Z:u,+251,60M16S,3;t,+500,30S46M,5;"),
        record("c", 256, "u", 251, "60M16H"),
    ]
    done, made, summary = run(lines, tmp_path)
    assert done.returncode == 0, done.stderr
    out = done.stdout.splitlines()
    assert out[:2] == [line.rstrip("\n") for line in HEAD]
    body = out[2:]
    # every record of the input is there, unchanged and in its place
    assert [line + "\n" for line in body if "xa:i:1" not in line] == lines[2:]
    added = [line.split("\t") for line in body if "xa:i:1" in line]
    assert len(added) == 2
    first = added[0]
    # of the flag only what is true of the read: paired and first. Secondary, and the
    # strand of the tag. Not "properly paired", and nothing of the mate
    assert (first[0], first[1], first[2], first[3], first[5]) == (
        "a",
        str(1 + 64 + 256 + 16),
        "u",
        "251",
        "76M",
    )
    assert first[4] == "255" and first[6:11] == ["*", "0", "0", "*", "*"]
    assert first[11:] == ["NM:i:2", "xa:i:1"]
    # it comes after the records of its read, and before the next read
    assert [line.split("\t")[0] for line in body] == ["a", "a", "a", "b", "b", "c", "c", "c"]
    assert (added[1][0], added[1][2], added[1][3], added[1][5]) == ("c", "t", "500", "30S46M")
    assert summary == {
        "reads": 3,
        "records": 6,
        "records_with_XA": 2,
        "XA_places": 3,
        "XA_places_that_a_record_has": 1,
        "XA_places_added": 2,
        "records_with_SA": 2,
        "SA_places": 2,
        "SA_places_that_a_record_has": 2,
        "SA_places_without_a_record": 0,
        "records_written": 8,
    }
    # the numbers of the added records are those that the evidence stage gives them
    assert [(row["record_number"], row["read_name"], row["reference"]) for row in made] == [
        ("3", "a", "u"),
        ("8", "c", "t"),
    ]
    table = tmp_path / "junctions.tsv"
    table.write_text(JUNCTIONS)
    write_junction_evidence(done.stdout.splitlines(True), table, tmp_path / "e", "x")
    with open(tmp_path / "e/x/x.junction_evidence.tsv", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    from_tags = {row["record_number"] for row in made}
    counted = {
        (row["read_name"], row["transcript_id"], row["record_number"] in from_tags) for row in rows
    }
    # a: counted on t by its record and on u by the record made from the tag
    assert ("a", "t", False) in counted and ("a", "u", True) in counted
    # without the tags, a is counted on t only
    write_junction_evidence(lines, table, tmp_path / "e", "plain")
    with open(tmp_path / "e/plain/plain.junction_evidence.tsv", newline="") as handle:
        plain = {
            (row["read_name"], row["transcript_id"])
            for row in csv.DictReader(handle, delimiter="\t")
        }
    assert ("a", "t") in plain and ("a", "u") not in plain


def test_the_two_mates_of_a_pair_are_told_apart(tmp_path):
    lines = [
        *HEAD,
        # the second mate has the place that the tag of the first mate names: that is
        # another read of the pair, so the place is added for the first mate
        record("a", 65, "t", 251, "76M", "XA:Z:u,+251,76M,1;"),
        record("a", 129, "u", 251, "76M"),
    ]
    done, made, summary = run(lines, tmp_path)
    assert done.returncode == 0 and summary["XA_places_added"] == 1
    assert made[0]["flag"] == str(1 + 64 + 256)


def test_a_place_of_an_sa_tag_without_a_record_is_counted_and_not_added(tmp_path):
    lines = [*HEAD, record("a", 0, "t", 251, "76M", "SA:Z:u,251,-,40S36M,0,1;")]
    done, made, summary = run(lines, tmp_path)
    assert done.returncode == 0 and made == []
    assert (
        summary["SA_places"],
        summary["SA_places_without_a_record"],
        summary["records_written"],
    ) == (1, 1, 1)


def test_records_of_a_read_that_are_not_together_are_refused(tmp_path):
    lines = [
        *HEAD,
        record("a", 0, "t", 251, "76M"),
        record("b", 0, "t", 251, "76M"),
        record("a", 256, "u", 251, "76M"),
    ]
    done, _made, _summary = run(lines, tmp_path)
    assert done.returncode != 0 and "the records of a are not together" in done.stderr
    done, _made, _summary = run(
        [*HEAD, record("a", 0, "t", 251, "76M", "XA:Z:u,251,76M;")], tmp_path
    )
    assert done.returncode != 0 and "is not understood" in done.stderr
