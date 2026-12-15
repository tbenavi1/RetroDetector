"""Run specification 018, the sequences at the 13 frozen sites: what the draft fixes
beforehand is what the frozen draw of run 017 and the manifest of the inputs say.

The specification is a draft for the review of its design. Its script and the tests of
its script are not written yet.
"""

import csv
import hashlib
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SPEC = REPO / "docs/dev/run-specs/018-the-sequences-at-the-13-frozen-sites.md"
DRAW = REPO / "docs/dev/run-specs/018/frozen_draw.tsv"
RUN_17 = REPO / "docs/dev/run-reports/017/long"
MANIFEST = REPO / "docs/dev/run-reports/018-inputs/manifest.tsv"
# the frozen selection, as the review agent accepted it on 13 December 2026
FROZEN = "352963ef1fad976d907f06fd7927a86bcb4a63b194c038c923e01ddac3a1fca0"
ON_PROJECT_STORAGE = "/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/run018-inputs/"


def read(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def cells(line: str) -> list[str]:
    return [cell.strip() for cell in line.strip().strip("|").split("|")]


def test_the_frozen_draw_is_the_13_taken_lines_of_run_017():
    assert hashlib.sha256(DRAW.read_bytes()).hexdigest() == FROZEN
    lines = (RUN_17 / "shared.draw.tsv").read_text().splitlines()
    head = lines[0].split("\t")
    taken = [line for line in lines[1:] if line.split("\t")[head.index("after")] == "taken"]
    taken.sort(key=lambda line: int(line.split("\t")[head.index("taken_order")]))
    assert DRAW.read_text() == "\n".join([lines[0], *taken]) + "\n"
    rows = read(DRAW)
    assert [int(row["taken_order"]) for row in rows] == list(range(1, 14))
    assert {row["to"] for row in rows} == {"gapless_5"}
    for row in rows:
        assert int(row["supporting_from"]) - int(row["supporting_to"]) == int(row["lost"])
        assert int(row["lost"]) >= 10


def test_the_table_of_the_specification_is_the_frozen_draw():
    text = SPEC.read_text()
    assert FROZEN in text
    rows = read(DRAW)
    table = [cells(line) for line in text.splitlines() if re.match(r"\| \d+ \| ", line)]
    assert len(table) == 13
    for row, line in zip(rows, table, strict=True):
        start = "`gapless_1`" if row["from"] == "gapless_1" else "nominated"
        if row["from"] != "gapless_1":
            assert row["from"] == "aligned_5_and_boundary_aligned"
        brk = f"{row['top_side']} {row['top_ends_with']}{row['top_length']}, run {row['top_run']}"
        assert line == [
            row["taken_order"],
            row["stratum"],
            f"`{row['gene_id']}`",
            f"`{row['contig']}:{row['intron_start']}-{row['intron_end']}`",
            start,
            row["supporting_from"],
            row["supporting_to"],
            row["lost"],
            brk,
            row["with_top"],
            str(min(3, int(row["supporting_to"]))),
        ]
    # the numbers that the text gives of the draw
    first = sum(int(row["lost"]) for row in rows if row["from"] == "gapless_1")
    second = sum(int(row["lost"]) for row in rows if row["from"] != "gapless_1")
    assert (first, second) == (978, 294)
    assert "lose 978 molecules, and the two that start at the nominated condition lose 294" in text
    slots = [min(3, int(row["supporting_to"])) for row in rows]
    assert (sum(slots), sum(1 for slot in slots if slot)) == (15, 7)
    assert "15 slots over seven sites" in text
    assert min(int(row["lost"]) for row in rows) == 11 and "The smallest pool has 11." in text
    assert "130 in all" in text


def test_the_second_comparison_is_the_intron_that_run_017_names():
    text = SPEC.read_text()
    rows = [
        row
        for row in read(RUN_17 / "shared.shared_introns.tsv")
        if (row["from"], row["to"], row["gene_id"]) == ("gapless_1", "gapless_5", "CG32708")
    ]
    assert len(rows) == 1
    row = rows[0]
    assert f"`{row['contig']}:{row['intron_start']}-{row['intron_end']}`" in text
    assert (row["lost"], row["lost_here_alone"], row["lost_at_another_intron"]) == (
        "823",
        "762",
        "61",
    )
    assert "loses 823 molecules" in text and "762 that are lost at no other intron" in text


def test_the_inputs_are_the_copies_of_the_manifest_by_their_checksums():
    text = SPEC.read_text()
    copies = {row["copy"].removeprefix(ON_PROJECT_STORAGE): row for row in read(MANIFEST)}
    named = [cells(line) for line in text.splitlines() if re.match(r"\| [^|]+ \| `run0\d\d/", line)]
    assert len(named) == 8
    for _what, path, digest in named:
        row = copies[path.strip("`")]
        assert row["copy"].startswith(ON_PROJECT_STORAGE)
        assert digest.strip("`") == row["copy_sha256"] == row["source_sha256"]
    assert f"`{ON_PROJECT_STORAGE.rstrip('/')}`" in text


def test_the_draft_says_that_it_is_not_to_be_run():
    text = SPEC.read_text()
    assert "**Status: a draft for the review of its design. It is not to be run.**" in text
    assert '["RetroDetector/run018/v1","long",from,to,gene_id,contig,intron_start,' in text
