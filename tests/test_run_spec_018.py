"""Run specification 018, the sequences at the 13 frozen sites: what the draft fixes
beforehand is what the frozen draw of run 017 and the manifest of the inputs say.

The specification is a draft for the review of its design. Its script and the tests of
its script are not written yet.
"""

import csv
import hashlib
import json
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
    assert "loses 823 molecules" in text and "which leaves 762" in text
    # the 61 of site 1 are all among the 823, by the table of pairs of run 017
    site = read(DRAW)[0]
    pairs = [
        pair
        for pair in read(RUN_17 / "shared.shared_pairs.tsv")
        if (pair["from"], pair["to"]) == ("gapless_1", "gapless_5")
        and {pair["first_gene_id"], pair["second_gene_id"]} == {"CG32708", site["gene_id"]}
    ]
    assert len(pairs) == 1
    assert (pairs[0]["lost_first"], pairs[0]["lost_second"], pairs[0]["in_both"]) == (
        "823",
        site["lost"],
        "61",
    )
    assert pairs[0]["in_either"] == "823"


def test_what_the_text_says_of_the_21_introns_is_what_run_017_counted():
    text = SPEC.read_text()
    groups = {
        row["group"]: row
        for row in read(RUN_17 / "shared.shared_groups.tsv")
        if (row["from"], row["to"]) == ("gapless_1", "gapless_5")
    }
    all_21 = groups["left_insertion_of_3_after_2"]
    assert (all_21["introns"], all_21["lost_union"], all_21["distinct_sets"]) == ("21", "61", "8")
    assert (all_21["largest_same_set"], all_21["lost_in_all"]) == ("14", "0")
    assert all_21["pairs"] == all_21["pairs_overlapping"]  # every two of them overlap
    assert (
        "Across the 21 introns there were 61 distinct lost molecules in eight overlapping "
        "sets. Fourteen introns lost the same 61. No molecule was lost at all 21" in text
    )


def test_the_top_signature_of_site_13_is_with_others_as_run_016_counted():
    """What the review agent pointed to: one signature for a molecule loses information."""
    site = read(DRAW)[12]
    assert (site["gene_id"], site["lost"], site["with_top"]) == ("CG32602", "78", "78")
    breaks = [
        row
        for row in read(REPO / "docs/dev/run-reports/016/long/aligned.lost_breaks.tsv")
        if (row["from"], row["to"], row["gene_id"]) == (site["from"], site["to"], site["gene_id"])
        and (row["intron_start"], row["intron_end"]) == (site["intron_start"], site["intron_end"])
    ]
    top = [
        row
        for row in breaks
        if (row["side"], row["ends_with"], row["length"], row["run"])
        == (site["top_side"], site["top_ends_with"], site["top_length"], site["top_run"])
    ]
    assert len(top) == 1 and len(breaks) == 11
    assert int(top[0]["molecules"]) - int(top[0]["molecules_with_only_it"]) == 43
    text = SPEC.read_text()
    assert "all 78 lost molecules have the top signature and 43 of them have another" in text


def test_the_example_of_the_ranking_has_the_digest_that_the_text_gives():
    text = SPEC.read_text()
    fields = ["RetroDetector/run018/v1", "long", "gapless_1", "gapless_5", "CG46509"]
    fields += ["NC_004354.4", "22173001", "22173073", "lost", "", "made-up-read-1"]
    array = json.dumps(fields, separators=(",", ":"), ensure_ascii=False)
    assert array in text
    assert f"has the SHA-256 `{hashlib.sha256(array.encode()).hexdigest()}`" in text


# what each input is, and where its copy lies under the folder on project storage
INPUTS = {
    "The long reads aligned to the transcripts, run 001": "run001/results/BAMS/ncbi_dmel/"
    "A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam",
    "The junction evidence table of run 006": "run006/work/evidence/ont_run001/"
    "ont_run001.junction_evidence.tsv",
    "The rows of the genome stage of run 009": "run009/work/genome/cli.w10/"
    "cli.w10.genome_evidence.tsv",
    "Its table of support by intron": "run009/work/genome/cli.w10/"
    "cli.w10.genome_intron_support.tsv",
    "The long-read records table of run 015": "run015/work/long/records.tsv",
    "The transcripts of run 001": "run001/results/Transcriptome/ncbi_dmel/"
    "ncbi_dmel.multiexontranscriptome.fna.gz",
    "Their table of junctions": "run001/results/Transcriptome/ncbi_dmel/"
    "ncbi_dmel.transcriptome.junctions.tsv",
    "The genome of run 001": "run001/results/Genome/ncbi_dmel/ncbi_dmel.genome.fna.gz",
    "The genome records of the reads of the evidence table, run 006, **for the bases of the "
    "drawn molecules alone**": "run006/work/genome/supporting.sam",
}


def test_the_inputs_are_the_copies_of_the_manifest_by_their_checksums():
    text = SPEC.read_text()
    copies = {row["copy"].removeprefix(ON_PROJECT_STORAGE): row for row in read(MANIFEST)}
    named = [cells(line) for line in text.splitlines() if re.match(r"\| [^|]+ \| `run0\d\d/", line)]
    # each input once, with its own path: a row written twice is not nine inputs
    assert {what: path.strip("`") for what, path, _digest in named} == INPUTS
    assert len(named) == len(INPUTS) == len(set(INPUTS.values())) == 9
    for _what, path, digest in named:
        row = copies[path.strip("`")]
        assert row["copy"].startswith(ON_PROJECT_STORAGE)
        assert digest.strip("`") == row["copy_sha256"] == row["source_sha256"]
    assert len({digest for _what, _path, digest in named}) == 9
    assert f"`{ON_PROJECT_STORAGE.rstrip('/')}`" in text


def test_the_draft_says_that_it_is_not_to_be_run():
    text = SPEC.read_text()
    assert "**Status: a draft for the review of its design. It is not to be run.**" in text
    assert '["RetroDetector/run018/v1","long",from,to,gene_id,contig,intron_start,' in text
