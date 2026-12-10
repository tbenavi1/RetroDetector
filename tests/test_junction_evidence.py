"""Tests for junction evidence from reads aligned to spliced transcripts."""

from __future__ import annotations

import io
import json
import random
import runpy
import sys
from pathlib import Path
from unittest.mock import patch

import pytest

from retrodetector.cli import main
from retrodetector.junction_evidence import (
    EVIDENCE_COLUMNS,
    EvidenceError,
    EvidenceSummary,
    TranscriptJunctions,
    direct_evidence,
    load_junctions,
    write_junction_evidence,
)
from retrodetector.outputs import OutputError

LEGACY_SCRIPT = (
    Path(__file__).resolve().parents[1] / "workflow/scripts/find_retrogene_alignments_long.py"
)
JUNCTIONS = {"tx": TranscriptJunctions("gene", ((1, 20), (2, 60)))}


def sam(name, reference, position, cigar, flag=0, mapq=60, tags=()) -> str:
    columns = [name, flag, reference, position, mapq, cigar, "*", 0, 0, "*", "*", *tags]
    return "\t".join(map(str, columns)) + "\n"


def evidence(records: str, junctions=JUNCTIONS, overhang=10, max_insertions=10, summary=None):
    return list(direct_evidence(io.StringIO(records), junctions, overhang, max_insertions, summary))


def junction_table(path: Path, junctions: dict[str, TranscriptJunctions]) -> Path:
    """Write a junction table. Introns are 1,000 bases unless the transcript says otherwise."""
    lines = [
        "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\tintron_length"
    ]
    for transcript_id, transcript in junctions.items():
        for index, position in transcript.junctions:
            length = transcript.intron_length(index) or 1000
            lines.append(
                f"{transcript.gene_id}\t{transcript_id}\t{index}\t{position}\tchr1\t+\t{length}"
            )
    path.write_text("\n".join(lines) + "\n")
    return path


def read_table(path: Path) -> list[dict[str, str]]:
    header, *rows = path.read_text().splitlines()
    names = header.split("\t")
    return [dict(zip(names, row.split("\t"), strict=True)) for row in rows]


def test_an_alignment_needs_the_full_overhang_on_both_sides():
    records = (
        sam("exact", "tx", 11, "20M")
        + sam("short_right", "tx", 11, "19M")
        + sam("short_left", "tx", 12, "20M")
    )
    rows = evidence(records)
    assert [(row.read_name, row.junction_position) for row in rows] == [("exact", 20)]
    (row,) = rows
    assert (row.alignment_start, row.alignment_end) == (11, 30)
    assert (row.window_inserted, row.window_aligned_left, row.window_aligned_right) == (0, 10, 10)
    assert (row.gene_id, row.junction_index, row.evidence_class) == ("gene", 1, "direct")


def test_inserted_bases_at_the_junction_are_limited():
    records = sam("at_limit", "tx", 1, "20M10I20M") + sam("over_limit", "tx", 1, "20M11I20M")
    assert [row.read_name for row in evidence(records)] == ["at_limit"]
    assert [row.read_name for row in evidence(records, max_insertions=11)] == [
        "at_limit",
        "over_limit",
    ]
    # an insertion outside the window does not count against the alignment
    outside = sam("outside", "tx", 1, "5M200I35M")
    assert [row.window_inserted for row in evidence(outside)] == [0]


def test_one_alignment_can_support_several_junctions():
    rows = evidence(sam("long", "tx", 1, "5S100M7H"))
    assert [(row.junction_index, row.junction_position) for row in rows] == [(1, 20), (2, 60)]
    assert {(row.left_clip, row.right_clip, row.read_length) for row in rows} == {(5, 7, 112)}


def test_a_deletion_across_the_junction_still_counts_but_is_visible():
    """Known weakness kept from the legacy rule: only inserted bases are limited.

    The alignment covers the window with a deletion, so no read base is aligned at the
    junction. The evidence row records that, which Phase 3 will use to tighten the rule.
    """
    (row,) = evidence(sam("deleted", "tx", 1, "10M20D10M"))
    assert (row.window_inserted, row.window_aligned_left, row.window_aligned_right) == (0, 0, 0)


def test_flags_and_read_groups_become_explicit_fields():
    records = (
        sam("a", "tx", 1, "40M", flag=0)
        + sam("a", "tx", 1, "40M", flag=16 | 256, mapq=0)
        + sam("a", "tx", 1, "40M", flag=2048, tags=["NM:i:0", "RG:Z:lib1"])
        + sam("p", "tx", 1, "40M", flag=1 | 2 | 64 | 32, tags=["RG:Z:lib2"])
        + sam("p", "tx", 1, "40M", flag=1 | 2 | 128 | 16, tags=["RG:Z:lib2"])
    )
    rows = evidence(records)
    assert [(r.read_group, r.read_name, r.mate, r.origin, r.strand, r.mapq) for r in rows] == [
        ("", "a", 0, "primary", "+", 60),
        ("", "a", 0, "secondary", "-", 0),
        ("lib1", "a", 0, "supplementary", "+", 60),
        ("lib2", "p", 1, "primary", "+", 60),
        ("lib2", "p", 2, "primary", "-", 60),
    ]
    # two records of one read are one molecule, and a read group separates equal names
    assert len({row.molecule for row in rows}) == 3
    assert [row.record_number for row in rows] == [1, 2, 3, 4, 5]
    assert [row.flag for row in rows] == [0, 272, 2048, 99, 147]
    # the raw flag keeps apart records that share an origin label
    both = evidence(sam("s", "tx", 1, "40M", flag=2048) + sam("s", "tx", 1, "40M", flag=2304))
    assert [(row.origin, row.flag) for row in both] == [
        ("supplementary", 2048),
        ("supplementary", 2304),
    ]


def test_records_that_cannot_give_evidence_are_counted():
    records = (
        "@HD\tVN:1.6\n"
        + sam("unmapped", "*", 0, "*", flag=4)
        + sam("elsewhere", "single_exon_tx", 1, "40M")
        + sam("no_junction", "tx", 25, "20M")
        + sam("good", "tx", 1, "40M", flag=256)
    )
    summary = EvidenceSummary()
    rows = evidence(records, summary=summary)
    assert [row.read_name for row in rows] == ["good"]
    assert summary.alignment_records == 4
    assert summary.records_unmapped == 1
    assert summary.records_on_references_not_in_junction_table == 1
    assert summary.records_on_references_in_junction_table == 2
    assert summary.supporting_records == 1
    assert summary.supporting_records_by_origin == {"secondary": 1}


def test_malformed_alignments_are_errors():
    with pytest.raises(EvidenceError, match="record 2: invalid CIGAR"):
        evidence("@HD\n" + sam("ok", "tx", 1, "40M") + sam("r", "tx", 1, "40Q"))
    with pytest.raises(EvidenceError, match="at least 11"):
        evidence("r\t0\ttx\t1\t60\t40M\n")
    with pytest.raises(EvidenceError, match="must be integers"):
        evidence(sam("r", "tx", "one", "40M"))


def test_tables_and_support_counts(tmp_path):
    table = junction_table(tmp_path / "ref.junctions.tsv", JUNCTIONS)
    records = "".join(sam(f"r{i}", "tx", 1, "40M") for i in range(3))
    records += sam("r0", "tx", 5, "30M", flag=2048)  # second record of the same molecule
    records += sam("r0", "tx", 1, "40M", tags=["RG:Z:other"])  # same name, other read group
    records += sam("far", "tx", 45, "40M")
    summary = write_junction_evidence(
        io.StringIO(records), table, tmp_path / "out", "s1", min_support=4
    )
    evidence_rows = read_table(tmp_path / "out/s1/s1.junction_evidence.tsv")
    assert tuple(evidence_rows[0]) == EVIDENCE_COLUMNS
    assert len(evidence_rows) == 6
    assert read_table(tmp_path / "out/s1/s1.junction_support.tsv") == [
        {
            "gene_id": "gene",
            "transcript_id": "tx",
            "junction_index": "1",
            "junction_position": "20",
            "intron_length": "1000",
            "junction_informative": "yes",
            "left_exon_length": "",
            "right_exon_length": "",
            "supporting_molecules": "4",
            "meets_min_support": "yes",
        },
        {
            "gene_id": "gene",
            "transcript_id": "tx",
            "junction_index": "2",
            "junction_position": "60",
            "intron_length": "1000",
            "junction_informative": "yes",
            "left_exon_length": "",
            "right_exon_length": "",
            "supporting_molecules": "1",
            "meets_min_support": "no",
        },
    ]
    assert summary.supporting_molecules == 5
    assert summary.junctions_with_support == 2
    assert summary.junctions_meeting_min_support == 1
    assert summary.genes_meeting_min_support == 1
    written = json.loads((tmp_path / "out/s1/s1.junction_evidence.summary.json").read_text())
    assert written["schema_version"] == 4
    assert (written["junction_overhang"], written["max_insertions"], written["min_support"]) == (
        10,
        10,
        4,
    )
    with pytest.raises(OutputError, match="already exist"):
        write_junction_evidence(io.StringIO(records), table, tmp_path / "out", "s1")


def test_junction_table_problems_are_errors(tmp_path):
    missing = tmp_path / "missing.tsv"
    missing.write_text("gene_id\ttranscript_id\tjunction_position\n")
    with pytest.raises(EvidenceError, match="missing column.*junction_index"):
        load_junctions(missing)
    bad = tmp_path / "bad.tsv"
    bad.write_text("gene_id\ttranscript_id\tjunction_index\tjunction_position\ng\tt\t1\tx\n")
    with pytest.raises(EvidenceError, match="line 2.*integers"):
        load_junctions(bad)
    two_genes = tmp_path / "two.tsv"
    two_genes.write_text(
        "gene_id\ttranscript_id\tjunction_index\tjunction_position\ng1\tt\t1\t5\ng2\tt\t2\t9\n"
    )
    with pytest.raises(EvidenceError, match="two genes"):
        load_junctions(two_genes)
    with pytest.raises(EvidenceError, match="junction_overhang"):
        write_junction_evidence(io.StringIO(""), two_genes, tmp_path / "out", "s", 0)
    assert not (tmp_path / "out").exists()


def random_cigar(rng: random.Random) -> str:
    parts = []
    if rng.random() < 0.4:
        parts.append(f"{rng.randint(1, 60)}{rng.choice('SH')}")
    blocks = rng.randint(1, 8)
    for block in range(blocks):
        parts.append(f"{rng.randint(1, 120)}{rng.choice('MMMM=X')}")
        if block < blocks - 1:
            for _ in range(rng.randint(1, 2)):
                parts.append(f"{rng.randint(1, 25)}{rng.choice('IIDDN')}")
    if rng.random() < 0.4:
        parts.append(f"{rng.randint(1, 60)}{rng.choice('SH')}")
    return "".join(parts)


def legacy_view(rows) -> tuple[list[str], list[str], list[str]]:
    """Express evidence rows in the formats written by the legacy script."""
    spanned, supporting, flanks = [], [], []
    for row in rows:
        spanned.append(
            f"{row.gene_id}\t{row.transcript_id}\t{row.junction_position}\t{row.read_name}"
        )
        if supporting and supporting[-1] == (row.record_number, row.read_name):
            continue
        supporting.append((row.record_number, row.read_name))
        prefix = f"{row.gene_id}\t{row.transcript_id}\t{row.read_name}:"
        if row.left_clip:
            flanks.append(f"{prefix}1-{row.left_clip}")
        if row.right_clip:
            flanks.append(f"{prefix}{row.read_length - row.right_clip + 1}-{row.read_length}")
    return spanned, [name for _, name in supporting], flanks


@pytest.mark.parametrize(("overhang", "max_insertions"), [(10, 10), (1, 0), (5, 3), (25, 10)])
def test_same_decisions_as_the_legacy_script(tmp_path, overhang, max_insertions):
    """Row for row, the new code accepts what find_retrogene_alignments_long.py accepts."""
    rng = random.Random(1000 * overhang + max_insertions)
    junctions = {}
    for number in range(12):
        positions, position = [], 0
        for _ in range(rng.randint(1, 9)):
            position += rng.randint(3, 160)
            positions.append(position)
        junctions[f"tx{number}"] = TranscriptJunctions(
            f"gene{number // 2}", tuple(enumerate(positions, start=1))
        )
    names = [*junctions, "tx_without_junctions"]
    records = "@SQ\tSN:tx0\tLN:5000\n" + "".join(
        sam(
            f"read{number // 3}",  # runs of three records share a read name
            rng.choice(names),
            rng.randint(1, 900),
            random_cigar(rng),
            flag=rng.choice([0, 16, 256, 272, 2048, 2064]),
        )
        for number in range(4000)
    )

    legacy_junctions = tmp_path / "legacy.junctions.tsv"
    legacy_junctions.write_text(
        "".join(
            f"{transcript.gene_id}\t{name}\t"
            + "\t".join(str(position) for _, position in transcript.junctions)
            + "\n"
            for name, transcript in junctions.items()
        )
    )
    outputs = [tmp_path / name for name in ("sam", "txt", "spanned", "flanks")]
    arguments = [str(LEGACY_SCRIPT), overhang, max_insertions, legacy_junctions, *outputs]
    with (
        patch.object(sys, "argv", list(map(str, arguments))),
        patch.object(sys, "stdin", io.StringIO(records)),
    ):
        runpy.run_path(str(LEGACY_SCRIPT))
    legacy_spanned = outputs[2].read_text().splitlines()
    legacy_supporting = [
        line.split("\t")[0] for line in outputs[0].read_text().splitlines() if line[0] != "@"
    ]
    legacy_flanks = outputs[3].read_text().splitlines()

    rows = evidence(records, junctions, overhang, max_insertions)
    spanned, supporting, flanks = legacy_view(rows)
    assert len(spanned) > 200  # the comparison is not vacuous
    assert spanned == legacy_spanned
    assert supporting == legacy_supporting
    assert flanks == legacy_flanks


def test_command_line_with_a_prepared_annotation(tmp_path, capsys, monkeypatch):
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr1\n" + "ACGT" * 50 + "\n")
    annotation = tmp_path / "a.gtf"
    annotation.write_text(
        "".join(
            f'chr1\tt\texon\t{start}\t{end}\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
            for start, end in ((1, 30), (61, 90), (121, 150))
        )
    )
    reference = tmp_path / "reference"
    assert (
        main(
            [
                "prepare-annotation",
                "-g",
                str(genome),
                "-a",
                str(annotation),
                "-o",
                str(reference),
                "--prefix",
                "ref",
            ]
        )
        == 0
    )
    capsys.readouterr()

    alignments = tmp_path / "reads.sam"
    alignments.write_text("".join(sam(f"r{i}", "t1", 11, "70M") for i in range(3)))
    arguments = [
        "junction-evidence",
        "-j",
        str(reference / "ref/ref.junctions.tsv"),
        "-o",
        str(tmp_path / "out"),
        "--min-support",
        "3",
    ]
    assert main([*arguments, "--prefix", "from_file", "--sam", str(alignments)]) == 0
    message = capsys.readouterr().err
    assert "3 records from 3 molecules cross a junction" in message
    assert "at least 3 supporting molecules: 2, in 1 genes" in message

    monkeypatch.setattr(sys, "stdin", io.StringIO(alignments.read_text()))
    assert main([*arguments, "--prefix", "from_stdin"]) == 0
    out = tmp_path / "out"
    assert sorted(path.name for path in out.iterdir()) == ["from_file", "from_stdin"]
    assert (out / "from_stdin/from_stdin.junction_support.tsv").read_text() == (
        out / "from_file/from_file.junction_support.tsv"
    ).read_text()
    assert len(list((out / "from_file").iterdir())) == 3

    assert main([*arguments, "--prefix", "from_file", "--sam", str(alignments)]) == 2
    assert "Choose another prefix or output directory" in capsys.readouterr().err
    assert main([*arguments, "--prefix", "x", "--sam", str(tmp_path / "missing.sam")]) == 2


def test_alignments_to_a_different_reference_are_an_error(tmp_path):
    """Names that never match would otherwise give an empty result that looks valid."""
    header = "@HD\tVN:1.6\n@SQ\tSN:lcl|tx\tLN:500\n@SQ\tSN:lcl|other\tLN:900\n"
    with pytest.raises(EvidenceError, match="none of the 2 reference sequences in the SAM header"):
        evidence(header)
    with pytest.raises(EvidenceError, match="'lcl\\|tx', while the junction table has 'tx'"):
        evidence(header + sam("r1", "lcl|tx", 1, "40M"))
    with pytest.raises(EvidenceError, match="none of the 2 mapped alignment records"):
        evidence(sam("r1", "lcl|tx", 1, "40M") + sam("r2", "lcl|tx", 1, "40M"))

    table = junction_table(tmp_path / "ref.junctions.tsv", JUNCTIONS)
    records = sam("r1", "lcl|tx", 1, "40M")
    with pytest.raises(EvidenceError, match="same transcript reference"):
        write_junction_evidence(io.StringIO(records), table, tmp_path / "out", "s")
    assert list((tmp_path / "out").iterdir()) == []


def test_empty_and_unsupported_inputs_are_not_errors(tmp_path):
    table = junction_table(tmp_path / "ref.junctions.tsv", JUNCTIONS)
    cases = {
        "no_records": "",
        "header_only": "@SQ\tSN:tx\tLN:500\n",
        "only_unmapped": sam("u", "*", 0, "*", flag=4),
        "crosses_nothing": "@SQ\tSN:tx\tLN:500\n" + sam("r", "tx", 25, "20M"),
        "partly_known_header": "@SQ\tSN:tx\tLN:500\n@SQ\tSN:single_exon\tLN:90\n"
        + sam("r", "single_exon", 1, "40M")
        + sam("r2", "tx", 25, "20M"),
    }
    for prefix, records in cases.items():
        summary = write_junction_evidence(io.StringIO(records), table, tmp_path / "out", prefix)
        assert summary.evidence_rows == 0
        assert read_table(tmp_path / f"out/{prefix}/{prefix}.junction_support.tsv") == []
    assert (summary.header_references, summary.header_references_in_junction_table) == (2, 1)
    assert summary.transcripts_in_junction_table == 1


def test_records_without_a_read_name_do_not_count_as_molecules(tmp_path):
    table = junction_table(tmp_path / "ref.junctions.tsv", JUNCTIONS)
    records = sam("*", "tx", 1, "40M") + sam("*", "tx", 1, "40M") + sam("named", "tx", 1, "40M")
    summary = write_junction_evidence(
        io.StringIO(records), table, tmp_path / "out", "s", min_support=2
    )
    assert len(read_table(tmp_path / "out/s/s.junction_evidence.tsv")) == 3
    (row,) = read_table(tmp_path / "out/s/s.junction_support.tsv")
    assert (row["supporting_molecules"], row["meets_min_support"]) == ("1", "no")
    assert summary.supporting_records == 3
    assert summary.supporting_records_without_read_name == 2
    assert summary.supporting_molecules == 1


def test_inconsistent_junction_tables_are_rejected(tmp_path):
    header = "gene_id\ttranscript_id\tjunction_index\tjunction_position\n"
    conflicting = tmp_path / "conflicting.tsv"
    conflicting.write_text(header + "g\tt\t1\t10\ng\tt\t1\t60\n")
    with pytest.raises(EvidenceError, match="line 3: junction 1 of transcript t is listed more"):
        load_junctions(conflicting)
    repeated = tmp_path / "repeated.tsv"
    repeated.write_text(header + "g\tt\t1\t10\ng\tt\t1\t10\n")
    with pytest.raises(EvidenceError, match="listed more than once"):
        load_junctions(repeated)
    for name, rows in (
        ("decreasing", "g\tt\t1\t60\ng\tt\t2\t10\n"),
        ("equal", "g\tt\t1\t10\ng\tt\t2\t10\n"),
    ):
        path = tmp_path / f"{name}.tsv"
        path.write_text(header + rows)
        with pytest.raises(EvidenceError, match="do not increase"):
            load_junctions(path)
    # the case from review: one molecule at each of two positions must not become two at one
    with pytest.raises(EvidenceError, match="listed more than once"):
        write_junction_evidence(
            io.StringIO(sam("a", "t", 1, "25M") + sam("b", "t", 45, "30M")),
            conflicting,
            tmp_path / "out",
            "s",
            min_support=2,
        )
    assert list((tmp_path / "out").iterdir()) == []


def test_identifiers_survive_the_junction_table_unchanged(tmp_path):
    """Quotes in an identifier are data. The table is read as literally as it is written."""
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr1\n" + "ACGT" * 30 + "\n")
    annotation = tmp_path / "a.gff3"
    annotation.write_text(
        "##gff-version 3\n"
        'chr1\t.\tgene\t1\t90\t.\t+\t.\tID="gene"\n'
        'chr1\t.\tmRNA\t1\t90\t.\t+\t.\tID=t1;Parent="gene"\n'
        "chr1\t.\texon\t1\t30\t.\t+\t.\tParent=t1\n"
        "chr1\t.\texon\t61\t90\t.\t+\t.\tParent=t1\n"
    )
    assert (
        main(
            [
                "prepare-annotation",
                "-g",
                str(genome),
                "-a",
                str(annotation),
                "-o",
                str(tmp_path / "ref"),
            ]
        )
        == 0
    )
    junctions = load_junctions(tmp_path / "ref/annotation/annotation.junctions.tsv")
    assert junctions == {"t1": TranscriptJunctions('"gene"', ((1, 30),), (30,), ((30, 30),))}
    (row,) = evidence(sam("r", "t1", 11, "40M"), junctions)
    assert row.gene_id == '"gene"'
