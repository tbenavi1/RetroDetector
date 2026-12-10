"""What the genome alignment of a read shows where the read supports a junction."""

import csv
import json
from pathlib import Path

import pytest

from retrodetector import cli
from retrodetector.cigar import as_sequenced, parse_cigar, read_bases_at, reference_positions
from retrodetector.genome_evidence import (
    CATEGORIES,
    GenomeEvidenceError,
    category_of,
    probes,
    write_genome_evidence,
)
from retrodetector.junction_evidence import write_junction_evidence

ARTIFACT_DATA = Path(__file__).parent / "data/parent_read_artifact"

# One gene on the forward strand of chr1: exons 1001-1100 and 1601-1700, with the
# intron 1101-1600 between them. Its transcript has 200 bases and one junction, after
# base 100.
JUNCTIONS = (
    "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
    "intron_start\tintron_end\tintron_length\tleft_exon_length\tright_exon_length\n"
    "g\tt\t1\t100\tchr1\t+\t1101\t1600\t500\t100\t100\n"
)


def record(name: str, flag: int, reference: str, position: int, cigar: str) -> str:
    return f"{name}\t{flag}\t{reference}\t{position}\t60\t{cigar}\t*\t0\t0\t*\t*\n"


# ---- where the junction lies in a read


@pytest.mark.parametrize(
    ("cigar", "position", "junction", "wanted"),
    [
        ("200M", 1, 100, (99, 100)),
        ("100S200M100S", 1, 100, (199, 200)),
        ("100H200M", 1, 100, (199, 200)),
        # the alignment starts ten bases before the junction
        ("389S111M500S", 90, 100, (399, 400)),
        # an insertion at the junction lies between the two read bases
        ("100M5I100M", 1, 100, (99, 105)),
        # a deletion across the junction: the nearest aligned bases on each side
        ("95M10D95M", 1, 100, (94, 95)),
        # an insertion before the junction moves both
        ("50M3I150M", 1, 100, (102, 103)),
        # nothing aligned after the junction, or before it
        ("100M", 1, 100, (99, None)),
        ("100M", 101, 100, (None, 0)),
        ("60=40X100=", 1, 100, (99, 100)),
    ],
)
def test_the_read_bases_on_the_two_sides_of_a_junction(cigar, position, junction, wanted):
    assert read_bases_at(parse_cigar(cigar), position, junction) == wanted


def test_a_position_in_the_read_as_it_was_sequenced():
    # a record on the forward strand gives the read as sequenced, counted from 0
    assert as_sequenced(0, 400, False) == 1 and as_sequenced(399, 400, False) == 400
    # one on the reverse strand gives it reversed
    assert as_sequenced(0, 400, True) == 400 and as_sequenced(399, 400, True) == 1
    assert as_sequenced(199, 400, True) == 201


def test_the_reference_base_of_a_read_base():
    operations = parse_cigar("10S20M5I20M100N20M10H")
    found = reference_positions(operations, 1001, [0, 9, 10, 29, 30, 34, 35, 54, 55, 74, 75, 84])
    assert found == {10: 1001, 29: 1020, 35: 1021, 54: 1040, 55: 1141, 74: 1160}
    assert reference_positions(operations, 1001, []) == {}
    # hard-clipped bases at the start are counted, as in the read
    assert reference_positions(parse_cigar("200H100M300H"), 1001, [249]) == {249: 1050}


def test_the_probes_lie_further_out_in_the_direction_of_the_transcript():
    assert probes(200, 201, 50, 400) == (150, 251)
    # a read of the other strand holds the transcript backward
    assert probes(201, 200, 50, 400) == (251, 150)
    assert probes(200, 201, 0, 400) == (200, 201)
    # past an end of the read there is no base
    assert probes(30, 31, 50, 400) is None
    assert probes(370, 371, 50, 400) is None
    assert probes(51, 52, 50, 102) == (1, 102)


# ---- the category of one pair of places

INTRON = ("chr1", 1101, 1600, 10)


@pytest.mark.parametrize(
    ("apart", "before", "after", "wanted"),
    [
        # straight on at another place: a copy that the reference has
        (101, ("chr2", 5150), ("chr2", 5251), ("elsewhere", 0)),
        (101, ("chr1", 90150), ("chr1", 90251), ("elsewhere", 0)),
        # straight on through the intron of the junction: the gene itself
        (101, ("chr1", 1550), ("chr1", 1651), ("parent_with_intron", 0)),
        (101, ("chr1", 1300), ("chr1", 1401), ("parent_with_intron", 0)),
        (101, ("chr1", 1050), ("chr1", 1158), ("parent_with_intron", 7)),
        # a jump of the length of the intron, from one exon to the next
        (101, ("chr1", 1050), ("chr1", 1651), ("parent_without_intron", 500)),
        (101, ("chr1", 1651), ("chr1", 1050), ("parent_without_intron", 500)),
        (101, ("chr1", 1050), ("chr1", 1660), ("parent_without_intron", 509)),
        # a jump that is not the intron
        (101, ("chr1", 1050), ("chr1", 1700), ("unclear", 549)),
        (101, ("chr1", 1050), ("chr1", 1351), ("unclear", 200)),
        # the length of the intron, and not across it
        (101, ("chr1", 3050), ("chr1", 3651), ("unclear", 500)),
        (101, ("chr1", 1050), ("chr3", 1651), ("unclear", None)),
        # straight on beside the intron, in an exon of the gene
        (101, ("chr1", 900), ("chr1", 1001), ("elsewhere", 0)),
        (101, ("chr1", 1601), ("chr1", 1702), ("elsewhere", 0)),
        (101, ("chr1", 1000), ("chr1", 1101), ("parent_with_intron", 0)),
    ],
)
def test_the_category_of_two_places(apart, before, after, wanted):
    assert category_of(apart, before, after, *INTRON) == wanted


def test_an_intron_no_longer_than_the_slack_cannot_be_judged():
    assert category_of(101, ("chr1", 1050), ("chr1", 1159), "chr1", 1101, 1108, 10)[0] == "unclear"
    assert category_of(101, ("chr1", 1050), ("chr1", 1151), "chr1", 1101, 1108, 10)[0] == "unclear"
    # with a slack of 0 nothing is allowed
    assert category_of(101, ("chr1", 1550), ("chr1", 1652), "chr1", 1101, 1600, 0) == ("unclear", 1)


# ---- the stage on constructed reads

# Reads of 400 bases or more. In each, where the transcript lies in the read is given.
TRANSCRIPT_RECORDS = {
    # a copy at another place: read bases 101 to 300 are the transcript
    "copy": [record("copy", 0, "t", 1, "100S200M100S")],
    # the same, sequenced from the other strand
    "rev": [record("rev", 16, "t", 1, "100S200M100S")],
    # a read of the gene. Read bases 401 to 500 are the second exon, and the alignment
    # reaches 11 bases further left, across the junction, into the end of the intron
    "parent": [record("parent", 0, "t", 90, "389S111M500S")],
    # a copy that the reference does not have: read bases 201 to 400
    "novel": [record("novel", 0, "t", 1, "200S200M200S")],
    "skip": [record("skip", 0, "t", 1, "200S200M200S")],
    # a read of 60 bases: nothing lies 50 bases out
    "tiny": [record("tiny", 0, "t", 71, "60M")],
    # a read that holds the gene and, further on, a copy
    "both": [
        record("both", 0, "t", 90, "389S111M1500S"),
        record("both", 256, "t", 1, "1300S200M500S"),
    ],
    # a read whose two halves lie on two contigs
    "split": [record("split", 0, "t", 1, "100S200M100S")],
}
GENOME_RECORDS = {
    "copy": [record("copy", 0, "chr2", 5001, "400M")],
    "rev": [record("rev", 16, "chr2", 5001, "400M")],
    "parent": [record("parent", 0, "chr1", 1201, "1000M")],
    # the flanks at the place of the copy, and each exon at the gene, in four records
    "novel": [
        record("novel", 0, "chr3", 7001, "200M400S"),
        record("novel", 2048, "chr1", 1001, "200H100M300H"),
        record("novel", 2048, "chr1", 1601, "300H100M200H"),
        record("novel", 2048, "chr3", 7201, "400H200M"),
    ],
    # both exons at the gene in one record that skips the intron
    "skip": [record("skip", 0, "chr1", 1001, "200S100M500N100M200S")],
    "tiny": [record("tiny", 0, "chr2", 5071, "60M")],
    "both": [
        record("both", 0, "chr1", 1201, "1000M1000S"),
        record("both", 2048, "chr2", 5001, "1200H400M400H"),
    ],
    "split": [
        record("split", 0, "chr2", 5001, "200M200S"),
        record("split", 2048, "chr4", 9001, "200H200M"),
    ],
}
WANTED = {
    "copy": "elsewhere",
    "rev": "elsewhere",
    "parent": "parent_with_intron",
    "novel": "parent_without_intron",
    "skip": "parent_without_intron",
    "tiny": "not_aligned",
    "both": "elsewhere",
    "split": "unclear",
}


def stage(tmp_path, names, genome=None, junctions=JUNCTIONS, **options):
    """Both stages on some of the reads. Returns the rows, the support, and the summary."""
    tmp_path.mkdir(exist_ok=True)
    table = tmp_path / "junctions.tsv"
    table.write_text(junctions)
    transcript = [line for name in names for line in TRANSCRIPT_RECORDS[name]]
    if not (tmp_path / "out/tx").exists():
        write_junction_evidence(transcript, table, tmp_path / "out", "tx")
    if genome is None:
        genome = [line for name in names for line in GENOME_RECORDS[name]]
    prefix = options.pop("prefix", "genome")
    summary = write_genome_evidence(
        genome,
        table,
        tmp_path / "out/tx/tx.junction_evidence.tsv",
        tmp_path / "out",
        prefix,
        **options,
    )
    tables = []
    for name in ("genome_evidence.tsv", "genome_support.tsv"):
        with open(tmp_path / f"out/{prefix}/{prefix}.{name}", newline="") as handle:
            tables.append(list(csv.DictReader(handle, delimiter="\t")))
    return tables[0], tables[1], summary


@pytest.mark.parametrize("name", sorted(WANTED))
def test_each_kind_of_read_by_itself(tmp_path, name):
    rows, support, summary = stage(tmp_path, [name])
    assert {row["category"] for row in rows} <= set(CATEGORIES)
    (junction,) = support
    counts = {category: int(junction[category]) for category in CATEGORIES}
    assert counts == {category: int(category == WANTED[name]) for category in CATEGORIES}
    assert int(junction["supporting_molecules"]) == int(WANTED[name] != "parent_with_intron")
    assert summary.molecules == 1 and summary.evidence_rows == len(rows)


def test_the_rows_say_what_was_looked_up_and_found(tmp_path):
    rows, _support, _summary = stage(tmp_path, ["copy", "rev", "parent", "novel", "tiny"])
    by_name = {row["read_name"]: row for row in rows}
    shown = ("read_base_before", "read_base_after", "probe_before", "probe_after")
    places = ("genome_before", "genome_after", "extra")
    assert [by_name["copy"][c] for c in shown] == ["200", "201", "150", "251"]
    assert [by_name["copy"][c] for c in places] == ["chr2:5150", "chr2:5251", "0"]
    # the read of the other strand holds the transcript backward, and its genome record
    # gives it reversed: the same two places, in the other order
    assert [by_name["rev"][c] for c in shown] == ["201", "200", "251", "150"]
    assert [by_name["rev"][c] for c in places] == ["chr2:5150", "chr2:5251", "0"]
    # the read of the gene runs straight on, from inside the intron into the exon
    assert [by_name["parent"][c] for c in shown] == ["400", "401", "350", "451"]
    assert [by_name["parent"][c] for c in places] == ["chr1:1550", "chr1:1651", "0"]
    # the copy that the reference lacks: one base in each exon, in two records
    assert [by_name["novel"][c] for c in places] == ["chr1:1050", "chr1:1651", "500"]
    assert [by_name["tiny"][c] for c in (*shown[2:], *places)] == ["."] * 5
    for row in rows:
        assert (row["contig"], row["intron_start"], row["intron_end"]) == ("chr1", "1101", "1600")


def test_only_a_read_that_holds_the_intron_is_left_out(tmp_path):
    rows, support, summary = stage(tmp_path, sorted(WANTED), min_support=8)
    (junction,) = support
    assert junction["molecules"] == "8" and junction["supporting_molecules"] == "7"
    assert (junction["met_min_support_before"], junction["meets_min_support"]) == ("yes", "no")
    assert summary.junctions_meeting_min_support_before == 1
    assert summary.junctions_meeting_min_support == 0
    assert summary.junctions_no_longer_meeting_min_support == 1
    assert (summary.genes_meeting_min_support_before, summary.genes_meeting_min_support) == (1, 0)
    # the read that holds the gene and a copy has a row of each, and counts
    both = sorted(row["category"] for row in rows if row["read_name"] == "both")
    assert both == ["elsewhere", "parent_with_intron"]
    assert summary.rows_by_category["parent_with_intron"] == 2
    assert summary.molecule_junctions_by_category == {
        "elsewhere": 3,
        "parent_without_intron": 2,
        "unclear": 1,
        "not_aligned": 1,
        "parent_with_intron": 1,
    }
    written = json.loads((tmp_path / "out/genome/genome.genome_evidence.summary.json").read_text())
    assert (written["probe"], written["slack"], written["min_support"]) == (50, 10, 8)
    assert written["schema_version"] == 4


def test_a_smaller_probe_reaches_into_short_reads(tmp_path):
    # 20 bases out, the read of 60 bases can be looked up
    rows, _support, _summary = stage(tmp_path / "short", ["tiny"], probe=20)
    assert [(row["probe_before"], row["probe_after"], row["category"]) for row in rows] == [
        ("10", "51", "elsewhere")
    ]
    # right at the junction, this read of the gene still runs straight on
    rows, _support, _summary = stage(tmp_path / "gene", ["parent"], probe=0)
    assert [(row["probe_before"], row["probe_after"], row["category"]) for row in rows] == [
        ("400", "401", "parent_with_intron")
    ]


def test_a_probe_base_that_is_not_aligned_is_tried_further_out(tmp_path):
    # read base 150 is inserted in the genome record, and so is 149
    genome = [record("copy", 0, "chr2", 5001, "148M2I250M")]
    rows, _support, _summary = stage(tmp_path, ["copy"], genome=genome)
    (row,) = rows
    assert (row["probe_before"], row["probe_after"]) == ("148", "253")
    assert (row["genome_before"], row["genome_after"], row["extra"]) == (
        "chr2:5148",
        "chr2:5251",
        "-2",
    )
    assert row["category"] == "elsewhere"
    # four distances are tried, and then the row is not_aligned
    genome = [record("copy", 0, "chr2", 5001, "140M10I250M")]
    rows, _support, _summary = stage(tmp_path, ["copy"], genome=genome, prefix="longer")
    assert [row["category"] for row in rows] == ["not_aligned"]


def test_records_that_are_not_used(tmp_path):
    genome = [
        "@SQ\tSN:chr1\tLN:99999\n",
        # a secondary record that would say otherwise
        record("copy", 256, "chr1", 1051, "400M"),
        record("copy", 0, "chr2", 5001, "400M"),
        # another read under the same name: 300 bases
        record("copy", 2048, "chr1", 1051, "300M"),
        record("copy", 4, "*", 0, "*"),
        record("stranger", 0, "chr1", 1051, "400M"),
        "\n",
    ]
    rows, _support, summary = stage(tmp_path, ["copy"], genome=genome)
    assert [row["category"] for row in rows] == ["elsewhere"]
    assert summary.genome_records == 5
    assert summary.genome_records_secondary == 1
    assert summary.genome_records_of_another_length == 1
    assert summary.genome_records_unmapped == 1
    assert summary.genome_records_of_other_reads == 1
    assert summary.genome_records_used == 1
    assert summary.molecules_with_a_genome_record == 1


def test_a_read_without_a_genome_record_counts(tmp_path):
    genome = GENOME_RECORDS["copy"]
    rows, support, summary = stage(tmp_path, ["copy", "parent"], genome=genome)
    assert {row["read_name"]: row["category"] for row in rows} == {
        "copy": "elsewhere",
        "parent": "not_aligned",
    }
    assert support[0]["supporting_molecules"] == "2"
    assert (summary.molecules, summary.molecules_with_a_genome_record) == (2, 1)


def test_read_groups_and_mates_are_part_of_the_read(tmp_path):
    table = tmp_path / "junctions.tsv"
    table.write_text(JUNCTIONS)
    transcript = [
        record("pair", 0x40 | 0x1, "t", 1, "100S200M100S").rstrip("\n") + "\tRG:Z:a\n",
        record("pair", 0x80 | 0x1, "t", 90, "389S111M500S").rstrip("\n") + "\tRG:Z:a\n",
    ]
    write_junction_evidence(transcript, table, tmp_path / "out", "tx")
    genome = [
        record("pair", 0x40 | 0x1, "chr2", 5001, "400M").rstrip("\n") + "\tRG:Z:a\n",
        record("pair", 0x80 | 0x1, "chr1", 1201, "1000M").rstrip("\n") + "\tRG:Z:a\n",
        # the same name in another read group is another read
        record("pair", 0x40 | 0x1, "chr1", 1051, "400M").rstrip("\n") + "\tRG:Z:b\n",
    ]
    evidence = tmp_path / "out/tx/tx.junction_evidence.tsv"
    summary = write_genome_evidence(genome, table, evidence, tmp_path / "out", "genome")
    with open(tmp_path / "out/genome/genome.genome_evidence.tsv", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert sorted((row["mate"], row["category"]) for row in rows) == [
        ("1", "elsewhere"),
        ("2", "parent_with_intron"),
    ]
    # the two mates are one molecule, and one of them counts
    assert summary.molecules == 1
    assert summary.molecule_junctions_by_category["elsewhere"] == 1
    assert summary.molecule_junctions_by_category["parent_with_intron"] == 0
    assert summary.genome_records_of_other_reads == 1


def test_inputs_that_do_not_belong_together_are_errors(tmp_path):
    with pytest.raises(GenomeEvidenceError, match="none of the 1 genome alignment records"):
        stage(tmp_path, ["copy"], genome=GENOME_RECORDS["parent"])
    # a junction table without the places of the introns, as the legacy table is
    legacy = "\n".join("\t".join(line.split("\t")[:4]) for line in JUNCTIONS.splitlines()) + "\n"
    (tmp_path / "legacy.tsv").write_text(legacy)
    evidence = tmp_path / "out/tx/tx.junction_evidence.tsv"
    with pytest.raises(GenomeEvidenceError, match="missing column.*contig"):
        write_genome_evidence([], tmp_path / "legacy.tsv", evidence, tmp_path / "out", "a")
    # an evidence table from before the stage said where the junction lies in the read
    header, *lines = evidence.read_text().splitlines()
    keep = [i for i, name in enumerate(header.split("\t")) if not name.startswith("read_base_")]
    old = ["\t".join(line.split("\t")[i] for i in keep) for line in (header, *lines)]
    (tmp_path / "old.tsv").write_text("\n".join(old) + "\n")
    with pytest.raises(GenomeEvidenceError, match="read_base_before"):
        write_genome_evidence(
            [], tmp_path / "junctions.tsv", tmp_path / "old.tsv", tmp_path / "out", "b"
        )
    # a junction of the evidence that the table does not have
    (tmp_path / "other.tsv").write_text(JUNCTIONS.replace("\tt\t1\t", "\tt\t2\t"))
    with pytest.raises(GenomeEvidenceError, match="t junction 1 is not in"):
        write_genome_evidence([], tmp_path / "other.tsv", evidence, tmp_path / "out", "c")
    for options in ({"probe": -1}, {"slack": -1}, {"min_support": 0}):
        with pytest.raises(GenomeEvidenceError):
            write_genome_evidence(
                [], tmp_path / "junctions.tsv", evidence, tmp_path / "out", "d", **options
            )
    with pytest.raises(GenomeEvidenceError, match="expected at least 11"):
        write_genome_evidence(
            ["copy\t0\tchr2\n"], tmp_path / "junctions.tsv", evidence, tmp_path / "out", "e"
        )
    # nothing was written by any of them
    assert sorted(path.name for path in (tmp_path / "out").iterdir()) == ["tx"]


def test_an_evidence_table_without_rows_is_not_an_error(tmp_path):
    table = tmp_path / "junctions.tsv"
    table.write_text(JUNCTIONS)
    write_junction_evidence([record("far", 0, "t", 120, "80M")], table, tmp_path / "out", "tx")
    evidence = tmp_path / "out/tx/tx.junction_evidence.tsv"
    summary = write_genome_evidence(
        GENOME_RECORDS["copy"], table, evidence, tmp_path / "out", "genome"
    )
    assert (summary.evidence_rows, summary.junctions_with_support_before) == (0, 0)
    assert summary.genome_records_of_other_reads == 1


def test_the_command_line(tmp_path, capsys):
    table = tmp_path / "junctions.tsv"
    table.write_text(JUNCTIONS)
    names = ["copy", "parent"]
    (tmp_path / "tx.sam").write_text("".join(line for n in names for line in TRANSCRIPT_RECORDS[n]))
    (tmp_path / "genome.sam").write_text("".join(line for n in names for line in GENOME_RECORDS[n]))
    out = str(tmp_path / "out")
    assert (
        cli.main(
            ["junction-evidence", "-j", str(table), "-s", str(tmp_path / "tx.sam"), "-o", out]
            + ["--prefix", "tx", "--min-support", "2"]
        )
        == 0
    )
    arguments = ["genome-evidence", "-j", str(table), "-o", out, "--min-support", "2"]
    arguments += ["-e", str(tmp_path / "out/tx/tx.junction_evidence.tsv")]
    arguments += ["-s", str(tmp_path / "genome.sam")]
    capsys.readouterr()
    assert cli.main([*arguments, "--prefix", "genome"]) == 0
    said = capsys.readouterr().err
    assert "1 pairs of a molecule and a junction hold the intron" in said
    assert "at least 2 supporting molecules: 0, of 1 before" in said
    # a directory that holds results is not written into again
    assert cli.main([*arguments, "--prefix", "genome"]) == 2
    assert "already exists" in capsys.readouterr().err
    assert cli.main([*arguments, "--prefix", "wide", "--probe", "5000"]) == 0
    assert "of 1 before" in capsys.readouterr().err
    support = (tmp_path / "out/wide/wide.genome_support.tsv").read_text().splitlines()
    assert support[1].split("\t")[-3:] == ["2", "yes", "yes"]


# ---- the reads behind the defect


def test_the_saved_parent_reads_hold_the_intron(tmp_path):
    """The 23 reads of the gene that support a junction of tx017 (see the README there).

    The evidence stage counts all 23, as the legacy script does. Their genome
    alignments show that each of them runs straight on through the intron, and none
    is left.
    """
    table = ARTIFACT_DATA / "junctions.genome.tsv"
    lines = (ARTIFACT_DATA / "alignments.sam").read_text().splitlines(keepends=True)
    before = write_junction_evidence(lines, table, tmp_path / "out", "tx")
    assert before.junctions_meeting_min_support == 1 and before.supporting_molecules == 23
    genome = (ARTIFACT_DATA / "genome.sam").read_text().splitlines(keepends=True)
    evidence = tmp_path / "out/tx/tx.junction_evidence.tsv"
    summary = write_genome_evidence(genome, table, evidence, tmp_path / "out", "genome")
    assert summary.molecules == summary.molecules_with_a_genome_record == 23
    assert summary.molecule_junctions_by_category == {
        "elsewhere": 0,
        "parent_without_intron": 0,
        "unclear": 0,
        "not_aligned": 0,
        "parent_with_intron": 23,
    }
    assert summary.junctions_meeting_min_support_before == 1
    assert summary.junctions_meeting_min_support == 0
    with open(tmp_path / "out/genome/genome.genome_support.tsv", newline="") as handle:
        (junction,) = csv.DictReader(handle, delimiter="\t")
    assert (junction["transcript_id"], junction["junction_position"]) == ("tx017", "819")
    assert (junction["molecules"], junction["supporting_molecules"]) == ("23", "0")


HAND_READS = Path(__file__).parent / "data/run003_hand_reads"
CHOSEN = Path(__file__).resolve().parents[1] / "docs/dev/run-reports/003/hand-reads/chosen.json"


def test_the_twenty_real_reads_that_run_003_looked_at_by_hand(tmp_path):
    """Real reads of a fly, with the alignments of run 001 (see the README there).

    Run 003 found, read by read, that the ten reads at ``parent_only`` junctions hold
    the intron at the parent gene and that the ten at ``distant`` junctions align
    somewhere else. The stage says the same of all twenty.
    """
    chosen = json.loads(CHOSEN.read_text())
    assert len(chosen) == 20
    header = "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
    lines = {header + "intron_start\tintron_end\tintron_length": None}
    for read in chosen:
        values = [read[name] for name in ("gene_id", "transcript_id", "junction_index")]
        values += [read["junction_position"], read["contig"], "."]
        values += [read["intron_start"], read["intron_end"]]
        values += [read["intron_end"] - read["intron_start"] + 1]
        lines["\t".join(map(str, values))] = None
    table = tmp_path / "junctions.tsv"
    table.write_text("\n".join(lines) + "\n")
    transcript = (HAND_READS / "transcript.sam").read_text().splitlines(keepends=True)
    before = write_junction_evidence(transcript, table, tmp_path / "out", "tx")
    assert (before.evidence_rows, before.supporting_molecules) == (20, 20)
    genome = (HAND_READS / "genome.sam").read_text().splitlines(keepends=True)
    evidence = tmp_path / "out/tx/tx.junction_evidence.tsv"
    summary = write_genome_evidence(genome, table, evidence, tmp_path / "out", "genome")
    assert (summary.genome_records, summary.genome_records_secondary) == (26, 5)
    assert summary.genome_records_used == 21 and summary.genome_records_of_another_length == 0
    with open(tmp_path / "out/genome/genome.genome_evidence.tsv", newline="") as handle:
        category = {row["read_name"]: row for row in csv.DictReader(handle, delimiter="\t")}
    for read in chosen:
        row = category[read["read_name"]]
        if read["set"].startswith("parent_only"):
            assert read["junction_majority_class"] == "intron_present"
            assert row["category"] == "parent_with_intron", read["read_name"]
            # the two read bases lie on either side of an end of the intron
            places = sorted(
                int(row[name].split(":")[1]) for name in ("genome_before", "genome_after")
            )
            ends = (read["intron_start"], read["intron_end"])
            assert any(places[0] <= end <= places[1] for end in ends), read["read_name"]
        else:
            assert read["set"] == "distant"
            assert row["category"] == "elsewhere", read["read_name"]
        assert abs(int(row["extra"])) <= 2
    assert summary.molecule_junctions_by_category["parent_with_intron"] == 10
    assert summary.molecule_junctions_by_category["elsewhere"] == 10
