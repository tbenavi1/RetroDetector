"""Junctions whose intron is too short to tell a spliced copy from the gene itself.

A read from the parent gene holds the intron, which an alignment to the spliced
transcript shows as inserted bases at the junction. The evidence rule accepts up to
``max_insertions`` inserted bases. So when an annotated intron is that short, the intact
gene passes the rule, and support for the junction means nothing. Annotations do contain
such introns: HPC run 002 counted 37 of 10 bases or fewer in GENCODE v50, 243 in the NCBI
human annotation, 28 in Arabidopsis, and 2 in the NCBI fly GFF3
(``docs/dev/run-reports/002``).

Every test here has two reads at a junction, with exactly ``OVERHANG`` aligned bases on
each side:

* the *intact parent*: the read holds the intron, written as an insertion
* the *spliced control*: the read has no intron, as in a retrocopy
"""

from __future__ import annotations

import csv
import io
import json
from pathlib import Path

import pytest

from retrodetector.annotation import prepare_annotation
from retrodetector.cli import main
from retrodetector.junction_evidence import (
    EvidenceError,
    TranscriptJunctions,
    direct_evidence,
    junction_informative,
    load_junctions,
    write_junction_evidence,
)

OVERHANG = 10
JUNCTION = 50  # transcript position of the last base before the junction


def sam(name: str, transcript_id: str, cigar: str, position: int = JUNCTION - OVERHANG + 1) -> str:
    return f"{name}\t0\t{transcript_id}\t{position}\t60\t{cigar}\t*\t0\t0\t*\t*\n"


def intact_parent(transcript_id: str, intron: int, name: str = "parent") -> str:
    """Ten aligned bases, the whole intron as an insertion, ten aligned bases."""
    return sam(name, transcript_id, f"{OVERHANG}M{intron}I{OVERHANG}M")


def spliced_control(transcript_id: str, name: str = "spliced") -> str:
    return sam(name, transcript_id, f"{2 * OVERHANG}M")


def table(path: Path, introns: dict[str, int | str | None], gene: str = "gene") -> Path:
    """One junction per transcript at JUNCTION. None leaves the intron_length column out."""
    with_length = not all(value is None for value in introns.values())
    header = "gene_id\ttranscript_id\tjunction_index\tjunction_position"
    lines = [header + ("\tintron_length" if with_length else "")]
    for transcript_id, intron in introns.items():
        row = f"{gene}_{transcript_id}\t{transcript_id}\t1\t{JUNCTION}"
        lines.append(row + (f"\t{'' if intron is None else intron}" if with_length else ""))
    path.write_text("\n".join(lines) + "\n")
    return path


def read_table(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def run(tmp_path: Path, records: str, introns: dict, **options):
    summary = write_junction_evidence(
        io.StringIO(records),
        table(tmp_path / "junctions.tsv", introns),
        tmp_path / "out",
        "s",
        junction_overhang=OVERHANG,
        **{"min_support": 1, **options},
    )
    evidence = read_table(tmp_path / "out/s/s.junction_evidence.tsv")
    support = {
        row["transcript_id"]: row for row in read_table(tmp_path / "out/s/s.junction_support.tsv")
    }
    return summary, evidence, support


def test_the_class_follows_the_intron_length_and_the_allowance():
    assert junction_informative(1, 10) == "no"
    assert junction_informative(10, 10) == "no"
    assert junction_informative(11, 10) == "yes"
    assert junction_informative(11, 11) == "no"
    assert junction_informative(1, 0) == "yes"  # no insertion is allowed, so none can pass
    assert junction_informative(None, 10) == "unknown"


@pytest.mark.parametrize("allowance", [0, 5, 10, 12])
def test_an_intact_parent_passes_exactly_up_to_the_allowance(allowance):
    """The reason for the class: the raw rule, at the boundary, for several settings."""
    at, above = max(allowance, 1), allowance + 1
    junctions = {
        "at": TranscriptJunctions("g", ((1, JUNCTION),), (at,)),
        "above": TranscriptJunctions("g", ((1, JUNCTION),), (above,)),
    }
    records = (
        intact_parent("at", at)
        + spliced_control("at")
        + intact_parent("above", above)
        + spliced_control("above")
    )
    rows = list(direct_evidence(io.StringIO(records), junctions, OVERHANG, allowance))
    found = {(row.transcript_id, row.read_name) for row in rows}
    # an intron longer than the allowance: only the spliced read is evidence
    assert ("above", "spliced") in found and ("above", "parent") not in found
    assert {row.junction_informative for row in rows if row.transcript_id == "above"} == {"yes"}
    if allowance == 0:
        # with no insertion allowed, a 1-base intron already keeps the parent out
        assert ("at", "parent") not in found
        assert {row.junction_informative for row in rows if row.transcript_id == "at"} == {"yes"}
    else:
        # an intron at the allowance: the intact parent is indistinguishable from the copy
        assert {("at", "parent"), ("at", "spliced")} <= found
        assert {row.junction_informative for row in rows if row.transcript_id == "at"} == {"no"}
    for row in rows:
        assert (row.window_aligned_left, row.window_aligned_right) == (OVERHANG, OVERHANG)


def test_the_default_boundary_is_ten_and_eleven(tmp_path):
    """The pair the review asked for, through the whole command, with default settings."""
    records = (
        intact_parent("ten", 10)
        + spliced_control("ten")
        + intact_parent("eleven", 11)
        + spliced_control("eleven")
    )
    summary, evidence, support = run(tmp_path, records, {"ten": 10, "eleven": 11})
    assert summary.max_insertions == 10
    # the raw observations are all there, with the length and the class beside them
    assert [
        (
            r["transcript_id"],
            r["read_name"],
            r["window_inserted"],
            r["intron_length"],
            r["junction_informative"],
        )
        for r in evidence
    ] == [
        ("ten", "parent", "10", "10", "no"),
        ("ten", "spliced", "0", "10", "no"),
        ("eleven", "spliced", "0", "11", "yes"),
    ]
    # counted, and not called
    assert (support["ten"]["supporting_molecules"], support["ten"]["junction_informative"]) == (
        "2",
        "no",
    )
    assert support["ten"]["meets_min_support"] == "no"
    assert (support["eleven"]["supporting_molecules"], support["eleven"]["meets_min_support"]) == (
        "1",
        "yes",
    )
    assert summary.junctions_meeting_min_support == 1
    assert summary.genes_meeting_min_support == 1
    assert summary.junctions_in_junction_table == 2
    assert summary.uninformative_junctions_in_junction_table == 1
    assert summary.uninformative_junctions_with_support == 1
    assert summary.uninformative_junctions_reaching_min_support == 1
    assert summary.junctions_with_unknown_intron_length == 0


@pytest.mark.parametrize("allowance", [5, 12])
def test_changing_the_allowance_moves_the_boundary(tmp_path, allowance):
    introns = {"at": allowance, "above": allowance + 1}
    records = "".join(
        intact_parent(name, intron) + spliced_control(name) for name, intron in introns.items()
    )
    summary, evidence, support = run(tmp_path, records, introns, max_insertions=allowance)
    assert {(r["transcript_id"], r["read_name"]) for r in evidence} == {
        ("at", "parent"),
        ("at", "spliced"),
        ("above", "spliced"),
    }
    assert (support["at"]["junction_informative"], support["at"]["meets_min_support"]) == (
        "no",
        "no",
    )
    assert (support["above"]["junction_informative"], support["above"]["meets_min_support"]) == (
        "yes",
        "yes",
    )
    assert summary.uninformative_junctions_in_junction_table == 1


def test_uninformative_junctions_can_be_counted_on_request(tmp_path):
    records = intact_parent("ten", 10) + spliced_control("ten")
    summary, _evidence, support = run(tmp_path, records, {"ten": 10}, count_uninformative=True)
    assert support["ten"]["junction_informative"] == "no"
    assert support["ten"]["meets_min_support"] == "yes"
    assert summary.count_uninformative_junctions is True
    assert summary.junctions_meeting_min_support == 1
    assert summary.uninformative_junctions_reaching_min_support == 1


def test_a_gene_is_still_called_through_its_other_junctions(tmp_path):
    """Only the short intron is set aside. The gene keeps the evidence of the long one."""
    path = tmp_path / "junctions.tsv"
    path.write_text(
        "gene_id\ttranscript_id\tjunction_index\tjunction_position\tintron_length\n"
        "PTEN\ttx\t1\t50\t1\n"
        "PTEN\ttx\t2\t150\t3000\n"
    )
    # twelve reads of a retrocopy span both junctions, and twelve parent reads hold the
    # 1-base intron and stop before the second junction
    records = "".join(sam(f"copy{i}", "tx", "200M", position=1) for i in range(12))
    records += "".join(sam(f"parent{i}", "tx", "50M1I49M", position=1) for i in range(12))
    summary = write_junction_evidence(io.StringIO(records), path, tmp_path / "out", "s")
    first, second = read_table(tmp_path / "out/s/s.junction_support.tsv")
    assert (first["supporting_molecules"], first["junction_informative"]) == ("24", "no")
    assert first["meets_min_support"] == "no"
    assert (second["supporting_molecules"], second["meets_min_support"]) == ("12", "yes")
    assert summary.genes_meeting_min_support == 1
    assert summary.junctions_meeting_min_support == 1


def test_a_table_without_intron_lengths_is_reported_as_unknown(tmp_path, capsys):
    """Older or hand-made tables: nothing is set aside, and the summary and a warning say so."""
    records = intact_parent("old", 10) + spliced_control("old")
    summary, evidence, support = run(tmp_path, records, {"old": None})
    assert {row["junction_informative"] for row in evidence} == {"unknown"}
    assert {row["intron_length"] for row in evidence} == {""}
    assert support["old"]["junction_informative"] == "unknown"
    assert support["old"]["meets_min_support"] == "yes"
    assert summary.junctions_with_unknown_intron_length == 1
    assert summary.uninformative_junctions_in_junction_table == 0

    alignments = tmp_path / "reads.sam"
    alignments.write_text(records)
    arguments = [
        "junction-evidence",
        "--junctions",
        str(tmp_path / "junctions.tsv"),
        "--sam",
        str(alignments),
        "--outdir",
        str(tmp_path / "cli"),
        "--prefix",
        "s",
        "--min-support",
        "1",
    ]
    assert main(arguments) == 0
    assert "gives no intron length for 1 junctions" in capsys.readouterr().err


def test_a_single_missing_length_is_unknown_and_a_bad_one_is_an_error(tmp_path):
    loaded = load_junctions(table(tmp_path / "mixed.tsv", {"known": 7, "blank": None}))
    assert loaded["known"].intron_lengths == (7,) and loaded["blank"].intron_lengths == (None,)
    for bad in ("0", "-3", "ten", "1.5"):
        with pytest.raises(EvidenceError, match="line 2: intron_length must be a positive"):
            load_junctions(table(tmp_path / "bad.tsv", {"tx": bad}))


def test_lengths_stay_with_their_junctions_whatever_the_row_order(tmp_path):
    path = tmp_path / "shuffled.tsv"
    path.write_text(
        "gene_id\ttranscript_id\tjunction_index\tjunction_position\tintron_length\n"
        "g2\tsecond\t2\t90\t7\n"
        "g1\tfirst\t3\t300\t33\n"
        "g2\tsecond\t1\t40\t\n"
        "g1\tfirst\t1\t100\t11\n"
        "g1\tfirst\t2\t200\t22\n"
    )
    loaded = load_junctions(path)
    # transcripts in the order they first appear, junctions by index
    assert list(loaded) == ["second", "first"]
    assert loaded["first"] == TranscriptJunctions(
        "g1", ((1, 100), (2, 200), (3, 300)), (11, 22, 33)
    )
    assert loaded["second"] == TranscriptJunctions("g2", ((1, 40), (2, 90)), (None, 7))
    assert loaded["second"].intron_length(2) == 7 and loaded["second"].intron_length(1) is None


def test_the_command_line_reports_what_was_set_aside(tmp_path, capsys):
    records = intact_parent("ten", 10) + spliced_control("ten") + spliced_control("eleven")
    alignments = tmp_path / "reads.sam"
    alignments.write_text(records)
    arguments = [
        "junction-evidence",
        "--junctions",
        str(table(tmp_path / "junctions.tsv", {"ten": 10, "eleven": 11})),
        "--sam",
        str(alignments),
        "--min-support",
        "1",
        "--outdir",
        str(tmp_path / "out"),
    ]
    assert main([*arguments, "--prefix", "default"]) == 0
    message = capsys.readouterr().err
    assert "1 of 2 junctions have an annotated intron of at most 10 bases" in message
    assert "reported and not called" in message
    assert "With support: 1. Reaching the minimum support: 1." in message
    written = json.loads(
        (tmp_path / "out/default/default.junction_evidence.summary.json").read_text()
    )
    assert written["junctions_meeting_min_support"] == 1
    assert written["count_uninformative_junctions"] is False

    assert main([*arguments, "--prefix", "counted", "--count-uninformative-junctions"]) == 0
    assert "--count-uninformative-junctions" in capsys.readouterr().err
    counted = json.loads(
        (tmp_path / "out/counted/counted.junction_evidence.summary.json").read_text()
    )
    assert counted["junctions_meeting_min_support"] == 2

    # raising the allowance to 11 makes the second junction uninformative as well
    assert main([*arguments, "--prefix", "wider", "--max-insertions", "11"]) == 0
    assert (
        "2 of 2 junctions have an annotated intron of at most 11 bases" in capsys.readouterr().err
    )


def test_annotation_and_coordinates_are_kept_for_a_two_base_intron(tmp_path):
    """From an annotation with a 2-base intron to the class of its junction."""
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr1\n" + "ACGT" * 100 + "\n")
    annotation = tmp_path / "genes.gtf"
    exons = [(1, 50), (53, 100), (201, 250)]  # introns of 2 and 100 bases
    annotation.write_text(
        "".join(
            f'chr1\tx\texon\t{start}\t{end}\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
            for start, end in exons
        )
    )
    summary = prepare_annotation(genome, annotation, tmp_path / "ref")
    assert summary.junctions == 2
    rows = read_table(tmp_path / "ref/annotation/annotation.junctions.tsv")
    # the annotation step keeps both junctions, with their coordinates and lengths
    assert [
        (r["junction_position"], r["intron_start"], r["intron_end"], r["intron_length"])
        for r in rows
    ] == [
        ("50", "51", "52", "2"),
        ("98", "101", "200", "100"),
    ]
    fasta = (tmp_path / "ref/annotation/annotation.multiexon.fa").read_text().split("\n", 1)[1]
    assert len(fasta.replace("\n", "")) == 148
    junctions = load_junctions(tmp_path / "ref/annotation/annotation.junctions.tsv")
    assert junctions["t1"].intron_lengths == (2, 100)
    assert [junction_informative(length, 10) for length in junctions["t1"].intron_lengths] == [
        "no",
        "yes",
    ]


def test_exon_lengths_are_passed_on_and_nothing_is_left_out_for_them(tmp_path):
    """A junction next to an exon of a few bases is hard to judge from an alignment of
    the transcript to an assembly. For reads, nothing is known yet either way, so the
    two lengths go into both tables and every row is kept."""
    path = tmp_path / "junctions.tsv"
    header = "gene_id\ttranscript_id\tjunction_index\tjunction_position\tintron_length"
    rows = ("g\ttx\t1\t50\t800", "g\ttx\t2\t58\t900", "g\ttx\t3\t150\t700")
    exons = ((50, 8), (8, 92), (92, 50))
    path.write_text(
        header
        + "\tleft_exon_length\tright_exon_length\n"
        + "".join(
            f"{row}\t{left}\t{right}\n" for row, (left, right) in zip(rows, exons, strict=True)
        )
    )
    assert load_junctions(path)["tx"].exon_lengths == exons
    records = "".join(sam(f"copy{i}", "tx", "200M", position=1) for i in range(12))
    summary = write_junction_evidence(io.StringIO(records), path, tmp_path / "out", "s")
    support = read_table(tmp_path / "out/s/s.junction_support.tsv")
    assert [(row["left_exon_length"], row["right_exon_length"]) for row in support] == [
        ("50", "8"),
        ("8", "92"),
        ("92", "50"),
    ]
    # all three junctions count, also the two at the exon of 8 bases
    assert [row["meets_min_support"] for row in support] == ["yes"] * 3
    assert summary.junctions_meeting_min_support == 3
    evidence = read_table(tmp_path / "out/s/s.junction_evidence.tsv")
    assert len(evidence) == 36
    assert {
        (row["junction_index"], row["left_exon_length"], row["right_exon_length"])
        for row in evidence
    } == {("1", "50", "8"), ("2", "8", "92"), ("3", "92", "50")}
    # a table without the two columns: empty values, and the same counts
    path.write_text(header + "\n" + "".join(row + "\n" for row in rows))
    assert load_junctions(path)["tx"].exon_lengths == ()
    again = write_junction_evidence(io.StringIO(records), path, tmp_path / "old", "s")
    support = read_table(tmp_path / "old/s/s.junction_support.tsv")
    assert {(row["left_exon_length"], row["right_exon_length"]) for row in support} == {("", "")}
    assert again.junctions_meeting_min_support == 3
    # one value missing is unknown for that exon, and a bad one is an error
    path.write_text(header + "\tleft_exon_length\tright_exon_length\n" + rows[0] + "\t50\t\n")
    assert load_junctions(path)["tx"].exon_lengths == ((50, None),)
    for bad in ("0", "-3", "ten"):
        path.write_text(
            header + "\tleft_exon_length\tright_exon_length\n" + rows[0] + f"\t50\t{bad}\n"
        )
        with pytest.raises(EvidenceError, match="line 2: right_exon_length must be a positive"):
            load_junctions(path)
