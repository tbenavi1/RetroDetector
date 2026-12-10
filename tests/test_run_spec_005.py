"""The scripts of run specification 005.

They describe what the two truth-set scripts wrote: the control by the length of the
exons at a junction, each place by what makes it hard to judge, each flank by the rule
it met in its own assembly, the introns that one assembly lacks, and a second look at
places without a junction row in the other assembly. None of them changes a state or a
threshold.

Several tests are cases that the review agent built against the first version of these
scripts. Each one says so.
"""

from __future__ import annotations

import csv
import json
import random
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
from assembly_truth import (
    ASSEMBLIES,
    SCRIPT,
    alleles_at,
    flank_alignments,
    junction_rows,
    places_of,
    read_rows,
    transcript_alignments,
)
from test_truth_locus_alleles import place_row, sam, write_places
from test_truth_short_exons import both_scripts, build

from retrodetector.annotation import prepare_annotation
from retrodetector.simulate import Scenario, write_simulation

REPOSITORY = Path(__file__).resolve().parents[1]
SCRIPTS = REPOSITORY / "docs/dev/run-specs/005"
SUMMARY_004 = REPOSITORY / "docs/dev/run-specs/004/junction_table_summary.py"
COMPARE_004 = REPOSITORY / "docs/dev/run-specs/004/compare_places.py"
REPORT_004 = REPOSITORY / "docs/dev/run-reports/004"


def run(script: str, *arguments) -> subprocess.CompletedProcess:
    command = [sys.executable, str(SCRIPTS / script), *map(str, arguments)]
    return subprocess.run(command, capture_output=True, text=True, check=False)


def table(path: Path, header: str, rows: list[tuple]) -> Path:
    lines = ["\t".join(header.split())] + ["\t".join(map(str, row)) for row in rows]
    path.write_text("\n".join(lines) + "\n")
    return path


def by(path: Path, *keys: str) -> dict:
    return {tuple(row[key] for key in keys): row for row in read_rows(path)}


# ---- the control by exon length

PER_JUNCTION = (
    "gene_id transcript_id junction_index intron_length left_exon_length right_exon_length "
    "set_aside"
)
ROWS_AT_GENE = "transcript_id junction_index state at_annotated_locus"


def test_the_control_is_counted_by_the_shorter_exon_and_its_kind(tmp_path):
    rows = [
        # exons of 100, 12, 100, and 30 bases: the exon of 12 is internal, and the one
        # of 30 is the last of its transcript
        ("g", "t", 1, 500, 100, 12, "short_adjacent_exon"),
        ("g", "t", 2, 500, 12, 100, "short_adjacent_exon"),
        ("g", "t", 3, 500, 100, 30, "."),
        # two exons, of 15 and 200 bases: the short one is the first
        ("h", "u", 1, 500, 15, 200, "short_adjacent_exon"),
        # a tie goes to the exon before the junction, which is the first here
        ("i", "v", 1, 8, 60, 60, "."),
        ("i", "v", 2, 500, 60, 60, "."),
    ]
    per_junction = table(tmp_path / "rows.per_junction.tsv", PER_JUNCTION, rows)
    control = table(
        tmp_path / "control.tsv",
        "outcome gene_id transcript_id junction_index",
        [
            ("no_intron_at_gene", "g", "t", 1),
            ("other_gap_at_gene", "g", "t", 2),
            ("exact_after_shift", "h", "u", 1),
            ("uninformative", "i", "v", 1),
        ],
    )
    # the rows at the genes. The third junction of t has its intron in one row and
    # lacks it in another, which is the review agent's case: its outcome is exact, and
    # it still makes a false place at the gene.
    rows = table(
        tmp_path / "rows.junctions.tsv",
        ROWS_AT_GENE,
        [
            ("t", 1, "no_intron", "yes"),
            ("t", 2, "other_gap", "yes"),
            ("t", 3, "intron_like", "yes"),
            ("t", 3, "no_intron", "yes"),
            ("u", 1, "intron_like", "yes"),
            # a row without the intron that is not at the gene is a candidate copy
            ("u", 1, "no_intron", "no"),
            ("v", 2, "intron_like", "yes"),
        ],
    )
    done = run("control_by_exon_length.py", per_junction, control, rows, tmp_path / "out")
    assert done.returncode == 0, done.stderr
    lengths = by(tmp_path / "out.by_length.tsv", "kind", "shorter_exon")
    short = lengths[("all", "10-14")]
    assert (short["any_no_intron_at_gene"], short["right_and_any_no_intron_at_gene"]) == ("1", "0")
    last = lengths[("terminal", "30-39")]
    assert (last["exact"], last["any_no_intron_at_gene"]) == ("1", "1")
    assert last["right_and_any_no_intron_at_gene"] == "1"
    assert lengths[("terminal", "15-19")]["any_no_intron_at_gene"] == "0"
    assert (short["junctions"], short["right"]) == ("2", "0")
    assert (short["no_intron_at_gene"], short["other_gap_at_gene"]) == ("1", "1")
    assert lengths[("internal", "10-14")] == {**short, "kind": "internal"}
    assert lengths[("terminal", "10-14")]["junctions"] == "0"
    assert (lengths[("terminal", "15-19")]["right"], lengths[("terminal", "30-39")]["exact"]) == (
        "1",
        "1",
    )
    # the two junctions between exons of 60 bases: the first is terminal by its exon
    # before, and the second internal
    assert lengths[("terminal", "50-99")]["uninformative"] == "1"
    assert lengths[("internal", "50-99")]["exact"] == "1"
    assert sum(int(row["junctions"]) for (kind, _), row in lengths.items() if kind == "all") == 6
    cutoffs = by(tmp_path / "out.by_cutoff.tsv", "kind", "cutoff")
    at_20 = cutoffs[("all", "20")]
    assert (at_20["set_aside"], at_20["set_aside_not_right"]) == ("3", "2")
    assert (at_20["set_aside_no_intron_at_gene"], at_20["counted"]) == ("1", "2")
    assert (at_20["counted_not_right"], at_20["counted_no_intron_at_gene"]) == ("0", "0")
    # by its outcome no junction that still counts is wrong, and one of them has a row
    # without its intron at the gene all the same
    assert at_20["counted_any_no_intron_at_gene"] == "1"
    assert at_20["set_aside_any_no_intron_at_gene"] == "1"
    assert cutoffs[("all", "40")]["set_aside_any_no_intron_at_gene"] == "2"
    at_15 = cutoffs[("all", "15")]
    assert (at_15["set_aside"], at_15["counted"], at_15["counted_not_right"]) == ("2", "3", "0")
    nothing = cutoffs[("all", "0")]
    assert (nothing["set_aside"], nothing["counted"], nothing["counted_not_right"]) == (
        "0",
        "5",
        "2",
    )
    assert cutoffs[("terminal", "20")]["set_aside"] == "1"
    summary = json.loads((tmp_path / "out.json").read_text())
    assert summary["junctions"] == 6 and summary["outcomes"]["exact"] == 2
    assert summary["set_aside_in_the_rows"] == {"short_adjacent_exon": 3, ".": 3}
    assert summary["any_no_intron_at_gene"] == 2
    joined = {name: n for name, n in summary["any_no_intron_at_gene_by_outcome"].items() if n}
    assert joined == {"exact": 1, "no_intron_at_gene": 1}


def test_the_control_by_exon_length_refuses_tables_that_do_not_fit(tmp_path):
    header = "outcome gene_id transcript_id junction_index"
    control = table(tmp_path / "control.tsv", header, [("no_row_at_gene", "g", "t", 1)])
    rows = table(tmp_path / "rows.tsv", ROWS_AT_GENE, [("x", 1, "intron_like", "yes")])
    unknown = table(tmp_path / "old.tsv", PER_JUNCTION, [("g", "t", 1, 500, 100, ".", "unknown")])
    done = run("control_by_exon_length.py", unknown, control, rows, tmp_path / "out")
    assert done.returncode != 0 and "unknown length" in done.stderr
    other = table(tmp_path / "other.tsv", PER_JUNCTION, [("g", "x", 1, 500, 100, 50, ".")])
    done = run("control_by_exon_length.py", other, control, rows, tmp_path / "out")
    assert done.returncode != 0 and "are not in" in done.stderr
    odd = table(tmp_path / "odd.tsv", header, [("fine", "g", "x", 1)])
    done = run("control_by_exon_length.py", other, odd, rows, tmp_path / "out")
    assert done.returncode != 0 and "unknown outcome" in done.stderr
    # rows of an assembly that is not the annotated one
    fine = table(tmp_path / "fine.tsv", header, [("exact_after_shift", "g", "x", 1)])
    plain = table(tmp_path / "plain.tsv", ROWS_AT_GENE, [("x", 1, "intron_like", ".")])
    done = run("control_by_exon_length.py", other, fine, plain, tmp_path / "out")
    assert done.returncode != 0 and "at_annotated_locus is not filled" in done.stderr
    # an outcome that the rows contradict, either way
    wrong = table(tmp_path / "wrong.tsv", header, [("no_intron_at_gene", "g", "x", 1)])
    done = run("control_by_exon_length.py", other, wrong, rows, tmp_path / "out")
    assert done.returncode != 0 and "must be of the same rows" in done.stderr
    absent = table(tmp_path / "absent.tsv", header, [("no_row_at_gene", "g", "x", 1)])
    joined = table(tmp_path / "joined.tsv", ROWS_AT_GENE, [("x", 1, "no_intron", "yes")])
    done = run("control_by_exon_length.py", other, absent, joined, tmp_path / "out")
    assert done.returncode != 0 and "must be of the same rows" in done.stderr


# ---- coverage of queries by their alignments


def paf(path: Path, rows: list[tuple]) -> Path:
    path.write_text("".join("\t".join(map(str, row)) + "\n" for row in rows))
    return path


def test_coverage_of_each_query_by_its_alignments(tmp_path):
    (tmp_path / "q.fa").write_text(">a\n" + "A" * 100 + "\n>b\n" + "C" * 50 + "\n>c\nGGGG\n")
    rows = [
        # a: two targets, t1 covers bases 0..60 in two overlapping alignments, t2 40..100
        ("a", 100, 0, 40, "+", "t1", 500, 0, 40, 40, 40, 60, "cg:Z:40="),
        ("a", 100, 30, 60, "+", "t1", 500, 100, 130, 27, 30, 60, "tp:A:P", "cg:Z:27=3X"),
        ("a", 100, 40, 100, "-", "t2", 900, 0, 60, 30, 60, 60, "cg:Z:30=30X"),
        # b: only itself
        ("b", 50, 0, 50, "+", "b", 50, 0, 50, 50, 50, 60, "cg:Z:50M"),
    ]
    paf(tmp_path / "x.paf", rows)
    done = run("paf_coverage.py", tmp_path / "x.paf", tmp_path / "q.fa", tmp_path / "out.tsv")
    assert done.returncode == 0, done.stderr
    rows = by(tmp_path / "out.tsv", "query")
    a = rows[("a",)]
    assert (a["length"], a["covered"], a["targets"]) == ("100", "1.0000", "2")
    assert (a["best_target"], a["best_target_covered"]) == ("t1", "0.6000")
    assert (a["covered_bases"], a["best_target_covered_bases"]) == ("100", "60")
    assert (a["best_target_spanned_bases"], a["widest_target"]) == ("60", "t1")
    assert (a["covered_90_by_one_target"], a["spanned_90_by_one_target"]) == ("no", "no")
    # 67 matching bases over 70 columns, in the two alignments to t1 together
    assert (a["best_target_identity"], a["other_targets"]) == ("0.9571", "t2:0.60")
    assert rows[("b",)]["covered"] == "1.0000" and rows[("c",)]["covered"] == "0.0000"
    assert rows[("c",)]["best_target"] == "." and rows[("c",)]["widest_target"] == "."
    assert rows[("c",)]["covered_90_by_one_target"] == "no"
    assert (rows[("b",)]["covered_90_by_one_target"], rows[("b",)]["widest_target"]) == ("yes", "b")
    done = run(
        "paf_coverage.py",
        tmp_path / "x.paf",
        tmp_path / "q.fa",
        tmp_path / "out.tsv",
        "--not-itself",
    )
    assert done.returncode == 0, done.stderr
    assert by(tmp_path / "out.tsv", "query")[("b",)]["covered"] == "0.0000"
    (tmp_path / "x.paf").write_text("z\t10\t0\t10\t+\tt\t10\t0\t10\t10\t10\t60\tcg:Z:10=\n")
    done = run("paf_coverage.py", tmp_path / "x.paf", tmp_path / "q.fa", tmp_path / "out.tsv")
    assert done.returncode != 0 and "is not in" in done.stderr


def test_query_bases_that_the_target_lacks_are_not_covered(tmp_path):
    """Found by the review agent: a query of 1,000 bases aligned to one element of 800
    with ``400=200I400=`` was called covered in full. 800 of its bases have an element
    base opposite them."""
    (tmp_path / "q.fa").write_text(
        ">d\n" + "A" * 1000 + "\n>e\n" + "C" * 100 + "\n>f\n" + "G" * 100 + "\n"
    )
    rows = [
        ("d", 1000, 0, 1000, "+", "te", 800, 0, 800, 800, 1000, 60, "cg:Z:400=200I400="),
        # e, on the reverse strand: the CIGAR string runs from the end of the query,
        # so the 20 bases that the target lacks are query bases 50 to 69. A second
        # target covers exactly those.
        ("e", 100, 0, 100, "-", "te", 800, 0, 80, 80, 100, 60, "cg:Z:30=20I50="),
        ("e", 100, 50, 70, "+", "other", 90, 0, 20, 20, 20, 60, "cg:Z:20="),
        # f: target bases that the query lacks take nothing from the query
        ("f", 100, 10, 100, "+", "te", 800, 0, 390, 90, 390, 60, "cg:Z:40=300D50="),
    ]
    paf(tmp_path / "x.paf", rows)
    done = run("paf_coverage.py", tmp_path / "x.paf", tmp_path / "q.fa", tmp_path / "out.tsv")
    assert done.returncode == 0, done.stderr
    rows = by(tmp_path / "out.tsv", "query")
    d = rows[("d",)]
    assert (d["covered"], d["best_target_covered"], d["best_target_spanned"]) == (
        "0.8000",
        "0.8000",
        "1.0000",
    )
    # the 800 bases that are aligned are equal, and 200 of 1,000 columns are a gap
    assert (d["best_target_identity"], d["best_target_identity_with_gaps"]) == ("1.0000", "0.8000")
    e = rows[("e",)]
    assert (e["covered"], e["best_target"], e["best_target_covered"]) == ("1.0000", "te", "0.8000")
    assert e["other_targets"] == "other:0.20"
    f = rows[("f",)]
    assert (f["covered"], f["best_target_spanned"]) == ("0.9000", "0.9000")
    assert (f["best_target_identity"], f["best_target_identity_with_gaps"]) == ("1.0000", "0.2308")
    # a file without the CIGAR strings cannot be counted this way, and is refused
    paf(tmp_path / "plain.paf", [("d", 1000, 0, 1000, "+", "te", 800, 0, 800, 800, 1000, 60)])
    done = run("paf_coverage.py", tmp_path / "plain.paf", tmp_path / "q.fa", tmp_path / "o.tsv")
    assert done.returncode != 0 and "minimap2 -c" in done.stderr
    # and so is a string that does not fit its line
    short = ("d", 1000, 0, 1000, "+", "te", 800, 0, 800, 800, 1000, 60, "cg:Z:400=200I300=")
    paf(tmp_path / "short.paf", [short])
    done = run("paf_coverage.py", tmp_path / "short.paf", tmp_path / "q.fa", tmp_path / "o.tsv")
    assert done.returncode != 0 and "covers 900 query bases" in done.stderr


def test_the_threshold_is_asked_of_the_counts(tmp_path):
    """Found by the review agent. 8,187 of 9,097 bases are 89.997%, and the share is
    printed as 0.9000. Whether a query reaches 90% is decided from whole numbers."""
    (tmp_path / "q.fa").write_text(
        ">under\n" + "A" * 9097 + "\n>at\n" + "C" * 9100 + "\n>two\n" + "G" * 100 + "\n"
    )
    rows = [
        ("under", 9097, 0, 8187, "+", "te", 9000, 0, 8187, 8187, 8187, 60, "cg:Z:8187="),
        ("at", 9100, 0, 8190, "+", "te", 9000, 0, 8190, 8190, 8190, 60, "cg:Z:8190="),
        # Target A covers 85 bases and spans those. Target B covers 80 and spans all 100.
        ("two", 100, 0, 85, "+", "A", 500, 0, 85, 85, 85, 60, "cg:Z:85="),
        ("two", 100, 0, 100, "+", "B", 500, 0, 80, 80, 100, 60, "cg:Z:40=20I40="),
    ]
    paf(tmp_path / "x.paf", rows)
    done = run("paf_coverage.py", tmp_path / "x.paf", tmp_path / "q.fa", tmp_path / "out.tsv")
    assert done.returncode == 0, done.stderr
    rows = by(tmp_path / "out.tsv", "query")
    under, at, two = rows[("under",)], rows[("at",)], rows[("two",)]
    assert (under["best_target_covered"], under["best_target_covered_bases"]) == ("0.9000", "8187")
    assert (under["covered_90_by_one_target"], under["spanned_90_by_one_target"]) == ("no", "no")
    assert (at["best_target_covered"], at["covered_90_by_one_target"]) == ("0.9000", "yes")
    # the span of the target that covers most is not the widest span of any target
    assert (two["best_target"], two["best_target_spanned"]) == ("A", "0.8500")
    assert (two["widest_target"], two["widest_target_spanned_bases"]) == ("B", "100")
    assert (two["covered_90_by_one_target"], two["spanned_90_by_one_target"]) == ("no", "yes")
    # The threshold cannot be set. An earlier version took another one and wrote its
    # answers under the names for 90%, as the review agent pointed out.
    arguments = (tmp_path / "x.paf", tmp_path / "q.fa", tmp_path / "out.tsv")
    done = run("paf_coverage.py", *arguments, "--share", "17/20")
    assert done.returncode != 0 and "unrecognized arguments" in done.stderr


def test_the_coverage_of_an_alignment_that_the_aligner_wrote(tmp_path):
    """The same count on a file of the minimap2 program, on both strands, made with the
    options of the run specification. It runs where the program is installed.

    Without ``--no-end-flt`` minimap2 2.31 writes one half of each of these alignments
    and not the other, and the share comes out as 0.4.
    """
    if shutil.which("minimap2") is None:
        pytest.skip("needs the minimap2 program")
    rng = random.Random(7)
    element = "".join(rng.choice("ACGT") for _ in range(1200))
    extra = "".join(rng.choice("ACGT") for _ in range(300))
    # the element with 300 bases of something else in its middle, as it lies and reversed
    query = element[:600] + extra + element[600:]
    reverse = query.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    (tmp_path / "te.fa").write_text(f">te\n{element}\n")
    (tmp_path / "q.fa").write_text(f">forward\n{query}\n>reverse\n{reverse}\n")
    command = ["minimap2", "-c", "--eqx", "-x", "asm20", "-P", "--no-end-flt"]
    done = subprocess.run(
        [*command, str(tmp_path / "te.fa"), str(tmp_path / "q.fa")],
        capture_output=True,
        text=True,
        check=True,
    )
    (tmp_path / "x.paf").write_text(done.stdout)
    done = run("paf_coverage.py", tmp_path / "x.paf", tmp_path / "q.fa", tmp_path / "out.tsv")
    assert done.returncode == 0, done.stderr
    for row in read_rows(tmp_path / "out.tsv"):
        # 1,200 of the 1,500 bases have an element base opposite them
        assert row["best_target"] == "te", row
        assert 0.79 <= float(row["best_target_covered"]) <= 0.81, row
        assert float(row["covered"]) <= 0.81, row
        assert float(row["best_target_spanned"]) > 0.99, row
        assert float(row["best_target_identity"]) > 0.99, row


# ---- strata of places

TRANSCRIPTS = "transcript_id gene_id gene_type"


def test_each_place_is_described_and_nothing_is_decided(tmp_path):
    places = [
        place_row(place_id="A:c:1001-1500", gene_ids="g", members="t:1,2"),
        # the same junction 3,000 bases further on, and a gene of another kind with it
        place_row(
            place_id="A:c:4501-5000",
            start=4501,
            end=5000,
            gene_ids="g;h",
            members="t:1;u:1",
            left_flank_start=3851,
            left_flank_end=4350,
            right_flank_start=5151,
            right_flank_end=5650,
        ),
        # a place on another contig, set aside, with a flank that was not written
        place_row(
            place_id="A:d:1001-1500",
            contig="d",
            gene_ids="h",
            members="u:2",
            members_set_aside="u:2",
            set_aside="short_adjacent_exon",
            left_flank="contig_end",
        ),
    ]
    write_places(tmp_path / "A.places.tsv", places)
    table(
        tmp_path / "tx.tsv",
        TRANSCRIPTS,
        [("t", "g", "protein_coding"), ("u", "h", "lncRNA"), ("w", "i", "")],
    )
    # contig c: the first place and its flanks are uppercase, the second place lies
    # in lowercase sequence. Contig d: all uppercase.
    contig_c = "ACGT" * 900 + "acgt" * 600
    (tmp_path / "A.fa").write_text(f">c\n{contig_c}\n>d\n" + "ACGT" * 1000 + "\n")
    states = {"A:c:1001-1500": "occupied", "A:c:4501-5000": "unknown", "A:d:1001-1500": "occupied"}
    table(
        tmp_path / "A.at_B.alleles.tsv",
        "place_id state reason",
        [
            (name, state, "." if state == "occupied" else "left_flank_not_unique_in_source")
            for name, state in states.items()
        ],
    )
    arguments = (tmp_path / "A.places.tsv", tmp_path / "tx.tsv", tmp_path / "A.fa", tmp_path / "A")
    done = run("place_strata.py", *arguments, "--alleles", f"B={tmp_path / 'A.at_B.alleles.tsv'}")
    assert done.returncode == 0, done.stderr
    rows = by(tmp_path / "A.strata.tsv", "place_id")
    first, second, third = (rows[(name,)] for name in states)
    assert (first["gene_types"], second["gene_types"]) == (
        "protein_coding",
        "lncRNA,protein_coding",
    )
    assert (first["genes"], second["genes"], third["genes"]) == ("g", "g;h", ".")
    # Gene g is named by two places and gene h by two, of which one is set aside. A
    # place that is set aside is described from every member only.
    assert (first["places_of_gene"], second["places_of_gene"], third["places_of_gene"]) == (
        "2",
        "2",
        ".",
    )
    assert [row["places_of_gene_all_members"] for row in (first, second, third)] == ["2"] * 3
    assert (third["gene_types"], third["gene_types_all_members"]) == (".", "lncRNA")
    assert (first["shared_junction_places"], first["nearest_shared_junction"]) == ("1", "3000")
    assert (third["shared_junction_places"], third["nearest_shared_junction"]) == (".", ".")
    assert third["shared_junction_places_all_members"] == "0"
    assert third["nearest_shared_junction_all_members"] == "."
    assert (first["lowercase_place"], first["lowercase_left_flank"]) == ("0.000", "0.000")
    assert (second["lowercase_place"], second["lowercase_right_flank"]) == ("1.000", "1.000")
    assert (third["lowercase_left_flank"], third["lowercase_right_flank"]) == (".", "0.000")
    assert (second["state_in_B"], second["reason_in_B"]) == (
        "unknown",
        "left_flank_not_unique_in_source",
    )
    summary = json.loads((tmp_path / "A.strata.json").read_text())
    assert summary["places"] == 3 and summary["other_assemblies"] == ["B"]
    assert (summary["places_not_set_aside"], summary["soft_masked"]) == (2, "yes")
    assert summary["lowercase_share_of_the_assembly"] == 0.24
    strata = summary["strata"]
    assert strata["set_aside"]["short_adjacent_exon"]["places"] == 1
    assert strata["set_aside"]["not_set_aside"]["B"]["occupied"] == 1
    assert strata["set_aside"]["not_set_aside"]["B"]["unknown"] == 1
    # the tables by gene and by neighbor count the places that are not set aside
    assert set(strata["nearest_shared_junction"]) == {"within_10000"}
    assert strata["nearest_shared_junction"]["within_10000"]["places"] == 2
    every = summary["strata_all_members"]
    assert every["nearest_shared_junction"]["none_on_the_contig"]["places"] == 1
    assert every["places_of_gene"]["2-5"]["places"] == 3
    assert set(every["gene_types"]) == {"lncRNA", "lncRNA,protein_coding", "protein_coding"}
    assert strata["lowercase_in_the_flanks"] == {
        "0.5_or_more": {"places": 1, "B": {**dict.fromkeys(summary_states(), 0), "unknown": 1}},
        "a_flank_not_written": {
            "places": 1,
            "B": {**dict.fromkeys(summary_states(), 0), "occupied": 1},
        },
        "under_0.1": {"places": 1, "B": {**dict.fromkeys(summary_states(), 0), "occupied": 1}},
    }
    assert strata["places_of_gene"]["2-5"]["places"] == 2
    # with another distance for "near", and tables that do not fit
    done = run("place_strata.py", *arguments, "--near", "1000")
    assert done.returncode == 0, done.stderr
    near = json.loads((tmp_path / "A.strata.json").read_text())["strata"]["nearest_shared_junction"]
    assert near["beyond_1000"]["places"] == 2
    table(tmp_path / "other.tsv", "place_id state reason", [("A:c:1-2", "empty", ".")])
    done = run("place_strata.py", *arguments, "--alleles", f"B={tmp_path / 'other.tsv'}")
    assert done.returncode != 0 and "is not a table of the places" in done.stderr
    table(tmp_path / "few.tsv", TRANSCRIPTS, [("t", "g", "protein_coding")])
    done = run("place_strata.py", arguments[0], tmp_path / "few.tsv", *arguments[2:])
    assert done.returncode != 0 and "has no transcript u" in done.stderr


def summary_states() -> tuple[str, ...]:
    return ("occupied", "empty", "with_introns", "unresolved", "unknown")


def test_a_member_that_is_set_aside_does_not_describe_a_place_that_counts(tmp_path):
    """Found by the review agent. A place of a coding gene that also names a junction
    of a lncRNA that is set aside was filed under both kinds of gene, and a second place
    that shares only that junction was counted as its neighbor."""
    shared = {"members_set_aside": "u:1", "junctions_not_set_aside": 1}
    places = [
        place_row(place_id="A:c:1001-1500", gene_ids="g;h", members="t:1;u:1", **shared),
        place_row(
            place_id="A:c:4501-5000",
            start=4501,
            end=5000,
            gene_ids="h;i",
            members="u:1;w:1",
            left_flank_start=3851,
            left_flank_end=4350,
            right_flank_start=5151,
            right_flank_end=5650,
            **shared,
        ),
    ]
    write_places(tmp_path / "A.places.tsv", places)
    table(
        tmp_path / "tx.tsv",
        TRANSCRIPTS,
        [("t", "g", "protein_coding"), ("u", "h", "lncRNA"), ("w", "i", "protein_coding")],
    )
    # an assembly without a lowercase base
    (tmp_path / "A.fa").write_text(">c\n" + "ACGT" * 1500 + "\n")
    done = run(
        "place_strata.py",
        tmp_path / "A.places.tsv",
        tmp_path / "tx.tsv",
        tmp_path / "A.fa",
        tmp_path / "A",
    )
    assert done.returncode == 0, done.stderr
    first, second = read_rows(tmp_path / "A.strata.tsv")
    assert (first["gene_ids"], first["genes"], first["gene_types"]) == (
        "g;h",
        "g",
        "protein_coding",
    )
    assert first["gene_types_all_members"] == "lncRNA,protein_coding"
    assert (second["genes"], second["gene_types"]) == ("i", "protein_coding")
    for row in (first, second):
        assert (row["places_of_gene"], row["places_of_gene_all_members"]) == ("1", "2")
        assert (row["shared_junction_places"], row["nearest_shared_junction"]) == ("0", ".")
        assert row["shared_junction_places_all_members"] == "1"
        assert row["nearest_shared_junction_all_members"] == "3000"
        # not soft-masked: no share is given, since 0 would read as "no repeat"
        assert row["lowercase_place"] == row["lowercase_left_flank"] == "."
        assert row["lowercase_right_flank"] == "."
    summary = json.loads((tmp_path / "A.strata.json").read_text())
    assert (summary["soft_masked"], summary["lowercase_share_of_the_assembly"]) == ("no", 0)
    assert summary["strata"]["gene_types"] == {"protein_coding": {"places": 2}}
    assert summary["strata"]["nearest_shared_junction"] == {"none_on_the_contig": {"places": 2}}
    assert summary["strata"]["lowercase_in_the_flanks"] == {
        "assembly_not_soft_masked": {"places": 2}
    }
    assert summary["strata_all_members"]["gene_types"] == {"lncRNA,protein_coding": {"places": 2}}
    assert summary["strata_all_members"]["nearest_shared_junction"] == {
        "within_10000": {"places": 2}
    }


def test_two_tables_of_places_are_compared_by_the_places_that_count(tmp_path):
    """Found by the review agent. One table has a place that counts, and the other one
    only a place that is set aside at the same spot. The comparison of every place
    calls it shared. The comparison of the places that count must not."""
    write_places(tmp_path / "first.places.tsv", [place_row()])
    aside = place_row(
        place_id="A:c:1201-1700",
        start=1201,
        end=1700,
        members="u:1",
        members_set_aside="u:1",
        set_aside="short_adjacent_exon",
        junctions=1,
        junctions_not_set_aside=0,
    )
    write_places(tmp_path / "second.places.tsv", [aside])

    def compared(*options) -> dict:
        command = [sys.executable, str(COMPARE_004)]
        command += [str(tmp_path / f"{name}.places.tsv") for name in ("first", "second")]
        done = subprocess.run(
            [*command, str(tmp_path / "out"), *options], capture_output=True, text=True
        )
        assert done.returncode == 0, done.stderr
        return json.loads((tmp_path / "out.json").read_text())

    every = compared()
    assert (every["shared_first"], every["only_first"], every["only_second"]) == (1, 0, 0)
    counted = compared("--not-set-aside")
    assert (counted["places_first"], counted["places_second"]) == (1, 0)
    assert (counted["shared_first"], counted["only_first"], counted["only_second"]) == (0, 1, 0)
    assert counted["places_set_aside_left_out"] == {"first": 0, "second": 1}
    assert counted["junctions_in_places_only_first"] == 2
    (alone,) = read_rows(tmp_path / "out.only_first.tsv")
    assert alone["place_id"] == "A:c:1001-1500"
    # a table from before the rule has no such column
    old = table(tmp_path / "old.tsv", "place_id contig start end length members junctions", [])
    command = [sys.executable, str(COMPARE_004), str(old), str(old), str(tmp_path / "x")]
    done = subprocess.run([*command, "--not-set-aside"], capture_output=True, text=True)
    assert done.returncode != 0 and "needs the column set_aside" in done.stderr


# ---- flanks in their own assembly


def own_sam(place_id: str, side: str, contig: str, position: int, cigar: str = "500=") -> str:
    return sam(side, contig, position, cigar).replace("A:c:1001-1500", place_id)


def test_each_flank_is_given_the_rule_it_met(tmp_path):
    names = ["A:c:1001-1500", "A:c:2-3", "A:c:4-5", "A:c:6-7", "A:c:8-9", "A:c:10-11"]
    write_places(tmp_path / "A.places.tsv", [place_row(place_id=name) for name in names])
    home = {"left": 351, "right": 1651}
    lines = ""
    # the first place: both flanks once, where they were taken from
    lines += own_sam(names[0], "left", "c", 351) + own_sam(names[0], "right", "c", 1651)
    # the second: the left flank lies in full at a second place
    lines += own_sam(names[1], "left", "c", 351) + own_sam(names[1], "left", "e", 9001)
    lines += own_sam(names[1], "right", "c", 1651)
    # the third: the half of the right flank that lies away from the place has a second copy
    lines += own_sam(names[2], "left", "c", 351) + own_sam(names[2], "right", "c", 1651)
    lines += own_sam(names[2], "right", "e", 5001, "250S250=")
    # the fourth: the left flank's own alignment leaves out 30 bases toward the place,
    # and the right flank is found only elsewhere
    lines += own_sam(names[3], "left", "c", 351, "470=30S") + own_sam(names[3], "right", "e", 77)
    # the fifth: an own alignment of 150 bases, and one at 85% identity
    lines += own_sam(names[4], "left", "c", 701, "350S150=")
    lines += own_sam(names[4], "right", "c", 1651, "425=75X")
    # the sixth: no alignment of either flank
    (tmp_path / "own.sam").write_text(lines)
    done = run(
        "flank_diagnosis.py", tmp_path / "A.places.tsv", tmp_path / "own.sam", tmp_path / "A"
    )
    assert done.returncode == 0, done.stderr
    rows = by(tmp_path / "A.flanks.tsv", "place_id", "side")
    outcomes = {key: row["outcome"] for key, row in rows.items()}
    assert outcomes == {
        (names[0], "left"): "placed_once",
        (names[0], "right"): "placed_once",
        (names[1], "left"): "several_full_placements",
        (names[1], "right"): "placed_once",
        (names[2], "left"): "placed_once",
        (names[2], "right"): "a_second_copy_of_part_of_the_flank",
        (names[3], "left"): "own_alignment_clipped",
        (names[3], "right"): "own_place_not_among_the_alignments",
        (names[4], "left"): "own_alignment_too_short",
        (names[4], "right"): "own_alignment_identity_low",
        (names[5], "left"): "no_alignment",
        (names[5], "right"): "no_alignment",
    }
    assert home["left"] == 351
    several = rows[(names[1], "left")]
    assert (several["alignments"], several["full_placements"], several["locus_outcome"]) == (
        "2",
        "2",
        "not_unique",
    )
    assert several["best_other_place"] == "e:9001-9500:+"
    partly = rows[(names[2], "right")]
    assert (partly["full_placements"], partly["rivals"], partly["best_other_aligned"]) == (
        "1",
        "1",
        "250",
    )
    clipped = rows[(names[3], "left")]
    assert (clipped["own_aligned"], clipped["own_clip_toward_place"]) == ("470", "30")
    # elsewhere the flank is placed once, and not at home: the locus script would use
    # nothing of this place
    away = rows[(names[3], "right")]
    assert (away["locus_outcome"], away["at_home"], away["own_aligned"]) == ("placed", "no", ".")
    assert rows[(names[4], "right")]["own_identity"] == "0.8500"
    summary = json.loads((tmp_path / "A.flanks.json").read_text())
    assert (summary["places"], summary["flanks_written"]) == (6, 12)
    assert summary["flanks_by_outcome"]["placed_once"] == 4
    assert summary["flanks_by_full_placements"] == {"0": 5, "1": 6, "2": 1}
    by_place = summary["places_by_the_outcomes_of_their_flanks"]
    assert by_place["both_flanks_placed_once"] == 1 and by_place["no_alignment"] == 1
    assert by_place["placed_once and several_full_placements"] == 1
    # a flank that was not written, and alignments of something else
    write_places(tmp_path / "B.places.tsv", [place_row(left_flank="gap")])
    (tmp_path / "b.sam").write_text(own_sam("A:c:1001-1500", "right", "c", 1651))
    done = run("flank_diagnosis.py", tmp_path / "B.places.tsv", tmp_path / "b.sam", tmp_path / "B")
    assert done.returncode == 0, done.stderr
    summary = json.loads((tmp_path / "B.flanks.json").read_text())
    assert summary["flanks_not_written"] == {"gap": 1} and summary["flanks_written"] == 1
    assert summary["places_by_the_outcomes_of_their_flanks"] == {
        "not_written_gap and placed_once": 1
    }
    done = run(
        "flank_diagnosis.py", tmp_path / "B.places.tsv", tmp_path / "own.sam", tmp_path / "B"
    )
    assert done.returncode != 0 and "is no flank of these places" in done.stderr


# ---- the introns that one assembly lacks

ALLELES = (
    "place_id members members_set_aside set_aside state reason other_contig other_start "
    "other_end other_strand at_annotated_gene other_rows"
)
JUNCTIONS = "gene_id transcript_id junction_index contig strand intron_start intron_end"
# contig c: 100 bases, an intron of 40 bases that starts with GT and ends with AG, and
# 100 bases. The six bases before the intron are also its last six. Contig d holds an
# intron of a gene on the reverse strand: CT..AC as it lies.
INTRON = "GT" + "C" * 32 + "TTACAG"
CONTIG_C = "A" * 94 + "TTACAG" + INTRON.lower() + "T" * 100
REVERSE_INTRON = "CT" + "G" * 20 + "AC"
CONTIG_D = "A" * 50 + REVERSE_INTRON + "A" * 50


def intron_inputs(tmp_path) -> tuple[Path, Path]:
    (tmp_path / "B.fa").write_text(f">c\n{CONTIG_C}\n>d\n{CONTIG_D}\n")
    table(
        tmp_path / "j.tsv",
        JUNCTIONS,
        [
            ("g", "t", 1, "c", "+", 101, 140),
            ("g", "t2", 1, "c", "+", 101, 140),
            ("g", "t", 2, "c", "+", 150, 160),
            ("g", "t3", 1, "c", "+", 150, 185),
            ("h", "u", 1, "d", "-", 51, 74),
            ("h", "u", 2, "d", "-", 5, 9),
        ],
    )
    return tmp_path / "j.tsv", tmp_path / "B.fa"


def introns_of(tmp_path, rows: list[tuple], *options) -> subprocess.CompletedProcess:
    table(tmp_path / "A.at_B.alleles.tsv", ALLELES, rows)
    return run(
        "intron_sequences.py",
        tmp_path / "A.at_B.alleles.tsv",
        *intron_inputs(tmp_path),
        tmp_path / "out",
        *options,
    )


def test_the_introns_are_those_of_the_rows_that_were_counted(tmp_path):
    with_intron = "t:1|intron_like|100|141|+;t2:1|intron_like|100|141|+"
    rows = [
        # Three rows and two stretches: two transcripts share the first intron. The
        # review agent's second case, which gave "3 introns" for two records.
        (
            "A:x:1-9",
            "t:1,2;t2:1;t3:1",
            "t:2",
            ".",
            "with_introns",
            ".",
            "c",
            60,
            200,
            "+",
            "yes",
            f"{with_intron};t3:1|intron_like|149|186|+",
        ),
        # on the reverse strand the base before the junction is the higher one
        (
            "A:x:20-29",
            "u:1,2",
            ".",
            ".",
            "with_introns",
            ".",
            "d",
            40,
            90,
            "-",
            "yes",
            "u:1|intron_like|75|50|-",
        ),
        # The review agent's first case: the place is not at the annotated gene, and
        # the annotated intron of its junction lies between the flanks. The row has an
        # intron two bases to the side. What is written is what the row shows.
        (
            "A:x:40-49",
            "t:1",
            ".",
            ".",
            "with_introns",
            ".",
            "c",
            60,
            200,
            "+",
            "no",
            "t:1|intron_like|98|139|+",
        ),
        # an intron of the junction somewhere else than the annotation has it, with a
        # row in another state beside it, which is no intron
        (
            "A:x:50-59",
            "u:2",
            ".",
            ".",
            "with_introns",
            ".",
            "d",
            10,
            90,
            "-",
            "no",
            "u:2|intron_like|41|30|-;u:2|other_gap|45|20|-",
        ),
        # not taken: another state, and a place that is set aside
        ("A:x:60-69", "t:1", ".", ".", "occupied", ".", "c", 60, 200, "+", ".", "."),
        (
            "A:x:80-89",
            "t:1",
            "t:1",
            "short_adjacent_exon",
            "with_introns",
            ".",
            "c",
            60,
            200,
            "+",
            ".",
            "t:1|intron_like|100|141|+",
        ),
    ]
    done = introns_of(tmp_path, rows)
    assert done.returncode == 0, done.stderr
    assert "4 places, 5 introns written, 6 links" in done.stderr
    fasta = (tmp_path / "out.introns.fa").read_text().split()
    assert fasta[0::2] == [">c:99-138", ">c:101-140", ">c:150-185", ">d:31-40", ">d:51-74"]
    assert fasta[3] == INTRON.lower() and fasta[9] == REVERSE_INTRON
    assert fasta[1] == CONTIG_C[98:138]
    introns = by(tmp_path / "out.introns.tsv", "intron")
    # every record of the FASTA file has one line, under the same name
    assert [f">{name}" for (name,) in introns] == fasta[0::2]
    first = introns[("c:101-140",)]
    assert (first["length"], first["strands"], first["ends"]) == ("40", "+", "GT..AG")
    assert (first["genes"], first["junctions"], first["places"]) == ("g", "t2:1,t:1", "A:x:1-9")
    assert (first["match"], first["links"]) == ("annotated", "2")
    assert (first["repeat_before"], first["repeat_after"]) == ("6", "0")
    assert (first["lowercase"], first["n_bases"]) == ("1.000", "0")
    # the gene on the reverse strand reads its intron as GT..AG too
    second = introns[("d:51-74",)]
    assert (second["ends"], second["strands"], second["repeat_before"]) == ("GT..AG", "-", "0")
    assert introns[("c:99-138",)]["match"] == "shifted"
    assert introns[("d:31-40",)]["match"] == "elsewhere"
    places = by(tmp_path / "out.places.tsv", "place_id")
    counts = {
        name: (row["introns"], row["links"], row["annotated"], row["shifted"], row["elsewhere"])
        for (name,), row in places.items()
    }
    assert counts == {
        "A:x:1-9": ("2", "3", "2", "0", "0"),
        "A:x:20-29": ("1", "1", "1", "0", "0"),
        "A:x:40-49": ("1", "1", "0", "1", "0"),
        "A:x:50-59": ("1", "1", "0", "0", "1"),
    }
    assert places[("A:x:1-9",)]["names"] == "c:101-140,c:150-185"
    assert {row["note"] for row in places.values()} == {"."}
    links = read_rows(tmp_path / "out.links.tsv")
    assert len(links) == 6
    shifted = next(row for row in links if row["match"] == "shifted")
    assert (shifted["place_id"], shifted["intron"]) == ("A:x:40-49", "c:99-138")
    assert (shifted["annotated_start"], shifted["annotated_end"]) == ("101", "140")
    assert (shifted["start_difference"], shifted["end_difference"]) == ("-2", "-2")
    away = next(row for row in links if row["match"] == "elsewhere")
    assert (away["first"], away["last"], away["annotated_start"]) == ("31", "40", "5")
    summary = json.loads((tmp_path / "out.introns.json").read_text())
    assert (summary["places"], summary["introns"], summary["links"]) == (4, 5, 6)
    assert summary["links_by_match"] == {"annotated": 4, "shifted": 1, "elsewhere": 1}
    assert summary["legacy"] is False


def test_one_stretch_on_both_strands_is_one_record(tmp_path):
    """The name of a record and the key of its line are the same thing: contig, first
    base, and last base. The strands of the rows are a column."""
    rows = [
        (
            "A:x:1-9",
            "t:1",
            ".",
            ".",
            "with_introns",
            ".",
            "c",
            60,
            200,
            "+",
            "yes",
            "t:1|intron_like|100|141|+",
        ),
        (
            "A:x:20-29",
            "u:1",
            ".",
            ".",
            "with_introns",
            ".",
            "c",
            60,
            200,
            "-",
            "no",
            "u:1|intron_like|141|100|-",
        ),
    ]
    done = introns_of(tmp_path, rows)
    assert done.returncode == 0, done.stderr
    assert (tmp_path / "out.introns.fa").read_text().split() == [">c:101-140", INTRON.lower()]
    (line,) = read_rows(tmp_path / "out.introns.tsv")
    assert (line["strands"], line["match"], line["links"]) == ("+,-", "annotated,elsewhere", "2")
    assert line["ends"] == "GT..AG,CT..AC" and line["places"] == "A:x:1-9,A:x:20-29"


def test_a_flag_that_its_rows_contradict_is_an_error(tmp_path):
    row = ["A:x:1-9", "t:1", ".", ".", "with_introns", ".", "c", 60, 200, "+", "yes"]
    done = introns_of(tmp_path, [(*row, "t:1|intron_like|98|139|+")])
    assert done.returncode != 0 and "1 places do not fit their line" in done.stderr
    (place,) = read_rows(tmp_path / "out.places.tsv")
    assert place["note"] == "at_annotated_gene_differs_from_the_rows"
    # the tables are written all the same, so that the place can be looked at
    assert (tmp_path / "out.introns.fa").read_text().startswith(">c:99-138\n")
    done = introns_of(tmp_path, [(*row, "t:1|intron_like|98")])
    assert done.returncode != 0 and "cannot read the row" in done.stderr
    done = introns_of(tmp_path, [(*row, "x:1|intron_like|100|141|+")])
    assert done.returncode != 0 and "has no junction 1 of x" in done.stderr
    # a table from before the column, without the two options for such a table
    table(tmp_path / "old.tsv", ALLELES.replace(" other_rows", ""), [tuple(row)])
    done = run(
        "intron_sequences.py", tmp_path / "old.tsv", *intron_inputs(tmp_path), tmp_path / "out"
    )
    assert done.returncode != 0 and "missing columns" in done.stderr


OLD_ALLELES = (
    "place_id contig start end members state other_contig other_start other_end other_strand "
    "source_span other_junctions_without_intron other_junctions_with_intron at_annotated_gene"
)
OLD_PLACES = "place_id contig start end strands left_flank_end right_flank_start"
ROWS = "transcript_id junction_index contig strand left_position right_position state"


def legacy(tmp_path, alleles: list[tuple], rows: list[tuple]) -> subprocess.CompletedProcess:
    """Places of 500 bases with their flanks 150 bases away, as the old tables have them."""
    table(tmp_path / "old.alleles.tsv", OLD_ALLELES, alleles)
    places = [(row[0], row[1], row[2], row[3], "+", row[2] - 151, row[3] + 151) for row in alleles]
    table(tmp_path / "old.places.tsv", OLD_PLACES, places)
    table(tmp_path / "old.rows.tsv", ROWS, rows)
    (tmp_path / "B.fa").write_text(">d\n" + "ACGT" * 4000 + "\n>e\n" + "ACGT" * 4000 + "\n")
    annotation = [
        ("g", "t", 1, "d", "+", 11101, 11400),
        ("g", "t", 2, "d", "+", 11601, 12000),
        ("h", "u", 1, "e", "-", 11101, 11400),
    ]
    table(tmp_path / "j.tsv", JUNCTIONS, annotation)
    return run(
        "intron_sequences.py",
        tmp_path / "old.alleles.tsv",
        tmp_path / "j.tsv",
        tmp_path / "B.fa",
        tmp_path / "out",
        "--legacy-places",
        tmp_path / "old.places.tsv",
        "--legacy-rows",
        tmp_path / "old.rows.tsv",
    )


def test_a_table_from_before_the_rows_were_listed(tmp_path):
    """The tables of run 004. The rows are found again as that run found them: where
    the place would lie, with 150 bases of margin and 30 of slack, on the strand of
    the place."""
    # the place of 500 bases and its two introns of 300 and 400 bases between the
    # flanks, which end at 10850 and start again at 12351
    place = ("A:c:1001-1500", "c", 1001, 1500, "t:1,2", "with_introns", "d", 10851, 12350, "+")
    rows = [
        ("t", 1, "d", "+", 11100, 11401, "intron_like"),
        ("t", 2, "d", "+", 11600, 12001, "intron_like"),
        # not counted: in the margin, on the other strand, and outside the flanks
        ("t", 1, "d", "+", 10860, 10960, "intron_like"),
        ("t", 2, "d", "-", 11700, 11300, "intron_like"),
        ("t", 1, "d", "+", 100, 401, "intron_like"),
        # a place on a contig where the flanks lie reversed: its strand is turned
        ("u", 1, "e", "-", 11401, 11100, "intron_like"),
    ]
    turned = ("A:c:5001-5500", "c", 5001, 5500, "u:1", "with_introns", "e", 10851, 11950, "-")
    # a place in another state is not taken
    other = ("A:c:8001-8500", "c", 8001, 8500, "t:1", "occupied", "d", 10851, 12350, "+")
    alleles = [(*place, 800, 0, 2, "yes"), (*turned, 800, 0, 1, "yes"), (*other, 800, 1, 0, ".")]
    done = legacy(tmp_path, alleles, rows)
    assert done.returncode == 0, done.stderr
    assert "2 places, 3 introns written, 3 links" in done.stderr
    names = (tmp_path / "out.introns.fa").read_text().split()[0::2]
    assert names == [">d:11101-11400", ">d:11601-12000", ">e:11101-11400"]
    places = by(tmp_path / "out.places.tsv", "place_id")
    assert (places[("A:c:1001-1500",)]["annotated"], places[("A:c:1001-1500",)]["note"]) == (
        "2",
        ".",
    )
    assert places[("A:c:5001-5500",)]["names"] == "e:11101-11400"
    assert json.loads((tmp_path / "out.introns.json").read_text())["legacy"] is True
    # A flank that was clipped by 5 bases at its end toward the place: the old table
    # does not say which one, so where the place would lie is not known to the base.
    done = legacy(tmp_path, [(*place, 805, 0, 2, "yes")], rows)
    assert done.returncode == 0, done.stderr
    (line,) = read_rows(tmp_path / "out.places.tsv")
    assert (line["introns"], line["note"]) == ("0", "margins_not_known")
    assert (tmp_path / "out.introns.fa").read_text() == ""
    # rows that are not those the old table counted
    done = legacy(tmp_path, [(*place, 800, 0, 1, "yes")], rows)
    assert done.returncode != 0 and "do not fit their line" in done.stderr
    (line,) = read_rows(tmp_path / "out.places.tsv")
    assert line["note"] == "rows_differ_from_the_table"
    done = legacy(tmp_path, [(*place, 800, 0, 2, "yes")], rows[:1])
    assert done.returncode != 0 and "do not fit their line" in done.stderr
    # the two options belong together
    done = run(
        "intron_sequences.py",
        tmp_path / "old.alleles.tsv",
        tmp_path / "j.tsv",
        tmp_path / "B.fa",
        tmp_path / "out",
        "--legacy-rows",
        tmp_path / "old.rows.tsv",
    )
    assert done.returncode != 0 and "are given together" in done.stderr


def test_the_31_places_of_run_004_can_be_read_from_its_tables(tmp_path):
    """The archived tables of run 004 hold what the second form needs: 31 places in the
    state, each in the places table, and no flank of them clipped toward its place.
    The rows of that run are on the cluster, so none is given here, and every place
    must then be reported as not fitting its line."""
    table(tmp_path / "rows.tsv", ROWS, [])
    table(tmp_path / "j.tsv", JUNCTIONS, [("g", "t", 1, "c", "+", 5, 9)])
    (tmp_path / "B.fa").write_text(">c\nACGT\n")
    done = run(
        "intron_sequences.py",
        REPORT_004 / "alleles/a4.at_ref.alleles.tsv",
        tmp_path / "j.tsv",
        tmp_path / "B.fa",
        tmp_path / "out",
        "--legacy-places",
        REPORT_004 / "places/k11_w3.a4.places.tsv",
        "--legacy-rows",
        tmp_path / "rows.tsv",
    )
    assert done.returncode != 0 and "31 places do not fit their line" in done.stderr
    places = read_rows(tmp_path / "out.places.tsv")
    assert len(places) == 31
    assert {row["note"] for row in places} == {"rows_differ_from_the_table"}
    assert sum(row["at_annotated_gene"] == "yes" for row in places) == 29
    summary = json.loads((REPORT_004 / "alleles/a4.at_ref.summary.json").read_text())
    assert summary["settings"]["same_tolerance"] == 30


# ---- the places of an earlier run beside those of this one

OLD = "place_id contig start end members state"
NEW = OLD + " set_aside members_set_aside"


def test_old_places_are_kept_as_they_were_and_set_beside_the_new_ones(tmp_path):
    state, aside = "with_introns", "short_adjacent_exon"
    table(
        tmp_path / "old.tsv",
        OLD,
        [
            ("O1", "c", 100, 200, "t:1", state),
            ("O2", "c", 1000, 1100, "t:5,6", state),
            ("O3", "c", 2000, 2100, "v:1", state),
            ("O4", "c", 3000, 3100, "v:2", state),
            ("O5", "c", 4000, 4100, "v:3", "occupied"),
            ("O6", "c", 6000, 6100, "v:4", state),
            ("O7", "c", 6150, 6250, "v:5", state),
            ("O8", "c", 7000, 7100, "w:1,2", state),
            ("O9", "d", 100, 200, "v:6", state),
        ],
    )
    table(
        tmp_path / "new.tsv",
        NEW,
        [
            # the same place, which now also names a junction that is set aside
            ("N1", "c", 100, 200, "s:2;t:1", state, ".", "s:2"),
            # other ends, and another state
            ("N2", "c", 1000, 1050, "t:5", "unresolved", ".", "."),
            # only a place that is set aside is left
            ("N3", "c", 2000, 2100, "v:1", state, aside, "v:1"),
            # in the state now, where the old run had another state
            ("N5", "c", 4000, 4100, "v:3", state, ".", "."),
            ("N6", "c", 5000, 5100, "v:9", state, ".", "."),
            # one place where the old run had two
            ("N8", "c", 6000, 6250, "v:4;v:5", state, ".", "."),
            # the same place, of which one junction is set aside now
            ("N9", "c", 7000, 7100, "w:1,2", state, ".", "w:2"),
            # in the state and set aside: not a place that counts, so not "new"
            ("N10", "e", 100, 200, "v:7", state, aside, "v:7"),
            # the same numbers on another contig are another place
            ("N11", "e", 100, 200, "v:6", "occupied", ".", "."),
        ],
    )
    done = run("place_crosswalk.py", tmp_path / "old.tsv", tmp_path / "new.tsv", tmp_path / "x")
    assert done.returncode == 0, done.stderr
    lines = read_rows(tmp_path / "x.crosswalk.tsv")
    found = {
        (row["old_places"], row["new_places"]): (row["category"], row["in_the_state_now"])
        for row in lines
    }
    assert found == {
        ("O1", "N1"): ("retained", "yes"),
        ("O2", "N2"): ("regrouped", "no"),
        ("O3", "N3"): ("lost", "no"),
        ("O4", "."): ("lost", "no"),
        ("O6", "N8"): ("regrouped", "yes"),
        ("O7", "N8"): ("regrouped", "yes"),
        ("O8", "N9"): ("retained", "yes"),
        ("O9", "."): ("lost", "no"),
        ("O5", "N5"): ("new", "yes"),
        (".", "N6"): ("new", "yes"),
    }
    by_old = {row["old_places"]: row for row in lines}
    # the members of an old place are written as they were
    assert by_old["O2"]["old_members"] == "t:5,6"
    assert (by_old["O1"]["same_junctions"], by_old["O1"]["junctions_now_set_aside"]) == ("yes", ".")
    assert (by_old["O8"]["same_junctions"], by_old["O8"]["junctions_now_set_aside"]) == (
        "no",
        "w:2",
    )
    assert (by_old["O3"]["new_set_aside"], by_old["O3"]["new_states"]) == (aside, state)
    assert (by_old["O5"]["category"], by_old["O5"]["old_states"]) == ("new", "occupied")
    summary = json.loads((tmp_path / "x.crosswalk.json").read_text())
    assert summary["lines_by_category"] == {"retained": 2, "regrouped": 3, "lost": 3, "new": 2}
    assert summary["old_places_in_the_state"] == 8
    assert summary["new_places_in_the_state_not_set_aside"] == 5
    assert summary["old_places_by_category_and_in_the_state_now"] == {
        "retained": {"yes": 2, "no": 0},
        "regrouped": {"yes": 2, "no": 1},
        "lost": {"yes": 0, "no": 3},
    }
    # the table of run 004 beside itself, with the two columns it lacks: all retained
    old = read_rows(REPORT_004 / "alleles/a4.at_ref.alleles.tsv")
    table(
        tmp_path / "same.tsv",
        NEW,
        [(*(row[column] for column in OLD.split()), ".", ".") for row in old],
    )
    done = run(
        "place_crosswalk.py",
        REPORT_004 / "alleles/a4.at_ref.alleles.tsv",
        tmp_path / "same.tsv",
        tmp_path / "y",
    )
    assert done.returncode == 0, done.stderr
    summary = json.loads((tmp_path / "y.crosswalk.json").read_text())
    assert summary["lines_by_category"] == {"retained": 31, "regrouped": 0, "lost": 0, "new": 0}


# ---- a second look at places without a junction row

REASON = "sequence_in_other_without_junction_rows"
RECHECK = (
    "place_id members members_set_aside set_aside state reason other_contig other_start "
    "other_end other_strand other_counted_start other_counted_end other_member_strands"
)
TARGETS = (
    "stretch place_id contig first last other_start other_end other_strand counted_start "
    "counted_end junctions junction_strands junctions_set_aside"
)
LOCAL_ROWS = "transcript_id junction_index contig strand left_position right_position state"
CLOSE_UP = ("without_intron", "with_intron", "other_rows", "rows_elsewhere_only", "no_row")


def test_places_without_a_junction_row_are_cut_out_with_what_was_asked(tmp_path):
    contig = "".join("ACGT"[(i * 7 + i // 3) % 4] for i in range(9000))
    (tmp_path / "B.fa").write_text(f">c\n{contig}\n")
    (tmp_path / "tx.fa").write_text(">t\nAAAA\n>u\nCCCC\n>w\nGGGG\n")
    rows = [
        (
            "A:x:1-9",
            "t:1,2;u:1",
            "t:2",
            ".",
            "unresolved",
            REASON,
            "c",
            3001,
            3500,
            "+",
            3121,
            3380,
            "t:+,+;u:-",
        ),
        # near the start of the contig: the pad stops at base 1
        ("A:x:20-29", "u:1", ".", ".", "unresolved", REASON, "c", 501, 900, "-", 621, 780, "u:+-"),
        # not taken: another reason, another state, and a place that is set aside
        ("A:x:40-49", "w:1", ".", ".", "unresolved", "size_differs", "c", 1, 9, "+", 1, 9, "w:+"),
        ("A:x:60-69", "w:1", ".", ".", "occupied", ".", "c", 1, 9, "+", 1, 9, "w:+"),
        (
            "A:x:80-89",
            "w:1",
            "w:1",
            "short_adjacent_exon",
            "unresolved",
            REASON,
            "c",
            1,
            9,
            "+",
            1,
            9,
            "w:+",
        ),
    ]
    table(tmp_path / "A.at_B.alleles.tsv", RECHECK, rows)
    arguments = ("local_recheck.py", "prepare", tmp_path / "A.at_B.alleles.tsv", tmp_path / "B.fa")
    done = run(*arguments, tmp_path / "tx.fa", tmp_path / "out")
    assert done.returncode == 0, done.stderr
    assert "2 places, 2 transcripts" in done.stderr
    first, second = read_rows(tmp_path / "out.targets.tsv")
    assert (first["stretch"], first["place_id"], first["first"], first["last"]) == (
        "stretch1",
        "A:x:1-9",
        "1001",
        "5500",
    )
    assert (second["stretch"], second["first"], second["last"]) == ("stretch2", "1", "2900")
    # what the comparison of the two assemblies asked, copied as it is
    assert (first["other_start"], first["other_end"]) == ("3001", "3500")
    assert (first["counted_start"], first["counted_end"]) == ("3121", "3380")
    # the junction that is set aside is not asked about, and its strand is left out too
    assert (first["junctions"], first["junction_strands"]) == ("t:1;u:1", "t:+;u:-")
    assert (second["junctions"], second["junction_strands"]) == ("u:1", "u:+-")
    # it is still named, for the check that the records give no row between the flanks
    assert (first["junctions_set_aside"], second["junctions_set_aside"]) == ("t:2", ".")
    fasta = (tmp_path / "out.targets.fa").read_text().split()
    assert fasta == [">stretch1", contig[1000:5500], ">stretch2", contig[:2900]]
    assert (tmp_path / "out.transcripts.fa").read_text() == ">t\nAAAA\n>u\nCCCC\n"
    (tmp_path / "few.fa").write_text(">t\nAAAA\n")
    done = run(*arguments, tmp_path / "few.fa", tmp_path / "x")
    assert done.returncode != 0 and "has no transcript u" in done.stderr
    # a table of the comparison from before these columns
    table(tmp_path / "old.tsv", " ".join(RECHECK.split()[:10]), [row[:10] for row in rows])
    done = run(
        "local_recheck.py",
        "prepare",
        tmp_path / "old.tsv",
        tmp_path / "B.fa",
        tmp_path / "tx.fa",
        tmp_path / "x",
    )
    assert done.returncode != 0 and "missing columns" in done.stderr


# One place for the tests below: the stretch between the flanks is 2501 to 3300 of
# contig c, a row counts from 2621 to 3180, and the stretch that is cut out, with a pad
# of 2,000 bases, is 501 to 5300.
def target(
    number: int, junctions: str = "t:1", strands: str = "t:+", set_aside: str = "."
) -> tuple:
    name = f"stretch{number}"
    place = (name, f"A:x:{number}", "c", 501, 5300, 2501, 3300, "+", 2621, 3180)
    return (*place, junctions, strands, set_aside)


def close_up(tmp_path, rows: list[tuple], targets: list[tuple] | None = None) -> dict:
    """The line of the first place, for rows given in positions of the assembly."""
    table(tmp_path / "targets.tsv", TARGETS, targets or [target(1)])
    local = [(*row[:4], row[4] - 500, row[5] - 500, row[6]) for row in rows]
    table(tmp_path / "local.junctions.tsv", LOCAL_ROWS, local)
    done = run(
        "local_recheck.py",
        "report",
        tmp_path / "targets.tsv",
        tmp_path / "local.junctions.tsv",
        tmp_path / "out",
    )
    assert done.returncode == 0, done.stderr
    return read_rows(tmp_path / "out.recheck.tsv")[0]


def test_a_row_of_the_close_up_counts_only_where_the_place_would_lie(tmp_path):
    """Found by the review agent. A row 2,000 bases before the place, in the pad, a row
    on the other strand, and a row at the place each gave ``without_intron``. The rows
    are carried back to the assembly and asked what the comparison asks."""
    in_the_pad = ("t", 1, "stretch1", "+", 520, 521, "no_intron")
    line = close_up(tmp_path, [in_the_pad])
    assert (line["close_up"], line["rows_by_state"]) == ("rows_elsewhere_only", ".")
    assert line["rows"] == "t:1|no_intron|520|521|+|outside_the_flanks"
    other_strand = ("t", 1, "stretch1", "-", 2901, 2900, "no_intron")
    line = close_up(tmp_path, [other_strand])
    assert line["close_up"] == "rows_elsewhere_only"
    assert line["rows"] == "t:1|no_intron|2901|2900|-|on_the_other_strand"
    at_the_place = ("t", 1, "stretch1", "+", 2900, 2901, "no_intron")
    line = close_up(tmp_path, [at_the_place])
    assert (line["close_up"], line["rows_by_state"]) == ("without_intron", "no_intron:1")
    assert line["rows"] == "t:1|no_intron|2900|2901|+|where_the_place_would_lie"
    # in the margin between a flank and the place, as a parent gene next to a copy is
    in_the_margin = ("t", 1, "stretch1", "+", 2550, 2551, "no_intron")
    line = close_up(tmp_path, [in_the_margin])
    assert line["close_up"] == "rows_elsewhere_only"
    assert line["rows"].endswith("|beside_the_place")
    # an intron that starts at the place and ends beyond the right flank
    across = ("t", 1, "stretch1", "+", 2900, 3400, "intron_like")
    assert close_up(tmp_path, [across])["rows"].endswith("|outside_the_flanks")
    # the slack of 30 bases is in the stretch that was copied: 2621 counts, 2620 does not
    line = close_up(tmp_path, [("t", 1, "stretch1", "+", 2621, 2622, "no_intron")])
    assert line["close_up"] == "without_intron"
    line = close_up(tmp_path, [("t", 1, "stretch1", "+", 2620, 2621, "no_intron")])
    assert line["close_up"] == "rows_elsewhere_only"
    # all of them together: the one row that counts decides, and the others are shown
    line = close_up(tmp_path, [in_the_pad, other_strand, at_the_place, in_the_margin])
    assert (line["close_up"], line["rows_by_state"]) == ("without_intron", "no_intron:1")
    assert line["rows"].count("|") == 20
    # the other answers, the junctions of other places, and each junction on its strand
    targets = [target(1, "t:1;u:1", "t:+;u:-"), target(2, "w:1", "w:+")]
    rows = [
        ("t", 1, "stretch1", "+", 2700, 3050, "intron_like"),
        ("u", 1, "stretch1", "-", 3101, 3100, "other_gap"),
        # the junction of the second place on the stretch of the first one says nothing
        ("w", 1, "stretch1", "+", 2900, 2901, "no_intron"),
    ]
    line = close_up(tmp_path, rows, targets)
    assert (line["close_up"], line["rows_by_state"]) == ("with_intron", "intron_like:1,other_gap:1")
    assert read_rows(tmp_path / "out.recheck.tsv")[1]["close_up"] == "no_row"
    line = close_up(tmp_path, rows[1:], targets)
    assert line["close_up"] == "other_rows"
    # u is asked for on the reverse strand, so its row on the forward strand is elsewhere
    line = close_up(tmp_path, [("u", 1, "stretch1", "+", 3000, 3001, "no_intron")], targets)
    assert line["close_up"] == "rows_elsewhere_only"
    summary = json.loads((tmp_path / "out.recheck.json").read_text())
    assert summary == {
        "places": 2,
        "close_up": {**dict.fromkeys(CLOSE_UP, 0), "rows_elsewhere_only": 1, "no_row": 1},
        "junctions": 3,
        "junctions_by_close_up": {
            **dict.fromkeys(CLOSE_UP, 0),
            "rows_elsewhere_only": 1,
            "no_row": 2,
        },
    }
    table(tmp_path / "odd.tsv", LOCAL_ROWS, [("t", 1, "chr1", "+", 1, 2, "no_intron")])
    done = run(
        "local_recheck.py", "report", tmp_path / "targets.tsv", tmp_path / "odd.tsv", tmp_path / "x"
    )
    assert done.returncode != 0 and "is no stretch" in done.stderr


ANNOTATION = (
    "gene_id transcript_id junction_index junction_position contig strand intron_start "
    "intron_end intron_length"
)
RULES = {
    "flank": 30,
    "min_aligned": 20,
    "max_gap": 10,
    "max_shift": 10,
    "min_flank_identity": 0.6,
    "short_exon": 20,
}


def record(name: str, flag: int, position: int, cigar: str) -> str:
    return f"{name}\t{flag}\tc\t{position}\t60\t{cigar}\t*\t0\t0\t*\t*\n"


def original(
    tmp_path,
    names: list[str],
    sam_text: str,
    targets: list[tuple] | None = None,
    rules: dict | None = None,
) -> subprocess.CompletedProcess:
    """One place per transcript, each asked about its first junction on the forward
    strand. The transcripts have 100 bases and a junction after base 40. ``v`` has
    two, after bases 50 and 55, ``w`` two, after bases 40 and 70, and ``y`` two, after
    bases 40 and 85."""
    if targets is None:
        targets = [target(number, f"{name}:1", f"{name}:+") for number, name in enumerate(names, 1)]
    table(tmp_path / "targets.tsv", TARGETS, targets)
    annotation = [("g", name, 1, 40, "c", "+", 9041, 9540, 500) for name in "abdefhkmnopqwy"]
    annotation += [("g", "w", 2, 70, "c", "+", 9571, 9870, 300)]
    annotation += [("g", "y", 2, 85, "c", "+", 9586, 9885, 300)]
    annotation += [("g", "v", 1, 50, "c", "+", 9051, 9550, 500)]
    annotation += [("g", "v", 2, 55, "c", "+", 9556, 9855, 300)]
    table(tmp_path / "j.tsv", ANNOTATION, annotation)
    (tmp_path / "rows.summary.json").write_text(json.dumps({**(rules or RULES), "rows": 5}))
    command = [sys.executable, str(SCRIPTS / "local_recheck.py"), "original"]
    command += [str(tmp_path / name) for name in ("targets.tsv", "j.tsv", "rows.summary.json")]
    return subprocess.run(
        [*command, str(tmp_path / "out")], input=sam_text, capture_output=True, text=True
    )


def test_the_records_say_which_requirement_kept_a_row_from_being_written(tmp_path):
    """Asked for by the review agent: an alignment to the stretch alone cannot say why
    the alignment to the whole assembly gave no row. The records that the rows were
    made from can, by the function that writes the rows."""
    sam_text = (
        "@SQ\tSN:c\tLN:9000\n"
        # a: no record between the flanks. One on another contig and one far away.
        + record("a", 0, 7000, "100=").replace("\tc\t", "\tz\t")
        + record("a", 256, 7000, "100=")
        # b: a record between the flanks, on the reverse strand, that ends at the junction
        + record("b", 16, 2800, "60S40=")
        # d: aligned up to the junction and not beyond it
        + record("d", 0, 2800, "40=60S")
        # e: 15 aligned bases before the junction, where 20 are asked for
        + record("e", 0, 2800, "25S75=")
        # v: the exon of 5 bases between its two junctions is left out
        + record("v", 0, 2800, "50=5I50=")
        # f: 13 of the 30 bases before the junction are mismatches
        + record("f", 0, 2800, "27=13X60=")
        # h: the junction lies at 2489, before the flanks' stretch, in an alignment that
        # reaches into it. Its row is not between the flanks.
        + record("h", 0, 2450, "100=")
        # k: two records. The one that came further decides.
        + record("k", 0, 2800, "40=60S")
        + record("k", 256, 2900, "27=13X60=")
        # m: unmapped
        + record("m", 4, 0, "*")
    )
    done = original(tmp_path, list("abdevfhkm"), sam_text)
    assert done.returncode == 0, done.stderr
    answers = {row["transcript_id"]: row for row in read_rows(tmp_path / "out.original.tsv")}
    assert {name: row["original"] for name, row in answers.items()} == {
        "a": "no_alignment_between_the_flanks",
        "b": "alignment_on_the_other_strand_only",
        "d": "junction_not_covered",
        "e": "flank_not_aligned",
        "v": "exon_not_aligned",
        "f": "flank_identity",
        "h": "junction_aligned_outside_the_flanks",
        "k": "flank_identity",
        "m": "no_alignment_between_the_flanks",
    }
    assert answers["k"]["all_found"] == "flank_identity,junction_not_covered"
    records = {
        (row["transcript_id"], row["record"]): row
        for row in read_rows(tmp_path / "out.original.records.tsv")
    }
    # the records of a that do not reach the stretch have no line
    assert {name for name, _ in records} == set("bdevfhk")
    low = records[("f", "7")]
    assert (low["found"], low["where"]) == ("flank_identity", "where_the_place_would_lie")
    assert (low["left_position"], low["right_position"]) == ("2839", "2840")
    assert (low["left_identity"], low["right_identity"]) == ("0.5667", "1.0000")
    assert (low["left_aligned"], low["strand_asked_for"]) == ("30", "yes")
    few = records[("e", "5")]
    assert (few["found"], few["left_aligned"], few["right_aligned"]) == (
        "flank_not_aligned",
        "15",
        "30",
    )
    assert records[("d", "4")]["left_position"] == "."
    reverse = records[("b", "3")]
    assert (reverse["strand"], reverse["strand_asked_for"]) == ("-", "no")
    outside = records[("h", "8")]
    assert (outside["found"], outside["where"]) == ("row:no_intron", "outside_the_flanks")
    assert (outside["alignment_start"], outside["alignment_end"]) == ("2450", "2549")
    summary = json.loads((tmp_path / "out.original.json").read_text())
    assert (summary["records"], summary["places"], summary["junctions"]) == (11, 9, 9)
    # the summary of the rows names one length, as a run before the two kinds of exon
    # were told apart does, and the step reads it with that length for every exon
    assert summary["settings"] == {**RULES, "short_terminal_exon": 20}
    assert summary["junctions_by_original"]["flank_identity"] == 2
    assert summary["places_by_the_junction_that_came_furthest"] == {
        "row_between_the_flanks": 0,
        "flank_identity": 2,
        "exon_not_aligned": 1,
        "flank_not_aligned": 1,
        "junction_not_covered": 1,
        "alignment_beside_the_place": 0,
        "junction_aligned_outside_the_flanks": 1,
        "alignment_on_the_other_strand_only": 1,
        "no_alignment_between_the_flanks": 2,
    }
    # each line of a record says what that record gives, and the gap with its shift
    assert (low["original"], low["gap"], low["gap_shift"]) == ("flank_identity", "0", "0")
    assert outside["original"] == "junction_aligned_outside_the_flanks"
    assert (reverse["original"], reverse["where"]) == (
        "alignment_on_the_other_strand_only",
        "where_the_place_would_lie",
    )
    # both answers of a place side by side
    table(tmp_path / "local.tsv", LOCAL_ROWS, [("f", 1, "stretch6", "+", 2400, 2401, "no_intron")])
    done = run(
        "local_recheck.py",
        "report",
        tmp_path / "targets.tsv",
        tmp_path / "local.tsv",
        tmp_path / "both",
        "--original",
        tmp_path / "out.original.tsv",
    )
    assert done.returncode == 0, done.stderr
    lines = by(tmp_path / "both.recheck.tsv", "place_id")
    assert (lines[("A:x:6",)]["original"], lines[("A:x:6",)]["close_up"]) == (
        "flank_identity",
        "without_intron",
    )
    assert lines[("A:x:1",)]["original"] == "no_alignment_between_the_flanks"
    summary = json.loads((tmp_path / "both.recheck.json").read_text())
    for title in (
        "junctions_by_original_and_close_up",
        "places_by_the_furthest_original_and_close_up",
    ):
        assert summary[title]["flank_identity"]["without_intron"] == 1
        assert summary[title]["flank_identity"]["no_row"] == 1
        assert "row_between_the_flanks" not in summary[title]
    own = by(tmp_path / "both.recheck.junctions.tsv", "place_id", "transcript_id")
    assert (own[("A:x:8", "k")]["original"], own[("A:x:8", "k")]["all_found"]) == (
        "flank_identity",
        "flank_identity,junction_not_covered",
    )
    # a table that is not of these places
    table(
        tmp_path / "other.tsv",
        "stretch transcript_id junction_index set_aside original all_found",
        [("stretch1", "a", 1, "no", "flank_identity", "flank_identity")],
    )
    done = run(
        "local_recheck.py",
        "report",
        tmp_path / "targets.tsv",
        tmp_path / "local.tsv",
        tmp_path / "both",
        "--original",
        tmp_path / "other.tsv",
    )
    assert done.returncode != 0 and "is not a table of the junctions" in done.stderr


@pytest.mark.parametrize(
    ("named", "wanted"),
    [
        ({"short_exon": 24}, (24, 24)),
        ({"short_exon": 0}, (0, 0)),
        ({"short_exon": 22, "short_terminal_exon": 20}, (22, 20)),
        ({"short_exon": 24, "short_terminal_exon": 30}, (24, 30)),
    ],
)
def test_the_replay_names_the_lengths_of_the_run_it_reads(tmp_path, named, wanted):
    """A summary with one length is of a run that used it for every exon, above 20 too."""
    done = original(tmp_path, ["a"], record("a", 0, 101, "100="), rules={**RULES, **named})
    assert done.returncode == 0, done.stderr
    settings = json.loads((tmp_path / "out.original.json").read_text())["settings"]
    assert (settings["short_exon"], settings["short_terminal_exon"]) == wanted


def test_an_alignment_that_skips_the_whole_stretch_is_still_read(tmp_path):
    """Found by the review agent. The alignment has 40 bases before the left flank's
    end and 60 after the right flank's start, and nothing between. Its row lies at
    2499 and 3302, which is between the flanks as the comparison asks it, to within 10
    bases. The records were chosen by their aligned bases, so this one was never
    read, and the command said that there was no alignment and ended well."""
    done = original(tmp_path, ["a"], record("a", 0, 2460, "40=802N60="))
    assert done.returncode != 0 and "1 junctions have a row between the flanks" in done.stderr
    (found,) = read_rows(tmp_path / "out.original.records.tsv")
    assert (found["found"], found["left_position"], found["right_position"]) == (
        "row:other_gap",
        "2499",
        "3302",
    )
    assert (found["where"], found["original"]) == ("beside_the_place", "row_between_the_flanks")
    assert read_rows(tmp_path / "out.original.tsv")[0]["original"] == "row_between_the_flanks"
    # with its two positions exactly at the ends of the stretch
    done = original(tmp_path, ["a"], record("a", 0, 2462, "40=798N60="))
    assert done.returncode != 0 and "row between the flanks" in done.stderr
    # and 14 bases beyond them, which the comparison does not count either
    done = original(tmp_path, ["a"], record("a", 0, 2448, "40=826N60="))
    assert done.returncode == 0, done.stderr
    assert read_rows(tmp_path / "out.original.records.tsv") == []
    (line,) = read_rows(tmp_path / "out.original.tsv")
    assert line["original"] == "no_alignment_between_the_flanks"
    # The same skip in a record that fails the identity of a flank gives no row. It
    # holds the junction between the flanks and beside the place, and has a line.
    done = original(tmp_path, ["a"], record("a", 0, 2460, "27=13X802N60="))
    assert done.returncode == 0, done.stderr
    (found,) = read_rows(tmp_path / "out.original.records.tsv")
    assert (found["found"], found["where"], found["original"]) == (
        "flank_identity",
        "beside_the_place",
        "alignment_beside_the_place",
    )


def test_a_row_of_a_junction_that_is_set_aside_contradicts_the_place_too(tmp_path):
    """Found by the review agent. The place has two junctions of one transcript, and
    the second, next to a last exon of 15 bases, is set aside. A record gives a row for
    that second junction where the place would lie. The comparison would then have
    given the place another reason. Only the first junction was read, so the command
    said that it was not covered and ended well."""
    targets = [target(1, "y:1", "y:+", "y:2")]
    done = original(tmp_path, [], record("y", 0, 2680, "65S35="), targets)
    assert done.returncode != 0, done.stderr
    assert "1 junctions have a row between the flanks" in done.stderr
    assert "(1 of them junctions that are set aside)" in done.stderr
    found = by(tmp_path / "out.original.records.tsv", "junction_index")
    # the junction that is asked about keeps its own answer
    assert (found[("1",)]["found"], found[("1",)]["original"]) == (
        "not_covered",
        "junction_not_covered",
    )
    assert found[("1",)]["junction_set_aside"] == "no"
    row = found[("2",)]
    assert (row["found"], row["left_position"], row["right_position"]) == (
        "row:no_intron",
        "2699",
        "2700",
    )
    assert (row["junction_set_aside"], row["original"], row["strand_asked_for"]) == (
        "yes",
        "row_between_the_flanks",
        ".",
    )
    first, second = read_rows(tmp_path / "out.original.tsv")
    assert (first["junction_index"], first["set_aside"], first["original"]) == (
        "1",
        "no",
        "junction_not_covered",
    )
    assert (second["junction_index"], second["set_aside"], second["original"]) == (
        "2",
        "yes",
        "row_between_the_flanks",
    )
    summary = json.loads((tmp_path / "out.original.json").read_text())
    assert summary["junctions_set_aside_with_a_row_between_the_flanks"] == 1
    assert summary["junctions_by_original"]["row_between_the_flanks"] == 0
    assert summary["places_by_the_junction_that_came_furthest"]["row_between_the_flanks"] == 1
    # also on the other strand and in a margin
    done = original(tmp_path, [], record("y", 16, 2500, "35=65S"), targets)
    assert done.returncode != 0 and "row between the flanks" in done.stderr
    # A record that gives the junction that is set aside no row has no line for it,
    # and nothing is counted for it.
    done = original(tmp_path, [], record("y", 0, 2680, "75S25="), targets)
    assert done.returncode == 0, done.stderr
    assert [row["junction_index"] for row in read_rows(tmp_path / "out.original.tsv")] == ["1"]
    lines = read_rows(tmp_path / "out.original.records.tsv")
    assert {row["junction_index"] for row in lines} == {"1"}


def test_where_a_record_holds_the_junction_comes_before_what_it_failed(tmp_path):
    """Found by the review agent. An alignment wholly in the left margin failed the
    identity of a flank, and the place was said to have no row for that reason. No
    alignment there could have given the place a row."""
    in_the_margin = record("n", 0, 2505, "27=13X60=")
    done = original(tmp_path, ["n"], in_the_margin)
    assert done.returncode == 0, done.stderr
    (line,) = read_rows(tmp_path / "out.original.tsv")
    assert (line["original"], line["all_found"]) == (
        "alignment_beside_the_place",
        "alignment_beside_the_place",
    )
    (found,) = read_rows(tmp_path / "out.original.records.tsv")
    # what was measured stays in the table of records
    assert (found["found"], found["where"]) == ("flank_identity", "beside_the_place")
    assert (found["left_position"], found["left_identity"]) == ("2544", "0.5667")
    assert found["original"] == "alignment_beside_the_place"
    # the same alignment where the place would lie is a failure of the identity
    done = original(tmp_path, ["n"], record("n", 0, 2700, "27=13X60="))
    assert done.returncode == 0, done.stderr
    assert read_rows(tmp_path / "out.original.tsv")[0]["original"] == "flank_identity"
    # both: the one at the place decides, and the other one is still listed
    done = original(tmp_path, ["n"], in_the_margin + record("n", 256, 2700, "27=13X60="))
    (line,) = read_rows(tmp_path / "out.original.tsv")
    assert (line["original"], line["all_found"]) == (
        "flank_identity",
        "flank_identity,alignment_beside_the_place",
    )
    # a record that ends at the junction and lies in the margin with all of its bases
    done = original(tmp_path, ["o"], record("o", 0, 2520, "40=60S"))
    (line,) = read_rows(tmp_path / "out.original.tsv")
    assert line["original"] == "alignment_beside_the_place"
    (found,) = read_rows(tmp_path / "out.original.records.tsv")
    assert (found["found"], found["where"], found["left_position"]) == (
        "not_covered",
        "beside_the_place",
        ".",
    )
    # the same record with bases where the place would lie
    done = original(tmp_path, ["o"], record("o", 0, 2600, "40=60S"))
    assert read_rows(tmp_path / "out.original.tsv")[0]["original"] == "junction_not_covered"
    # a margin hit ranks under every failure at the place and above a record outside
    summary = json.loads((tmp_path / "out.original.json").read_text())
    order = list(summary["junctions_by_original"])
    assert order.index("junction_not_covered") < order.index("alignment_beside_the_place")
    assert order.index("alignment_beside_the_place") < order.index(
        "junction_aligned_outside_the_flanks"
    )


def test_a_rejected_junction_lies_where_its_row_would_have_lain(tmp_path):
    """Found by the review agent. The aligner put a gap of 400 bases three bases after
    the junction. The junction script moves such a gap to the junction, so a row would
    have had its second position 400 bases on, beyond the flank. The rejected junction
    was located by the positions from before that."""
    done = original(tmp_path, ["p"], record("p", 0, 2900, "27=13X3=400N57="))
    assert done.returncode == 0, done.stderr
    (found,) = read_rows(tmp_path / "out.original.records.tsv")
    assert (found["found"], found["left_position"], found["right_position"]) == (
        "flank_identity",
        "2939",
        "3340",
    )
    assert (found["gap"], found["gap_shift"], found["where"]) == ("400", "3", "outside_the_flanks")
    (line,) = read_rows(tmp_path / "out.original.tsv")
    assert line["original"] == "junction_aligned_outside_the_flanks"
    # with the 13 mismatches as matches, the same path gives a row at the same two
    # positions, which is no row between the flanks
    done = original(tmp_path, ["q"], record("q", 0, 2900, "43=400N57="))
    assert done.returncode == 0, done.stderr
    (row,) = read_rows(tmp_path / "out.original.records.tsv")
    assert (row["found"], row["left_position"], row["right_position"]) == (
        "row:intron_like",
        "2939",
        "3340",
    )
    assert (row["gap"], row["gap_shift"], row["where"]) == ("400", "3", "outside_the_flanks")
    # An earlier rejection is located the same way. Here 25 bases are left out at the
    # start, so the junction lies at 2914 and, with the gap moved to it, 3315.
    done = original(tmp_path, ["p"], record("p", 0, 2900, "25S15=3=400N57="))
    (found,) = read_rows(tmp_path / "out.original.records.tsv")
    assert (found["found"], found["left_position"], found["right_position"]) == (
        "flank_not_aligned",
        "2914",
        "3315",
    )
    assert (found["gap_shift"], found["where"]) == ("3", "outside_the_flanks")


def test_the_two_answers_of_a_place_are_joined_junction_by_junction(tmp_path):
    """The review agent's answer: in a place with two junctions, the record that came
    furthest and the row of the close-up can be of different junctions."""
    targets = [target(1, "w:1,2", "w:+,+")]
    # the record ends 5 bases before the second junction, and fails the identity at
    # the first one
    done = original(tmp_path, [], record("w", 0, 2800, "27=13X25=35S"), targets)
    assert done.returncode == 0, done.stderr
    first, second = read_rows(tmp_path / "out.original.tsv")
    assert (first["original"], second["original"]) == ("flank_identity", "junction_not_covered")
    # the close-up shows the second junction
    table(tmp_path / "local.tsv", LOCAL_ROWS, [("w", 2, "stretch1", "+", 2369, 2370, "no_intron")])
    done = run(
        "local_recheck.py",
        "report",
        tmp_path / "targets.tsv",
        tmp_path / "local.tsv",
        tmp_path / "both",
        "--original",
        tmp_path / "out.original.tsv",
    )
    assert done.returncode == 0, done.stderr
    (place,) = read_rows(tmp_path / "both.recheck.tsv")
    assert (place["original"], place["close_up"]) == ("flank_identity", "without_intron")
    first, second = read_rows(tmp_path / "both.recheck.junctions.tsv")
    assert (first["junction_index"], first["original"], first["close_up"]) == (
        "1",
        "flank_identity",
        "no_row",
    )
    assert (second["junction_index"], second["original"], second["close_up"]) == (
        "2",
        "junction_not_covered",
        "without_intron",
    )
    assert second["rows"] == "w:2|no_intron|2869|2870|+|where_the_place_would_lie"
    summary = json.loads((tmp_path / "both.recheck.json").read_text())
    # no junction failed the identity and was then found. The place summary alone
    # would read as if one had.
    assert summary["junctions_by_original_and_close_up"] == {
        "flank_identity": {**dict.fromkeys(CLOSE_UP, 0), "no_row": 1},
        "junction_not_covered": {**dict.fromkeys(CLOSE_UP, 0), "without_intron": 1},
    }
    assert summary["places_by_the_furthest_original_and_close_up"] == {
        "flank_identity": {**dict.fromkeys(CLOSE_UP, 0), "without_intron": 1}
    }
    assert (summary["junctions"], summary["junctions_by_close_up"]["without_intron"]) == (2, 1)


def test_records_that_give_a_row_between_the_flanks_are_not_those_of_the_table(tmp_path):
    """The reason of the place says that the table has no row between the flanks. A
    record that gives one there means that something does not belong together."""
    done = original(tmp_path, ["a"], record("a", 0, 2800, "100="))
    assert done.returncode != 0 and "1 junctions have a row between the flanks" in done.stderr
    (line,) = read_rows(tmp_path / "out.original.tsv")
    assert line["original"] == "row_between_the_flanks"
    # also on the other strand, and in a margin: the table holds no row there either
    done = original(tmp_path, ["a"], record("a", 16, 2480, "100="))
    assert done.returncode != 0 and "row between the flanks" in done.stderr
    (found,) = read_rows(tmp_path / "out.original.records.tsv")
    assert (found["where"], found["strand_asked_for"]) == ("beside_the_place", "no")
    # input that does not fit
    done = original(tmp_path, ["a"], "")
    assert done.returncode != 0 and "no SAM records" in done.stderr
    done = original(tmp_path, ["x"], record("x", 0, 2800, "100="))
    assert done.returncode != 0 and "has no transcript x" in done.stderr
    (tmp_path / "rows.summary.json").write_text("{}")
    command = [sys.executable, str(SCRIPTS / "local_recheck.py"), "original"]
    command += [str(tmp_path / name) for name in ("targets.tsv", "j.tsv", "rows.summary.json")]
    done = subprocess.run(
        [*command, str(tmp_path / "out")],
        input=record("a", 0, 2800, "100="),
        capture_output=True,
        text=True,
    )
    assert done.returncode != 0 and "no setting flank" in done.stderr


# ---- all of it on the constructed gene with an exon of 9 bases


def test_the_scripts_on_a_gene_with_a_short_exon_and_a_real_aligner(tmp_path):
    pytest.importorskip("mappy", reason="needs minimap2's Python module")
    found = both_scripts(tmp_path, build(tmp_path, 0, "+"))
    annotation = tmp_path / "ref/annotation"
    # the control: one junction without its intron at the gene, one with another gap,
    # and one exact, by the length of the shorter exon
    done = subprocess.run(
        [
            sys.executable,
            str(SUMMARY_004),
            str(annotation / "annotation.junctions.tsv"),
            str(tmp_path / "truth.reference.junctions.tsv"),
            str(tmp_path / "summary.reference"),
        ],
        capture_output=True,
        text=True,
    )
    assert done.returncode == 0, done.stderr
    done = run(
        "control_by_exon_length.py",
        tmp_path / "truth.reference.per_junction.tsv",
        tmp_path / "summary.reference.control.tsv",
        tmp_path / "truth.reference.junctions.tsv",
        tmp_path / "control",
    )
    assert done.returncode == 0, done.stderr
    lengths = by(tmp_path / "control.by_length.tsv", "kind", "shorter_exon")
    short = lengths[("internal", "5-9")]
    assert (short["junctions"], short["right"]) == ("2", "0")
    assert (short["no_intron_at_gene"], short["other_gap_at_gene"]) == ("1", "1")
    assert (short["any_no_intron_at_gene"], short["right_and_any_no_intron_at_gene"]) == ("1", "0")
    assert lengths[("all", "100+")]["exact"] == "1"
    at_20 = by(tmp_path / "control.by_cutoff.tsv", "kind", "cutoff")[("all", "20")]
    assert (at_20["set_aside_not_right"], at_20["counted_not_right"]) == ("2", "0")
    assert at_20["set_aside_any_no_intron_at_gene"] == "1"
    assert at_20["counted_any_no_intron_at_gene"] == "0"
    # the tables of the comparison hold what the later steps read: no place here has
    # the reason that step H asks about, and none has introns in the other assembly
    done = run(
        "local_recheck.py",
        "prepare",
        tmp_path / "sample_at_reference.alleles.tsv",
        tmp_path / "reference.fa",
        annotation / "annotation.multiexon.fa",
        tmp_path / "recheck",
    )
    assert done.returncode == 0 and "0 places, 0 transcripts" in done.stderr, done.stderr
    done = run(
        "intron_sequences.py",
        tmp_path / "sample_at_reference.alleles.tsv",
        annotation / "annotation.junctions.tsv",
        tmp_path / "reference.fa",
        tmp_path / "introns",
    )
    assert done.returncode == 0 and "0 places, 0 introns written" in done.stderr, done.stderr
    # the places of the sample, in the reference
    done = run(
        "place_strata.py",
        tmp_path / "sample.places.tsv",
        annotation / "annotation.transcripts.tsv",
        tmp_path / "sample.fa",
        tmp_path / "sample",
        "--alleles",
        f"reference={tmp_path / 'sample_at_reference.alleles.tsv'}",
    )
    assert done.returncode == 0, done.stderr
    strata = json.loads((tmp_path / "sample.strata.json").read_text())["strata"]["set_aside"]
    assert strata["not_set_aside"]["reference"]["empty"] == 1
    assert strata["short_adjacent_exon"]["reference"]["occupied"] == 1
    rows = read_rows(tmp_path / "sample.strata.tsv")
    # The place at the gene and the copy share a junction, 6,000 bases apart. It is
    # the junction that is set aside, so the two are neighbors with every member only.
    # Among the places that count, the copy has no neighbor.
    assert {row["shared_junction_places_all_members"] for row in rows} == {"1"}
    assert all(5000 < int(row["nearest_shared_junction_all_members"]) < 8000 for row in rows)
    assert sorted(row["shared_junction_places"] for row in rows) == [".", "0"]
    # every flank of the sample lies once in the sample
    (tmp_path / "sample.own.sam").write_text(
        flank_alignments(tmp_path / "sample.fa", tmp_path / "sample.flanks.fa")
    )
    done = run(
        "flank_diagnosis.py",
        tmp_path / "sample.places.tsv",
        tmp_path / "sample.own.sam",
        tmp_path / "s",
    )
    assert done.returncode == 0, done.stderr
    summary = json.loads((tmp_path / "s.flanks.json").read_text())
    assert summary["flanks_by_outcome"] == {"placed_once": 4}
    assert len(found.places["sample"]) == 2
    with open(tmp_path / "s.flanks.tsv", newline="") as handle:
        assert {row["at_home"] for row in csv.DictReader(handle, delimiter="\t")} == {"yes"}
    assert SCRIPT.exists()


# ---- on simulated assemblies, with a real aligner


@pytest.fixture(scope="module")
def haplotype_in_reference(tmp_path_factory):
    """Seed 11 with diverged copies: one haplotype of the sample and the reference,
    through both truth-set scripts. The haplotype has lost an intron of one gene."""
    pytest.importorskip("mappy", reason="needs minimap2's Python module")
    root = tmp_path_factory.mktemp("pair")
    diverged = (0.99, 0.95, 0.9, 0.85, 0.8, 0.75)
    scenario = Scenario(seed=11, long_depth=0, short_depth=0, diverged_copies=diverged)
    simulation = write_simulation(scenario, root / "sim")
    prepare_annotation(root / "sim/reference.fa", root / "sim/annotation.gtf", root / "ref")
    records = transcript_alignments(simulation, root, "reference")
    junction_rows(simulation, root, "reference", sam=records)
    junction_rows(simulation, root, "haplotype1")
    for assembly in ("reference", "haplotype1"):
        places_of(root, assembly)
    alleles = alleles_at(root, "haplotype1", "reference")
    return SimpleNamespace(root=root, alleles=alleles, records=records)


def fasta_of(path: Path) -> dict[str, str]:
    found: dict[str, str] = {}
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            found[name] = ""
        else:
            found[name] += line
    return found


def test_the_intron_that_a_haplotype_lost_is_written_as_the_reference_has_it(
    haplotype_in_reference, tmp_path
):
    root = haplotype_in_reference.root
    lost = [row for row in haplotype_in_reference.alleles if row["state"] == "with_introns"]
    assert len(lost) == 1 and lost[0]["at_annotated_gene"] == "yes"
    arguments = (
        root / "haplotype1_at_reference.alleles.tsv",
        root / "ref/annotation/annotation.junctions.tsv",
        root / "sim" / ASSEMBLIES["reference"],
    )
    done = run("intron_sequences.py", *arguments, tmp_path / "now")
    assert done.returncode == 0, done.stderr
    links = read_rows(tmp_path / "now.links.tsv")
    assert links and {row["match"] for row in links} == {"annotated"}
    assert {row["place_id"] for row in links} == {lost[0]["place_id"]}
    # each record is the stretch of the reference that the annotation calls the intron
    reference = fasta_of(root / "sim" / ASSEMBLIES["reference"])
    written = fasta_of(tmp_path / "now.introns.fa")
    for row in links:
        start, end = int(row["annotated_start"]), int(row["annotated_end"])
        assert written[row["intron"]] == reference[row["contig"]][start - 1 : end]
        assert row["intron"] == f"{row['contig']}:{start}-{end}"
    for row in read_rows(tmp_path / "now.introns.tsv"):
        assert row["ends"] == "GT..AG", row
    # The second form finds the rows again from the junction table of the reference,
    # as a run before these columns did, and must come to the same introns. The tables
    # of this run have every column that an old table has.
    done = run(
        "intron_sequences.py",
        *arguments,
        tmp_path / "old",
        "--legacy-places",
        root / "haplotype1.places.tsv",
        "--legacy-rows",
        root / "truth.reference.junctions.tsv",
    )
    assert done.returncode == 0, done.stderr
    for name in ("introns.tsv", "introns.fa", "links.tsv", "places.tsv"):
        assert (tmp_path / f"old.{name}").read_text() == (tmp_path / f"now.{name}").read_text()
    (place,) = read_rows(tmp_path / "old.places.tsv")
    assert place["note"] == "."


def test_the_records_give_the_rows_that_the_table_has(haplotype_in_reference, tmp_path):
    """The other way round from step H, as a check of the reading of the records: at a
    place that the reference holds too, the table has rows where the place would lie.
    The records must give a row for each of them, at the same two positions."""
    root = haplotype_in_reference.root
    occupied = [row for row in haplotype_in_reference.alleles if row["state"] == "occupied"]
    assert len(occupied) >= 5
    targets = []
    expected = {}
    for number, place in enumerate(occupied, start=1):
        first = max(1, int(place["other_start"]) - 2000)
        targets.append(
            (
                f"stretch{number}",
                place["place_id"],
                place["other_contig"],
                first,
                int(place["other_end"]) + 2000,
                place["other_start"],
                place["other_end"],
                place["other_strand"],
                place["other_counted_start"],
                place["other_counted_end"],
                place["members"],
                place["other_member_strands"],
                ".",
            )
        )
        for entry in place["other_rows"].split(";"):
            member, state, left, right, strand = entry.rsplit("|", 4)
            expected[(place["place_id"], member, left, right, strand)] = f"row:{state}"
    table(tmp_path / "targets.tsv", TARGETS, targets)
    command = [sys.executable, str(SCRIPTS / "local_recheck.py"), "original"]
    command += [str(tmp_path / "targets.tsv")]
    command += [str(root / "ref/annotation/annotation.junctions.tsv")]
    command += [str(root / "truth.reference.summary.json"), str(tmp_path / "out")]
    done = subprocess.run(
        command, input=haplotype_in_reference.records, capture_output=True, text=True
    )
    # an error, as it must be for places whose reason would say that there is no row
    assert done.returncode != 0 and "have a row between the flanks" in done.stderr
    found = {
        (
            row["place_id"],
            f"{row['transcript_id']}:{row['junction_index']}",
            row["left_position"],
            row["right_position"],
            row["strand"],
        ): row["found"]
        for row in read_rows(tmp_path / "out.original.records.tsv")
        if row["where"] == "where_the_place_would_lie" and row["strand_asked_for"] == "yes"
    }
    assert len(expected) >= 5
    for key, state in expected.items():
        assert found.get(key) == state, key
    answers = read_rows(tmp_path / "out.original.tsv")
    assert {row["original"] for row in answers} == {"row_between_the_flanks"}
    # and the close-up reads the rows of the table itself as the comparison did, when
    # they are written as rows on the stretches
    local = []
    for number, place in enumerate(occupied, start=1):
        shift = max(1, int(place["other_start"]) - 2000) - 1
        for entry in place["other_rows"].split(";"):
            member, state, left, right, strand = entry.rsplit("|", 4)
            name, _, index = member.rpartition(":")
            local.append(
                (
                    name,
                    index,
                    f"stretch{number}",
                    strand,
                    int(left) - shift,
                    int(right) - shift,
                    state,
                )
            )
    table(tmp_path / "local.tsv", LOCAL_ROWS, local)
    done = run(
        "local_recheck.py",
        "report",
        tmp_path / "targets.tsv",
        tmp_path / "local.tsv",
        tmp_path / "x",
    )
    assert done.returncode == 0, done.stderr
    assert {row["close_up"] for row in read_rows(tmp_path / "x.recheck.tsv")} == {"without_intron"}
