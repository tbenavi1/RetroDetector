"""The scripts of run specification 005.

They describe what the two truth-set scripts wrote: the control by the length of the
exons at a junction, each place by what makes it hard to judge, each flank by the rule
it met in its own assembly, the introns that one assembly lacks, and a second look,
close up, at places without a junction row in the other assembly. None of them changes
a state or a threshold.
"""

from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest
from assembly_truth import SCRIPT, flank_alignments, read_rows
from test_truth_locus_alleles import place_row, sam, write_places
from test_truth_short_exons import both_scripts, build

REPOSITORY = Path(__file__).resolve().parents[1]
SCRIPTS = REPOSITORY / "docs/dev/run-specs/005"
SUMMARY_004 = REPOSITORY / "docs/dev/run-specs/004/junction_table_summary.py"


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
    done = run("control_by_exon_length.py", per_junction, control, tmp_path / "out")
    assert done.returncode == 0, done.stderr
    lengths = by(tmp_path / "out.by_length.tsv", "kind", "shorter_exon")
    short = lengths[("all", "10-14")]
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


def test_the_control_by_exon_length_refuses_tables_that_do_not_fit(tmp_path):
    header = "outcome gene_id transcript_id junction_index"
    control = table(tmp_path / "control.tsv", header, [("no_row_at_gene", "g", "t", 1)])
    unknown = table(tmp_path / "old.tsv", PER_JUNCTION, [("g", "t", 1, 500, 100, ".", "unknown")])
    done = run("control_by_exon_length.py", unknown, control, tmp_path / "out")
    assert done.returncode != 0 and "unknown length" in done.stderr
    other = table(tmp_path / "other.tsv", PER_JUNCTION, [("g", "x", 1, 500, 100, 50, ".")])
    done = run("control_by_exon_length.py", other, control, tmp_path / "out")
    assert done.returncode != 0 and "are not in" in done.stderr
    odd = table(tmp_path / "odd.tsv", header, [("fine", "g", "x", 1)])
    done = run("control_by_exon_length.py", other, odd, tmp_path / "out")
    assert done.returncode != 0 and "unknown outcome" in done.stderr


# ---- coverage of queries by their alignments


def test_coverage_of_each_query_by_its_alignments(tmp_path):
    (tmp_path / "q.fa").write_text(">a\n" + "A" * 100 + "\n>b\n" + "C" * 50 + "\n>c\nGGGG\n")
    paf = [
        # a: two targets, t1 covers bases 0..60 in two overlapping alignments, t2 40..100
        ("a", 100, 0, 40, "+", "t1", 500, 0, 40, 40, 40, 60),
        ("a", 100, 30, 60, "+", "t1", 500, 100, 130, 27, 30, 60),
        ("a", 100, 40, 100, "-", "t2", 900, 0, 60, 30, 60, 60),
        # b: only itself
        ("b", 50, 0, 50, "+", "b", 50, 0, 50, 50, 50, 60),
    ]
    (tmp_path / "x.paf").write_text("".join("\t".join(map(str, row)) + "\n" for row in paf))
    done = run("paf_coverage.py", tmp_path / "x.paf", tmp_path / "q.fa", tmp_path / "out.tsv")
    assert done.returncode == 0, done.stderr
    rows = by(tmp_path / "out.tsv", "query")
    a = rows[("a",)]
    assert (a["length"], a["covered"], a["targets"]) == ("100", "1.0000", "2")
    assert (a["best_target"], a["best_target_covered"]) == ("t1", "0.6000")
    # 67 matching bases over 70 columns, in the two alignments to t1 together
    assert (a["best_target_identity"], a["other_targets"]) == ("0.9571", "t2:0.60")
    assert rows[("b",)]["covered"] == "1.0000" and rows[("c",)]["covered"] == "0.0000"
    assert rows[("c",)]["best_target"] == "."
    done = run(
        "paf_coverage.py",
        tmp_path / "x.paf",
        tmp_path / "q.fa",
        tmp_path / "out.tsv",
        "--not-itself",
    )
    assert done.returncode == 0, done.stderr
    assert by(tmp_path / "out.tsv", "query")[("b",)]["covered"] == "0.0000"
    (tmp_path / "x.paf").write_text("z\t10\t0\t10\t+\tt\t10\t0\t10\t10\t10\t60\n")
    done = run("paf_coverage.py", tmp_path / "x.paf", tmp_path / "q.fa", tmp_path / "out.tsv")
    assert done.returncode != 0 and "is not in" in done.stderr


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
    # gene g is named by two places and gene h by two
    assert (first["places_of_gene"], second["places_of_gene"], third["places_of_gene"]) == (
        "2",
        "2",
        "2",
    )
    assert (first["shared_junction_places"], first["nearest_shared_junction"]) == ("1", "3000")
    assert (third["shared_junction_places"], third["nearest_shared_junction"]) == ("0", ".")
    assert (first["lowercase_place"], first["lowercase_left_flank"]) == ("0.000", "0.000")
    assert (second["lowercase_place"], second["lowercase_right_flank"]) == ("1.000", "1.000")
    assert (third["lowercase_left_flank"], third["lowercase_right_flank"]) == (".", "0.000")
    assert (second["state_in_B"], second["reason_in_B"]) == (
        "unknown",
        "left_flank_not_unique_in_source",
    )
    summary = json.loads((tmp_path / "A.strata.json").read_text())
    assert summary["places"] == 3 and summary["other_assemblies"] == ["B"]
    assert summary["lowercase_share_of_the_assembly"] == 0.24
    strata = summary["strata"]
    assert strata["set_aside"]["short_adjacent_exon"]["places"] == 1
    assert strata["set_aside"]["not_set_aside"]["B"]["occupied"] == 1
    assert strata["set_aside"]["not_set_aside"]["B"]["unknown"] == 1
    assert strata["nearest_shared_junction"]["within_10000"]["places"] == 2
    assert strata["nearest_shared_junction"]["none_on_the_contig"]["places"] == 1
    assert strata["lowercase_in_the_flanks"] == {
        "0.5_or_more": {"places": 1, "B": {**dict.fromkeys(summary_states(), 0), "unknown": 1}},
        "a_flank_not_written": {
            "places": 1,
            "B": {**dict.fromkeys(summary_states(), 0), "occupied": 1},
        },
        "under_0.1": {"places": 1, "B": {**dict.fromkeys(summary_states(), 0), "occupied": 1}},
    }
    assert strata["places_of_gene"]["2-5"]["places"] == 3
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
    "other_end other_strand at_annotated_gene"
)
JUNCTIONS = "gene_id transcript_id junction_index contig strand intron_start intron_end"


def test_the_introns_between_the_flanks_are_written_once_each(tmp_path):
    # contig c: 100 bases, an intron of 40 bases that starts with GT and ends with AG,
    # and 100 bases. The six bases before the intron are also its last six.
    intron = "GT" + "C" * 32 + "TTACAG"
    before = "A" * 94 + "TTACAG"
    contig = before + intron.lower() + "T" * 100
    # contig d holds an intron of a gene on the reverse strand: CT..AC as it lies
    reverse = "CT" + "G" * 20 + "AC"
    (tmp_path / "B.fa").write_text(f">c\n{contig}\n>d\n{'A' * 50}{reverse}{'A' * 50}\n")
    table(
        tmp_path / "j.tsv",
        JUNCTIONS,
        [
            ("g", "t", 1, "c", "+", 101, 140),
            ("g", "t2", 1, "c", "+", 101, 140),
            ("g", "t", 2, "c", "+", 150, 160),
            ("h", "u", 1, "d", "-", 51, 74),
            ("h", "u", 2, "d", "-", 5, 9),
        ],
    )
    rows = [
        # two transcripts share the intron. The second junction of t is set aside.
        ("A:x:1-9", "t:1,2;t2:1", "t:2", ".", "with_introns", ".", "c", 60, 200, "+", "yes"),
        ("A:x:20-29", "u:1,2", ".", ".", "with_introns", ".", "d", 40, 90, "-", "yes"),
        # the introns of this place lie elsewhere than between the flanks
        ("A:x:40-49", "u:2", ".", ".", "with_introns", ".", "d", 40, 90, "-", "no"),
        # not taken: another state, and a place that is set aside
        ("A:x:60-69", "t:1", ".", ".", "occupied", ".", "c", 60, 200, "+", "."),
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
        ),
    ]
    table(tmp_path / "A.at_B.alleles.tsv", ALLELES, rows)
    done = run(
        "intron_sequences.py",
        tmp_path / "A.at_B.alleles.tsv",
        tmp_path / "j.tsv",
        tmp_path / "B.fa",
        tmp_path / "out",
    )
    assert done.returncode == 0, done.stderr
    assert "3 places, 2 introns written" in done.stderr
    fasta = (tmp_path / "out.introns.fa").read_text().split()
    assert fasta == [">c:101-140", intron.lower(), ">d:51-74", reverse]
    introns = by(tmp_path / "out.introns.tsv", "intron")
    first = introns[("c:101-140",)]
    assert (first["length"], first["strand"], first["ends"]) == ("40", "+", "GT..AG")
    assert (first["genes"], first["junctions"], first["places"]) == ("g", "t2:1,t:1", "A:x:1-9")
    assert (first["repeat_before"], first["repeat_after"]) == ("6", "0")
    assert (first["lowercase"], first["n_bases"]) == ("1.000", "0")
    # the gene on the reverse strand reads its intron as GT..AG too
    second = introns[("d:51-74",)]
    assert (second["ends"], second["strand"], second["repeat_before"]) == ("GT..AG", "-", "0")
    places = by(tmp_path / "out.places.tsv", "place_id")
    assert [row["introns_written"] for row in places.values()] == ["2", "1", "0"]
    assert places[("A:x:40-49",)]["note"] == "no_annotated_intron_of_the_place_between_the_flanks"


# ---- a second look, close up


def test_places_without_a_junction_row_are_cut_out_and_looked_at_again(tmp_path):
    reason = "sequence_in_other_without_junction_rows"
    contig = "".join("ACGT"[(i * 7 + i // 3) % 4] for i in range(9000))
    (tmp_path / "B.fa").write_text(f">c\n{contig}\n")
    (tmp_path / "tx.fa").write_text(">t\nAAAA\n>u\nCCCC\n>w\nGGGG\n")
    rows = [
        ("A:x:1-9", "t:1,2;u:1", "t:2", ".", "unresolved", reason, "c", 3001, 3500, "+", "."),
        # near the start of the contig: the pad stops at base 1
        ("A:x:20-29", "u:1", ".", ".", "unresolved", reason, "c", 501, 900, "-", "."),
        # not taken: another reason, another state, and a place that is set aside
        ("A:x:40-49", "w:1", ".", ".", "unresolved", "size_differs", "c", 1, 9, "+", "."),
        ("A:x:60-69", "w:1", ".", ".", "occupied", ".", "c", 1, 9, "+", "."),
        (
            "A:x:80-89",
            "w:1",
            "w:1",
            "short_adjacent_exon",
            "unresolved",
            reason,
            "c",
            1,
            9,
            "+",
            ".",
        ),
    ]
    table(tmp_path / "A.at_B.alleles.tsv", ALLELES, rows)
    done = run(
        "local_recheck.py",
        "prepare",
        tmp_path / "A.at_B.alleles.tsv",
        tmp_path / "B.fa",
        tmp_path / "tx.fa",
        tmp_path / "out",
    )
    assert done.returncode == 0, done.stderr
    assert "2 places, 2 transcripts" in done.stderr
    targets = read_rows(tmp_path / "out.targets.tsv")
    assert [(row["stretch"], row["place_id"], row["first"], row["last"]) for row in targets] == [
        ("stretch1", "A:x:1-9", "1001", "5500"),
        ("stretch2", "A:x:20-29", "1", "2900"),
    ]
    # the junction that is set aside is not asked about
    assert [row["junctions"] for row in targets] == ["t:1;u:1", "u:1"]
    fasta = (tmp_path / "out.targets.fa").read_text().split()
    assert fasta == [">stretch1", contig[1000:5500], ">stretch2", contig[:2900]]
    assert (tmp_path / "out.transcripts.fa").read_text() == ">t\nAAAA\n>u\nCCCC\n"
    # the rows of the junction script for the alignments to those stretches
    table(
        tmp_path / "local.junctions.tsv",
        "transcript_id junction_index contig state",
        [
            ("t", 1, "stretch1", "no_intron"),
            ("t", 1, "stretch1", "other_gap"),
            # a junction that is set aside, and a transcript on a stretch of another place
            ("t", 2, "stretch1", "intron_like"),
            ("t", 1, "stretch2", "no_intron"),
        ],
    )
    done = run(
        "local_recheck.py",
        "report",
        tmp_path / "out.targets.tsv",
        tmp_path / "local.junctions.tsv",
        tmp_path / "out",
    )
    assert done.returncode == 0, done.stderr
    answers = by(tmp_path / "out.recheck.tsv", "place_id")
    assert answers[("A:x:1-9",)]["close_up"] == "without_intron"
    assert answers[("A:x:1-9",)]["rows_by_state"] == "no_intron:1,other_gap:1"
    assert (answers[("A:x:20-29",)]["close_up"], answers[("A:x:20-29",)]["rows_by_state"]) == (
        "no_row",
        ".",
    )
    summary = json.loads((tmp_path / "out.recheck.json").read_text())
    assert summary == {
        "places": 2,
        "close_up": {"without_intron": 1, "with_intron": 0, "other_rows": 0, "no_row": 1},
    }
    table(
        tmp_path / "odd.tsv",
        "transcript_id junction_index contig state",
        [("t", 1, "chr1", "no_intron")],
    )
    done = run(
        "local_recheck.py",
        "report",
        tmp_path / "out.targets.tsv",
        tmp_path / "odd.tsv",
        tmp_path / "x",
    )
    assert done.returncode != 0 and "is no stretch" in done.stderr
    (tmp_path / "few.fa").write_text(">t\nAAAA\n")
    done = run(
        "local_recheck.py",
        "prepare",
        tmp_path / "A.at_B.alleles.tsv",
        tmp_path / "B.fa",
        tmp_path / "few.fa",
        tmp_path / "x",
    )
    assert done.returncode != 0 and "has no transcript u" in done.stderr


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
        tmp_path / "control",
    )
    assert done.returncode == 0, done.stderr
    lengths = by(tmp_path / "control.by_length.tsv", "kind", "shorter_exon")
    short = lengths[("internal", "5-9")]
    assert (short["junctions"], short["right"]) == ("2", "0")
    assert (short["no_intron_at_gene"], short["other_gap_at_gene"]) == ("1", "1")
    assert lengths[("all", "100+")]["exact"] == "1"
    at_20 = by(tmp_path / "control.by_cutoff.tsv", "kind", "cutoff")[("all", "20")]
    assert (at_20["set_aside_not_right"], at_20["counted_not_right"]) == ("2", "0")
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
    # the place at the gene and the copy share a junction, 6,000 bases apart
    assert {row["shared_junction_places"] for row in rows} == {"1"}
    assert all(5000 < int(row["nearest_shared_junction"]) < 8000 for row in rows)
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
