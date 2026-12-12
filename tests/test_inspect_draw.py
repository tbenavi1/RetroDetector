"""``docs/dev/run-specs/014/inspect_draw.py``: drawn introns molecule by molecule, with
the annotated introns of the same gene beside them."""

import csv
import hashlib
import importlib.util
import json
import random
import subprocess
import sys
from pathlib import Path

import pytest
import test_aligned_at_junction as aligned

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "docs/dev/run-specs/014/inspect_draw.py"
# gene g has one intron in three annotated forms: t1 has it after base 100, t7 after
# base 102, and t4 after base 104. Their introns overlap and begin within four bases
# of one another: each is a candidate for the others. t6 has another intron of g that
# begins 41 bases after the end of that one: a neighbor, and no candidate. t5 has an
# intron of g far away. A copy that was made from the form of t1 lacks four bases of
# t4 right before its junction.
JUNCTIONS = (
    "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
    "intron_start\tintron_end\tintron_length\tleft_exon_length\tright_exon_length\n"
    "Dmel_g\tt1\t1\t100\tchr1\t+\t1101\t1600\t500\t100\t100\n"
    "Dmel_g\tt4\t1\t104\tchr1\t+\t1105\t1600\t496\t104\t100\n"
    "Dmel_g\tt5\t1\t60\tchr1\t+\t3001\t3400\t400\t60\t140\n"
    "Dmel_g\tt6\t1\t80\tchr1\t+\t1641\t1900\t260\t80\t120\n"
    "Dmel_g\tt7\t1\t102\tchr1\t+\t1103\t1600\t498\t102\t100\n"
    "Dmel_k\tt3\t1\t60\tchr3\t+\t2001\t2400\t400\t60\t60\n"
)
DRAW = (
    "selection\tstratum\tlong_table_line\tgene_id\tcontig\tintron_start\tintron_end\t"
    "as_now\tshort_line_if_shared_boundary_loss\n"
    "draw\tboundary\t7\tg\tchr1\t1105\t1600\t12\t.\n"
    "targeted\tboundary\t9\tk\tchr3\t2001\t2400\t4\t33\n"
)
DRAWN = ("1105", "1600")
SHIFTED = "100M4D100M"  # on t4: no read base at the base before the junction
FIRST, SECOND = 65, 129  # the flags of the two mates of a pair
TABLES = ("sites", "candidates", "patterns", "kinds", "placement", "row_pairs")
TABLES += ("molecules", "examples")


def line(name: str, flag: int, reference: str, position: int, cigar: str, group: str = "") -> str:
    text = aligned.record(name, flag, reference, position, cigar)
    return text.rstrip("\n") + f"\tRG:Z:{group}\n" if group else text


def a_molecule(name: str, *on_transcripts, genome=None, group: str = ""):
    """A read or a pair with records on transcripts (flag, transcript, CIGAR), and one
    genome record for each mate, elsewhere unless ``genome`` gives them."""
    lines = [
        line(name, flag, transcript, 1, cigar, group) for flag, transcript, cigar in on_transcripts
    ]
    flags = sorted({flag for flag, _transcript, _cigar in on_transcripts})
    return lines, genome or [
        line(name, flag, "chr2", 5001 + 300 * index, "200M", group)
        for index, flag in enumerate(flags)
    ]


def reads():
    found = []
    # six reads of a copy of the form of t1: direct at t1, and shifted at t4
    found += [a_molecule(f"copy{n}", (0, "t1", "200M"), (0, "t4", SHIFTED)) for n in range(6)]
    # three reads that hold the junction of t4, and have no record on t1
    found += [a_molecule(f"direct{n}", (0, "t4", "200M")) for n in range(3)]
    # one deletion over both bases of the junction of t4. One of the two reads also
    # holds the junction of the neighbor
    found += [a_molecule("crossed0", (0, "t4", "103M2D97M"))]
    found += [a_molecule("crossed1", (0, "t4", "103M2D97M"), (0, "t6", "200M"))]
    # not crossed, and two aligned bases on the side after the junction
    found += [a_molecule("short0", (0, "t4", "104M8D96M"))]
    # two reads of the gene itself, which the genome stage leaves out
    held = [[line(f"left{n}", 0, "chr1", 1001, "200M")] for n in range(2)]
    found += [a_molecule(f"left{n}", (0, "t4", "200M"), genome=held[n]) for n in range(2)]
    # direct at two candidates
    found += [a_molecule("tie0", (0, "t1", "200M"), (0, "t7", "200M"), (0, "t4", SHIFTED))]
    # direct at a candidate by a record with three read bases inserted at its junction
    found += [a_molecule("ins0", (0, "t1", "100M3I97M"), (0, "t4", SHIFTED))]
    # a pair: one mate is shifted at the drawn intron, and the other direct at t1
    found += [a_molecule("pair0", (FIRST, "t4", SHIFTED), (SECOND, "t1", "200M"))]
    # a pair with five aligned bases on each side on one mate, and both boundary bases
    # on the other, which has one aligned base before them
    there = [
        line("apart0", FIRST, "chr1", 9001, "200M"),
        line("apart0", SECOND, "chr2", 7001, "191M"),
    ]
    found += [
        a_molecule("apart0", (FIRST, "t4", SHIFTED), (SECOND, "t4", "94M9D97M"), genome=there)
    ]
    # a pair whose mates are shifted by another gap each, and lie on two contigs
    there = [
        line("mixed0", FIRST, "chr1", 9001, "200M"),
        line("mixed0", SECOND, "chr2", 7001, "199M"),
    ]
    found += [
        a_molecule("mixed0", (FIRST, "t4", SHIFTED), (SECOND, "t4", "99M5D100M"), genome=there)
    ]
    # two reads of one name in two read groups. The one of B is of the gene itself
    found += [a_molecule("same", (0, "t4", SHIFTED), group="A")]
    held = [line("same", 0, "chr1", 1001, "200M", "B")]
    found += [a_molecule("same", (0, "t4", "200M"), genome=held, group="B")]
    # the other gene of the draw
    found += [a_molecule(f"other{n}", (0, "t3", "200M")) for n in range(4)]
    return found


SHIFTED_HERE = [f"copy{n}" for n in range(6)] + ["tie0", "ins0", "pair0", "apart0", "mixed0"]


def load():
    module_spec = importlib.util.spec_from_file_location(SCRIPT.stem, SCRIPT)
    module = importlib.util.module_from_spec(module_spec)
    module_spec.loader.exec_module(module)
    return module


def read(path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def run(*arguments, stdin: str = "") -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), *map(str, arguments)],
        input=stdin,
        capture_output=True,
        text=True,
    )


@pytest.fixture
def made(tmp_path, monkeypatch):
    monkeypatch.setattr(aligned, "JUNCTIONS", JUNCTIONS)
    files, _records, _introns, _conditions, out = aligned.both_steps(tmp_path / "run", reads())
    draw = tmp_path / "draw.tsv"
    draw.write_text(DRAW)
    genome = tmp_path / "genome.sam"
    genome.write_text("".join(text for _transcript, lines in reads() for text in lines))
    return {
        "draw": draw,
        "records": tmp_path / "run/records.tsv",
        "rows": files["rows"],
        "introns": f"{out}.introns.tsv",
        "sam": files["sam"],
        "genome": genome,
        "out": tmp_path / "inspect/long",
    }


def molecules(made, *more):
    arguments = ["molecules", "--draw", made["draw"], "--records", made["records"]]
    arguments += ["--rows", made["rows"], "--introns", made["introns"], "--out", made["out"]]
    return run(*arguments, *more)


def records(made, stdin: str):
    arguments = ["records", "--examples", f"{made['out']}.examples.tsv"]
    return run(*arguments, "--genome-sam", made["genome"], "--out", made["out"], stdin=stdin)


def test_the_classes_of_a_row():
    module = load()
    measure = aligned.load().measure
    expected = {
        "200M": "direct",
        "100M4I96M": "direct",  # read bases inserted between the two bases
        "100M5D95M": "possible_shift",  # a deletion that begins at the junction
        "96M4D100M": "possible_shift",  # and one that ends at it
        "99M2D99M": "crossed",
        "99M2N99M": "crossed",
        "80M40D80M": "crossed",
        "90M9D101M": "other",  # both bases, and one aligned base before them
        "100M8D92M": "other",  # one base missing, and two aligned bases after it
    }
    for cigar, name in expected.items():
        assert module.class_of(measure(cigar, 1, 100, 10), "elsewhere") == name, cigar
        assert module.class_of(measure(cigar, 1, 100, 10), "parent_with_intron") == "left_out"
    assert module.first_of(["crossed", "left_out", "possible_shift"]) == "possible_shift"
    assert module.first_of(["possible_shift", "direct"]) == "direct"
    # the pattern of a row, and of several
    assert module.pattern_of(measure("100M5D95M", 1, 100, 10)) == ("after", ".", "5", "0", "5+")
    assert module.pattern_of(measure("90M9D101M", 1, 100, 10)) == ("none", ".", "0", "0", "1")
    assert module.pattern_of(measure("100M4I96M", 1, 100, 10)) == ("none", ".", "0", "4", "5+")
    assert module.pattern_of(measure("99M2N99M", 1, 100, 10)) == ("both", "N", "2", "0", "5+")
    two = [measure("100M5D95M", 1, 100, 10), measure("100M6D94M", 1, 100, 10)]
    assert module.one_pattern(two[:1] * 2) == ("after", ".", "5", "0", "5+")
    assert module.one_pattern(two) == ("mixed",) * 5


def test_a_candidate_is_another_boundary_and_a_neighbor_is_context():
    relation_of = load().relation_of
    here = ("g", "chr1", 13337540, 13337602)
    assert relation_of(here, here, 50) == "drawn"
    assert relation_of(("g", "chr1", 13337540, 13337606), here, 50) == "candidate"
    assert relation_of(("g", "chr1", 13337534, 13337597), here, 50) == "candidate"
    # an intron that ends 35 bases before the drawn one begins shares no base with it
    assert relation_of(("g", "chr1", 13336380, 13337504), here, 50) == "context"
    # one that overlaps, with one of its ends far away
    assert relation_of(("g", "chr1", 13337000, 13337602), here, 50) == "context"
    assert relation_of(("g", "chr1", 13337540, 13337700), here, 50) == "context"
    assert relation_of(("g", "chr1", 13337490, 13337652), here, 50) == "candidate"
    assert relation_of(("g", "chr1", 13337489, 13337602), here, 50) == "context"


def test_the_placement_is_of_every_row_of_the_class():
    placement_of = load().placement_of

    def row(before: str, after: str) -> dict[str, str]:
        return {"genome_before": before, "genome_after": after}

    on_gene, away = row("chr1:9090", "chr1:9111"), row("chr2:5090", "chr2:5111")
    assert placement_of([on_gene], "chr1") == "gene_contig"
    assert placement_of([on_gene, on_gene], "chr1") == "gene_contig"
    assert placement_of([away], "chr1") == "another_contig"
    assert placement_of([row("chr1:9090", "chr2:5111")], "chr1") == "split"
    assert placement_of([row(".", ".")], "chr1") == "unplaced"
    assert placement_of([on_gene, away], "chr1") == "conflicting"
    assert placement_of([away, on_gene], "chr1") == "conflicting"
    # a contig whose name has a colon
    assert placement_of([row("HLA:1:77", "HLA:1:98")], "HLA:1") == "gene_contig"


def test_the_read_bases_that_a_record_aligns():
    module = load()
    assert module.stretch("100M4D100M", 1, 104, 30) == "26M4D30M"
    assert module.stretch("50S100M4I96M20S", 1, 100, 10) == "10M4I10M"
    assert module.stretch("200M", 301, 100, 10) == "."
    # in the read as it was sequenced
    assert module.as_sequenced("10S80M5I5M100H", False) == (11, 100, 200)
    assert module.as_sequenced("10S80M5I5M100H", True) == (101, 190, 200)
    # an inserted base is not an aligned one (review agent, 11 December 2026)
    assert module.as_sequenced("5I115M", False) == (6, 120, 120)
    assert module.as_sequenced("5I115M", True) == (1, 115, 120)
    assert module.as_sequenced("3S5I100M2I10S", False) == (9, 108, 120)
    assert module.as_sequenced("3S5I100M2I10S", True) == (13, 112, 120)
    assert module.as_sequenced("20S10I", False) == (0, 0, 30)
    # the mate of a record, as each stage of the package takes it
    assert [module.evidence_mate(flag) for flag in (0, 65, 129, 64, 193)] == list("01200")
    assert [module.genome_mate(flag) for flag in (0, 65, 129, 64, 193)] == list("01211")


def test_the_sites_of_a_drawn_intron_and_its_molecules(made):
    done = molecules(made, "--draw-sha256", hashlib.sha256(DRAW.encode()).hexdigest())
    assert done.returncode == 0, done.stderr
    said = "2 drawn introns, 5 sites, 1 drawn introns with a candidate, 1 with a context site"
    assert said in done.stderr
    sites = {
        (row["long_table_line"], row["site_start"], row["site_end"]): row
        for row in read(f"{made['out']}.sites.tsv")
    }
    # the far intron of the gene is no site of the drawn one
    assert set(sites) == {
        ("7", "1101", "1600"),
        ("7", "1103", "1600"),
        ("7", *DRAWN),
        ("7", "1641", "1900"),
        ("9", "2001", "2400"),
    }
    assert all(
        (row["selection"], row["stratum"]) == ("draw", "boundary")
        for row in sites.values()
        if row["long_table_line"] == "7"
    )
    drawn = sites[("7", *DRAWN)]
    assert (drawn["relation"], drawn["start_offset"], drawn["end_offset"]) == ("drawn", "0", "0")
    counts = ("molecules", "direct", "possible_shift", "crossed", "other", "left_out")
    assert [drawn[name] for name in counts] == ["21", "3", "12", "2", "1", "3"]
    assert (drawn["shared_with_drawn"], drawn["direct_at_both"]) == ("21", "3")
    assert drawn["direct_here_and_not_at_drawn"] == "0"
    # ten molecules that are not direct at the drawn intron also meet the criterion
    # four bases away: nine without an inserted base, and nine by a mate that has a
    # row at the drawn intron. The pair is direct there by its other mate only
    beside = sites[("7", "1101", "1600")]
    assert (beside["relation"], beside["start_offset"], beside["end_offset"]) == (
        "candidate",
        "-4",
        "0",
    )
    assert [beside[name] for name in counts] == ["9", "9", "0", "0", "0", "0"]
    assert (beside["direct_without_insertion"], beside["shared_with_drawn"]) == ("8", "9")
    assert (beside["direct_at_both"], beside["direct_here_and_not_at_drawn"]) == ("0", "9")
    assert beside["direct_here_and_not_at_drawn_without_insertion"] == "8"
    assert beside["direct_here_and_not_at_drawn_by_a_mate_with_a_row_at_drawn"] == "8"
    second = sites[("7", "1103", "1600")]
    assert (second["relation"], second["direct"], second["start_offset"]) == (
        "candidate",
        "1",
        "-2",
    )
    # the neighbor shares a molecule with the drawn intron, and is no candidate
    neighbor = sites[("7", "1641", "1900")]
    assert (neighbor["relation"], neighbor["start_offset"], neighbor["end_offset"]) == (
        "context",
        "536",
        "300",
    )
    assert (neighbor["shared_with_drawn"], neighbor["direct_here_and_not_at_drawn"]) == ("1", "1")
    # the gene of the tables has a prefix that the draw does not have
    assert sites[("9", "2001", "2400")]["direct"] == "4"

    # distinct molecules over the candidates: the one that is direct at both is one
    by_line = {row["long_table_line"]: row for row in read(f"{made['out']}.candidates.tsv")}
    first = by_line["7"]
    assert (first["candidates"], first["context_sites"]) == ("2", "1")
    assert (first["molecules"], first["not_direct_at_drawn"]) == ("21", "18")
    assert first["of_those_direct_at_a_candidate"] == "9"
    assert first["of_those_direct_without_insertion_at_a_candidate"] == "8"
    assert first["of_those_direct_at_more_than_one_candidate"] == "1"
    assert first["of_those_direct_at_a_context_site_and_no_candidate"] == "1"
    assert (by_line["9"]["candidates"], by_line["9"]["not_direct_at_drawn"]) == ("0", "0")

    by_name = {
        (row["read_group"], row["read_name"]): row
        for row in read(f"{made['out']}.molecules.tsv")
        if row["long_table_line"] == "7"
    }
    assert len(by_name) == 21
    copy = by_name[("", "copy0")]
    assert (copy["class"], copy["rows_here"], copy["placement"]) == (
        "possible_shift",
        "1",
        "another_contig",
    )
    assert (copy["boundary_base_missing"], copy["crossed_by"], copy["gap_length"]) == (
        "before",
        ".",
        "4",
    )
    assert (copy["example_transcript_id"], copy["example_aligned_left"]) == ("t4", "6")
    assert copy["example_category"] == "elsewhere"
    assert copy["candidates_where_direct"] == "1101-1600"
    assert copy["context_sites_where_direct"] == "."
    tie = by_name[("", "tie0")]
    assert tie["candidates_where_direct"] == "1101-1600;1103-1600"
    inserted = by_name[("", "ins0")]
    assert inserted["candidates_where_direct"] == "1101-1600"
    assert inserted["candidates_where_direct_without_insertion"] == "."
    crossed = by_name[("", "crossed1")]
    assert (crossed["class"], crossed["candidates_where_direct"]) == ("crossed", ".")
    assert crossed["context_sites_where_direct"] == "1641-1900"
    assert by_name[("", "direct0")]["candidates_where_direct"] == "."
    assert by_name[("", "left0")]["class"] == "left_out"
    assert by_name[("", "left0")]["example_category"] == "parent_with_intron"
    assert by_name[("", "short0")]["class"] == "other"
    # two reads of one name are two molecules
    assert by_name[("A", "same")]["class"] == "possible_shift"
    assert by_name[("B", "same")]["class"] == "left_out"
    # one class by the first mate, and the row of the second is no row of that class
    apart = by_name[("", "apart0")]
    assert (apart["class"], apart["rows_here"], apart["rows_of_this_class"]) == (
        "possible_shift",
        "2",
        "1",
    )
    assert apart["placement"] == "gene_contig"
    # two rows of the class, with two gaps, on two contigs
    mixed = by_name[("", "mixed0")]
    assert (mixed["class"], mixed["rows_of_this_class"]) == ("possible_shift", "2")
    assert (mixed["placement"], mixed["gap_length"]) == ("conflicting", "mixed")
    assert mixed["example_record_number"] == min(
        row["record_number"] for row in read(made["rows"]) if row["read_name"] == "mixed0"
    )

    def by(name: str, *keys: str) -> dict[tuple[str, ...], str]:
        rows = [row for row in read(f"{made['out']}.{name}.tsv") if row["long_table_line"] == "7"]
        count = "rows" if name == "kinds" else "molecules"
        found = {tuple(row[key] for key in keys): row[count] for row in rows}
        assert len(found) == len(rows)
        return found

    keys = ("class", "boundary_base_missing", "crossed_by", "gap_length", "smaller_flank")
    kinds = by("kinds", *keys)
    assert kinds == {
        ("possible_shift", "before", ".", "4", "5+"): "12",
        ("possible_shift", "before", ".", "5", "5+"): "1",
        ("crossed", "both", "D", "2", "5+"): "2",
        ("other", "after", ".", "8", "2"): "1",
        ("other", "none", ".", "0", "1"): "1",
        ("direct", "none", ".", "0", "5+"): "3",
        ("left_out", "none", ".", "0", "5+"): "3",
    }
    # molecules by pattern: the pair with two gaps is apart from the eleven with one
    assert by("patterns", *keys) == {
        ("possible_shift", "before", ".", "4", "5+"): "11",
        ("possible_shift", "mixed", "mixed", "mixed", "mixed"): "1",
        ("crossed", "both", "D", "2", "5+"): "2",
        ("other", "after", ".", "8", "2"): "1",
        ("direct", "none", ".", "0", "5+"): "3",
        ("left_out", "none", ".", "0", "5+"): "3",
    }
    assert by("placement", "class", "placement") == {
        ("possible_shift", "another_contig"): "10",
        ("possible_shift", "gene_contig"): "1",
        ("possible_shift", "conflicting"): "1",
        ("crossed", "another_contig"): "2",
        ("other", "another_contig"): "1",
        ("direct", "another_contig"): "3",
        ("left_out", "gene_contig"): "3",
    }
    # the one molecule with each half of the condition on another row
    (pair,) = [row for row in read(f"{made['out']}.row_pairs.tsv") if row["long_table_line"] == "7"]
    assert (pair["flank_row_boundary_base_missing"], pair["flank_row_gap_length"]) == (
        "before",
        "4",
    )
    assert (pair["boundary_row_boundary_base_missing"], pair["boundary_row_smaller_flank"]) == (
        "none",
        "1",
    )
    assert (pair["boundary_row_gap_length"], pair["molecules"]) == ("0", "1")

    summary = json.loads(Path(f"{made['out']}.summary.json").read_text())
    assert summary["draw_sha256"] == hashlib.sha256(DRAW.encode()).hexdigest()
    first = summary["by_drawn_intron"][0]
    assert (first["long_table_line"], first["candidates"], first["context_sites"]) == (7, 2, 1)
    # what is left out is reported apart from what counts
    assert (first["molecules"], first["molecules_that_count"], first["left_out"]) == (21, 18, 3)
    assert first["not_direct_here_and_direct_at_a_candidate"] == 9
    assert first["not_direct_here_and_direct_at_a_context_site_only"] == 1
    assert first["placement_by_class"]["possible_shift"] == {
        "gene_contig": 1,
        "another_contig": 10,
        "split": 0,
        "unplaced": 0,
        "conflicting": 1,
    }
    assert first["examples"] == 5
    assert first["aligned_5_and_not_crossed_in_the_table"] == first["direct"] + 12 == 15
    assert first["molecules_with_five_aligned_bases_on_each_side_on_a_row"] == 17
    assert first["molecules_with_both_boundary_bases_on_a_row"] == 4
    assert first["molecules_with_each_on_another_row_and_both_on_none"] == 1


def test_the_order_of_the_rows_changes_no_table(made):
    assert molecules(made, "--examples", "30").returncode == 0
    before = {name: Path(f"{made['out']}.{name}.tsv").read_bytes() for name in TABLES}
    summary = Path(f"{made['out']}.summary.json").read_bytes()
    header, *rows = Path(made["rows"]).read_text().splitlines(True)
    for seed in (0, 1, "reversed"):
        mixed = rows[::-1] if seed == "reversed" else random.Random(seed).sample(rows, len(rows))
        assert mixed != rows
        Path(made["rows"]).write_text(header + "".join(mixed))
        assert molecules(made, "--examples", "30").returncode == 0
        for name in TABLES:
            assert Path(f"{made['out']}.{name}.tsv").read_bytes() == before[name], (seed, name)
        assert Path(f"{made['out']}.summary.json").read_bytes() == summary


def test_the_examples_are_chosen_by_a_rule_and_their_records_are_shown(made):
    assert molecules(made).returncode == 0
    examples = [row for row in read(f"{made['out']}.examples.tsv") if row["long_table_line"] == "7"]
    chosen = {
        (row["read_group"], row["read_name"]): row["class_at_the_drawn_intron"] for row in examples
    }
    digest = hashlib.sha256(DRAW.encode()).hexdigest()[:12]

    def order(molecule: tuple[str, str]) -> str:
        return hashlib.sha256(f"{digest}|7|{molecule[0]}|{molecule[1]}".encode()).hexdigest()

    by_class = {
        "possible_shift": sorted(
            [("", name) for name in SHIFTED_HERE] + [("A", "same")], key=order
        ),
        "crossed": sorted([("", "crossed0"), ("", "crossed1")], key=order),
        "other": [("", "short0")],
        "direct": sorted([("", f"direct{n}") for n in range(3)], key=order),
    }
    # one of each class that is not direct, and two that are direct
    expected = [by_class[name][0] for name in ("possible_shift", "crossed", "other")]
    expected += by_class["direct"][:2]
    assert list(chosen) == expected
    assert sorted(chosen.values()) == ["crossed", "direct", "direct", "other", "possible_shift"]
    # a copy has a row at the drawn intron and one at the candidate beside it
    for _group, name in chosen:
        sites = {row["site_start"] for row in examples if row["read_name"] == name}
        relations = {row["relation"] for row in examples if row["read_name"] == name}
        if name.startswith(("copy", "ins", "pair")):
            assert (sites, relations) == ({"1101", "1105"}, {"candidate", "drawn"}), name
    # with ten asked for, the rest is whatever is next in the order, and nothing that
    # is left out
    assert molecules(made, "--examples", "10").returncode == 0
    more = [row for row in read(f"{made['out']}.examples.tsv") if row["long_table_line"] == "7"]
    names = list(dict.fromkeys((row["read_group"], row["read_name"]) for row in more))
    rest = sorted((m for found in by_class.values() for m in found if m not in expected), key=order)
    assert names == expected + rest[:5]
    assert all(row["class_at_the_drawn_intron"] != "left_out" for row in more)
    # with every molecule asked for, the three that are left out are still not taken
    assert molecules(made, "--examples", "30").returncode == 0
    every = read(f"{made['out']}.examples.tsv")
    names = {
        (row["read_group"], row["read_name"]) for row in every if row["long_table_line"] == "7"
    }
    assert len(names) == 18 and ("B", "same") not in names and ("A", "same") in names

    lines = made["sam"].read_text().splitlines(True)
    done = records(made, "".join(lines))
    assert done.returncode == 0, done.stderr
    shown = read(f"{made['out']}.transcript_records.tsv")
    assert len(shown) == len(every)
    for row in shown:
        if row["read_name"].startswith("copy"):
            on_t4 = row["transcript_id"] == "t4"
            assert row["at_the_junction"] == ("26M4D30M" if on_t4 else "60M")
            assert row["cigar"] == (SHIFTED if on_t4 else "200M")
            assert (row["first_base"], row["last_base"]) == ("1", "204" if on_t4 else "200")
    assert all(row["first_read_base"] == "1" and row["strand"] == "+" for row in shown)
    assert all(
        row["clipped_left"] == "0" and row["read_length"] == "200"
        for row in shown
        if row["read_name"] not in ("apart0", "mixed0")
    )
    (second,) = [row for row in shown if (row["read_name"], row["mate"]) == ("apart0", "2")]
    assert (second["cigar"], second["last_read_base"], second["flag"]) == ("94M9D97M", "191", "129")

    genome = read(f"{made['out']}.genome_records.tsv")
    assert {(row["read_group"], row["read_name"]) for row in genome} == {
        (row["read_group"], row["read_name"]) for row in shown
    }
    # the record of the read of another group under the same name is not there
    (same,) = [row for row in genome if row["read_name"] == "same"]
    assert (same["read_group"], same["contig"]) == ("A", "chr2")
    one = next(row for row in genome if row["read_name"] == "copy0")
    assert (one["contig"], one["first_base"], one["last_base"], one["strand"]) == (
        "chr2",
        "5001",
        "5200",
        "+",
    )
    assert (one["first_read_base"], one["last_read_base"], one["kind"]) == ("1", "200", "primary")
    assert (one["cigar"], one["mate"], one["selection"], one["stratum"]) == (
        "200M",
        "0",
        "draw",
        "boundary",
    )
    # both mates of a pair, each with its number in the file and its own place
    genome_lines = made["genome"].read_text().splitlines()
    of_pair = {row["mate"]: row for row in genome if row["read_name"] == "apart0"}
    assert set(of_pair) == {"1", "2"}
    assert (of_pair["1"]["contig"], of_pair["2"]["contig"]) == ("chr1", "chr2")
    assert (of_pair["2"]["cigar"], of_pair["2"]["last_read_base"]) == ("191M", "191")
    for row in of_pair.values():
        fields = genome_lines[int(row["record_number"]) - 1].split("\t")
        assert (fields[0], fields[1], fields[2]) == ("apart0", row["flag"], row["contig"])
    # no base of a read is in any table
    for suffix in ("transcript_records", "genome_records", "molecules", "examples"):
        assert "ACGT" not in Path(f"{made['out']}.{suffix}.tsv").read_text()

    # alignments in another order are refused
    done = records(made, "".join(lines[:1] + lines[2:] + lines[1:2]))
    assert done.returncode != 0 and "not those of the evidence table" in done.stderr
    # and so is a record of the same name, transcript, and place in another read group
    text = "".join(lines)
    assert text.count("RG:Z:A") == 1
    done = records(made, text.replace("RG:Z:A", "RG:Z:C"))
    assert done.returncode != 0 and "not those of the evidence table" in done.stderr
    # or of the other mate
    assert text.count(f"pair0\t{FIRST}\t") == 1
    done = records(made, text.replace(f"pair0\t{FIRST}\t", f"pair0\t{SECOND}\t"))
    assert done.returncode != 0 and "not those of the evidence table" in done.stderr


def test_only_the_introns_that_are_shared_with_the_short_table(made):
    done = molecules(made, "--shared-only")
    assert done.returncode == 0, done.stderr
    assert {row["long_table_line"] for row in read(f"{made['out']}.sites.tsv")} == {"9"}


def test_the_introns_of_named_lines_and_the_rows_that_another_run_changed(made, tmp_path):
    done = molecules(made, "--lines", "7")
    assert done.returncode == 0, done.stderr
    assert {row["long_table_line"] for row in read(f"{made['out']}.sites.tsv")} == {"7"}
    summary = json.loads(Path(f"{made['out']}.summary.json").read_text())
    assert (summary["lines"], summary["shared_only"], summary["drawn_introns"]) == (["7"], False, 1)
    # the draw is as it was, and a line that it does not have is refused
    assert made["draw"].read_text() == DRAW
    done = molecules(made, "--lines", "7", "8")
    assert done.returncode != 0 and "no line 8 of the long table" in done.stderr
    done = molecules(made, "--lines", "7", "--shared-only")
    assert done.returncode != 0 and "not allowed with" in done.stderr

    changed = tmp_path / "changed.tsv"
    columns = ("category_before", "category", "read_group", "read_name", "gene_id", "contig")
    columns += ("intron_start", "intron_end")
    rows = [
        ("parent_with_intron", "unclear", "B", "same", "Dmel_g", "chr1", *DRAWN),
        ("parent_with_intron", "unclear", "", "left0", "Dmel_g", "chr1", *DRAWN),
        ("parent_with_intron", "unclear", "", "left0", "Dmel_g", "chr1", *DRAWN),
        ("unclear", "elsewhere", "", "left1", "g", "chr1", *DRAWN),
        # the same start with another end, the same intron on another contig, and
        # another gene are not rows at the drawn intron
        ("parent_with_intron", "unclear", "", "x", "Dmel_g", "chr1", "1105", "1604"),
        ("parent_with_intron", "unclear", "", "x", "Dmel_g", "chr2", *DRAWN),
        ("parent_with_intron", "unclear", "", "x", "Dmel_k", "chr1", *DRAWN),
    ]
    changed.write_text("".join("\t".join(row) + "\n" for row in (columns, *rows)))
    arguments = ["changed", "--draw", made["draw"], "--changed-rows", changed, "--out", made["out"]]
    done = run(*arguments)
    assert done.returncode == 0, done.stderr
    assert "4 changed rows at 2 drawn introns" in done.stderr
    by_line = {row["long_table_line"]: row for row in read(f"{made['out']}.changed_rows.tsv")}
    assert (by_line["7"]["changed_rows"], by_line["7"]["changed_molecules"]) == ("4", "3")
    assert by_line["7"]["rows_by_category_before_and_after"] == (
        "parent_with_intron>unclear:3;unclear>elsewhere:1"
    )
    assert (by_line["7"]["selection"], by_line["7"]["drawn_start"]) == ("draw", "1105")
    assert (by_line["9"]["changed_rows"], by_line["9"]["changed_molecules"]) == ("0", "0")
    assert by_line["9"]["rows_by_category_before_and_after"] == "."
    done = run(*arguments, "--shared-only")
    assert done.returncode == 0 and "0 changed rows at 1 drawn introns" in done.stderr
    changed.write_text(changed.read_text().replace("category_before", "before", 1))
    done = run(*arguments)
    assert done.returncode != 0 and "no column category_before" in done.stderr


def test_it_stops_on_tables_that_do_not_belong_together(made, tmp_path):
    done = molecules(made, "--draw-sha256", "0" * 64)
    assert done.returncode != 0 and "has the SHA-256" in done.stderr
    # an intron of the draw without a row
    made["draw"].write_text(DRAW.replace("\t1105\t", "\t1106\t"))
    done = molecules(made)
    assert done.returncode != 0 and "no row of g at chr1:1106-1600" in done.stderr
    made["draw"].write_text(DRAW)
    # a records table of another read
    text = made["records"].read_text()
    made["records"].write_text(text.replace("\tcopy0\t", "\tsomeone\t", 1))
    done = molecules(made)
    assert done.returncode != 0 and "of another read in" in done.stderr
    made["records"].write_text(text)
    # counts that are not those of the comparison
    introns = Path(made["introns"])
    whole = introns.read_text()
    lines = whole.splitlines()
    names = lines[0].split("\t")
    column = names.index("supporting_aligned_5_and_boundary_aligned")
    changed = []
    for text in lines[1:]:
        fields = text.split("\t")
        if fields[2] == "1105":
            fields[column] = "4"
        changed.append("\t".join(fields))
    introns.write_text("\n".join([lines[0], *changed]) + "\n")
    done = molecules(made)
    assert done.returncode != 0
    assert "3 molecules by this script and 4 in" in done.stderr
    # the direct molecules without an inserted base are checked too: the candidate at
    # 1101 has nine direct molecules, and eight of them without one
    column = names.index("supporting_aligned_5_and_junction_held")
    changed = []
    for text in lines[1:]:
        fields = text.split("\t")
        assert fields[column] == ("8" if fields[2] == "1101" else fields[column])
        if fields[2] == "1101":
            fields[column] = "9"
        changed.append("\t".join(fields))
    introns.write_text("\n".join([lines[0], *changed]) + "\n")
    done = molecules(made)
    assert done.returncode != 0
    assert (
        "8 molecules by this script and 9 in supporting_aligned_5_and_junction_held" in done.stderr
    )
    # a table without one of the three columns that are checked
    for name in (
        "supporting",
        "supporting_aligned_5_and_boundary_aligned",
        "supporting_aligned_5_and_junction_held",
        "supporting_aligned_5_and_not_crossed",
    ):
        introns.write_text(whole.replace(f"\t{name}\t", f"\t{name}_of_another_table\t", 1))
        done = molecules(made)
        assert done.returncode != 0 and f"no column {name}" in done.stderr, name
