"""``docs/dev/run-specs/014/inspect_draw.py``: drawn introns molecule by molecule, with
the annotated introns of the same gene beside them."""

import csv
import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest
import test_aligned_at_junction as aligned

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "docs/dev/run-specs/014/inspect_draw.py"
# gene g has one intron in two annotated forms: t1 has it after base 100, and t4, whose
# exon is four bases longer, after base 104. t5 has another intron of g far away. A copy
# that was made from the form of t1 lacks four bases of t4 right before its junction.
JUNCTIONS = (
    "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
    "intron_start\tintron_end\tintron_length\tleft_exon_length\tright_exon_length\n"
    "Dmel_g\tt1\t1\t100\tchr1\t+\t1101\t1600\t500\t100\t100\n"
    "Dmel_g\tt4\t1\t104\tchr1\t+\t1105\t1600\t496\t104\t100\n"
    "Dmel_g\tt5\t1\t60\tchr1\t+\t3001\t3400\t400\t60\t140\n"
    "Dmel_k\tt3\t1\t60\tchr3\t+\t2001\t2400\t400\t60\t60\n"
)
DRAW = (
    "selection\tstratum\tlong_table_line\tgene_id\tcontig\tintron_start\tintron_end\t"
    "as_now\tshort_line_if_shared_boundary_loss\n"
    "draw\tboundary\t7\tg\tchr1\t1105\t1600\t12\t.\n"
    "targeted\tboundary\t9\tk\tchr3\t2001\t2400\t4\t33\n"
)
ELSEWHERE = aligned.record("x", 0, "chr2", 5001, "200M")


def a_molecule(name: str, *on_transcripts, genome=None):
    lines = [aligned.record(name, 0, transcript, 1, cigar) for transcript, cigar in on_transcripts]
    return lines, [genome or ELSEWHERE.replace("x\t", f"{name}\t", 1)]


def reads():
    found = []
    # six reads of a copy of the form of t1: direct at t1, and shifted at t4
    found += [a_molecule(f"copy{n}", ("t1", "200M"), ("t4", "100M4D100M")) for n in range(6)]
    # three reads that hold the junction of t4, and have no record on t1
    found += [a_molecule(f"direct{n}", ("t4", "200M")) for n in range(3)]
    # one deletion over both bases of the junction of t4
    found += [a_molecule(f"crossed{n}", ("t4", "103M2D97M")) for n in range(2)]
    # not crossed, and two aligned bases on the side after the junction
    found += [a_molecule("short0", ("t4", "104M8D96M"))]
    # two reads of the gene itself, which the genome stage leaves out
    held = [aligned.record(f"left{n}", 0, "chr1", 1001, "200M") for n in range(2)]
    found += [a_molecule(f"left{n}", ("t4", "200M"), genome=held[n]) for n in range(2)]
    # the other gene of the draw
    found += [a_molecule(f"other{n}", ("t3", "200M")) for n in range(4)]
    return found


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
    genome.write_text("".join(line for _transcript, lines in reads() for line in lines))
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


def test_the_classes_of_a_row():
    module_spec = importlib.util.spec_from_file_location(SCRIPT.stem, SCRIPT)
    module = importlib.util.module_from_spec(module_spec)
    module_spec.loader.exec_module(module)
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
    assert module.stretch("100M4D100M", 1, 104, 30) == "26M4D30M"
    assert module.stretch("50S100M4I96M20S", 1, 100, 10) == "10M4I10M"
    assert module.stretch("200M", 301, 100, 10) == "."
    # the read bases that a record aligns, in the read as it was sequenced
    assert module.as_sequenced("10S80M5I5M100H", False) == (11, 100, 200)
    assert module.as_sequenced("10S80M5I5M100H", True) == (101, 190, 200)


def test_the_sites_of_a_drawn_intron_and_its_molecules(made):
    done = molecules(made, "--draw-sha256", hashlib.sha256(DRAW.encode()).hexdigest())
    assert done.returncode == 0, done.stderr
    assert "2 drawn introns, 3 sites, 1 drawn introns with another site" in done.stderr
    sites = {
        (row["long_table_line"], row["site_start"], row["site_end"]): row
        for row in read(f"{made['out']}.sites.tsv")
    }
    # the far intron of the gene is no site of the drawn one
    assert set(sites) == {("7", "1105", "1600"), ("7", "1101", "1600"), ("9", "2001", "2400")}
    drawn = sites[("7", "1105", "1600")]
    assert (drawn["is_the_drawn_intron"], drawn["start_offset"], drawn["end_offset"]) == (
        "yes",
        "0",
        "0",
    )
    counts = ("molecules", "direct", "possible_shift", "crossed", "other", "left_out")
    assert [drawn[name] for name in counts] == ["14", "3", "6", "2", "1", "2"]
    assert (drawn["shared_with_drawn"], drawn["direct_at_both"]) == ("14", "3")
    assert drawn["direct_here_and_not_at_drawn"] == "0"
    # the six molecules that are shifted at the drawn intron are direct four bases away
    beside = sites[("7", "1101", "1600")]
    assert (beside["is_the_drawn_intron"], beside["start_offset"], beside["end_offset"]) == (
        "no",
        "-4",
        "0",
    )
    assert [beside[name] for name in counts] == ["6", "6", "0", "0", "0", "0"]
    assert (beside["shared_with_drawn"], beside["direct_at_both"]) == ("6", "0")
    assert beside["direct_here_and_not_at_drawn"] == "6"
    # the gene of the tables has a prefix that the draw does not have
    assert sites[("9", "2001", "2400")]["direct"] == "4"

    by_name = {
        row["read_name"]: row
        for row in read(f"{made['out']}.molecules.tsv")
        if row["long_table_line"] == "7"
    }
    assert len(by_name) == 14
    copy = by_name["copy0"]
    assert (copy["class"], copy["transcript_id"], copy["rows_here"]) == (
        "possible_shift",
        "t4",
        "1",
    )
    assert (copy["before_aligned"], copy["after_aligned"], copy["crossed_by"]) == ("no", "yes", ".")
    assert (copy["gap_length"], copy["aligned_left"], copy["category"]) == ("4", "6", "elsewhere")
    assert (copy["best_class_at_another_site"], copy["that_site_start"]) == ("direct", "1101")
    assert by_name["direct0"]["best_class_at_another_site"] == "."
    assert by_name["left0"]["class"] == "left_out"
    assert by_name["left0"]["category"] == "parent_with_intron"
    assert by_name["short0"]["class"] == "other" and by_name["crossed1"]["class"] == "crossed"

    kinds = {
        (row["class"], row["boundary_base_missing"], row["crossed_by"], row["gap_length"]): row
        for row in read(f"{made['out']}.kinds.tsv")
        if row["long_table_line"] == "7"
    }
    assert kinds[("possible_shift", "before", ".", "4")]["rows"] == "6"
    assert kinds[("crossed", "both", "D", "2")]["rows"] == "2"
    assert kinds[("other", "after", ".", "8")]["rows"] == "1"
    assert sum(int(row["rows"]) for row in kinds.values()) == 14

    summary = json.loads(Path(f"{made['out']}.summary.json").read_text())
    assert summary["draw_sha256"] == hashlib.sha256(DRAW.encode()).hexdigest()
    first = summary["by_drawn_intron"][0]
    assert (first["long_table_line"], first["sites"], first["possible_shift"]) == (7, 2, 6)
    assert first["not_direct_here_and_direct_at_another_site"] == 6
    assert first["examples"] == 5
    assert first["aligned_5_and_not_crossed_in_the_table"] == first["direct"] + 6 == 9
    # the copies and the direct reads have five aligned bases on each side on a row,
    # and only the direct ones both boundary bases
    assert first["molecules_with_five_aligned_bases_on_each_side_on_a_row"] == 11
    assert first["molecules_with_both_boundary_bases_on_a_row"] == 3
    assert first["molecules_with_each_on_another_row_and_both_on_none"] == 0


def test_the_examples_are_chosen_by_a_rule_and_their_records_are_shown(made):
    assert molecules(made).returncode == 0
    examples = [row for row in read(f"{made['out']}.examples.tsv") if row["long_table_line"] == "7"]
    chosen = {row["read_name"]: row["class_at_the_drawn_intron"] for row in examples}
    # three that are not direct at the drawn intron and two that are, by the digest
    assert len(chosen) == 5 and sorted(chosen.values()).count("direct") == 2
    digest = hashlib.sha256(DRAW.encode()).hexdigest()[:12]

    def order(name: str) -> str:
        return hashlib.sha256(f"{digest}|7||{name}".encode()).hexdigest()

    names = [f"copy{n}" for n in range(6)] + [f"crossed{n}" for n in range(2)]
    names += ["short0", "left0", "left1"]
    assert {name for name, kind in chosen.items() if kind != "direct"} == set(
        sorted(names, key=order)[:3]
    )
    assert {name for name, kind in chosen.items() if kind == "direct"} == set(
        sorted([f"direct{n}" for n in range(3)], key=order)[:2]
    )
    # a copy has a row at the drawn intron and one at the site beside it
    for name in chosen:
        sites = {row["site_start"] for row in examples if row["read_name"] == name}
        assert sites == ({"1101", "1105"} if name.startswith("copy") else {"1105"}), name
    # with ten asked for, the rest is filled from either kind
    assert molecules(made, "--examples", "10").returncode == 0
    more = {
        r["read_name"] for r in read(f"{made['out']}.examples.tsv") if r["long_table_line"] == "7"
    }
    assert len(more) == 10
    assert molecules(made).returncode == 0

    lines = [line for line in made["sam"].read_text().splitlines(True)]
    done = run(
        "records",
        "--examples",
        f"{made['out']}.examples.tsv",
        "--genome-sam",
        made["genome"],
        "--out",
        made["out"],
        stdin="".join(lines),
    )
    assert done.returncode == 0, done.stderr
    shown = read(f"{made['out']}.transcript_records.tsv")
    assert len(shown) == len(read(f"{made['out']}.examples.tsv"))
    at = {(row["read_name"], row["transcript_id"]): row["at_the_junction"] for row in shown}
    for (name, transcript), stretch in at.items():
        if name.startswith("copy"):
            assert stretch == ("26M4D30M" if transcript == "t4" else "60M"), (name, transcript)
    assert all(row["first_base"] == "1" and row["clipped_left"] == "0" for row in shown)
    genome = read(f"{made['out']}.genome_records.tsv")
    assert {row["read_name"] for row in genome} == {row["read_name"] for row in shown}
    one = next(row for row in genome if row["read_name"].startswith("copy"))
    assert (one["contig"], one["first_base"], one["last_base"], one["strand"]) == (
        "chr2",
        "5001",
        "5200",
        "+",
    )
    assert (one["first_read_base"], one["last_read_base"], one["kind"]) == ("1", "200", "primary")
    # no base of a read is in any table
    for suffix in ("transcript_records", "genome_records", "molecules", "examples"):
        assert "ACGT" not in Path(f"{made['out']}.{suffix}.tsv").read_text()

    # alignments in another order are refused
    done = run(
        "records",
        "--examples",
        f"{made['out']}.examples.tsv",
        "--genome-sam",
        made["genome"],
        "--out",
        made["out"],
        stdin="".join(lines[:1] + lines[2:] + lines[1:2]),
    )
    assert done.returncode != 0 and "not those of the evidence table" in done.stderr


def test_only_the_introns_that_are_shared_with_the_short_table(made):
    done = molecules(made, "--shared-only")
    assert done.returncode == 0, done.stderr
    assert {row["long_table_line"] for row in read(f"{made['out']}.sites.tsv")} == {"9"}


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
    lines = introns.read_text().splitlines()
    names = lines[0].split("\t")
    column = names.index("supporting_aligned_5_and_boundary_aligned")
    changed = []
    for line in lines[1:]:
        fields = line.split("\t")
        if fields[2] == "1105":
            fields[column] = "4"
        changed.append("\t".join(fields))
    introns.write_text("\n".join([lines[0], *changed]) + "\n")
    done = molecules(made)
    assert done.returncode != 0
    assert "3 molecules by this script and 4 in" in done.stderr
