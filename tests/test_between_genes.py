"""``between_genes.py``: molecules that count for introns of two genes."""

import csv
import json
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "docs/dev/benchmarks/between_genes.py"
CATEGORIES = ("elsewhere", "parent_without_intron", "unclear", "not_aligned", "parent_with_intron")
END = {"A": "200", "B": "500", "C": "800"}  # the last base of the one intron of each gene


def run(*arguments, stdin: str = "") -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), *map(str, arguments)],
        input=stdin,
        capture_output=True,
        text=True,
    )


def read(path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path: Path, header: tuple[str, ...], rows: list[tuple]) -> Path:
    lines = ["\t".join(header)] + ["\t".join(map(str, row)) for row in rows]
    path.write_text("\n".join(lines) + "\n")
    return path


def tables(folder: Path, found: list[tuple], minimum: int = 10, **changes) -> dict[str, Path]:
    """The four tables of a run, from (read, mate, gene, category, edit distance,
    clipped bases) for each evidence row. Every row is a record of its own. The intron
    table is counted here as the stage counts it: a molecule once for an intron, in the
    first of the categories of its rows."""
    folder.mkdir(parents=True, exist_ok=True)
    evidence, distances, rows = [], [], []
    first: dict[str, dict[str, int]] = defaultdict(dict)
    for number, (name, mate, gene, category, edit, clips) in enumerate(found, start=1):
        evidence.append((number, name, clips, 0))
        distances.append((number, name, edit))
        rows.append((number, "", name, mate, gene, "c", int(END[gene]) - 99, END[gene], category))
        rank = CATEGORIES.index(category)
        first[gene][name] = min(rank, first[gene].get(name, rank))
    introns = []
    for gene, names in sorted(first.items()):
        supporting = sum(rank != 4 for rank in names.values())
        supporting = changes.get("supporting", {}).get(gene, supporting)
        meets = "yes" if supporting >= minimum else "no"
        introns.append(
            (gene, "c", int(END[gene]) - 99, END[gene], "yes", len(names), supporting, meets, meets)
        )
    return {
        "evidence": write(
            folder / "evidence.tsv",
            ("record_number", "read_name", "left_clip", "right_clip"),
            evidence,
        ),
        "distances": write(
            folder / "distances.tsv",
            ("record_number", "read_name", "edit_distance"),
            [row for row in distances if row[0] not in changes.get("without_distance", ())],
        ),
        "rows": write(
            folder / "rows.tsv",
            (
                "record_number",
                "read_group",
                "read_name",
                "mate",
                "gene_id",
                "contig",
                "intron_start",
                "intron_end",
                "category",
            ),
            rows,
        ),
        "introns": write(
            folder / "introns.tsv",
            (
                "gene_id",
                "contig",
                "intron_start",
                "intron_end",
                "junction_informative",
                "molecules",
                "supporting_molecules",
                "meets_min_support",
                "met_min_support_before",
            ),
            introns,
        ),
    }


def compare(made: dict[str, Path], out: Path, *more) -> subprocess.CompletedProcess:
    arguments = [f"--{name}={path}" for name, path in made.items()]
    return run("compare", *arguments, "--out", out, *more)


E, P = "elsewhere", "parent_with_intron"
FOUND = [
    # m1: at A alone
    ("m1", 1, "A", E, 0, 0),
    # m2: fits A better by both measures
    ("m2", 1, "A", E, 0, 0),
    ("m2", 1, "B", E, 2, 0),
    # m3: the same edit distance, and 30 clipped bases at B
    ("m3", 1, "A", E, 1, 0),
    ("m3", 1, "B", E, 1, 30),
    # m4: fits B better by both
    ("m4", 1, "A", E, 3, 0),
    ("m4", 1, "B", E, 0, 0),
    # m5: its first mate fits A better and its second fits B better
    ("m5", 1, "A", E, 0, 0),
    ("m5", 1, "B", E, 1, 0),
    ("m5", 2, "A", E, 2, 0),
    ("m5", 2, "B", E, 0, 0),
    # m6: one mate at A and the other at B. Two mates are not compared
    ("m6", 1, "A", E, 0, 0),
    ("m6", 2, "B", E, 5, 0),
    # m7: holds the intron at A, so it does not count there. It counts at B
    ("m7", 1, "A", P, 0, 0),
    ("m7", 1, "B", E, 0, 0),
    # m8: a piece without a mismatch at A, 40 bases clipped, and the whole read with one
    # mismatch at B
    ("m8", 1, "A", E, 0, 40),
    ("m8", 1, "B", E, 1, 0),
    # five more at A alone
    *((f"f{number}", 1, "A", E, 0, 0) for number in range(5)),
]


def test_which_gene_a_molecule_fits_better_mate_by_mate_and_by_two_measures(tmp_path):
    done = compare(tables(tmp_path, FOUND), tmp_path / "out")
    assert done.returncode == 0, done.stderr
    a, b = read(tmp_path / "out.introns.tsv")
    assert (a["gene_id"], a["molecules"], a["supporting"], a["called"]) == ("A", "13", "12", "yes")
    assert a["only_here"] == "7"  # m1, m6, and the five
    # m6 is at B by its other mate: shared, and not compared
    assert (a["at_another_gene"], a["compared"]) == ("6", "5")
    by_edit = [a[f"{name}_by_edit"] for name in ("here_better", "alike", "elsewhere_better")]
    assert [*by_edit, a["mates_disagree_by_edit"]] == ["2", "1", "1", "1"]  # m2 m8, m3, m4, m5
    by_clips = [
        a[f"{name}_by_edit_and_clips"] for name in ("here_better", "alike", "elsewhere_better")
    ]
    # with the clipped bases m3 fits A better and m8 fits B better
    assert [*by_clips, a["mates_disagree_by_edit_and_clips"]] == ["2", "0", "2", "1"]
    # 12 count. Without those that fit B better: 11 and 10. With those that fit A best
    # alone: 7 + 2 = 9, under the minimum
    assert a["meets_without_elsewhere_better_by_edit"] == "yes"
    assert a["meets_without_elsewhere_better_by_edit_and_clips"] == "yes"
    assert a["meets_on_here_best_by_edit"] == "no"
    assert a["meets_on_here_best_by_edit_and_clips"] == "no"
    assert (a["other_genes_counted"], a["other_genes"]) == ("1", "B:6")  # m7 does not count at A
    assert (b["gene_id"], b["supporting"], b["called"], b["only_here"]) == ("B", "7", "no", "1")
    assert b["meets_without_elsewhere_better_by_edit"] == "no"
    assert b["other_genes"] == "A:7"
    # at B, m7 is compared with its row at A, which the genome stage did not count:
    # every row of the same mate at another gene is asked
    assert [b[f"{name}_by_edit"] for name in ("here_better", "alike", "elsewhere_better")] == [
        "1",
        "2",
        "2",
    ]

    (pair,) = read(tmp_path / "out.gene_pairs.tsv")
    assert (pair["gene_a"], pair["gene_b"]) == ("A", "B")
    assert (pair["molecules_at_both"], pair["supporting_at_both"]) == ("7", "6")
    assert pair["by_different_mates"] == "1"  # m6
    names = ("a_better", "alike", "b_better", "mates_disagree")
    assert [pair[f"{name}_by_edit"] for name in names] == ["2", "2", "1", "1"]
    assert [pair[f"{name}_by_edit_and_clips"] for name in names] == ["2", "1", "2", "1"]
    assert (pair["introns_called_a"], pair["introns_called_b"]) == ("1", "0")

    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert summary["evidence_rows"] == len(FOUND) and summary["molecules"] == 13
    assert summary["molecules_at_two_or_more_genes"] == 7
    assert summary["molecules_counting_for_two_or_more_genes"] == 6
    assert (summary["introns"], summary["introns_called"], summary["genes_called"]) == (2, 1, 1)
    assert summary["introns_called_with_a_molecule_at_another_gene"] == 1
    assert summary["genes_called_with_a_molecule_at_another_gene"] == 1
    # m2 to m6 and m8 count for A and are at B, and m7 counts for B and is at A
    assert summary["supporting_molecules_at_another_gene"] == 7
    assert summary["supporting_molecules_compared_within_a_mate"] == 6
    assert summary["introns_called_with_a_molecule_compared_within_a_mate"] == 1
    assert summary["introns_called_that_meet_without_elsewhere_better_by_edit"] == 1
    assert summary["introns_called_that_meet_on_here_best_by_edit"] == 0
    assert summary["genes_called_that_keep_an_intron_on_here_best_by_edit_and_clips"] == 0
    assert summary["genes_called_that_keep_an_intron_without_elsewhere_better_by_edit"] == 1
    assert (summary["gene_pairs"], summary["gene_pairs_with_both_called"]) == (1, 0)
    assert summary["gene_pairs_with_min_support_at_both"] == 0


def test_a_tie_counts_for_both_genes_under_one_rule_and_for_neither_under_the_other(tmp_path):
    """Ten molecules that fit two genes alike, and one more at each alone."""
    found = [("only_a", 1, "A", E, 0, 0), ("only_b", 1, "B", E, 0, 0)]
    for number in range(10):
        found += [(f"t{number}", 1, "A", E, 1, 0), (f"t{number}", 1, "B", E, 1, 0)]
    done = compare(tables(tmp_path, found), tmp_path / "out")
    assert done.returncode == 0, done.stderr
    for row in read(tmp_path / "out.introns.tsv"):
        assert (row["supporting"], row["called"], row["alike_by_edit"]) == ("11", "yes", "10")
        assert row["meets_without_elsewhere_better_by_edit"] == "yes"
        assert row["meets_on_here_best_by_edit"] == "no"
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert summary["gene_pairs_with_both_called"] == 1
    assert summary["gene_pairs_with_min_support_at_both"] == 1


def test_tables_that_are_not_of_one_run_are_refused(tmp_path):
    # the intron table counts another number of molecules
    made = tables(tmp_path / "a", FOUND, supporting={"A": 11})
    done = compare(made, tmp_path / "a/out")
    assert done.returncode != 0 and "not of one run" in done.stderr
    # a row names a record without a distance
    made = tables(tmp_path / "b", FOUND, without_distance=(3,))
    done = compare(made, tmp_path / "b/out")
    assert done.returncode != 0 and "record 3 is not in" in done.stderr
    # another minimum than the stage had
    done = compare(tables(tmp_path / "c", FOUND), tmp_path / "c/out", "--min-support", 13)
    assert done.returncode != 0 and "--min-support" in done.stderr
    # an intron of the rows that the intron table lacks
    made = tables(tmp_path / "d", FOUND)
    lines = made["introns"].read_text().splitlines()
    made["introns"].write_text("\n".join(lines[:2]) + "\n")
    done = compare(made, tmp_path / "d/out")
    assert done.returncode != 0 and "are not in" in done.stderr
    # a table without a column
    made = tables(tmp_path / "e", FOUND)
    made["rows"].write_text(made["rows"].read_text().replace("category", "class"))
    done = compare(made, tmp_path / "e/out")
    assert done.returncode != 0 and "no column category" in done.stderr


def test_the_lists_of_the_legacy_workflow_beside_the_genes_called(tmp_path):
    found = [(f"f{number}", 1, "A", E, 0, 0) for number in range(10)]
    found += [("x", 1, "B", E, 0, 0)]
    made = tables(tmp_path, found)
    for name in ("rows", "introns"):
        text = made[name].read_text()
        made[name].write_text(
            text.replace("\nA\t", "\nDmel_A\t").replace("\tA\tc\t", "\tDmel_A\tc\t")
        )
    # the legacy lists name a gene without the prefix, in the first of four columns
    listed = tmp_path / "legacy.tsv"
    listed.write_text("A\ttx1\t3\t1\nA\ttx2\t3\t1\nB\ttx3\t2\t1\nZ\ttx4\t2\t2\n")
    done = compare(made, tmp_path / "out", "--legacy", f"all={listed}")
    assert done.returncode == 0, done.stderr
    (row,) = read(tmp_path / "out.legacy.tsv")
    assert row == {
        "list": "all",
        "genes": "3",
        "with_a_row_here": "2",
        "called_before_the_genome_stage": "1",
        "called_here": "1",
        "called_here_and_not_in_the_list": "0",
    }
    done = compare(made, tmp_path / "out", "--legacy", str(listed))
    assert done.returncode != 0 and "NAME=TABLE" in done.stderr


SAM = [
    "@SQ\tSN:t\tLN:900\n",
    "a\t0\tt\t101\t60\t76M\t*\t0\t0\t*\t*\tNM:i:2\tAS:i:66\n",
    "\n",
    "b\t0\tt\t101\t60\t76M\t*\t0\t0\t*\t*\tAS:i:76\tNM:i:0\n",
    "c\t16\tu\t205\t60\t76M\t*\t0\t0\t*\t*\tNM:i:7\n",
]
RECORD = ("record_number", "read_name", "flag", "transcript_id", "alignment_start")


def test_the_edit_distance_of_the_records_that_a_table_names(tmp_path):
    rows = [(1, "a", 0, "t", 101), (3, "c", 16, "u", 205), (3, "c", 16, "u", 205)]
    evidence = write(tmp_path / "evidence.tsv", RECORD, rows)
    out = tmp_path / "d/distances.tsv"
    done = run("distances", "--evidence", evidence, "--out", out, stdin="".join(SAM))
    assert done.returncode == 0, done.stderr
    # header lines and blank lines have no number, as in the evidence stage
    assert read(out) == [
        {"record_number": "1", "read_name": "a", "edit_distance": "2"},
        {"record_number": "3", "read_name": "c", "edit_distance": "7"},
    ]
    # other alignments, or the same in another order
    evidence = write(tmp_path / "evidence.tsv", RECORD, [(1, "b", 0, "t", 101)])
    done = run("distances", "--evidence", evidence, "--out", out, stdin="".join(SAM))
    assert done.returncode != 0 and "not the alignments that the table was made from" in done.stderr
    # fewer records than the table names
    evidence = write(
        tmp_path / "evidence.tsv", RECORD, [(1, "a", 0, "t", 101), (9, "z", 0, "t", 1)]
    )
    done = run("distances", "--evidence", evidence, "--out", out, stdin="".join(SAM))
    assert done.returncode != 0 and "1 of the 2 records" in done.stderr
    # a record without the tag
    evidence = write(tmp_path / "evidence.tsv", RECORD, [(1, "a", 0, "t", 101)])
    done = run("distances", "--evidence", evidence, "--out", out, stdin=SAM[1].replace("NM", "XM"))
    assert done.returncode != 0 and "no NM tag" in done.stderr
    # a table that gives two records one number
    evidence = write(
        tmp_path / "evidence.tsv", RECORD, [(1, "a", 0, "t", 101), (1, "a", 0, "u", 101)]
    )
    done = run("distances", "--evidence", evidence, "--out", out, stdin="".join(SAM))
    assert done.returncode != 0 and "is two records" in done.stderr


def test_two_records_of_one_read_in_another_order_are_not_taken_for_each_other(tmp_path):
    """The review's case: the same read name at two transcripts, with edit distances of
    0 and 4. With the two lines exchanged, the name alone would give each the other's."""
    first = "r\t0\tt\t101\t60\t76M\t*\t0\t0\t*\t*\tNM:i:0\n"
    second = "r\t2048\tu\t301\t60\t30H46M\t*\t0\t0\t*\t*\tNM:i:4\n"
    evidence = write(
        tmp_path / "evidence.tsv", RECORD, [(1, "r", 0, "t", 101), (2, "r", 2048, "u", 301)]
    )
    out = tmp_path / "distances.tsv"
    done = run("distances", "--evidence", evidence, "--out", out, stdin=first + second)
    assert done.returncode == 0, done.stderr
    assert [row["edit_distance"] for row in read(out)] == ["0", "4"]
    done = run("distances", "--evidence", evidence, "--out", out, stdin=second + first)
    assert done.returncode != 0 and "not the alignments that the table was made from" in done.stderr
    # one field of the four is enough: the same transcript at another base
    moved = first.replace("\t101\t", "\t102\t")
    done = run("distances", "--evidence", evidence, "--out", out, stdin=moved + second)
    assert done.returncode != 0 and "first base" in done.stderr


def test_a_molecule_at_another_gene_by_its_other_mate_is_shared_and_not_compared(tmp_path):
    """The review's case: ten molecules count for A by their first mate, and one of them
    is at B by its second mate alone."""
    found = [(f"m{number}", 1, "A", E, 0, 0) for number in range(10)]
    found.append(("m0", 2, "B", E, 0, 0))
    done = compare(tables(tmp_path, found), tmp_path / "out")
    assert done.returncode == 0, done.stderr
    a, b = read(tmp_path / "out.introns.tsv")
    assert (a["supporting"], a["called"], a["other_genes"]) == ("10", "yes", "B:1")
    assert (a["at_another_gene"], a["compared"], a["only_here"]) == ("1", "0", "10")
    assert (b["at_another_gene"], b["compared"], b["only_here"]) == ("1", "0", "1")
    (pair,) = read(tmp_path / "out.gene_pairs.tsv")
    assert (pair["supporting_at_both"], pair["by_different_mates"]) == ("1", "1")
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert summary["supporting_molecules_at_another_gene"] == 1
    assert summary["introns_called_with_a_molecule_at_another_gene"] == 1
    assert summary["genes_called_with_a_molecule_at_another_gene"] == 1
    assert summary["supporting_molecules_compared_within_a_mate"] == 0
    assert summary["introns_called_with_a_molecule_compared_within_a_mate"] == 0
    assert summary["genes_called_with_a_molecule_compared_within_a_mate"] == 0
    # both rules leave the call: nothing is compared, so nothing is taken away
    assert a["meets_on_here_best_by_edit"] == "yes"


def test_every_other_gene_is_counted_and_five_are_named(tmp_path, monkeypatch):
    """Seven other genes share molecules with gene A. The list names five of them, in the
    order of their molecules, and ``other_genes_counted`` says seven (review agent, 13
    December 2026: the number of other genes is counted before the list is cut)."""
    others = [f"G{number}" for number in range(7)]
    monkeypatch.setitem(END, "A", END["A"])
    for number, gene in enumerate(others):
        monkeypatch.setitem(END, gene, str(5000 + 1000 * number))
    found = []
    for number, gene in enumerate(others):
        # gene G0 shares seven molecules with A, G1 six, and so on to one
        for copy in range(7 - number):
            found += [
                (f"m{number}_{copy}", 1, "A", E, 0, 0),
                (f"m{number}_{copy}", 1, gene, E, 1, 0),
            ]
    done = compare(tables(tmp_path, found), tmp_path / "out")
    assert done.returncode == 0, done.stderr
    rows = {row["gene_id"]: row for row in read(tmp_path / "out.introns.tsv")}
    a = rows["A"]
    assert (a["supporting"], a["at_another_gene"], a["other_genes_counted"]) == ("28", "28", "7")
    assert a["other_genes"] == "G0:7,G1:6,G2:5,G3:4,G4:3"
    # each of the others shares with A alone, and a gene that shares with none has none
    assert (rows["G6"]["other_genes_counted"], rows["G6"]["other_genes"]) == ("1", "A:1")
    header = (tmp_path / "out.introns.tsv").read_text().splitlines()[0].split("\t")
    assert header[-2:] == ["other_genes_counted", "other_genes"]


def test_a_gene_alone_has_no_other_gene(tmp_path):
    found = [(f"m{number}", 1, "A", E, 0, 0) for number in range(3)]
    done = compare(tables(tmp_path, found), tmp_path / "out")
    assert done.returncode == 0, done.stderr
    (a,) = read(tmp_path / "out.introns.tsv")
    assert (a["at_another_gene"], a["other_genes_counted"], a["other_genes"]) == ("0", "0", ".")
