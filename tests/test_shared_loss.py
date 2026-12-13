"""``shared_loss.py``: the molecules that a stricter rule takes away, each counted once,
the script that checks its tables, and run specification 017."""

import csv
import hashlib
import importlib.util
import random
import re
import subprocess
import sys
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from types import SimpleNamespace

import pytest
import test_aligned_at_junction as base

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "docs/dev/benchmarks/shared_loss.py"
SPEC = REPO / "docs/dev/run-specs/017-the-lost-molecules-once-each.md"
FOLDER = REPO / "docs/dev/run-specs/017"
CHECK = FOLDER / "shared_adds_up.py"
DRAW = FOLDER / "provisional_draw.tsv"
REPORTS = REPO / "docs/dev/run-reports"
NOMINATED = "aligned_5_and_boundary_aligned"
PAIRS = ("as_now:gapless_5", "gapless_1:gapless_3", "gapless_1:gapless_5")
PAIRS += (f"{NOMINATED}:gapless_5",)
INTRON = ("gene_id", "contig", "intron_start", "intron_end")
# gene a has two introns, after bases 100 and 200 of its transcript. Genes c and d
# have one interval. Every other gene has one intron, after base 100.
PLACES = (
    ("a", 1, 100, "chrA", 1101),
    ("a", 2, 200, "chrA", 2101),
    ("b", 1, 100, "chrB", 1101),
    ("c", 1, 100, "chrC", 1101),
    ("d", 1, 100, "chrC", 1101),
    ("e", 1, 100, "chrE", 1101),
)
JUNCTIONS = base.JUNCTIONS.splitlines()[0] + "\n"
JUNCTIONS += "".join(
    f"{gene}\tt_{gene}\t{index}\t{position}\t{contig}\t+\t{start}\t{start + 499}\t500\t100\t100\n"
    for gene, index, position, contig, start in PLACES
)
A1, A2 = ("a", "chrA", "1101", "1600"), ("a", "chrA", "2101", "2600")
B, C = ("b", "chrB", "1101", "1600"), ("c", "chrC", "1101", "1600")
D, E = ("d", "chrC", "1101", "1600"), ("e", "chrE", "1101", "1600")
HELD, BROKEN, CROSSED = "200M", "97M2I103M", "99M2D99M"
MINIMUM = 3


@pytest.fixture(scope="module")
def module():
    spec = importlib.util.spec_from_file_location(SCRIPT.stem, SCRIPT)
    found = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(found)
    return found


def molecule(name: str, **on: str):
    """A read with a record on the transcript of every gene that is named, by CIGAR."""
    lines = [
        base.record(name, 256 if index else 0, f"t_{gene}", 1, cigar)
        for index, (gene, cigar) in enumerate(on.items())
    ]
    first = next(iter(on.values()))
    return (lines, [base.record(name, 0, "chr2", 5001, f"{base.bases(first)}M")])


def reads():
    """With a minimum of three molecules. Under ``gapless_1``: three hold both
    junctions of a. Three break the junctions of b, c, and d, two that of b alone, and
    one those of c and d, so c and d lose the same four. Three hold that of c, which
    keeps its call. Three break that of e, one that of e and the first of a, whose
    second it holds, and one those of e and b, which joins all into one chain. One
    holds that of e, which is under the minimum. Three are crossed at b and count as
    the package counts today and under no ``gapless``."""
    found = [molecule(f"a{n}", a="300M") for n in range(3)]
    found += [molecule(f"x{n}", b=BROKEN, c=BROKEN, d=BROKEN) for n in range(3)]
    found += [molecule(f"y{n}", b=BROKEN) for n in range(2)]
    found += [molecule("z0", c=BROKEN, d=BROKEN)]
    found += [molecule(f"h{n}", c=HELD) for n in range(3)]
    found += [molecule(f"w{n}", e=BROKEN) for n in range(3)]
    found += [molecule("v0", a="97M2I203M", e="97M2I103M100S"), molecule("u0", e=BROKEN, b=BROKEN)]
    found += [molecule("k0", e=HELD)]
    found += [molecule(f"c{n}", b=CROSSED) for n in range(3)]
    return found


def run(script: Path, *arguments) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(script), *map(str, arguments)], capture_output=True, text=True
    )


def read(path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def of_pair(path, start: str = "gapless_1", end: str = "gapless_5") -> list[dict[str, str]]:
    return [line for line in read(path) if (line["from"], line["to"]) == (start, end)]


GROUPS = (("cd", C), ("cd", D), ("be", B), ("be", E), ("ad", A2), ("ad", D))
# a group that is all in another
GROUPS += (("bc", B), ("bc", C), ("bcd", B), ("bcd", C), ("bcd", D))
SAID = ("gapless_1:gapless_5", "as_now:gapless_5")


@pytest.fixture(scope="module")
def counted(tmp_path_factory):
    """Both stages, ``compare`` with ``--lost``, and ``shared_loss.py`` on the reads."""
    folder = tmp_path_factory.mktemp("shared")
    more = ("--gapless", 1, 5, "--min-support", MINIMUM, "--lost", *SAID)
    made, _records, introns, _conditions, before = base.both_steps(
        folder, reads(), *more, junctions=JUNCTIONS, min_support=MINIMUM
    )
    groups = folder / "groups.tsv"
    groups.write_text(
        "\t".join(("group", *INTRON)) + "\n" + "".join("\t".join((g, *i)) + "\n" for g, i in GROUPS)
    )
    inputs = ("--records", folder / "records.tsv", "--rows", made["rows"])
    inputs += ("--introns", made["introns"], "--gapless", 1, 5, "--min-support", MINIMUM)
    out = folder / "shared/aligned"
    done = run(SCRIPT, *inputs, "--pairs", *SAID, "--groups", groups, "--out", out)
    assert done.returncode == 0, done.stderr
    assert "gapless_1 to gapless_5: 11 molecules lost at 6 introns" in done.stderr
    return SimpleNamespace(
        folder=folder, inputs=inputs, out=out, before=before, groups=groups, introns=introns
    )


def test_every_lost_molecule_is_counted_once(counted, module):
    out = counted.out
    names = ("supporting", "supporting_gapless_1", "supporting_gapless_5")
    support = {
        intron: [int(row[name]) for name in names] for intron, row in counted.introns.items()
    }
    assert support == {
        A1: [4, 4, 3],
        A2: [4, 4, 4],
        B: [9, 6, 0],
        C: [7, 7, 3],
        D: [4, 4, 0],
        E: [6, 6, 1],
    }
    totals = {line["count"]: int(line["value"]) for line in of_pair(f"{out}.shared.tsv")}
    assert tuple(totals) == module.TOTALS
    # twenty molecules at an intron are eleven molecules
    assert totals == {
        "introns_called_from": 6,
        "introns_losing_the_call": 3,
        "introns_keeping_the_call": 3,
        "introns_with_a_lost_molecule": 5,
        "molecule_introns_lost": 20,
        "molecule_introns_lost_where_the_call_is_lost": 15,
        "molecule_introns_lost_where_the_call_is_kept": 5,
        "molecules_lost": 11,
        "molecules_lost_where_a_call_is_lost": 11,
        "molecules_lost_where_a_call_is_kept": 5,
        "molecules_lost_at_both": 5,
        "molecules_lost_at_one_intron": 5,
        "molecules_lost_at_more_introns": 6,
        "molecules_lost_in_more_genes": 6,
        "molecules_lost_that_count_elsewhere": 1,
        "overlapping_pairs": 5,
        "pairs_with_the_same_set": 1,
        "introns_overlapping_another": 5,
        "same_sets": 1,
        "introns_in_same_sets": 2,
        "components": 1,
        "introns_in_components": 5,
        "genes_called_from": 5,
        "genes_losing_the_last_call": 3,
        "losing_genes_sharing_with_a_losing_gene": 3,
        "losing_genes_sharing_with_a_gene": 3,
        "losing_genes_with_a_lost_molecule_kept_in_the_gene": 0,
        "losing_genes_with_support_left": 1,
    }
    # the three crossed molecules are lost from the caller as it is, at b alone
    now = {line["count"]: int(line["value"]) for line in of_pair(f"{out}.shared.tsv", "as_now")}
    assert (now["molecule_introns_lost"], now["molecules_lost"]) == (23, 14)
    assert now["molecules_lost_at_one_intron"] == 8 and now["overlapping_pairs"] == 5

    lines = of_pair(f"{out}.shared_introns.tsv")
    assert tuple(lines[0]) == module.INTRON_COLUMNS
    found = {tuple(line[name] for name in INTRON): list(line.values())[6:] for line in lines}
    # supporting under both, lost, called, here alone, at another intron, at another
    # gene, kept elsewhere, kept in the gene, overlapping, same set and its size, component
    assert found == {
        A1: ["4", "3", "1", "yes", "0", "1", "1", "1", "1", "1", ".", ".", "1"],
        A2: ["4", "4", "0", "yes", "0", "0", "0", "0", "0", "0", ".", ".", "."],
        B: ["6", "0", "6", "no", "2", "4", "4", "0", "0", "3", ".", ".", "1"],
        C: ["7", "3", "4", "yes", "0", "4", "4", "0", "0", "2", "1", "2", "1"],
        D: ["4", "0", "4", "no", "0", "4", "4", "0", "0", "2", "1", "2", "1"],
        E: ["6", "1", "5", "no", "3", "2", "2", "1", "0", "2", ".", ".", "1"],
    }
    pairs = of_pair(f"{out}.shared_pairs.tsv")
    assert tuple(pairs[0]) == module.PAIR_COLUMNS
    found = {
        (line["first_gene_id"], line["second_gene_id"]): list(line.values())[10:] for line in pairs
    }
    # the two sizes, in both, in either, same set, same gene, same interval, the calls
    assert found == {
        ("a", "e"): ["1", "5", "1", "5", "no", "no", "no", "yes", "no"],
        ("b", "c"): ["6", "4", "3", "7", "no", "no", "no", "no", "yes"],
        ("b", "d"): ["6", "4", "3", "7", "no", "no", "no", "no", "no"],
        ("b", "e"): ["6", "5", "1", "10", "no", "no", "no", "no", "no"],
        ("c", "d"): ["4", "4", "4", "4", "yes", "no", "yes", "yes", "no"],
    }
    # one chain of five introns at four intervals, and no molecule that all have lost
    (component,) = of_pair(f"{out}.shared_components.tsv")
    assert tuple(component) == module.COMPONENT_COLUMNS
    assert list(component.values())[2:] == "1 5 4 5 3 2 20 11 0 4 2 10 5 1 4".split()
    kinds = [list(line.values())[2:] for line in of_pair(f"{out}.shared_molecules.tsv")]
    # introns that lose the call, that keep it, genes, kept at, kept in a gene, molecules
    assert kinds == [
        ["1", "0", "1", "0", "0", "5"],
        ["1", "1", "2", "0", "0", "1"],
        ["1", "1", "2", "1", "1", "1"],
        ["2", "0", "2", "0", "0", "1"],
        ["2", "1", "3", "0", "0", "3"],
    ]
    genes = of_pair(f"{out}.shared_genes.tsv")
    assert tuple(genes[0]) == module.GENE_COLUMNS
    assert {line["gene_id"]: list(line.values())[3:] for line in genes} == {
        "a": ["2", "2", "2", "no", "1", "1", "1", "4", "1", "1", "1", "1"],
        "b": ["1", "1", "0", "yes", "6", "6", "0", "0", "3", "2", "4", "4"],
        "c": ["1", "1", "1", "no", "4", "4", "0", "3", "2", "2", "4", "4"],
        "d": ["1", "1", "0", "yes", "4", "4", "0", "0", "2", "1", "4", "3"],
        "e": ["1", "1", "0", "yes", "5", "5", "0", "1", "2", "1", "2", "1"],
    }


def test_the_groups_that_are_named(counted, module):
    groups = of_pair(f"{counted.out}.shared_groups.tsv")
    assert tuple(groups[0]) == module.GROUP_COLUMNS
    # listed, not called, and then as a component. The smallest overlap is over all pairs
    assert {line["group"]: " ".join(list(line.values())[3:]) for line in groups} == {
        "cd": "2 0 2 1 2 1 1 8 4 4 1 2 1 1 4 4",
        "be": "2 0 2 2 2 2 0 11 10 1 2 1 1 1 1 1",
        "ad": "2 0 2 2 2 1 1 4 4 0 2 1 1 0 0 0",
        "bc": "2 0 2 2 2 1 1 10 7 3 2 1 1 1 3 3",
        "bcd": "3 0 3 2 3 2 1 14 7 3 2 2 3 3 3 4",
    }
    found = of_pair(f"{counted.out}.shared_group_pairs.tsv")
    assert [" ".join(list(line.values())[2:]) for line in found] == [
        "cd be 0 4 10 3",
        "cd ad 1 4 4 4",
        "cd bc 1 4 7 4",
        "cd bcd 2 4 7 4",
        "be ad 0 10 4 3",
        "be bc 1 10 7 6",
        "be bcd 1 10 7 6",
        "ad bc 0 4 7 4",
        "ad bcd 1 4 7 4",
        "bc bcd 2 7 7 7",
    ]
    # an intron that is not in the support table, and one that is twice in a group
    other = counted.folder / "other.tsv"
    head = "\t".join(("group", *INTRON)) + "\n"
    for lines, message in (
        ("g\tq\tchrQ\t1\t2\n", "is no intron of the support table"),
        ("g\t" + "\t".join(B) + "\n" + "g\t" + "\t".join(B) + "\n", "is twice in g"),
    ):
        other.write_text(head + lines)
        done = run(SCRIPT, *counted.inputs, "--pairs", SAID[0], "--groups", other, "--out", other)
        assert done.returncode != 0 and message in done.stderr


def test_the_check_holds_and_stops_at_a_number_that_does_not_follow(counted, tmp_path):
    arguments = ("--before", counted.before, "--lost", f"{counted.before}.lost.tsv")
    arguments += ("--pairs", *SAID, "--min-support", MINIMUM, "--groups", counted.groups)
    done = run(CHECK, "--now", counted.out, *arguments)
    assert done.returncode == 0, done.stderr
    printed = done.stdout.splitlines()
    assert sum(line.startswith("holds: ") for line in printed) == 16
    assert (
        "holds: gapless_1 to gapless_5: the molecules lost at each are those of --lost" in printed
    )
    assert "holds: gapless_1 to gapless_5: 1 same sets and 1 components, by the pairs" in printed
    assert "counted: gapless_1 to gapless_5: molecule_introns_lost: 20" in printed
    assert "counted: gapless_1 to gapless_5: molecules_lost: 11" in printed
    assert "counted: as_now to gapless_5: genes_losing_the_last_call: 3" in printed
    assert printed[-1] == (
        "counted: genes that lose their last call to gapless_5, from gapless_1 and from as_now: "
        "3 from both, 3 from one or the other"
    )
    names = ("shared", "shared_introns", "shared_pairs", "shared_components")
    names += ("shared_molecules", "shared_genes", "shared_groups", "shared_group_pairs")
    texts = {name: Path(f"{counted.out}.{name}.tsv").read_text() for name in names}

    def changed(name: str, old: str, new: str) -> str:
        """What the check says when one table has another number."""
        assert texts[name].count(old) == 1, (name, old)
        for other, text in texts.items():
            text = text.replace(old, new) if other == name else text
            (tmp_path / f"aligned.{other}.tsv").write_text(text)
        done = run(CHECK, "--now", tmp_path / "aligned", *arguments)
        assert done.returncode != 0 and done.stderr.startswith("does not hold: "), done.stderr
        return done.stderr

    lead = "gapless_1\tgapless_5\t"
    b, c, d = ("\t".join(intron) for intron in (B, C, D))
    # a total, the support of an intron, a pair, a same set, a component, a kind of
    # molecule, a gene, and a group
    assert "molecules_lost is 12" in changed(
        "shared", f"{lead}molecules_lost\t11", f"{lead}molecules_lost\t12"
    )
    assert "supporting_to" in changed(
        "shared_introns", f"{lead}{c}\t7\t3\t4", f"{lead}{c}\t7\t4\t4"
    )
    assert "alone and at another" in changed(
        "shared_introns", f"{lead}{b}\t6\t0\t6\tno\t2\t4", f"{lead}{b}\t6\t0\t6\tno\t3\t4"
    )
    assert "in either" in changed(
        "shared_pairs", f"{lead}{b}\t{c}\t6\t4\t3\t7", f"{lead}{b}\t{c}\t6\t4\t3\t8"
    )
    assert "overlapping introns" in changed(
        "shared_pairs", f"{lead}{b}\t{d}\t6\t4\t3\t7\tno\tno\tno\tno\tno\n", ""
    )
    assert "same_set" in changed(
        "shared_introns",
        f"{lead}{d}\t4\t0\t4\tno\t0\t4\t4\t0\t0\t2\t1\t2\t1",
        f"{lead}{d}\t4\t0\t4\tno\t0\t4\t4\t0\t0\t2\t.\t.\t1",
    )
    assert "lost_sum" in changed(
        "shared_components", f"{lead}1\t5\t4\t5\t3\t2\t20", f"{lead}1\t5\t4\t5\t3\t2\t21"
    )
    assert "more in all sets" in changed(
        "shared_components",
        f"{lead}1\t5\t4\t5\t3\t2\t20\t11\t0",
        f"{lead}1\t5\t4\t5\t3\t2\t20\t11\t1",
    )
    assert "by molecule" in changed(
        "shared_molecules", f"{lead}2\t1\t3\t0\t0\t3", f"{lead}2\t1\t3\t0\t0\t4"
    )
    assert "genes_sharing" in changed(
        "shared_genes",
        f"{lead}b\t1\t1\t0\tyes\t6\t6\t0\t0\t3\t2",
        f"{lead}b\t1\t1\t0\tyes\t6\t6\t0\t0\t2\t2",
    )
    assert "loses the last call" in changed(
        "shared_genes", f"{lead}d\t1\t1\t0\tyes", f"{lead}d\t1\t1\t0\tno"
    )
    assert "group cd" in changed(
        "shared_groups",
        f"{lead}cd\t2\t0\t2\t1\t2\t1\t1\t8\t4\t4",
        f"{lead}cd\t2\t0\t2\t1\t2\t1\t1\t8\t5\t4",
    )
    assert "cd, be" in changed(
        "shared_group_pairs", f"{lead}cd\tbe\t0\t4\t10\t3", f"{lead}cd\tbe\t0\t4\t10\t5"
    )
    # what the review agent changed, and the check let through (12 December 2026)
    # the union of the one component, which the molecules lost must add up to
    assert "the components with the introns that overlap no other have 12" in changed(
        "shared_components",
        f"{lead}1\t5\t4\t5\t3\t2\t20\t11\t0",
        f"{lead}1\t5\t4\t5\t3\t2\t20\t12\t0",
    )
    # two introns with the same set, and nothing said to be in both
    assert "group cd: fewer in all sets than the union leaves" in changed(
        "shared_groups",
        f"{lead}cd\t2\t0\t2\t1\t2\t1\t1\t8\t4\t4",
        f"{lead}cd\t2\t0\t2\t1\t2\t1\t1\t8\t4\t0",
    )
    # three sets: the union follows from the overlaps and what is in all
    assert "the union of three is 8, and their overlaps give 7" in changed(
        "shared_groups",
        f"{lead}bcd\t3\t0\t3\t2\t3\t2\t1\t14\t7\t3",
        f"{lead}bcd\t3\t0\t3\t2\t3\t2\t1\t14\t8\t3",
    )
    assert "the union of three is 7, and their overlaps give 6" in changed(
        "shared_groups",
        f"{lead}bcd\t3\t0\t3\t2\t3\t2\t1\t14\t7\t3",
        f"{lead}bcd\t3\t0\t3\t2\t3\t2\t1\t14\t7\t2",
    )
    # two groups with no intron in both: no more in both unions than their introns overlap
    # by (review agent, 12 December 2026). b overlaps a's second by nothing and d by three
    assert (
        "be and ad have 4 in both unions, and the introns and their overlaps leave room for 3"
        in (
            changed(
                "shared_group_pairs", f"{lead}be\tad\t0\t10\t4\t3", f"{lead}be\tad\t0\t10\t4\t4"
            )
        )
    )
    # no count is under zero: the chain has nothing in all of its sets, and not less
    assert ".shared_components.tsv: lost_in_all under zero" in changed(
        "shared_components",
        f"{lead}1\t5\t4\t5\t3\t2\t20\t11\t0",
        f"{lead}1\t5\t4\t5\t3\t2\t20\t11\t-1",
    )
    # a group that is all in another has its whole union in the union of the other
    assert "bc is in bcd, and not its union" in changed(
        "shared_group_pairs", f"{lead}bc\tbcd\t2\t7\t7\t7", f"{lead}bc\tbcd\t2\t7\t7\t6"
    )


def small(tmp_path, kind: str):
    """Three genes with three reads on all three, which all hold or all break the
    junctions, counted and checked."""
    genes = ("p", "q", "r")
    junctions = base.JUNCTIONS.splitlines()[0] + "\n"
    junctions += "".join(
        f"{gene}\tt_{gene}\t1\t100\tchr{gene}\t+\t1101\t1600\t500\t100\t100\n" for gene in genes
    )
    made = [molecule(f"m{number}", **dict.fromkeys(genes, kind)) for number in range(3)]
    more = ("--gapless", 1, 5, "--min-support", MINIMUM)
    stages, _records, _introns, _conditions, before = base.both_steps(
        tmp_path, made, *more, junctions=junctions, min_support=MINIMUM
    )
    inputs = ("--records", tmp_path / "records.tsv", "--rows", stages["rows"])
    out = tmp_path / "shared/aligned"
    done = run(
        SCRIPT, *inputs, "--introns", stages["introns"], *more, "--pairs", SAID[0], "--out", out
    )
    assert done.returncode == 0, done.stderr
    arguments = ("--now", out, "--before", before, "--pairs", SAID[0], "--min-support", MINIMUM)
    done = run(CHECK, *arguments)
    assert done.returncode == 0, done.stderr
    return out, arguments


def test_three_introns_with_one_set_are_three_molecules(tmp_path):
    """The example of the review agent: three introns of three genes that each lose the
    same three molecules. The check let a union of 6 and nothing in all through."""
    out, arguments = small(tmp_path, BROKEN)
    path = Path(f"{out}.shared_components.tsv")
    text = path.read_text()
    # introns, intervals, genes, lose and keep the call, sum, union, in all, distinct
    # sets, the most introns with one set, pairs, overlapping, smallest and largest overlap
    line = "gapless_1\tgapless_5\t1\t3\t3\t3\t3\t0\t9\t3\t3\t1\t3\t3\t3\t3\t3\n"
    assert text.endswith(line) and text.count("\n") == 2
    totals = {line["count"]: line["value"] for line in read(f"{out}.shared.tsv")}
    assert (totals["molecule_introns_lost"], totals["molecules_lost"]) == ("9", "3")
    assert (totals["same_sets"], totals["introns_in_same_sets"]) == ("1", "3")
    for old, new, message in (
        ("\t9\t3\t3\t1", "\t9\t6\t3\t1", "the union of three is 6, and their overlaps give 3"),
        ("\t9\t3\t3\t1", "\t9\t3\t0\t1", "fewer in all sets than the union leaves"),
    ):
        path.write_text(text.replace(old, new))
        done = run(CHECK, *arguments)
        assert done.returncode != 0 and f"component 1: {message}" in done.stderr, done.stderr
    path.write_text(text)


def test_a_sample_that_loses_nothing_is_counted_and_checked(tmp_path):
    out, _arguments = small(tmp_path, HELD)
    totals = {line["count"]: line["value"] for line in read(f"{out}.shared.tsv")}
    assert totals["introns_called_from"] == "3" and totals["genes_called_from"] == "3"
    assert {value for name, value in totals.items() if "lost" in name or "sets" in name} == {"0"}
    assert read(f"{out}.shared_molecules.tsv") == [] and read(f"{out}.shared_pairs.tsv") == []


@pytest.mark.parametrize("seed", [1, 2, 3])
def test_drawn_reads_give_the_sets_that_they_were_made_with(tmp_path, seed):
    """Reads that hold or break the junctions of eight genes as a draw says, with the
    loss sets taken from how each read was made and not from a table."""
    draw = random.Random(seed)
    genes = [f"g{number}" for number in range(8)]
    junctions = base.JUNCTIONS.splitlines()[0] + "\n"
    junctions += "".join(
        f"{gene}\tt_{gene}\t1\t100\tchr{gene}\t+\t1101\t1600\t500\t100\t100\n" for gene in genes
    )
    # a read of 200 bases either way: all aligned, or two inserted three before the junction
    kinds = {"held": "200M", "broken": "97M2I101M"}
    made, held, broken = [], defaultdict(set), defaultdict(set)
    for number in range(70):
        # most reads are on one gene, and some on up to five that are alike
        on = draw.sample(genes[:5] if number % 3 else genes, draw.choice((1, 1, 2, 3, 5)))
        kind = {gene: draw.choice(("held", "broken", "broken")) for gene in on}
        made.append(molecule(f"m{number}", **{gene: kinds[kind[gene]] for gene in on}))
        for gene in on:
            (held if kind[gene] == "held" else broken)[gene].add(number)
    more = ("--gapless", 1, 5, "--min-support", MINIMUM)
    stages, _records, _introns, _conditions, before = base.both_steps(
        tmp_path, made, *more, junctions=junctions, min_support=MINIMUM
    )
    inputs = ("--records", tmp_path / "records.tsv", "--rows", stages["rows"])
    inputs += ("--introns", stages["introns"], *more)
    out = tmp_path / "shared/aligned"
    done = run(SCRIPT, *inputs, "--pairs", SAID[0], "--out", out)
    assert done.returncode == 0, done.stderr
    # by how the reads were made: an intron is called from three molecules, and its
    # loss set is the reads that break its junction
    called = [gene for gene in genes if len(held[gene] | broken[gene]) >= MINIMUM]
    gone = {gene: broken[gene] for gene in called}
    keeps = {gene: len(held[gene]) >= MINIMUM for gene in called}
    lines = {line["gene_id"]: line for line in read(f"{out}.shared_introns.tsv")}
    assert list(lines) == called and len(called) >= 5
    for gene, line in lines.items():
        assert int(line["lost"]) == len(gone[gene]) and line["called_to"] == yes(keeps[gene])
        alone = sum(not any(read in gone[o] for o in called if o != gene) for read in gone[gene])
        assert int(line["lost_here_alone"]) == alone
        kept = sum(any(read in held[other] for other in genes) for read in gone[gene])
        assert int(line["kept_elsewhere"]) == kept
    pairs = {
        (line["first_gene_id"], line["second_gene_id"]): int(line["in_both"])
        for line in read(f"{out}.shared_pairs.tsv")
    }
    wanted = {(one, two): len(gone[one] & gone[two]) for one, two in combinations(called, 2)}
    assert pairs == {pair: size for pair, size in wanted.items() if size} and len(pairs) >= 3
    totals = {line["count"]: int(line["value"]) for line in read(f"{out}.shared.tsv")}
    everyone = set().union(*gone.values())
    assert totals["molecule_introns_lost"] == sum(map(len, gone.values()))
    assert totals["molecules_lost"] == len(everyone) < totals["molecule_introns_lost"]
    several = sum(sum(read in gone[gene] for gene in called) > 1 for read in everyone)
    assert totals["molecules_lost_at_more_introns"] == totals["molecules_lost_in_more_genes"]
    assert totals["molecules_lost_at_more_introns"] == several > 0
    assert totals["genes_losing_the_last_call"] == sum(not keeps[gene] for gene in called)
    # the components, by joining the genes that share a read
    reach = {gene: {gene} for gene in called if gone[gene]}
    for one, two in pairs:
        joined = reach[one] | reach[two]
        for gene in joined:
            reach[gene] = joined
    components = {frozenset(found) for found in reach.values() if len(found) > 1}
    assert totals["components"] == len(components)
    found = read(f"{out}.shared_components.tsv")
    assert sorted(int(line["lost_union"]) for line in found) == sorted(
        len(set().union(*(gone[gene] for gene in component))) for component in components
    )
    assert sorted(int(line["lost_in_all"]) for line in found) == sorted(
        len(set.intersection(*(gone[gene] for gene in component))) for component in components
    )
    done = run(
        CHECK, "--now", out, "--before", before, "--pairs", SAID[0], "--min-support", MINIMUM
    )
    assert done.returncode == 0, done.stderr


def yes(flag: bool) -> str:
    return "yes" if flag else "no"


def a_draw(*lines) -> str:
    """A draw of introns of the reads above: status, stratum, rank, intron, and the
    support under ``gapless_1`` and ``gapless_5`` with the molecules lost."""
    columns = ("status", "stratum", "rank", "from", "to", *INTRON)
    columns += ("supporting_from", "supporting_to", "lost")
    return (
        "\t".join(columns)
        + "\n"
        + "".join(
            "\t".join(
                (status, stratum, str(rank), "gapless_1", "gapless_5", *intron, *numbers.split())
            )
            + "\n"
            for status, stratum, rank, intron, numbers in lines
        )
    )


def test_a_draw_passes_over_a_line_that_shares_a_molecule(counted, tmp_path):
    draw = tmp_path / "draw.tsv"
    draw.write_text(
        a_draw(
            ("initial", "first", 1, B, "6 0 6"),
            ("reserve", "first", 2, A2, "4 4 0"),
            # d and e each share a molecule with b, and the first of a shares none
            ("initial", "second", 1, D, "4 0 4"),
            ("reserve", "second", 2, E, "6 1 5"),
            ("reserve", "second", 3, A1, "4 3 1"),
            # c shares three with b, and the stratum has no other line
            ("initial", "third", 1, C, "7 3 4"),
        )
    )
    out = tmp_path / "shared"
    done = run(SCRIPT, *counted.inputs, "--pairs", SAID[0], "--draw", draw, "--out", out)
    assert done.returncode == 0, done.stderr
    made = read(f"{out}.draw.tsv")
    # what became of it, its place in the order of taking, what it was passed over for,
    # the lines that share a molecule with it, and its molecules that they have
    assert [tuple(list(line.values())[-5:]) for line in made] == [
        ("taken", "1", ".", "0", "0"),
        ("not_reached", ".", ".", ".", "."),
        ("passed_over", ".", "shares", "1", "3"),
        # e shares one molecule with b and another with the first of a, taken after it
        ("passed_over", ".", "shares", "2", "2"),
        ("taken", "2", ".", "0", "0"),
        ("taken_with_shared_molecules", "3", ".", "1", "3"),
    ]
    assert Path(f"{out}.draw.tsv").read_text().splitlines()[0].split("\t")[:12] == (
        draw.read_text().splitlines()[0].split("\t")
    )
    # a line with every line that it was set against and shares a molecule with. Not d
    # with c, which was taken in a later stratum
    assert [" ".join(line.values()) for line in read(f"{out}.draw_pairs.tsv")] == [
        "first 1 second 1 6 4 3 no",
        "first 1 second 2 6 5 1 no",
        "first 1 third 1 6 4 3 yes",
        "second 2 second 3 5 1 1 no",
    ]
    arguments = ("--before", counted.before, "--pairs", SAID[0], "--min-support", MINIMUM)
    done = run(CHECK, "--now", out, *arguments, "--draw", draw)
    assert done.returncode == 0, done.stderr
    assert "counted: the draw: second: 1 taken" in done.stdout
    assert (
        done.stdout.count("holds: the draw: 6 lines as drawn, 3 taken by its rule, 1 of them") == 1
    )
    # the check applies the rule again, and stops at a table that the rule does not give
    texts = {name: Path(f"{out}.{name}.tsv").read_text() for name in ("draw", "draw_pairs")}
    lead = "gapless_1\tgapless_5\t"
    for name, old, new, message in (
        # an overlap larger than both sets (review agent), and one that is merely wrong
        (
            "draw_pairs",
            "first\t1\tthird\t1\t6\t4\t3",
            "first\t1\tthird\t1\t6\t4\t9999",
            "in_both is 9999",
        ),
        (
            "draw_pairs",
            "first\t1\tsecond\t1\t6\t4\t3",
            "first\t1\tsecond\t1\t6\t4\t2",
            "second 1: shared_molecules",
        ),
        (
            "draw_pairs",
            "first\t1\tsecond\t2\t6\t5\t1",
            "first\t1\tsecond\t2\t6\t5\t2",
            "2 shared, and .shared_pairs.tsv has 1",
        ),
        (
            "draw_pairs",
            "first\t1\tthird\t1\t6\t4",
            "first\t1\tthird\t1\t6\t5",
            "the sizes are not those",
        ),
        (
            "draw_pairs",
            "first\t1\tthird\t1\t6\t4\t3\tyes",
            "first\t1\tthird\t1\t6\t4\t3\tno",
            "both_taken",
        ),
        # without the pair, d shares nothing with b and the rule takes it
        ("draw_pairs", "first\t1\tsecond\t1\t6\t4\t3\tno\n", "", "second 1: the rule gives taken"),
        ("draw_pairs", "second\t2\tsecond\t3\t5\t1\t1\tno\n", "", "second 2: shares_with"),
        (
            "draw",
            "taken_with_shared_molecules\t3\t.",
            "passed_over\t.\tshares",
            "the rule gives taken_with",
        ),
        ("draw", "taken\t2\t.\t0\t0", "taken\t3\t.\t0\t0", "taken_order"),
        (
            "draw",
            "passed_over\t.\tshares\t1\t3",
            "passed_over\t.\tgene\t1\t3",
            "passed over for shares",
        ),
        # two lines have one molecule each of it, so they have two between them, each once
        (
            "draw",
            "passed_over\t.\tshares\t2\t2",
            "passed_over\t.\tshares\t2\t3",
            "shared_molecules",
        ),
        (
            "draw",
            f"{lead}{chr(9).join(C)}\t7\t3\t4",
            f"{lead}{chr(9).join(C)}\t7\t3\t5",
            "third 1: the line",
        ),
    ):
        assert texts[name].count(old) == 1, old
        Path(f"{out}.{name}.tsv").write_text(texts[name].replace(old, new))
        done = run(CHECK, "--now", out, *arguments, "--draw", draw)
        assert done.returncode != 0 and message in done.stderr, (message, done.stderr)
        Path(f"{out}.{name}.tsv").write_text(texts[name])
    # a stratum that cannot be filled stays short: c and d have one interval
    short = tmp_path / "short.tsv"
    short.write_text(
        a_draw(
            ("initial", "first", 1, B, "6 0 6"),
            ("initial", "second", 1, C, "7 3 4"),
            ("initial", "second", 2, D, "4 0 4"),
        )
    )
    done = run(SCRIPT, *counted.inputs, "--pairs", SAID[0], "--draw", short, "--out", out)
    assert done.returncode == 0 and "the draw: second: 1 taken, of 2 asked for" in done.stderr
    assert [tuple(list(line.values())[-5:]) for line in read(f"{out}.draw.tsv")] == [
        ("taken", "1", ".", "0", "0"),
        ("taken_with_shared_molecules", "2", ".", "1", "3"),
        # the three of b are among the four of c
        ("passed_over", ".", "interval+shares", "2", "4"),
    ]
    done = run(CHECK, "--now", out, *arguments, "--draw", short)
    assert done.returncode == 0, done.stderr
    assert "counted: the draw: second: 1 taken, of 2 asked for" in done.stdout
    # a draw that is not of these rows, of a pair that is not counted, or of an intron
    # that the rule does not call
    for old, new, message in (
        ("6\t0\t6", "6\t0\t5", "The draw is not of these rows"),
        (
            "gapless_1\tgapless_5\tb",
            "gapless_1\tgapless_3\tb",
            "gapless_1:gapless_3 is not counted",
        ),
        ("chrB\t1101", "chrB\t1102", "gapless_1 does not call the intron"),
        ("initial\tfirst", "chosen\tfirst", "a status 'chosen'"),
        ("reserve\tfirst\t2", "reserve\tfirst\t1", "a rank is twice in the stratum first"),
        (
            f"reserve\tfirst\t2\t{lead}{chr(9).join(A2)}\t4\t4\t0",
            f"reserve\tfirst\t2\t{lead}{chr(9).join(B)}\t6\t0\t6",
            "an intron is twice in the draw",
        ),
    ):
        other = tmp_path / "other.tsv"
        other.write_text(draw.read_text().replace(old, new, 1))
        done = run(SCRIPT, *counted.inputs, "--pairs", SAID[0], "--draw", other, "--out", out)
        assert done.returncode != 0 and message in done.stderr, done.stderr


def applied(module, tmp_path, shared: dict[int, int] | None = None) -> list[dict[str, str]]:
    """The draw of the review agent on loss sets that share nothing, but for the lines
    of ``shared``: a line by its number, with the line whose first molecule it has."""
    lines = read(DRAW)
    gone, from_, to = {}, {}, {}
    for number, line in enumerate(lines, 2):
        key = (line["from"], line["to"])
        intron = tuple(line[name] for name in INTRON)
        gone.setdefault(key, {})[intron] = {(number, n) for n in range(int(line["lost"]))}
        from_.setdefault(key, {})[intron] = int(line["supporting_from"])
        to.setdefault(key, {})[intron] = int(line["supporting_to"])
    for number, other in (shared or {}).items():
        line, source = lines[number - 2], lines[other - 2]
        here = gone[(line["from"], line["to"])][tuple(line[name] for name in INTRON)]
        assert (line["from"], line["to"]) == (source["from"], source["to"])
        here.remove((number, 0))
        here.add((other, 0))
    losses = {
        key: SimpleNamespace(
            gone={i: frozenset(s) for i, s in sets.items()}, from_=from_[key], to=to[key]
        )
        for key, sets in gone.items()
    }
    module.apply_draw(str(DRAW), losses, str(tmp_path / "shared"))
    return read(tmp_path / "shared.draw.tsv")


def place(line: dict[str, str]) -> tuple[str, str]:
    return (line["stratum"], line["rank"])


def test_the_draw_of_the_review_agent_is_taken_as_it_was_chosen(module, tmp_path):
    """With no molecule shared, the lines that are taken are the 13 initial choices of
    the review agent (12 December 2026), so the rule is the rule of the draw."""
    digest = hashlib.sha256(DRAW.read_bytes()).hexdigest()
    assert digest == "14c6f3f1d0729a8012c3c3f8bd09d9126cbb0cd57df0ae93f043ee611993b2b5"
    assert digest in SPEC.read_text()
    drawn = read(DRAW)
    assert len(drawn) == 93 and sum(line["status"] == "initial" for line in drawn) == 13
    strata = list(dict.fromkeys(line["stratum"] for line in drawn))
    assert strata == ["cluster", "insertion", "deletion", "junction", "lower_share", "retained"]
    made = applied(module, tmp_path)
    assert [line["after"] == "taken" for line in made] == [
        line["status"] == "initial" for line in drawn
    ]
    assert not any(line["after"] == "taken_with_shared_molecules" for line in made)
    passed = {
        place(line): line["passed_over_for"] for line in made if line["after"] == "passed_over"
    }
    # four with the summary of the first of their stratum, and one with a gene taken before
    assert passed == {("lower_share", str(rank)): "summary" for rank in (2, 3, 4, 5)} | {
        ("retained", "2"): "gene"
    }
    assert read(tmp_path / "shared.draw_pairs.tsv") == []
    # every line of the draw is a line of the table of run 016 that it names
    lost = (REPORTS / "016/long/aligned.lost.tsv").read_text().splitlines()
    head = lost[0].split("\t")
    for line in drawn:
        of_table = dict(zip(head, lost[int(line["long_lost_line"]) - 1].split("\t"), strict=True))
        assert all(of_table[name] == value for name, value in line.items() if name in of_table)


def test_a_shared_molecule_replaces_a_choice_of_the_draw(module, tmp_path):
    # line 86 is the sixth of the lower shares, which was chosen, and line 81 the first
    drawn = read(DRAW)
    assert (drawn[84]["stratum"], drawn[84]["rank"], drawn[84]["status"]) == (
        "lower_share",
        "6",
        "initial",
    )
    assert (drawn[79]["stratum"], drawn[79]["rank"]) == ("lower_share", "1")
    made = applied(module, tmp_path, {86: 81})
    after = {place(line): line for line in made}
    assert after[("lower_share", "6")]["after"] == "passed_over"
    assert list(after[("lower_share", "6")].values())[-3:] == ["shares", "1", "1"]
    assert after[("lower_share", "7")]["after"] == "taken"
    assert sum(line["after"] == "taken" for line in made) == 13
    # when every later line of the stratum shares one too, the sixth is taken after all
    made = applied(module, tmp_path, {86: 81, 87: 81, 88: 81, 89: 81})
    after = {place(line): line for line in made}
    assert after[("lower_share", "6")]["after"] == "taken_with_shared_molecules"
    # the seventh has one molecule, which the first and the sixth both have: two lines, once
    for rank in (7, 8, 9):
        assert (
            list(after[("lower_share", str(rank))].values())[-5:]
            == "passed_over . shares 2 1".split()
        )
    pairs = [" ".join(line.values()) for line in read(tmp_path / "shared.draw_pairs.tsv")]
    assert len(pairs) == 7 and [pair for pair in pairs if pair.endswith("yes")] == [
        "lower_share 1 lower_share 6 31 13 1 yes"
    ]


def of_taken(made: list[dict[str, str]]) -> list[dict[str, str]]:
    """The lines that are taken, in the order of taking, none with the gene, the
    interval, or the summary of another."""
    taken = sorted(
        (line for line in made if line["after"].startswith("taken")),
        key=lambda line: int(line["taken_order"]),
    )
    assert [int(line["taken_order"]) for line in taken] == list(range(1, len(taken) + 1))
    own = ("status", "stratum", "rank", "long_lost_line", "sha256", *INTRON)
    added = ("after", "taken_order", "passed_over_for", "shares_with", "shared_molecules")
    for kind in (
        lambda line: line["gene_id"],
        lambda line: tuple(line[name] for name in INTRON[1:]),
        lambda line: tuple(v for name, v in line.items() if name not in (*own, *added)),
    ):
        assert len({kind(line) for line in taken}) == len(taken)
    return taken


def test_a_line_taken_after_all_is_asked_everything_again(module, tmp_path):
    """The example of the review agent (12 December 2026): the first of the lower
    shares and the sixth to the ninth each have one molecule of the first line of the
    draw. The first waits, the second is taken, and the first has the summary of the
    second: it is not taken after all, and the sixth is."""
    made = applied(module, tmp_path, {81: 2, 86: 2, 87: 2, 88: 2, 89: 2})
    after = {place(line): list(line.values())[-5:] for line in made}
    assert [after[("lower_share", str(rank))] for rank in range(1, 10)] == [
        "passed_over . summary+shares 2 1".split(),
        "taken 10 . 0 0".split(),
        *["passed_over . summary 0 0".split()] * 3,
        "taken_with_shared_molecules 11 . 1 1".split(),
        # the first line of the draw and the sixth of the stratum have its one molecule
        *["passed_over . shares 2 1".split()] * 3,
    ]
    taken = of_taken(made)
    assert len(taken) == 13 and len(of_taken(applied(module, tmp_path))) == 13
    assert [place(line) for line in taken][9:11] == [("lower_share", "2"), ("lower_share", "6")]
    # a line taken after all keeps out a later one with its summary: when all nine share
    # a molecule with the first line of the draw, the first and the sixth are taken
    made = applied(module, tmp_path, dict.fromkeys(range(81, 90), 2))
    after = {place(line): list(line.values())[-5:] for line in made}
    assert [after[("lower_share", str(rank))][0] for rank in range(1, 10)] == [
        "taken_with_shared_molecules",
        *["passed_over"] * 4,
        "taken_with_shared_molecules",
        *["passed_over"] * 3,
    ]
    assert after[("lower_share", "2")][2] == "summary+shares"
    assert len(of_taken(made)) == 13


def table(text: str, title: str) -> list[list[str]]:
    """The lines of the table of the specification that follows a line with ``title``."""
    lines = text.split(title, 1)[1].splitlines()
    start = next(index for index, line in enumerate(lines) if line.startswith("|---"))
    found = []
    for line in lines[start + 1 :]:
        if not line.startswith("|"):
            break
        found.append([cell.strip().replace(",", "") for cell in line.strip("|").split("|")])
    return found


def known(prefix: Path) -> tuple[list[list[int]], list[int]]:
    """For each pair of rules, from the tables of run 015: the introns that the first
    rule calls, those that lose the call, the molecules at an intron lost, at those and
    at the others, the genes called and those that lose their last call. Then the genes
    of the last kind with a molecule left at an informative intron."""
    introns, genes = read(f"{prefix}.introns.tsv"), read(f"{prefix}.genes.tsv")
    numbers, left = [], []
    for said in PAIRS:
        start, end = said.split(":")
        first = "supporting" if start == "as_now" else f"supporting_{start}"
        second = f"supporting_{end}"
        called = [
            row for row in introns if row["junction_informative"] != "no" and int(row[first]) >= 10
        ]
        losing = [row for row in called if int(row[second]) < 10]
        gone = [
            sum(int(row[first]) - int(row[second]) for row in rows) for rows in (called, losing)
        ]
        column = "called" if start == "as_now" else f"called_{start}"
        of_genes = [row["gene_id"] for row in genes if int(row[column])]
        last = {
            row["gene_id"] for row in genes if int(row[column]) and not int(row[f"called_{end}"])
        }
        numbers.append([len(called), len(losing), gone[0], gone[1], gone[0] - gone[1]])
        numbers[-1] += [len(of_genes), len(last)]
        with_some = {
            row["gene_id"]
            for row in introns
            if row["junction_informative"] != "no" and int(row[second]) and row["gene_id"] in last
        }
        left.append(len(with_some))
    return numbers, left


def test_what_the_specification_knows_beforehand():
    text = SPEC.read_text()
    for title, prefix, said in (
        ("### A. Part L", REPORTS / "015/long/aligned", "26, 18, 23, and 22 have an informative"),
        (
            "### B. Part S",
            REPORTS / "015/short/aligned.run013",
            "2, 0, 2, and 2 have an informative",
        ),
    ):
        numbers, left = known(prefix)
        lines = table(text.split(title, 1)[1], "| Pair of rules |")
        assert [line[0] for line in lines] == [
            "`{}` to `{}`".format(*pair.split(":")) for pair in PAIRS
        ]
        assert [list(map(int, line[1:])) for line in lines] == numbers
        assert ", ".join(map(str, left[:-1])) + f", and {left[-1]} have an informative" == said
        assert said in text
    # the genes that lose their last call from the caller as it is: 94 and 10
    assert known(REPORTS / "015/long/aligned")[0][0][5:] == [219, 94]
    assert known(REPORTS / "015/short/aligned.run013")[0][0][5:] == [134, 10]
    assert "are 94 of 219 on the long reads under the caller as it is, and 75 of 200" in text
    # the genes that lose their last call from two rules to a flank of five, by name
    said = {
        "long/aligned": "69 lose their last call from both `gapless_1` and the nominated "
        "condition, and 81 from one or the other. Of the 94 from the caller as it is, 13 are "
        "among neither",
        "short/aligned.run013": "4 lose it from both `gapless_1` and the nominated condition, 9 "
        "from one or the other, and 1 of the 10 from the caller as it is is among neither",
    }
    for name, (both, either, alone, sentence) in {
        "long/aligned": (69, 81, 13, said["long/aligned"]),
        "short/aligned.run013": (4, 9, 1, said["short/aligned.run013"]),
    }.items():
        genes = read(REPORTS / f"015/{name}.genes.tsv")
        last = {
            start: {
                row["gene_id"]
                for row in genes
                if int(row[column]) and not int(row["called_gapless_5"])
            }
            for start, column in (
                ("as_now", "called"),
                ("gapless_1", "called_gapless_1"),
                (NOMINATED, f"called_{NOMINATED}"),
            )
        }
        one, two = last["gapless_1"], last[NOMINATED]
        assert (len(one & two), len(one | two), len(last["as_now"] - one - two)) == (
            both,
            either,
            alone,
        )
        assert sentence in text
        # six of each on the long reads, and two and three on the pairs
        assert (len(one - two), len(two - one)) == ((6, 6) if name.startswith("long") else (2, 3))
    assert "with six in each that are not in the other" in text
    # what each group loses under each pair of rules, with every intron of it called
    introns = {
        tuple(row[name] for name in INTRON): row
        for row in read(REPORTS / "015/long/aligned.introns.tsv")
    }
    lost: dict[str, list[int]] = {}
    for line in read(FOLDER / "groups.tsv"):
        row = introns[tuple(line[name] for name in INTRON)]
        here = lost.setdefault(line["group"], [0, 0, 0, 0])
        for index, pair in enumerate(PAIRS):
            start, end = pair.split(":")
            first = "supporting" if start == "as_now" else f"supporting_{start}"
            assert row["junction_informative"] != "no" and int(row[first]) >= 10
            here[index] += int(row[first]) - int(row[f"supporting_{end}"])
    found = table(text, "| Group | `as_now` to `gapless_5` |")
    assert {line[0].strip("`"): list(map(int, line[1:])) for line in found} == lost
    assert lost["same_summary_of_2"] == [112, 0, 112, 112]
    assert "Every intron of every group is called under the first rule of each pair." in text
    # the lost molecules of the three pairs of run 016 are those of its tables
    for folder, name in (("long", "aligned"), ("short", "aligned.run013")):
        prefix = REPORTS / f"015/{folder}/{name}"
        lost = read(REPORTS / f"016/{folder}/{name}.lost.tsv")
        for said, numbers in zip(PAIRS[1:], known(prefix)[0][1:], strict=True):
            here = [line for line in lost if f"{line['from']}:{line['to']}" == said]
            assert [len(here), sum(int(line["lost"]) for line in here)] == numbers[:3:2]


def test_the_specification_names_what_exists_and_its_steps_are_those_of_the_scripts():
    text = SPEC.read_text()
    assert set(re.findall(r"\$S/(\w+\.\w+)", text)) == {
        "shared_adds_up.py",
        "groups.tsv",
        "provisional_draw.tsv",
    }
    assert set(re.findall(r"\$B/(\w+\.\w+)", text)) == {"shared_loss.py"}
    for path in re.findall(r"`(docs/dev/[^`\s]+)`", text):
        assert (REPO / path).exists() or path == "docs/dev/run-reports/017/", path
    assert f'PAIRS="{" ".join(PAIRS)}"' in text
    # every option of a command of the specification is an option of its script
    commands = re.findall(r"python \$[BS]/(\w+\.py)((?: [^\n]*\\\n)*[^\n]*)", text)
    assert [name for name, _rest in commands] == ["shared_loss.py", "shared_adds_up.py"] * 2
    for name, rest in commands:
        script = (SCRIPT if name == SCRIPT.name else CHECK).read_text()
        options = re.findall(r"(--[a-z-]+)", rest)
        assert options and all(f'"{option}"' in script for option in options), (name, options)
    # the folders and the checksums of the inputs are those of run specification 016
    before = (REPO / "docs/dev/run-specs/016-the-molecules-that-a-flank-takes-away.md").read_text()
    for line in text.splitlines():
        if line.startswith(("| `W15`", "| `ROWS`", "| `ROWS13`")):
            assert line in before, line[:20]
    assert "It writes ten tables" in text and "and the six of `short/shared.run013`" in text


def test_the_groups_are_those_of_run_016_by_rule(tmp_path):
    out = tmp_path / "groups.tsv"
    lost = REPORTS / "016/long/aligned.lost.tsv"
    done = run(FOLDER / "groups_of_run_016.py", "--lost", lost, "--out", out)
    assert done.returncode == 0, done.stderr
    assert out.read_text() == (FOLDER / "groups.tsv").read_text()
    groups: dict[str, list[tuple]] = {}
    for line in read(out):
        groups.setdefault(line["group"], []).append(tuple(line[name] for name in INTRON))
    assert {name: len(introns) for name, introns in groups.items()} == {
        "left_insertion_of_3_after_2": 21,
        "same_summary_of_14": 14,
        "same_summary_of_5": 5,
        "same_summary_of_2": 2,
    }
    cluster = groups["left_insertion_of_3_after_2"]
    # the two sets of 21 have the 14 in common and are 28 introns together
    assert set(groups["same_summary_of_14"]) <= set(cluster)
    assert not set(cluster) & set(groups["same_summary_of_5"] + groups["same_summary_of_2"])
    assert len({intron for introns in groups.values() for intron in introns}) == 28
    assert len({intron[0] for intron in cluster}) == 21 and {i[1] for i in cluster} == {
        "NC_004354.4"
    }
    assert (
        min(int(i[2]) for i in cluster) == 22143418 and max(int(i[3]) for i in cluster) == 22252014
    )
    five, two = groups["same_summary_of_5"], groups["same_summary_of_2"]
    assert {i[1] for i in five} == {"NC_004354.4"} and len({i[1:] for i in five}) == 5
    assert (min(int(i[2]) for i in five), max(int(i[3]) for i in five)) == (20182692, 20229139)
    assert {i[1:] for i in two} == {("NT_033777.3", "8246401", "8246454")}
    # every intron of a group is called under each rule to start from but as the
    # specification says: the table of run 016 has a line for it from gapless_1
    called = {
        tuple(line[name] for name in INTRON)
        for line in read(lost)
        if (line["from"], line["to"]) == ("gapless_1", "gapless_5")
    }
    assert all(intron in called for introns in groups.values() for intron in introns)
