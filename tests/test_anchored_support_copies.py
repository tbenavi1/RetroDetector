"""The table of copies of the controls on pairs: what a copy has beside a junction, by
the edits that the simulator keeps, and which transcript its sequence fits."""

import functools
import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
import test_anchored_support as controls
import test_anchored_support_shifted as shifted

from retrodetector.simulate import CopyEdit

FOLDER = controls.FOLDER
LENGTHS = controls.LENGTHS


def edit(operation: str, position: int, length: int = 1) -> CopyEdit:
    return CopyEdit(operation, position, 0, length, ".", ".")


def test_the_runs_beside_a_junction():
    """The last base before the junction is 100, and the first after it 101."""
    module = controls.load()

    def runs(*edits) -> tuple:
        return module.runs_beside(SimpleNamespace(copy_edits=edits), 100)

    assert module.WINDOW == 10
    assert runs() == (10, ".", 10, ".")
    assert runs(edit("substitution", 100), edit("substitution", 101)) == (10, ".", 10, ".")
    # inserted bases follow the base that they are drawn at
    assert runs(edit("insertion", 98)) == (2, "I1", 10, ".")
    assert runs(edit("insertion", 99, 3)) == (1, "I3", 10, ".")
    assert runs(edit("insertion", 100, 2)) == (0, "I2", 0, "I2")
    assert runs(edit("insertion", 101)) == (10, ".", 1, "I1")
    assert runs(edit("insertion", 103)) == (10, ".", 3, "I1")
    # a deletion is named by its first base
    assert runs(edit("deletion", 95, 3)) == (3, "D3", 10, ".")
    assert runs(edit("deletion", 99, 2)) == (0, "D2", 10, ".")
    assert runs(edit("deletion", 100, 1)) == (0, "D1", 10, ".")
    assert runs(edit("deletion", 100, 2)) == (0, "D2", 0, "D2")
    assert runs(edit("deletion", 101, 2)) == (10, ".", 0, "D2")
    assert runs(edit("deletion", 104)) == (10, ".", 3, "D1")
    # beyond ten bases nothing is seen, and the nearest on each side is the one named
    assert runs(edit("insertion", 89), edit("deletion", 112)) == (10, ".", 10, ".")
    assert runs(edit("insertion", 90), edit("deletion", 111)) == (10, ".", 10, ".")
    assert runs(edit("deletion", 91), edit("insertion", 110)) == (9, "D1", 10, ".")
    assert runs(edit("insertion", 91), edit("deletion", 110)) == (9, "I1", 9, "D1")
    found = runs(edit("deletion", 92), edit("insertion", 96, 2), edit("deletion", 103, 3))
    assert found == (4, "I2", 2, "D3")


def test_the_fewest_differences_without_a_gap():
    module = controls.load()
    copy = b"AAAAACCCCCGGGGGTTTTTACGTACGTAC"
    assert module.FLANK == 5 and module.REACH == 12
    # the ten bases of the copy around its fifteenth base, there and a few bases off
    assert module.differences(b"CCCCCGGGGG", copy, 10) == 0
    assert module.differences(b"CCCCCGGGGG", copy, 14) == 0
    assert module.differences(b"CCCCCGGGGG", copy, 22) == 0
    assert module.differences(b"CCCCAGGGGG", copy, 10) == 1
    # not found farther off than the reach: the best that is left is counted
    assert module.differences(b"CCCCCGGGGG", copy, 28) > 0
    # no stretch of the copy of that length within the reach
    assert module.differences(b"CCCCCGGGGG", b"CCCCCGGGG", 5) is None


@functools.cache
def rows_of(length: int) -> tuple[dict[str, str], ...]:
    text = (FOLDER / f"copies_{length}.tsv").read_text()
    lines = [line for line in text.splitlines() if not line.startswith("#")]
    header = lines[0].split("\t")
    return tuple(dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:])


def number(row: dict[str, str], name: str) -> int:
    return int(row[name])


def near(row: dict[str, str]) -> bool:
    """The copy has an inserted or deleted base of its own within five bases."""
    return min(number(row, "run_left"), number(row, "run_right")) < 5


def called(row: dict[str, str], rule: str) -> bool:
    return number(row, f"molecules_{rule}") >= 10


def own_of(length: int, copy=None) -> list[dict[str, str]]:
    return [
        row
        for row in rows_of(length)
        if row["annotation"] == "as_simulated" and (copy is None or copy(row["copy"]))
    ]


def forms_of(length: int, copy=None) -> list[dict[str, str]]:
    return [
        row
        for row in rows_of(length)
        if (row["annotation"], row["intron"] != "simulated") == ("with_shifted_forms", True)
        and (copy is None or copy(row["copy"]))
    ]


def diverged(copy: str) -> bool:
    return copy.startswith("diverged")


def test_the_tables_of_copies_go_with_the_tables_of_groups():
    module = controls.load()
    for length in LENGTHS:
        lines = (FOLDER / f"copies_{length}.tsv").read_text().splitlines()
        said = f"# made with shifted_forms_{length}.tsv, whose first lines say how, by "
        assert lines[0] == said + f"--copies copies_{length}.tsv"
        assert tuple(lines[1].split("\t")) == module.COPY_COLUMNS
        rows = rows_of(length)
        assert {row["annotation"] for row in rows} == {"as_simulated", "with_shifted_forms"}
        assert {row["seed"] for row in rows} == {str(seed) for seed in range(11, 21)}
        assert {row["copy"] for row in rows} == {"identical", *shifted.COPIES[1:4]}
        # an intron of a gene's own transcript is in both annotations, and a form in one
        own = [row for row in rows if row["intron"] == "simulated"]
        assert len(own) == 2 * len(own_of(length)) and len(forms_of(length)) == 1088 + 480
        # the calls of each group are those of the table of groups: an intron counts
        # there when it has ten molecules, and every intron here is informative
        for annotation in ("as_simulated", "with_shifted_forms"):
            for rule in module.COPY_RULES:
                found: dict[tuple, int] = {}
                for row in rows:
                    if row["annotation"] == annotation:
                        key = (row["intron"], row["copy"])
                        found[key] = found.get(key, 0) + called(row, rule)
                for (intron, copy), count in found.items():
                    where = {"annotation": annotation, "intron": intron, "copy": copy}
                    assert shifted.count(length, rule, **where) == count, (length, rule, intron)
                    molecules = sum(
                        number(row, f"molecules_{rule}")
                        for row in rows
                        if (row["annotation"], row["intron"], row["copy"])
                        == (annotation, intron, copy)
                    )
                    assert shifted.count(length, rule, "molecules", **where) == molecules
        # an identical copy has no edit, and its sequence is its transcript
        for row in rows:
            if row["copy"] == "identical":
                assert (row["run_left"], row["left_gap"]) == ("10", ".")
                assert (row["run_right"], row["right_gap"]) == ("10", ".")
                assert row["own_differences"] == "0"
            if row["intron"] == "simulated":
                assert row["fits"] == "own" and row["own_differences"] == row["form_differences"]
            else:
                expected = number(row, "form_differences") - number(row, "own_differences")
                assert row["fits"] == ("form" if expected < 0 else "own" if expected else "tie")
            assert (row["left_gap"] == ".") == (row["run_left"] == "10")
            assert (row["right_gap"] == ".") == (row["run_right"] == "10")


def test_why_a_diverged_copy_loses_a_call_and_what_is_left_at_the_forms():
    readme = controls.README.read_text()
    section = readme.split("## The copies, by what they have beside a junction")[1]
    held = "aligned_5_and_junction_held"
    expected = {
        (150, True): [14, 13, 10, 1, 302, 15],
        (150, False): [71, 71, 71, 71, 1815, 1803],
        (76, True): [14, 8, 8, 0, 152, 6],
        (76, False): [71, 66, 66, 66, 1435, 1420],
        (45, True): [14, 4, 4, 0, 89, 1],
        (45, False): [70, 42, 42, 42, 827, 821],
    }
    lost = []
    for (length, with_one), numbers in expected.items():
        rows = [
            row
            for row in own_of(length, diverged)
            if number(row, "spanning_pairs") >= 10 and near(row) == with_one
        ]
        found = [len(rows)] + [sum(called(row, rule) for row in rows) for rule in ("as_now", held)]
        found.append(sum(called(row, "gapless_5") for row in rows))
        found += [sum(number(row, f"molecules_{rule}") for row in rows) for rule in ("as_now",)]
        found.append(sum(number(row, "molecules_gapless_5") for row in rows))
        assert found == numbers, (length, with_one)
        cells = " | ".join(f"{value:,}" for value in numbers)
        assert f"| {length} | {'yes' if with_one else 'no'} | {cells} |" in section
        if with_one:
            lost.append(found[1] - found[3])
        else:
            # where the copy has none within five bases, no call is lost
            assert found[1] == found[3]
    assert lost == [12, 8, 4]
    assert "that `gapless_5` loses (12, 8, and 4) is at a junction where the copy itself" in section
    # those are all the right calls of diverged copies that the rule loses
    for length, count in zip(LENGTHS, lost, strict=True):
        where = shifted.eligible(diverged)
        now = shifted.count(length, "as_now", **where)
        assert now - shifted.count(length, "gapless_5", **where) == count
    shares = [
        round(100 * expected[(length, False)][5] / expected[(length, False)][4], 1)
        for length in LENGTHS
    ]
    assert shares == [99.3, 99.0, 99.3] and "(99.3%, 99.0%, and 99.3%)" in section
    assert "1,803 of 1,815, 1,420 of 1,435, and 821 of 827 molecules" in section
    for length in LENGTHS:
        every = own_of(length, diverged)
        assert (len(every), sum(near(row) for row in every)) == (85, 14)
    assert "14 of the 85 junctions of diverged copies have such a base within five" in section
    (kept,) = [row for row in own_of(150, diverged) if near(row) and called(row, "gapless_5")]
    assert (kept["run_right"], kept["right_gap"], kept["own_differences"]) == ("1", "I2", "3")
    assert kept["molecules_as_now"] == kept["molecules_gapless_5"] == "14"
    assert "with all 14 of its molecules: the copy has two inserted bases one base after" in section

    # the forms, by the ten bases around the junction
    fits = {}
    for length in LENGTHS:
        for name, copy in (("diverged", diverged), ("identical", lambda copy: copy == "identical")):
            for row in forms_of(length, copy):
                key = (length, name, row["fits"])
                here = fits.setdefault(key, [0, 0])
                here[0] += 1
                here[1] += called(row, "gapless_5")
    for length in LENGTHS:
        assert [fits[(length, "diverged", name)][0] for name in ("form", "tie", "own")] == [
            17,
            23,
            440,
        ]
        assert fits[(length, "identical", "tie")][0] == 2
        assert fits[(length, "identical", "own")] == [1086, 0]
        assert (length, "identical", "form") not in fits
    assert "the copy fits the form better at 17, ties at 23, and fits the gene's own" in section
    left = {150: [17, 1, 5, 3, 8], 76: [8, 1, 1, 2, 4], 45: [0, 0, 0, 0, 0]}
    for length, numbers in left.items():
        found = [fits[(length, "identical", "tie")][1]]
        found += [fits[(length, "diverged", name)][1] for name in ("form", "tie", "own")]
        assert [sum(found), *found] == numbers
        assert shifted.count(length, "gapless_5", **shifted.shifted()) == numbers[0]
        assert f"| {length} | " + " | ".join(map(str, numbers)) + " |" in section
    # the two forms of identical copies that tie do so without a difference, and one of
    # them is never called under the rule
    for length in LENGTHS:
        ties = [
            row for row in forms_of(length) if (row["copy"], row["fits"]) == ("identical", "tie")
        ]
        assert {row["form_differences"] for row in ties} == {"0"}
        assert {row["intron"] for row in ties} == {"end_plus_4", "start_minus_4"}
        (never,) = [row for row in ties if row["intron"] == "end_plus_4"]
        assert never["molecules_gapless_5"] == "0" and called(never, "as_now")
    # the calls at forms that the copy fits less well: what the copy has beside the junction
    for length, runs in ((150, [2, 4, 4, 6, 6, 6, 10, 10]), (76, [4, 4, 6, 6])):
        rows = [
            row
            for row in forms_of(length, diverged)
            if row["fits"] == "own" and called(row, "gapless_5")
        ]
        found = sorted(min(number(row, "run_left"), number(row, "run_right")) for row in rows)
        assert found == runs
        if length == 150:
            without = [row for row in rows if not near(row) and row["run_left"] == row["run_right"]]
            assert {row["form_differences"] for row in without} == {"3"} and len(without) == 2
    assert "**8 of the 16 calls at forms of diverged copies, and 4 of the 7, are at" in section
    assert "At the other two, which are two forms of one junction," in section
    assert len({(row["seed"], row["gene_id"]) for row in without}) == 1
    assert "### Where the calls of diverged copies are lost" in section
    assert "Why one alignment passed and another did not was not looked at." in section
    assert "tested now" not in section and "**Half" not in section
    # the three read lengths are the same copies: the junctions that lose the call
    # with shorter pairs are among those with pairs of 150 bases
    gone, at_forms = {}, {}
    for length in LENGTHS:
        gone[length] = {
            (row["seed"], row["gene_id"], row["intron_start"])
            for row in own_of(length, diverged)
            if number(row, "spanning_pairs") >= 10
            and called(row, "as_now")
            and not called(row, "gapless_5")
        }
        at_forms[length] = {
            (row["seed"], row["gene_id"], row["intron"])
            for row in forms_of(length)
            if called(row, "gapless_5")
        }
    assert [len(gone[length]) for length in LENGTHS] == [12, 8, 4]
    assert gone[76] <= gone[150] and gone[45] <= gone[150]
    assert "so these are 12 junctions and not 24" in section
    sources = [len({key[:2] for key in at_forms[length]}) for length in (150, 76)]
    assert sources == [9, 4] and at_forms[76] <= at_forms[150]
    assert "The 17 and 8 calls are at forms of 9 and 4 junctions, and all 8" in section
    # the junction where the ten bases and the pairs disagree
    for length, at_the_forms in ((150, ["31", "31"]), (76, ["20", "19"])):
        of_one = [
            row
            for row in rows_of(length)
            if (row["seed"], row["gene_id"], row["annotation"])
            == ("18", "gene012", "with_shifted_forms")
        ]
        beside = [row for row in of_one if row["intron"] in ("end_minus_1", "start_plus_1")]
        runs = ("run_left", "left_gap", "run_right", "right_gap")
        # the junction that the forms were made from has what they have beside it
        (itself,) = [
            row
            for row in of_one
            if row["intron"] == "simulated"
            and [row[name] for name in runs] == [beside[0][name] for name in runs]
        ]
        assert [itself[name] for name in runs] == ["10", ".", "4", "I1"]
        assert (itself["copy"], itself["own_differences"]) == ("diverged_90", "1")
        assert itself["molecules_gapless_5"] == "0"
        assert [row["form_differences"] for row in beside] == ["4", "4"]
        assert [row["molecules_gapless_5"] for row in beside] == at_the_forms
    assert "and 31 pass at each of the two forms with pairs of 150 bases, and 20 and 19" in section
    # the event of a line is one of those that hold the intron
    for length in LENGTHS:
        shared = [row for row in rows_of(length) if row["event"].startswith("two_copies")]
        assert {row["event"] for row in shared} == {"two_copies_ref"} and len(shared) == 218
    assert "and 218 lines of each table are of such a parent" in section
    assert "so a `tie` does not say that the copy has both sequences at one place" in section
    assert "At six of the eight, and at all four, the copy has six or fewer bases" in section
    for said in (
        "**This looks at ten bases.**",
        "What was inferred on 12 December and not tested is now counted.",
        "The tables above come out byte for byte as they were.",
        "Keeping them draws nothing",
        "is the share of no real genome",
    ):
        assert said in section, said


def test_the_two_tables_are_two_files(tmp_path):
    """The review agent, 12 December 2026: with one name for both, the table of copies
    was written and then written over, and a folder for it alone was not made."""
    module = controls.load()
    out = tmp_path / "tables/groups.tsv"
    module.prepare_outputs(str(out), None)
    assert out.parent.is_dir() and not out.exists()
    copies = tmp_path / "apart/of/copies.tsv"
    module.prepare_outputs(str(out), str(copies))
    assert copies.parent.is_dir() and not copies.exists()
    out.write_text("kept\n")
    link, hard = tmp_path / "link.tsv", tmp_path / "hard.tsv"
    link.symlink_to(out)
    hard.hardlink_to(out)
    for other in (out, tmp_path / "tables/../tables/groups.tsv", link, hard):
        with pytest.raises(SystemExit, match="are one file. Give two."):
            module.prepare_outputs(str(out), str(other))
        with pytest.raises(SystemExit, match="are one file. Give two."):
            module.prepare_outputs(str(other), str(out))
    # two names that are both new, on a file system that takes them for one file: the
    # other name is there as soon as the first is made (review agent, 12 December
    # 2026, with data.tsv and Data.tsv). Modelled here by a link that appears then.
    lower, upper = tmp_path / "new/data.tsv", tmp_path / "new/Data.tsv"

    def touch_both(path: Path) -> None:
        path.write_text("")
        other = lower if path == upper else upper
        other.hardlink_to(path)

    with pytest.raises(SystemExit, match="are one file. Give two."):
        module.prepare_outputs(str(lower), str(upper), touch=touch_both)
    # the name that was tried is taken away again, and on a file system that tells the
    # two apart both are accepted and nothing is left
    assert not upper.exists()
    lower.unlink()
    module.prepare_outputs(str(lower), str(upper))
    assert lower.parent.is_dir() and not lower.exists() and not upper.exists()
    # a table of copies that is there is not emptied or taken away by the look
    upper.write_text("copies\n")
    module.prepare_outputs(str(lower), str(upper))
    assert upper.read_text() == "copies\n"
    # and once the table of copies is written, the two names are looked at again
    lower.hardlink_to(upper)
    assert module.one_file(lower, upper) and not module.one_file(lower, out)
    source = controls.SCRIPT.read_text()
    written = source.index('out.write("\\t".join(str(line[name]) for name in COPY_COLUMNS)')
    again = source.index("if one_file(Path(options.out), Path(options.copies)):")
    opened = source.index('with open(options.out, "w") as out:')
    assert written < again < opened
    # the script stops there, before it looks for the aligners or maps anything
    arguments = ["--seeds", "11", "--read-lengths", "76", "--out", str(out)]
    done = subprocess.run(
        [sys.executable, str(controls.SCRIPT), *arguments, "--copies", str(hard)],
        capture_output=True,
        text=True,
        env={**os.environ, "PATH": ""},
    )
    assert done.returncode != 0 and "are one file. Give two." in done.stderr
    assert "needs" not in done.stderr and "read length" not in done.stderr
    assert out.read_text() == "kept\n"
