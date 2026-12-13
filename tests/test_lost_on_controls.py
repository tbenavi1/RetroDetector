"""``lost_on_controls.py``: the counter of run 016 on the controls of
``anchored_support.py``, where the origin of every read is known."""

import functools
import importlib.util
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

import pytest
import test_anchored_support as controls

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "docs/dev/benchmarks/lost_on_controls.py"
FOLDER = controls.FOLDER
LENGTHS = controls.LENGTHS
INTRON = ("gene_id", "contig", "intron_start", "intron_end")
NOMINATED = "aligned_5_and_boundary_aligned"
MAIN = ("gapless_1", "gapless_5")
PAIRS = (("gapless_1", "gapless_3"), MAIN, (NOMINATED, "gapless_5"))
SEEDS = tuple(map(str, range(11, 21)))


@functools.cache
def load():
    spec = importlib.util.spec_from_file_location(SCRIPT.stem, SCRIPT)
    module = importlib.util.module_from_spec(spec)
    sys.modules[SCRIPT.stem] = module
    spec.loader.exec_module(module)
    return module


@functools.cache
def rows_of(length: int) -> tuple[dict[str, str], ...]:
    return tuple(load().read_table(FOLDER / f"lost_{length}.tsv"))


def a_line(**values) -> dict[str, str]:
    line = {"read_length": "76", "annotation": "as_simulated", "from": "gapless_1"}
    line |= {"to": "gapless_5", "site": "simulated", "copy": "diverged_90", "copy_indel": "none"}
    line |= {"run_left": "10", "left_gap": ".", "run_right": "10", "right_gap": ".", "lost": "0"}
    line |= {"called_to": "yes", "top_side": ".", "top_ends_with": ".", "top_length": "."}
    line |= {"top_run": ".", "tied": "0", "share_class": "no_loss"}
    return line | {name: str(value) for name, value in values.items()}


def test_what_a_copy_has_beside_the_junction_and_what_became_of_a_call():
    module = load()
    runs = {"run_left": "10", "run_right": "10"}
    assert module.copy_indel(None) == "."
    assert module.copy_indel(runs) == "none"
    assert module.copy_indel(runs | {"run_left": "5"}) == "within_10"
    assert module.copy_indel(runs | {"run_right": "9"}) == "within_10"
    assert module.copy_indel(runs | {"run_right": "4"}) == "within_5"
    assert module.copy_indel(runs | {"run_left": "0", "run_right": "7"}) == "within_5"
    assert module.outcome_of(a_line(called_to="no", lost=12)) == "loses_the_call"
    assert module.outcome_of(a_line(lost=1)) == "keeps_it_with_a_loss"
    assert module.outcome_of(a_line()) == "keeps_it_without_a_loss"
    # the top break is the indel of the copy: the side, the kind and length, and the run
    top = {"top_side": "left", "top_ends_with": "D", "top_length": "2", "top_run": "3"}
    of_copy = {"run_left": "3", "left_gap": "D2", "copy_indel": "within_5"}
    assert module.top_is_copy_indel(a_line(**top, **of_copy))
    assert not module.top_is_copy_indel(a_line(**top, **of_copy | {"run_left": "4"}))
    assert not module.top_is_copy_indel(a_line(**top, **of_copy | {"left_gap": "D1"}))
    assert not module.top_is_copy_indel(a_line(**top, **of_copy | {"left_gap": "I2"}))
    assert not module.top_is_copy_indel(a_line(**top, run_right="3", right_gap="D2"))
    assert not module.top_is_copy_indel(a_line(**top | {"top_side": "junction"}, **of_copy))
    assert not module.top_is_copy_indel(a_line())
    # bases inserted between the two bases of the junction: no run on either side, and
    # the same insertion on both (review agent, 13 December 2026)
    between = {"top_side": "junction", "top_ends_with": "I", "top_length": "1", "top_run": "0"}
    inserted = {"run_left": "0", "left_gap": "I1", "run_right": "0", "right_gap": "I1"}
    assert module.top_is_copy_indel(a_line(**between, **inserted))
    assert not module.top_is_copy_indel(a_line(**between | {"top_length": "2"}, **inserted))
    assert not module.top_is_copy_indel(a_line(**between, **inserted | {"right_gap": "I2"}))
    assert not module.top_is_copy_indel(a_line(**between, **inserted | {"run_right": "1"}))
    assert not module.top_is_copy_indel(a_line(**between, **inserted, site="start_minus_1"))
    assert not module.top_is_copy_indel(a_line(**between))
    # and it is counted: ten molecules lost at such a junction are one site that matches
    line = a_line(**between, **inserted, called_to="no", lost=10, share_class="90_or_more", tied=1)
    (made,) = module.summarize([line | {"from": NOMINATED, "copy_indel": "within_5"}])
    assert (made["introns"], made["lost"], made["top_is_copy_indel"]) == (1, 10, 1)


def test_the_lines_are_added_up_over_the_seeds():
    module = load()
    top = {"top_side": "left", "top_ends_with": "D", "top_length": "2", "top_run": "3"}
    of_copy = {"run_left": "3", "left_gap": "D2", "copy_indel": "within_5"}
    lines = [
        # two introns of copies with the indel lose the call, one with a tie
        a_line(called_to="no", lost=12, share_class="90_or_more", tied=1, **top, **of_copy),
        a_line(called_to="no", lost=20, share_class="50_to_90", tied=2, **top, **of_copy),
        # one molecule lost is counted apart, whatever its class says
        a_line(lost=1, share_class="90_or_more", tied=3, top_side="junction"),
        a_line(lost=4, share_class="under_50", tied=1, top_side="right"),
        a_line(),
        a_line(),
        # a form, of the same copy, and an intron that no retrocopy holds
        a_line(site="start_minus_4", annotation="with_shifted_forms", called_to="no", lost=30)
        | {"share_class": "90_or_more", "tied": "1"},
        a_line(copy="parent_deletion", copy_indel="."),
    ]
    made = module.summarize(lines)
    assert [tuple(line.values())[4:] for line in made] == [
        ("source", "diverged_90", "none", "keeps_it_with_a_loss", 2, 5, 1, 0, 0, 1, 0, 0),
        ("source", "diverged_90", "none", "keeps_it_without_a_loss", 2, 0, 0, 0, 0, 0, 0, 0),
        ("source", "diverged_90", "within_5", "loses_the_call", 2, 32, 0, 1, 1, 0, 1, 2),
        ("source", "parent_deletion", ".", "keeps_it_without_a_loss", 1, 0, 0, 0, 0, 0, 0, "."),
        ("form", "diverged_90", "none", "loses_the_call", 1, 30, 0, 1, 0, 0, 0, 0),
    ]
    assert tuple(made[0]) == module.SUMMARY_COLUMNS
    assert [line["annotation"] for line in made] == ["as_simulated"] * 4 + ["with_shifted_forms"]


def test_the_tables_are_those_of_the_counter_and_of_the_copies():
    module = load()
    aligned = controls.load().script("aligned_at_junction")
    for length in LENGTHS:
        rows = rows_of(length)
        assert tuple(rows[0]) == (*module.KEYS, *module.ADDED, *aligned.LOST_COLUMNS)
        keys = [tuple(row[name] for name in (*module.KEYS, "from", "to", *INTRON)) for row in rows]
        assert len(set(keys)) == len(keys)
        assert {(row["annotation"], row["seed"]) for row in rows} == {
            (annotation, seed) for annotation in module.ANNOTATIONS for seed in SEEDS
        }
        assert {(row["from"], row["to"]) for row in rows} == set(PAIRS)
        for row in rows:
            first, second, lost = (
                int(row[name]) for name in ("supporting_from", "supporting_to", "lost")
            )
            assert first >= 10 and lost == first - second and row["called_from"] == "yes"
            assert row["called_to"] == ("yes" if second >= 10 else "no")
            assert row["share_class"] == aligned.share_class(int(row["with_top"]), lost)
            assert (row["site"] == "simulated") == (row["annotation"] == "as_simulated") or (
                row["annotation"] == "with_shifted_forms"
            )
            if row["site"] == "simulated":
                assert (row["source_start"], row["source_end"]) == tuple(row[n] for n in INTRON[2:])
        # every line is of an intron that an event holds with ten spanning pairs, or of a
        # form made from one, at an informative junction: no rule to start from calls another
        assert {row["spanned"] for row in rows} == {"ten"}
        assert {row["junction_informative"] for row in rows} == {"yes"}
        assert not {row["copy"] for row in rows} & {"none", "other_intron"}
        # the table of copies of anchored_support.py: the same copy beside the junction,
        # and the same molecules under the nominated condition and under gapless_5
        copies = {
            tuple(row[name] for name in (*module.KEYS, *INTRON[:1], *INTRON[2:])): row
            for row in module.read_table(FOLDER / f"copies_{length}.tsv")
        }
        nominated = [row for row in rows if row["from"] == NOMINATED]
        seen = set()
        for row in nominated:
            key = tuple(row[name] for name in (*module.KEYS, *INTRON[:1], *INTRON[2:]))
            if row["copy"] == "parent_deletion":
                assert key not in copies and row["copy_indel"] == "."
                continue
            of_copy = copies[key]
            seen.add(key)
            assert (of_copy["intron"], of_copy["copy"]) == (row["site"], row["copy"])
            assert all(of_copy[name] == row[name] for name in module.OF_COPY)
            assert of_copy[f"molecules_{NOMINATED}"] == row["supporting_from"]
            assert of_copy["molecules_gapless_5"] == row["supporting_to"]
            nearest = min(int(row["run_left"]), int(row["run_right"]))
            assert row["copy_indel"] == (
                "within_5" if nearest < 5 else "within_10" if nearest < 10 else "none"
            )
        # and no intron of a retrocopy with ten molecules under the condition is left out
        assert seen == {
            key for key, row in copies.items() if int(row[f"molecules_{NOMINATED}"]) >= 10
        }
    # the forms of identical copies that the nominated condition calls, as published before
    forms = [
        sum(
            row["from"] == NOMINATED and row["site"] != "simulated" and row["copy"] == "identical"
            for row in rows_of(length)
        )
        for length in LENGTHS
    ]
    assert forms == [540, 527, 307]


def test_the_summary_is_that_of_the_three_tables(tmp_path):
    module = load()
    out = tmp_path / "summary.tsv"
    tables = [FOLDER / f"lost_{length}.tsv" for length in LENGTHS]
    done = subprocess.run(
        [sys.executable, str(SCRIPT), "--summarize", *map(str, tables), "--out", str(out)],
        capture_output=True,
        text=True,
    )
    assert done.returncode == 0, done.stderr
    assert out.read_text() == (FOLDER / "lost_summary.tsv").read_text()
    summary = module.read_table(out)
    assert sum(int(line["introns"]) for line in summary) == sum(map(len, map(rows_of, LENGTHS)))
    # the read lengths from the longest down, in whatever order the tables are given
    lines = [row for length in reversed(LENGTHS) for row in rows_of(length)]
    assert list(dict.fromkeys(line["read_length"] for line in module.summarize(lines))) == [
        "150",
        "76",
        "45",
    ]
    for arguments in ((), ("--seeds", "11", "--summarize", str(tables[0]))):
        done = subprocess.run(
            [sys.executable, str(SCRIPT), *arguments, "--out", str(out)],
            capture_output=True,
            text=True,
        )
        assert done.returncode != 0 and "give --seeds to count samples, or" in done.stderr


def kind_of(row: dict[str, str]) -> str:
    if row["site"] != "simulated":
        return "form"
    return "source_with_indel" if row["copy_indel"] == "within_5" else "source_without"


def counted(pair: tuple[str, str], kind: str) -> dict[str, list[int]]:
    """For a pair of rules and a kind of site, at the three read lengths: the introns
    that the first rule calls, and what became of them. A source is counted with the
    annotation as simulated, and a form with the shifted forms."""
    found: dict[str, list[int]] = {}
    annotation = "with_shifted_forms" if kind == "form" else "as_simulated"
    for length in LENGTHS:
        rows = [
            row
            for row in rows_of(length)
            if (row["from"], row["to"], row["annotation"]) == (*pair, annotation)
            and kind_of(row) == kind
        ]
        losing = [row for row in rows if row["called_to"] == "no"]
        keeping = [row for row in rows if row["called_to"] == "yes" and int(row["lost"])]
        here = Counter(called=len(rows), lose=len(losing), keep_with_loss=len(keeping))
        here["keep_without_loss"] = len(rows) - len(losing) - len(keeping)
        for name, some in (("lose", losing), ("keep", keeping)):
            here[f"{name}_one"] = sum(int(row["lost"]) == 1 for row in some)
            more = [row for row in some if int(row["lost"]) > 1]
            for share in ("90_or_more", "50_to_90", "under_50"):
                here[f"{name}_{share}"] = sum(row["share_class"] == share for row in more)
            here[f"{name}_tied"] = sum(int(row["tied"]) > 1 for row in more)
        here["lost_where_the_call_is_lost"] = sum(int(row["lost"]) for row in losing)
        here["least_lost"] = min((int(row["lost"]) for row in losing), default=0)
        here["top_is_copy_indel"] = sum(load().top_is_copy_indel(row) for row in losing)
        here["top_like_copy_indel"] = sum(
            row["top_side"] in ("left", "right")
            and row[f"{row['top_side']}_gap"][:1] == row["top_ends_with"]
            for row in losing
        )
        if kind == "form":
            inserted = ("end_plus", "start_minus")
            here["top_is_the_shift"] = sum(
                row["top_length"] == row["site"].rsplit("_", 1)[1]
                and row["top_ends_with"] == ("I" if row["site"].startswith(inserted) else "D")
                for row in losing
            )
        for name, value in here.items():
            found.setdefault(name, []).append(value)
    return found


def test_what_the_text_says_of_the_three_tables():
    text = controls.README.read_text().split("## The molecules that a flank takes away")[1]
    with_indel, without, forms = (
        counted(MAIN, kind) for kind in ("source_with_indel", "source_without", "form")
    )
    # a junction of a copy with an indel of its own within five bases
    assert with_indel["called"] == [10, 8, 4] and with_indel["lose"] == [9, 8, 4]
    assert with_indel["lose_90_or_more"] == [9, 8, 4] and with_indel["lose_one"] == [0, 0, 0]
    assert with_indel["keep_with_loss"] == [0, 0, 0] and with_indel["least_lost"] == [15, 12, 14]
    assert with_indel["top_is_copy_indel"] == [6, 5, 3]
    assert with_indel["top_like_copy_indel"] == [9, 8, 4] and with_indel["lose_tied"] == [1, 0, 0]
    # every other junction that an event holds
    assert without["called"] == [325, 304, 235] and without["lose"] == [1, 1, 1]
    assert without["lose_one"] == [1, 1, 1] and without["keep_with_loss"] == [33, 28, 21]
    assert without["keep_one"] == [31, 26, 20] and without["keep_50_to_90"] == [2, 2, 1]
    assert without["keep_tied"] == [2, 2, 1] and without["keep_90_or_more"] == [0, 0, 0]
    assert without["keep_without_loss"] == [291, 275, 213]
    # the shifted forms
    assert forms["called"] == [331, 272, 123] and forms["lose"] == [314, 264, 123]
    assert forms["lose_90_or_more"] == [313, 264, 123] and forms["lose_50_to_90"] == [1, 0, 0]
    assert forms["lose_one"] == [0, 0, 0] and forms["least_lost"] == [10, 10, 10]
    assert forms["keep_with_loss"] == [1, 0, 0] and forms["keep_without_loss"] == [16, 8, 0]
    assert forms["lose_tied"] == [9, 5, 0] and forms["top_is_the_shift"] == [286, 253, 123]
    assert forms["lost_where_the_call_is_lost"] == [7097, 5090, 2122]
    for line in (
        "| A copy with an indel of its own within five bases | 10, 8, 4 | 9, 8, 4 | 9, 8, 4 "
        "| 0 | 0 | 1, 0, 0 |",
        "| Every other junction that an event holds | 325, 304, 235 | 1, 1, 1 | 0 | 1, 1, 1 "
        "| 33, 28, 21 | 291, 275, 213 |",
        "| A shifted form | 331, 272, 123 | 314, 264, 123 | 313, 264, 123 | 0 | 1, 0, 0 "
        "| 16, 8, 0 |",
        "in side, type, length, and run at 6 of 9, 5 of 8, and 3 of 4 of these lost calls",
        "matched the expected type and length of the shift at 286 of 314, 253 of 264, and 123 of",
        "1, 0, and 0 of those junctions and 9, 5, and 0 of those forms have a tie",
        "are 8, 8, and 4 junctions beside 304, 259, and 123 forms",
        "The lost forms are forms of 91, 80, and 50 distinct junctions.",
        "The 9, 8, and 4 are nine distinct junctions over the three read lengths",
        "all 13, 10, and 2 of those keep the call",
        "fall from 239 to 232 when the forms are added, and those of a copy with an indel within "
        "five bases from four to two",
        "the two breaks are each on all 15 of the molecules that it loses, which is the one tie",
        "31, 26, and 20 lose one molecule",
        "The other 2, 2, and 1 lose two molecules, with two top breaks that tie",
        "9 of 10, 8 of 8, and 4 of 4",
    ):
        assert line in text, line
    main = [
        row for length in LENGTHS for row in rows_of(length) if (row["from"], row["to"]) == MAIN
    ]
    sources = [row for row in main if row["annotation"] == "as_simulated"]
    # where the top break is not exactly the indel of the copy, it is one base off
    for row in sources:
        if kind_of(row) == "source_with_indel" and row["called_to"] == "no":
            side = row["top_side"]
            gap, run = row[f"{side}_gap"], int(row[f"run_{side}"])
            off = abs(run - int(row["top_run"])) + abs(int(gap[1:]) - int(row["top_length"]))
            assert gap[0] == row["top_ends_with"] and off == (
                0 if load().top_is_copy_indel(row) else 1
            )
    # the one that keeps every molecule, and the identical copy that loses one of ten
    (kept,) = [
        row for row in sources if kind_of(row) == "source_with_indel" and row["called_to"] == "yes"
    ]
    assert (kept["read_length"], kept["run_right"], kept["right_gap"], kept["lost"]) == (
        "150",
        "1",
        "I2",
        "0",
    )
    once = [
        (row["copy"], row["supporting_from"], row["supporting_to"])
        for row in sources
        if kind_of(row) == "source_without" and row["called_to"] == "no"
    ]
    assert once == [("identical", "10", "9")] * 3
    # the forms that keep the call without a loss, by the copy that they are forms of
    kept_forms = Counter(
        (row["read_length"], row["copy"] == "identical")
        for row in main
        if row["site"] != "simulated" and row["called_to"] == "yes" and row["lost"] == "0"
    )
    assert kept_forms == {("150", False): 16, ("76", False): 7, ("76", True): 1}
    # with a flank of three, the junctions that lose the call have the indel within three
    for length in LENGTHS:
        for row in rows_of(length):
            if (row["from"], row["to"], row["annotation"]) != (*PAIRS[0], "as_simulated"):
                continue
            if row["site"] == "simulated" and row["called_to"] == "no":
                assert min(int(row["run_left"]), int(row["run_right"])) < 3
    for line in (
        "all but 2, 1, and 1 of the lost calls",
        "beside 313, 264, and 123 forms that no copy has",
        "are all forms of diverged copies, and so are 7 of the 8 with pairs of 76 bases",
        "an identical copy that goes from ten molecules to nine",
        "(15, 12, and 14 at the least)",
    ):
        assert line in text, line
    # the ties, the distinct junctions, the copies with a nearest run of 5 to 9, and what
    # the forms take from the junctions with pairs of 45 bases before any flank
    # a lost call with one top break, on 90% or more of two or more lost molecules
    untied = [
        [
            sum(
                row["read_length"] == str(length)
                and row["called_to"] == "no"
                and int(row["lost"]) > 1
                and (row["share_class"], row["tied"]) == ("90_or_more", "1")
                for row in some
            )
            for length in LENGTHS
        ]
        for some in (
            [row for row in sources if kind_of(row) == "source_with_indel"],
            [row for row in main if row["site"] != "simulated"],
        )
    ]
    assert untied == [[8, 8, 4], [304, 259, 123]]

    def source(row: dict[str, str]) -> tuple:
        names = ("seed", "gene_id", "contig", "source_start", "source_end")
        return tuple(row[name] for name in names)

    lost_forms = [row for row in main if row["site"] != "simulated" and row["called_to"] == "no"]
    assert [
        len({source(row) for row in lost_forms if row["read_length"] == str(length)})
        for length in LENGTHS
    ] == [91, 80, 50]
    with_indel_lost = [
        row for row in sources if kind_of(row) == "source_with_indel" and row["called_to"] == "no"
    ]
    assert len(with_indel_lost) == 21 and len({source(row) for row in with_indel_lost}) == 9
    nearer = [
        row for row in sources if row["site"] == "simulated" and row["copy_indel"] == "within_10"
    ]
    assert Counter(row["read_length"] for row in nearer) == {"150": 13, "76": 10, "45": 2}
    assert {row["called_to"] for row in nearer} == {"yes"}
    assert sorted((row["read_length"], row["lost"]) for row in nearer if row["lost"] != "0") == [
        ("150", "1"),
        ("45", "1"),
    ]
    at_45 = Counter(
        (row["annotation"], row["copy_indel"] == "within_5")
        for row in main
        if row["read_length"] == "45" and row["site"] == "simulated"
    )
    assert at_45[("as_simulated", True)] + at_45[("as_simulated", False)] == 239
    assert at_45[("with_shifted_forms", True)] + at_45[("with_shifted_forms", False)] == 232
    assert (at_45[("as_simulated", True)], at_45[("with_shifted_forms", True)]) == (4, 2)
    # two forms of one junction match the shift and a recorded indel of the copy at once.
    # The junction itself has both breaks on all 15 of the molecules that it loses
    both = [
        row
        for row in lost_forms
        if row["read_length"] == "150"
        and load().top_is_copy_indel(row)
        and row["top_length"] == row["site"].rsplit("_", 1)[1]
    ]
    # each has one break, the insertion or the deletion of two bases that its shift is
    assert sorted(
        (row["site"], row["top_ends_with"] + row["top_length"], row["breaks"], row["tied"])
        for row in both
    ) == [("end_plus_2", "I2", "1", "1"), ("start_plus_2", "D2", "1", "1")]
    assert sorted((row["lost"], row["with_top"]) for row in both) == [("13", "13"), ("15", "15")]
    assert len({source(row) for row in both}) == 1
    (tied,) = [row for row in with_indel_lost if int(row["tied"]) > 1]
    assert source(tied) == source(both[0]) and tied["read_length"] == "150"
    assert (tied["left_gap"], tied["right_gap"]) == ("D2", "I2")
    assert (tied["lost"], tied["with_top"], tied["tied"], tied["breaks"]) == ("15", "15", "2", "2")
    # the molecules that the two or three lose
    several = [
        int(row["lost"])
        for length in LENGTHS
        for row in rows_of(length)
        if (row["from"], row["to"], row["annotation"]) == (*MAIN, "as_simulated")
        and kind_of(row) == "source_without"
        and int(row["lost"]) > 1
    ]
    assert set(several) == {2} and len(several) == 5
    # the other two pairs of rules
    flank_3 = counted(PAIRS[0], "source_with_indel"), counted(PAIRS[0], "form")
    assert flank_3[0]["lose"] == [3, 2, 1] and flank_3[1]["lose"] == [280, 239, 115]
    assert flank_3[1]["called"] == [331, 272, 123] and flank_3[1]["lose_90_or_more"] == [
        279,
        239,
        115,
    ]
    assert counted(PAIRS[0], "source_without")["lose"] == [0, 0, 0]
    from_nominated = [
        counted(PAIRS[2], kind) for kind in ("source_with_indel", "source_without", "form")
    ]
    assert from_nominated[0]["called"] == [11, 8, 4] and from_nominated[0]["lose"] == [10, 8, 4]
    assert from_nominated[1]["lose"] == [1, 2, 1] == from_nominated[1]["lose_one"]
    assert from_nominated[2]["called"] == [826, 710, 326]
    assert from_nominated[2]["lose"] == [809, 702, 326]
    assert from_nominated[2]["lose_90_or_more"] == [805, 700, 326]
    assert from_nominated[2]["lose_50_to_90"] == [4, 2, 0]
    for line in (
        "3, 2, and 1 of the junctions of copies with an indel of their own",
        "280 of 331, 239 of 272, and 115 of 123",
        "10 of 11, 8 of 8, and 4 of 4",
        "809 of 826, 702 of 710, and 326 of 326",
        "805, 700, and 326",
    ):
        assert line in text, line
    # a source is the same line in both annotations with pairs of 150 bases, and not at
    # the two shorter lengths, where the forms take molecules from it
    same = []
    for length in LENGTHS:
        sources = Counter(
            (row["annotation"], tuple(v for name, v in row.items() if name != "annotation"))
            for row in rows_of(length)
            if row["site"] == "simulated"
        )
        first, second = (
            {key for (annotation, key) in sources if annotation == name}
            for name in load().ANNOTATIONS
        )
        same.append(first == second)
    assert same == [True, False, False]


def test_one_sample_comes_out_as_published():
    module = load()
    base = controls.load()
    if base.stage.missing_tools():
        pytest.skip("needs bwa and samtools")
    lines: list[dict] = []
    with tempfile.TemporaryDirectory() as folder:
        mapped = base.stage.map_reads(
            Path(folder) / "sample",
            11,
            alternates=base.stage.SHIFTED,
            short_read_length=76,
            diverged_copies=base.DIVERGED,
            diverged_indels=base.INDEL_SHARE,
        )

        def inspect(found) -> None:
            found.base = base
            module.collect(found, lines)

        base.measure(mapped, module.FLANKS, apart=True, inspect=inspect)
    made = [
        {"read_length": "76", "seed": "11", "annotation": "with_shifted_forms"}
        | {name: str(value) for name, value in line.items()}
        for line in lines
    ]
    wanted = [
        row
        for row in rows_of(76)
        if (row["seed"], row["annotation"]) == ("11", "with_shifted_forms")
    ]
    assert made == wanted and len(made) > 150
