"""``lost_on_long_controls.py``: the counter of run 016 on the long-read controls of
``direct_support.py``."""

import functools
import importlib.util
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "docs/dev/benchmarks/lost_on_long_controls.py"
FOLDER = REPO / "docs/dev/benchmarks/direct_support"
SCENARIOS = ("exact_copies", "exact_copies_noisy_reads", "diverged_copies")
SEEDS = tuple(map(str, range(11, 16)))
INTRON = ("gene_id", "contig", "intron_start", "intron_end")
NOMINATED = "aligned_5_and_boundary_aligned"
MAIN = ("gapless_1", "gapless_5")
PAIRS = (("gapless_1", "gapless_3"), MAIN, (NOMINATED, "gapless_5"))


@functools.cache
def load():
    spec = importlib.util.spec_from_file_location(SCRIPT.stem, SCRIPT)
    module = importlib.util.module_from_spec(spec)
    sys.modules[SCRIPT.stem] = module
    spec.loader.exec_module(module)
    return module


@functools.cache
def pairs_of():
    return load().script("lost_on_controls")


@functools.cache
def rows_of(scenario: str) -> tuple[dict[str, str], ...]:
    return tuple(pairs_of().read_table(FOLDER / f"lost_{scenario}.tsv"))


def test_the_tables_are_those_of_the_counter_and_of_the_published_calls():
    module = load()
    aligned = module.script("direct_support").aligned_at_junction()
    for scenario in SCENARIOS:
        rows = rows_of(scenario)
        head = (FOLDER / f"lost_{scenario}.tsv").read_text().splitlines()[0]
        assert head.endswith(f"--seeds 11 12 13 14 15 --scenarios {scenario}")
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
            assert (row["site"] == "annotated") or row["annotation"] == "with_other_forms"
            if row["site"] == "annotated":
                assert (row["source_start"], row["source_end"]) == tuple(row[n] for n in INTRON[2:])
            if row["copy_indel"] != ".":
                nearest = min(int(row["run_left"]), int(row["run_right"]))
                assert row["copy_indel"] == (
                    "within_5" if nearest < 5 else "within_10" if nearest < 10 else "none"
                )
            else:
                assert row["copy"] == "control_intron_deletion"
        # every line is of a junction that a copy holds with ten of its reads, or of a
        # form of one, at an informative junction
        assert {row["spanned"] for row in rows} == {"ten"}
        assert {row["junction_informative"] for row in rows} == {"yes"}
        assert not any("no_copy" in row["copy"] for row in rows)
        # a junction of the annotation has the same line in both annotations
        sources = [
            {
                tuple(v for name, v in row.items() if name != "annotation")
                for row in rows
                if row["site"] == "annotated" and row["annotation"] == annotation
            }
            for annotation in module.ANNOTATIONS
        ]
        assert sources[0] == sources[1] and sources[0]
    # the calls under the nominated condition and under gapless_5 are those that
    # direct_support.py published, by scenario, seed, form, and copies
    wanted_first, wanted_second = Counter(), Counter()
    for row in pairs_of().read_table(FOLDER / "introns.tsv"):
        if row["seed"] != "total":
            key = (row["scenario"], row["seed"], row["form"], row["copies"])
            wanted_first[key] += int(row["called_boundary_aligned"])
            wanted_second[key] += int(row["called_gapless"])
    first, second = Counter(), Counter()
    for scenario in SCENARIOS:
        for row in rows_of(scenario):
            if (row["annotation"], row["from"]) == ("with_other_forms", NOMINATED):
                key = (row["scenario"], row["seed"], row["site"], row["copy"])
                first[key] += 1
                second[key] += row["called_to"] == "yes"
    assert +first == +wanted_first and sum(first.values()) == 742
    assert +second == +wanted_second and sum(second.values()) == 443


def test_the_summary_is_that_of_the_three_tables(tmp_path):
    out = tmp_path / "summary.tsv"
    tables = [str(FOLDER / f"lost_{scenario}.tsv") for scenario in SCENARIOS]
    done = subprocess.run(
        [sys.executable, str(SCRIPT), "--summarize", *tables, "--out", str(out)],
        capture_output=True,
        text=True,
    )
    assert done.returncode == 0, done.stderr
    assert out.read_text() == (FOLDER / "lost_summary.tsv").read_text()
    summary = pairs_of().read_table(out)
    assert tuple(summary[0])[0] == "scenario"
    assert list(dict.fromkeys(line["scenario"] for line in summary)) == list(SCENARIOS)
    assert sum(int(line["introns"]) for line in summary) == sum(map(len, map(rows_of, SCENARIOS)))
    done = subprocess.run([sys.executable, str(SCRIPT), "--out", str(out)], capture_output=True)
    assert done.returncode != 0 and b"give --seeds to count samples, or" in done.stderr


def kind_of(row: dict[str, str]) -> str:
    if row["site"] != "annotated":
        return "form"
    return "source_with_indel" if row["copy_indel"] == "within_5" else "source_without"


def counted(pair: tuple[str, str], kind: str) -> dict[str, list[int]]:
    """For a pair of rules and a kind of site, in the three scenarios: the introns that
    the first rule calls, and what became of them. A junction of the annotation is
    counted with the annotation as simulated, and a form with the other forms."""
    found: dict[str, list[int]] = {}
    annotation = "with_other_forms" if kind == "form" else "as_simulated"
    for scenario in SCENARIOS:
        rows = [
            row
            for row in rows_of(scenario)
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
        here["supporting_from"] = sum(int(row["supporting_from"]) for row in rows)
        here["lost"] = sum(int(row["lost"]) for row in rows)
        here["least_lost"] = min((int(row["lost"]) for row in losing), default=0)
        here["top_is_copy_indel"] = sum(
            pairs_of().top_is_copy_indel(row, "annotated") for row in losing
        )
        if kind == "form":
            here["top_is_the_shift"] = sum(
                row["top_length"] == row["site"].rsplit("_", 1)[1]
                and row["top_ends_with"] == ("I" if row["site"].startswith("start_minus") else "D")
                for row in losing
            )
            here["sources"] = len(
                {(row["seed"], row["gene_id"], row["source_start"]) for row in losing}
            )
        for name, value in here.items():
            found.setdefault(name, []).append(value)
    return found


def test_what_the_text_says_of_the_three_tables():
    text = (FOLDER / "README.md").read_text().split("## The molecules that a flank takes away")[1]
    with_indel, without, forms = (
        counted(MAIN, kind) for kind in ("source_with_indel", "source_without", "form")
    )
    # only the scenario with diverged copies has a copy with an indel of its own
    assert with_indel["called"] == [0, 0, 5] and with_indel["lose"] == [0, 0, 5]
    assert with_indel["lose_90_or_more"] == [0, 0, 5] and with_indel["top_is_copy_indel"][2] == 4
    assert with_indel["least_lost"][2] == 22
    assert without["called"] == [138, 133, 171] and without["lose"] == [0, 2, 0]
    assert without["keep_with_loss"] == [31, 126, 37] and without["keep_one"] == [28, 18, 33]
    assert without["keep_90_or_more"] == [1, 3, 1] and without["keep_50_to_90"] == [2, 40, 3]
    assert without["keep_under_50"] == [0, 65, 0] and without["keep_without_loss"] == [107, 5, 134]
    assert without["supporting_from"] == [3641, 3529, 4637] and without["lost"] == [34, 497, 41]
    assert without["lose_50_to_90"] == [0, 1, 0] and without["lose_under_50"] == [0, 1, 0]
    assert forms["called"] == [35, 31, 51] and forms["lose"] == [34, 30, 50]
    assert forms["lose_90_or_more"] == [34, 6, 50] and forms["lose_50_to_90"] == [0, 24, 0]
    assert forms["keep_with_loss"] == [0, 1, 0] and forms["keep_without_loss"] == [1, 0, 1]
    assert forms["least_lost"] == [11, 12, 11] and forms["top_is_the_shift"] == [34, 30, 48]
    assert forms["sources"] == [24, 22, 35] and forms["lose_one"] == [0, 0, 0]
    # five junctions on four copies, by seed, gene, and the identity asked for
    indel = [
        row
        for row in rows_of("diverged_copies")
        if (row["from"], row["to"], row["annotation"]) == (*MAIN, "as_simulated")
        and row["copy_indel"] == "within_5"
    ]
    assert len(indel) == 5 and {row["called_to"] for row in indel} == {"no"}
    assert len({(row["seed"], row["gene_id"], row["copy"]) for row in indel}) == 4
    # the control apart from the retrocopies, at source junctions and at forms
    apart = []
    for scenario in SCENARIOS:
        here = Counter()
        for row in rows_of(scenario):
            form = row["site"] != "annotated"
            wanted = "with_other_forms" if form else "as_simulated"
            if (row["from"], row["to"], row["annotation"]) == (*MAIN, wanted):
                key = (form, row["copy"] == "control_intron_deletion")
                here[(*key, "called")] += 1
                here[(*key, "lost")] += row["called_to"] == "no"
        apart.append(
            " | ".join(
                f"{here[(*key, 'lost')]} of {here[(*key, 'called')]}"
                for key in ((False, False), (False, True), (True, False), (True, True))
            )
        )
    assert apart == [
        "0 of 135 | 0 of 3 | 29 of 30 | 5 of 5",
        "1 of 130 | 1 of 3 | 28 of 29 | 2 of 2",
        "5 of 173 | 0 of 3 | 45 of 46 | 5 of 5",
    ]
    for scenario, cells in zip(SCENARIOS, apart, strict=True):
        assert f"| `{scenario}` | {cells} |" in text

    # the scenario with diverged copies has every line of the one with exact copies
    def bare(scenario: str) -> set[tuple]:
        return {
            tuple(v for name, v in row.items() if name != "scenario") for row in rows_of(scenario)
        }

    assert bare("exact_copies") <= bare("diverged_copies") and len(bare("exact_copies")) == 987
    added = [
        row
        for row in rows_of("diverged_copies")
        if (row["from"], row["to"]) == MAIN
        and row["copy"] not in ("exact", "control_intron_deletion")
    ]
    sources = [
        row for row in added if (row["site"], row["annotation"]) == ("annotated", "as_simulated")
    ]
    lost_forms = [row for row in added if row["site"] != "annotated" and row["called_to"] == "no"]
    assert len(sources) == 38 and len(lost_forms) == 16
    assert len({(row["seed"], row["gene_id"], row["source_start"]) for row in lost_forms}) == 11
    assert {row["share_class"] for row in lost_forms} == {"90_or_more"}
    # with noisy reads: what the 126 lose, and the three with a high share
    noisy = [
        row
        for row in rows_of("exact_copies_noisy_reads")
        if (row["from"], row["to"], row["annotation"]) == (*MAIN, "as_simulated")
    ]
    keeping = [row for row in noisy if row["called_to"] == "yes" and int(row["lost"])]
    assert len(noisy) == 133 and len(keeping) == 126
    assert sum(int(row["lost"]) for row in keeping) == 487
    assert sum(int(row["supporting_from"]) for row in keeping) == 3415
    assert sum(row["lost"] == "0" for row in noisy) == 5
    assert [
        row["lost"]
        for row in keeping
        if int(row["lost"]) > 1 and row["share_class"] == "90_or_more"
    ] == ["2", "2", "2"]
    for line in (
        "| A copy with an indel of its own within five bases | 0, 0, 5 | 0, 0, 5 | 0, 0, 5 "
        "| 0 | 0 |",
        "| Every other source junction, the control among them | 138, 133, 171 | 0, 2, 0 | 0 "
        "| 31, 126, 37 | 107, 5, 134 |",
        "**Those 5 junctions are on 4 diverged copies,**",
        "All 987 lines of `exact_copies` are lines of `diverged_copies`",
        "38 source junctions on diverged copies and the forms of 11 of them",
        "126 keep the call with a loss (487 of their 3,415 molecules), 2 lose it (10 molecules), "
        "and 5 lose nothing",
        "Each of the 3 loses two molecules.",
        "The 16 forms that `diverged_copies` adds to the lost forms are forms of 11 source",
        "| Another form of an intron, 4 or 8 bases off | 35, 31, 51 | 34, 30, 50 | 34, 6, 50 "
        "| 0, 1, 0 | 1, 0, 1 |",
        "34 of 3,641, 497 of 3,529, and 41 of 4,637",
        "28 of 31 and 33 of 37 of those that keep the call with a loss lose one molecule",
        "18 lose one molecule, and of the 108 others the top break is on 90% or more at 3, on "
        "50% to 90% at 40, and on less than half at 65",
        "at only 6 of the 30, and on 50% to 90% at the other 24",
        "matched the expected type and length of the shift at 34 of 34, 30 of 30, and 48 of 50",
        "forms of 24, 22, and 35 distinct junctions",
        "in side, type, length, and run at 4 of the 5",
        "They lose 7 of 16 and 3 of 11 molecules",
    ):
        assert line in text, line
    # the two calls that noisy reads take from a junction that a copy holds
    lost_calls = [
        (row["copy"], row["supporting_from"], row["lost"], row["share_class"])
        for row in rows_of("exact_copies_noisy_reads")
        if (row["from"], row["to"], row["annotation"]) == (*MAIN, "as_simulated")
        and row["called_to"] == "no"
    ]
    assert lost_calls == [
        ("exact", "16", "7", "50_to_90"),
        ("control_intron_deletion", "11", "3", "under_50"),
    ]
    # the other two pairs of rules
    flank_3 = [counted(PAIRS[0], kind) for kind in ("source_with_indel", "source_without", "form")]
    assert flank_3[0]["lose"] == [0, 0, 1] and flank_3[1]["lose"] == [0, 1, 0]
    assert flank_3[1]["lost"] == [16, 282, 20]
    assert flank_3[2]["lose"] == [31, 27, 47] and flank_3[2]["lose_90_or_more"] == [31, 5, 47]
    nominated = [
        counted(PAIRS[2], kind) for kind in ("source_with_indel", "source_without", "form")
    ]
    assert nominated[0]["lose"] == [0, 0, 5] and nominated[1]["lose"] == [0, 2, 0]
    assert nominated[2]["called"] == [89, 86, 120] and nominated[2]["lose"] == [88, 85, 119]
    assert nominated[2]["lose_90_or_more"] == [87, 9, 118]
    for line in (
        "31 of 35, 27 of 31, and 47 of 51",
        "16, 282, and 20 molecules",
        "88 of 89, 85 of 86, and 119 of 120",
        "87, 9, and 118",
    ):
        assert line in text, line


def test_one_sample_comes_out_as_published():
    pytest.importorskip("mappy")
    module = load()
    direct = module.script("direct_support")
    with tempfile.TemporaryDirectory() as root:
        made = module.one_sample(Path(root), 11, direct.SCENARIOS["diverged_copies"], True)
    head = {"scenario": "diverged_copies", "seed": "11", "annotation": "with_other_forms"}
    made = [head | {name: str(value) for name, value in line.items()} for line in made]
    wanted = [
        row
        for row in rows_of("diverged_copies")
        if (row["seed"], row["annotation"]) == ("11", "with_other_forms")
    ]
    assert made == wanted and len(made) > 100
