"""``differing_bases.py``: the bases that differ beside a junction in the rows that hold
it in one stretch, on the controls of ``anchored_support.py``."""

import functools
import importlib.util
import sys
import tempfile
from pathlib import Path

import pytest
import test_anchored_support as controls
import test_anchored_support_shifted as shifted

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "docs/dev/benchmarks/differing_bases.py"
FOLDER = controls.FOLDER
LENGTHS = controls.LENGTHS
ALLOWANCES = (0, 1, 2, 3, 4)


@functools.cache
def load():
    spec = importlib.util.spec_from_file_location(SCRIPT.stem, SCRIPT)
    module = importlib.util.module_from_spec(spec)
    sys.modules[SCRIPT.stem] = module
    spec.loader.exec_module(module)
    return module


def test_the_bases_that_differ_beside_a_junction():
    """A transcript of forty bases with a junction after base 20, and a flank of five:
    the ten bases are 16 to 25."""
    module = load()
    aligned = controls.load().script("aligned_at_junction")
    transcript = b"ACGTACGTACGTACGTACGTTGCATGCATGCATGCATGCA"
    assert len(transcript) == 40

    def count(cigar: str, sequence: str, position: int = 1, flank: int = 5):
        operations = aligned.parse_cigar(cigar)
        return module.differing_bases(operations, position, sequence, transcript, 20, flank)

    read = transcript.decode()
    assert count("40M", read) == 0
    assert count("40M", read.lower()) == 0
    # one base of the ten, the first and the last of them, and the bases just outside
    for place, expected in ((16, 1), (20, 1), (21, 1), (25, 1), (15, 0), (26, 0), (1, 0), (40, 0)):
        changed = read[: place - 1] + ("A" if read[place - 1] != "A" else "C") + read[place:]
        assert count("40M", changed) == expected, place
    changed = "".join("N" if 16 <= place <= 25 else base for place, base in enumerate(read, 1))
    assert count("40M", changed) == 10
    # a record that begins later, with clipped bases before it, and = and X for M
    assert count("3S30M", "GGG" + read[5:35], position=6) == 0
    assert count("5H30M", read[5:35], position=6) == 0
    # the bases decide, and not what the CIGAR calls them
    assert read[15] == "T" and count("10=1X19=", read[5:35], position=6) == 0
    assert count("10=1X19=", read[5:15] + "G" + read[16:35], position=6) == 1
    assert count("30M", read[5:15] + "G" + read[16:35], position=6) == 1
    # an inserted base outside the ten moves the read and no transcript base
    assert count("10M2I30M", read[:10] + "GG" + read[10:]) == 0
    assert count("28M1D11M", read[:28] + read[29:]) == 0
    # a deleted base among the ten: not every one of them has a read base, and there is
    # no count. With bases inserted among the ten each has one, and the count is of
    # those. Neither row passes gapless_5, so neither is ever counted
    assert count("18M1D21M", read[:18] + read[19:]) is None
    assert count("18M2I22M", read[:18] + "GG" + read[18:]) == 0
    for cigar in ("18M1D21M", "18M2I22M"):
        assert not aligned.gapless(aligned.measure(cigar, 1, 20, 10), 5)
    # the record ends inside the ten, or has no read bases
    assert count("22M", read[:22]) is None
    assert count("40M", "*") is None and count("40M", "") is None
    assert count("40M", read[:20]) is None
    # another flank
    assert count("40M", read[:10] + "A" + read[11:], flank=10) == (read[10] != "A")
    assert count("40M", read, flank=3) == 0


@functools.cache
def rows_of(length: int) -> tuple[dict[str, str], ...]:
    text = (FOLDER / f"differing_{length}.tsv").read_text()
    lines = [line for line in text.splitlines() if not line.startswith("#")]
    header = lines[0].split("\t")
    return tuple(dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:])


def number(row: dict[str, str], name: str) -> int:
    return int(row[name])


def called(row: dict[str, str], name: str) -> bool:
    return number(row, name) >= 10


RULES = ("molecules_gapless_5", "at_most_4", "at_most_3", "at_most_2", "at_most_1", "at_most_0")


def kind_of(copy: str) -> str:
    return "diverged" if copy.startswith("diverged") else copy


def test_the_tables_go_with_the_tables_of_groups():
    module = load()
    for length in LENGTHS:
        head = (FOLDER / f"differing_{length}.tsv").read_text().splitlines()[:3]
        assert head[0] == (
            "# made by docs/dev/benchmarks/differing_bases.py --seeds 11 12 13 14 15 16 17 18 "
            f"19 20 --read-lengths {length}"
        )
        assert "bwa Version: 0.7.17" in head[1] and "samtools 1.16.1" in head[1]
        assert tuple(head[2].split("\t")) == module.COLUMNS
        rows = rows_of(length)
        assert {row["annotation"] for row in rows} == set(module.ANNOTATIONS)
        assert {row["copy"] for row in rows} == set(shifted.COPIES[:5])
        assert sum(number(row, "unavailable_rows") for row in rows) == 0
        for row in rows:
            counts = [number(row, f"at_most_{allowance}") for allowance in ALLOWANCES]
            assert counts == sorted(counts) and counts[-1] <= number(row, "molecules_gapless_5")
            assert number(row, "molecules_gapless_5") <= number(row, "molecules_as_now")
            assert number(row, "molecules_gapless_5") <= number(row, "rows_gapless_5")
        # the molecules and the calls of each group are those of the tables of groups
        for annotation in module.ANNOTATIONS:
            found: dict[tuple, list[int]] = {}
            for row in rows:
                if row["annotation"] == annotation:
                    here = found.setdefault((row["intron"], row["copy"], row["spanned"]), [0] * 4)
                    here[0] += number(row, "molecules_as_now")
                    here[1] += number(row, "molecules_gapless_5")
                    here[2] += called(row, "molecules_as_now")
                    here[3] += called(row, "molecules_gapless_5")
            assert len(found) > (5 if annotation == "as_simulated" else 50)
            for (intron, copy, spanned), counts in found.items():
                where = {"annotation": annotation, "intron": intron, "copy": copy}
                where["spanned"] = spanned
                expected = [
                    shifted.count(length, "as_now", "molecules", **where),
                    shifted.count(length, "gapless_5", "molecules", **where),
                    shifted.count(length, "as_now", **where),
                    shifted.count(length, "gapless_5", **where),
                ]
                assert counts == expected, (length, annotation, intron, copy, spanned)


def test_what_an_allowance_costs_and_what_it_removes():
    readme = controls.README.read_text()
    section = readme.split("## The bases that differ beside a junction (12 December 2026)")[1]
    groups = {
        "identical": "identical retrocopies",
        "diverged": "diverged retrocopies",
        "parent_deletion": "the deletion in a parent",
    }
    cost = {
        (150, "identical"): [245, 244, 244, 244, 244, 244, 244],
        (150, "diverged"): [85, 72, 72, 72, 68, 56, 33],
        (150, "parent_deletion"): [9, 9, 9, 9, 9, 9, 9],
        (76, "identical"): [231, 229, 229, 229, 229, 229, 228],
        (76, "diverged"): [85, 66, 66, 66, 64, 52, 32],
        (76, "parent_deletion"): [8, 8, 8, 8, 8, 8, 8],
        (45, "identical"): [188, 187, 187, 187, 187, 187, 187],
        (45, "diverged"): [84, 42, 42, 42, 41, 38, 26],
        (45, "parent_deletion"): [5, 5, 5, 5, 5, 5, 5],
    }
    right: dict[int, list[int]] = {}
    for (length, kind), numbers in cost.items():
        rows = [
            row
            for row in rows_of(length)
            if (row["annotation"], row["intron"], row["spanned"])
            == ("as_simulated", "simulated", "ten")
            and kind_of(row["copy"]) == kind
        ]
        found = [len(rows)] + [sum(called(row, rule) for row in rows) for rule in RULES]
        assert found == numbers, (length, kind)
        assert f"| {length} | {groups[kind]} | " + " | ".join(map(str, numbers)) + " |" in section
        if kind != "parent_deletion":
            totals = right.setdefault(length, [0] * 6)
            for index, value in enumerate(numbers[1:]):
                totals[index] += value
    assert [right[length][0] for length in LENGTHS] == [316, 295, 229]
    costs = {
        length: [right[length][0] - value for value in right[length][1:]] for length in LENGTHS
    }
    assert costs == {150: [0, 0, 4, 16, 39], 76: [0, 0, 2, 14, 35], 45: [0, 0, 1, 4, 16]}
    assert "**An allowance of 2 costs 4, 2, and 1 calls, all of diverged copies.**" in section
    assert (
        "One of 1 costs 16, 14, and 4, and asking for all ten bases costs 39, 34, and 16" in section
    )
    # the forms
    removes = {
        (150, "identical"): [987, 1, 1, 1, 1, 1, 1],
        (150, "diverged"): [421, 16, 14, 11, 6, 5, 1],
        (150, "parent_deletion"): [64, 0, 0, 0, 0, 0, 0],
        (76, "identical"): [971, 1, 1, 1, 1, 1, 1],
        (76, "diverged"): [281, 7, 6, 3, 2, 1, 0],
        (76, "parent_deletion"): [39, 0, 0, 0, 0, 0, 0],
    }
    left: dict[int, list[int]] = {length: [0] * 6 for length in LENGTHS}
    forms_of = {
        length: [
            row
            for row in rows_of(length)
            if row["annotation"] == "with_shifted_forms" and row["intron"] != "simulated"
        ]
        for length in LENGTHS
    }
    for (length, kind), numbers in removes.items():
        rows = [row for row in forms_of[length] if kind_of(row["copy"]) == kind]
        found = [sum(called(row, "molecules_as_now") for row in rows)]
        found += [sum(called(row, rule) for row in rows) for rule in RULES]
        assert found == numbers, (length, kind)
        said = f"| {length} | {groups[kind]} | " + " | ".join(map(str, numbers)) + " |"
        assert said in section, said
    for length in LENGTHS:
        assert len(forms_of[length]) == 1632
        left[length] = [sum(called(row, rule) for row in forms_of[length]) for rule in RULES]
    assert sum(called(row, "molecules_as_now") for row in forms_of[45]) == 710
    assert "| 45 | all | 710 | 0 | 0 | 0 | 0 | 0 | 0 |" in section and left[45] == [0] * 6
    assert left[150] == [17, 15, 12, 7, 6, 2] and left[76] == [8, 7, 4, 3, 2, 1]
    for index, allowance in enumerate((4, 3, 2, 1, 0)):
        cells = []
        for length in LENGTHS:
            cells += [costs[length][index], left[length][index + 1]]
        assert f"| {allowance} | " + " | ".join(map(str, cells)) + " |" in section
    for said in (
        "**It is a diagnostic that the review agent asked for (12 December 2026). No rule is",
        "No row lacked its read bases.",
        "**An allowance of 3 costs no call here,**",
        "**The one call at a form of an identical copy stays under every allowance.**",
        "an allowance of 3 leaves 11 and 3, and one of 2 leaves 6 and 2",
        "one of 3 is free and removes 5 of 17 and 4 of 8 calls at shifted forms",
        "so the columns of two read lengths are no two trials",
        "Real reads. Nothing of this was counted on the cluster.",
    ):
        assert said in section, said
    # the call at a form of an identical copy is the one whose ten bases are in the copy
    for length in (150, 76):
        (form,) = [
            row
            for row in forms_of[length]
            if row["copy"] == "identical" and called(row, "molecules_gapless_5")
        ]
        assert (form["seed"], form["intron"]) == ("15", "start_minus_4")
        assert called(form, "at_most_0")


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

        base.measure(mapped, (module.FLANK,), apart=True, inspect=inspect)
    made = [
        "\t".join(
            str({"read_length": 76, "seed": 11, "annotation": "with_shifted_forms", **line}[name])
            for name in module.COLUMNS
        )
        for line in lines
    ]
    text = (FOLDER / "differing_76.tsv").read_text().splitlines()
    wanted = [line for line in text if line.startswith("76\t11\twith_shifted_forms\t")]
    assert made == wanted and len(made) > 150
