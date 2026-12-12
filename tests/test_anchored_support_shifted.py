"""The tables of the controls on pairs with the conditions ``gapless_K`` and with forms
of an intron 1 to 8 bases off, the forms themselves, and one sample of the tables."""

import functools
import tempfile
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

import pytest
import short_read_stage as stage
import test_anchored_support as controls

FOLDER = controls.FOLDER
LENGTHS = controls.LENGTHS
KEYS = controls.KEYS
K = (1, 3, 4, 5, 6, 8, 10)
CONDITIONS = (*controls.CONDITIONS, *(f"gapless_{flank}" for flank in K))
NOMINATED, HELD = "aligned_5_and_boundary_aligned", "aligned_5_and_junction_held"
FEWER = ("start_minus", "end_plus")  # the form has fewer bases than the gene's transcript
COPIES = ("identical", "diverged_95", "diverged_90", "diverged_85", "parent_deletion")
COPIES += ("other_intron", "none")


@functools.cache
def rows_of(length: int) -> tuple[dict[str, str], ...]:
    text = (FOLDER / f"shifted_forms_{length}.tsv").read_text()
    lines = [line for line in text.splitlines() if not line.startswith("#")]
    header = lines[0].split("\t")
    return tuple(dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:])


@functools.cache
def totals_of(length: int) -> dict[str, tuple[dict[str, str], ...]]:
    """The lines of the totals of a read length by condition, read once."""
    found: dict[str, list] = {}
    for row in rows_of(length):
        if row["seed"] == "total":
            found.setdefault(row["condition"], []).append(row)
    return {name: tuple(rows) for name, rows in found.items()}


def count(length: int, condition: str, column: str = "called", rows=None, **where) -> int:
    """A column added up over the totals of a read length that are as ``where`` says. A
    value that is a function is asked of the value of the row."""
    found = 0
    for row in totals_of(length)[condition] if rows is None else rows:
        if all(
            test(row[name]) if callable(test) else row[name] == test for name, test in where.items()
        ):
            found += int(row[column])
    return found


def retrocopy(copy: str) -> bool:
    return copy == "identical" or copy.startswith("diverged")


def diverged(copy: str) -> bool:
    return copy.startswith("diverged")


def eligible(copy=retrocopy) -> dict:
    return {"annotation": "as_simulated", "intron": "simulated", "copy": copy, "spanned": "ten"}


def shifted(**more) -> dict:
    return {"annotation": "with_shifted_forms", "intron": lambda name: name != "simulated", **more}


def test_the_tables_were_made_as_their_heads_say_and_the_totals_are_sums():
    for length in LENGTHS:
        head = (FOLDER / f"shifted_forms_{length}.tsv").read_text().splitlines()[:2]
        assert head[0].endswith(
            f"--seeds 11 12 13 14 15 16 17 18 19 20 --read-lengths {length} "
            "--annotations as_simulated with_shifted_forms --gapless 1 3 4 5 6 8 10 --events apart"
        )
        assert "bwa Version: 0.7.17" in head[1] and "samtools 1.16.1" in head[1]
        rows = rows_of(length)
        assert {row["annotation"] for row in rows} == {"as_simulated", "with_shifted_forms"}
        assert list(dict.fromkeys(row["condition"] for row in rows)) == list(CONDITIONS)
        assert {row["copy"] for row in rows} == set(COPIES)
        sums: dict[tuple, Counter] = {}
        given = {}
        for row in rows:
            key = tuple(row[name] for name in KEYS[2:])
            if row["seed"] == "total":
                given[key] = controls.numbers(row)
            else:
                sums.setdefault(key, Counter()).update(controls.numbers(row))
        assert {key: dict(counts) for key, counts in sums.items()} == given
        # a longer stretch leaves no more of anything, and gapless_1 is junction_held
        by_group: dict[tuple, dict[str, dict[str, int]]] = {}
        for key, counts in given.items():
            by_group.setdefault(key[:4], {})[key[4]] = counts
        for found in by_group.values():
            assert list(found) == list(CONDITIONS)
            assert found["gapless_1"] == found["junction_held"]
            chain = ["as_now", *(f"gapless_{flank}" for flank in K)]
            for name in ("called", "rows", "counting_rows", "molecules", "spanning_molecules"):
                values = [found[condition][name] for condition in chain]
                assert values == sorted(values, reverse=True), name
                assert found["gapless_5"][name] <= found[HELD][name]
            assert len({found[condition]["introns"] for condition in CONDITIONS}) == 1


def test_the_reads_are_those_of_the_controls_before():
    """The same seeds and the same annotation: the lines of ``as_simulated`` under the
    eleven conditions of before are the lines of ``controls_*.tsv``, once the deletion
    in a parent is with the identical copies again and an intron that no event holds is
    of no copy, as the script of 11 December had them."""
    module = controls.load()
    for length in LENGTHS:
        before = {
            tuple(row[name] for name in KEYS): controls.numbers(row)
            for row in controls.rows_of(length)
            if row["annotation"] == "as_simulated"
        }
        assert {key[4] for key in before} == set(COPIES) - {"parent_deletion", "other_intron"}
        now: dict[tuple, Counter] = {}
        apart = 0
        for row in rows_of(length):
            if row["annotation"] == "as_simulated" and row["condition"] in controls.CONDITIONS:
                key = tuple(
                    module.pooled(row[name]) if name == "copy" else row[name] for name in KEYS
                )
                now.setdefault(key, Counter()).update(controls.numbers(row))
                apart += row["copy"] in ("parent_deletion", "other_intron")
        assert {key: dict(counts) for key, counts in now.items()} == before
        assert len(now) > 500 and apart > 100


def test_what_the_rules_cost_and_what_they_remove():
    readme = controls.README.read_text()
    section = readme.split("## One stretch without a gap, and forms 1 to 8 bases off")[1]
    rules = ("as_now", NOMINATED, HELD, "gapless_3", "gapless_4", "gapless_5", "gapless_6")
    rules += ("gapless_8", "gapless_10")
    right = {
        150: [329, 327, 326, 323, 318, 316, 313, 308, 303],
        76: [305, 305, 304, 302, 296, 295, 292, 288, 284],
        45: [234, 234, 234, 233, 231, 229, 228, 227, 226],
    }
    introns = {150: 330, 76: 316, 45: 272}
    held_by_an_event = eligible(lambda copy: retrocopy(copy) or copy == "parent_deletion")
    for length in LENGTHS:
        assert count(length, "as_now", "introns", **eligible()) == introns[length]
        assert [count(length, rule, **eligible()) for rule in rules] == right[length]
        line = f"| {length} | {introns[length]} | " + " | ".join(map(str, right[length])) + " |"
        assert line in section, line
        # no intron outside the eligible set is called under any rule
        for rule in CONDITIONS:
            everywhere = count(length, rule, annotation="as_simulated")
            assert everywhere == count(length, rule, **held_by_an_event), (length, rule)
    # the deletion in a parent: one intron for a sample, called where ten pairs span it
    deleted = {"annotation": "as_simulated", "intron": "simulated", "copy": "parent_deletion"}
    with_ten = [count(length, "as_now", "introns", **deleted, spanned="ten") for length in LENGTHS]
    assert with_ten == [9, 8, 5]
    for length, expected in zip(LENGTHS, with_ten, strict=True):
        assert count(length, "as_now", "introns", **deleted) == 10
        for rule in CONDITIONS:
            assert count(length, rule, **deleted, spanned="ten") == expected, (length, rule)
            assert count(length, rule, **deleted, spanned="fewer") == 0
    molecules = [
        [count(length, rule, "molecules", **eligible("parent_deletion")) for length in LENGTHS]
        for rule in ("as_now", "gapless_5")
    ]
    assert molecules == [[121, 91, 57], [121, 91, 57]]
    assert "Ten pairs span it in 9, 8, and 5 of them, and it is called there under every" in section
    assert "with the same 121, 91, and 57 molecules under `as_now` and under `gapless_5`" in section
    # with it, the right calls are those of the tables of 11 December
    pooled = [
        count(length, "as_now", **eligible())
        + count(length, "as_now", **eligible("parent_deletion"))
        for length in LENGTHS
    ]
    assert pooled == [controls.right(length, "as_now") for length in LENGTHS] == [338, 313, 239]
    assert "9, 8, and 5 of the right calls below are of it" in readme
    cost = [right[length][0] - right[length][5] for length in LENGTHS]
    assert cost == [13, 10, 5] and "**`gapless_5` costs 13, 10, and 5 right calls" in section
    identical = [
        tuple(count(length, rule, **eligible("identical")) for rule in ("as_now", "gapless_5"))
        for length in LENGTHS
    ]
    assert identical == [(245, 244), (231, 229), (188, 187)]
    assert "it keeps 244 of 245, 229 of 231, and 187 of 188 calls" in section
    molecules = [
        tuple(
            count(length, rule, "molecules", **eligible("identical"))
            for rule in ("as_now", "gapless_5")
        )
        for length in LENGTHS
    ]
    assert molecules == [(5552, 5518), (4620, 4598), (3272, 3250)]
    assert (
        "5,518 of 5,552, 4,598 of 4,620, and 3,250 of 3,272 molecules (99.3% to 99.5%)" in section
    )
    assert sorted(round(100 * left / now, 1) for now, left in molecules) == [99.3, 99.4, 99.5]
    of_diverged = [
        [count(150, rule, **eligible(copy)) for rule in ("as_now", HELD, "gapless_5")]
        for copy in ("diverged_95", "diverged_90", "diverged_85")
    ]
    assert of_diverged == [[33, 33, 31], [30, 30, 24], [21, 18, 17]]
    said = "33, 33, and 31 where 95% was asked for, 30, 30, and 24 at 90%, and 21, 18, and 17"
    assert said in section
    assert [count(length, "aligned_10", **eligible()) for length in LENGTHS] == [316, 295, 228]
    assert "The totals are 316, 295, and 229 against 316, 295, and 228." in section
    # the two totals are close, and by sample and kind of copy the calls differ
    differ = []
    for length in LENGTHS:
        by_group = {}
        for rule in ("gapless_5", "aligned_10"):
            for row in rows_of(length):
                key = (row["seed"], row["copy"])
                wanted = (row["annotation"], row["intron"], row["spanned"], row["condition"])
                if row["seed"] != "total" and wanted == ("as_simulated", "simulated", "ten", rule):
                    by_group.setdefault(key, {})[rule] = int(row["called"])
        differ.append(sum(len(set(found.values())) > 1 for found in by_group.values()))
    assert differ == [8, 8, 5] and "the two differ in 8, 8, and 5 groups" in section

    # the forms: 384 introns for a sample, by the intron that a form was made from
    shown = ("as_now", NOMINATED, HELD, "gapless_3", "gapless_5", "gapless_10")
    not_ten = {"spanned": lambda name: name != "ten"}
    made_from = {
        "an identical copy, with ten spanning pairs": (
            {"copy": "identical", "spanned": "ten"},
            [992, 976, 800],
        ),
        "an identical copy, with fewer": ({"copy": "identical", **not_ten}, [96, 112, 288]),
        "a diverged copy": ({"copy": diverged}, [480, 480, 480]),
        "the deletion in a parent, with ten spanning pairs": (
            {"copy": "parent_deletion", "spanned": "ten"},
            [64, 48, 0],
        ),
        "the deletion in a parent, with fewer": (
            {"copy": "parent_deletion", **not_ten},
            [0, 16, 64],
        ),
        "a gene where an event holds another intron (`other_intron`)": (
            {"copy": "other_intron"},
            [288, 288, 288],
        ),
        "a gene without an event that holds a junction (`none`)": ({"copy": "none"}, [1920] * 3),
    }
    for name, (where, expected) in made_from.items():
        found = [count(length, "as_now", "introns", **shifted(**where)) for length in LENGTHS]
        assert found == expected, name
        assert f"| {name} | " + " | ".join(f"{n:,}" for n in found) + " |" in section, name
    assert [sum(column) for column in zip(*(e for _w, e in made_from.values()), strict=True)] == [
        3840
    ] * 3
    for length in LENGTHS:
        assert count(length, "as_now", "introns", **shifted()) == 3840
        for rule in CONDITIONS:
            assert count(length, rule, **shifted(copy="none")) == 0
            assert count(length, rule, **shifted(copy="other_intron")) == 0
            assert count(length, rule, **shifted(**not_ten)) <= 13
        # no copy holds such an intron, so no pair spans it by the simulator
        assert count(length, "as_now", "spanning_molecules", **shifted()) == 0
        assert count(length, "as_now", "molecules", **shifted()) > 15000
    assert "**None of the 2,208 of the last two lines is called under any rule.**" in section
    assert "**The genes without a retrocopy have 2,080 of the forms**" in section
    deleted_itself = [
        [count(length, rule, **shifted(copy="parent_deletion")) for length in LENGTHS]
        for rule in ("as_now", "gapless_5")
    ]
    assert deleted_itself == [[64, 39, 0], [0, 0, 0]] and 1920 + 64 + 96 == 2080
    assert "(called 64, 39, and 0 times under `as_now`, and never under `gapless_5`)" in section
    # with the annotation as simulated, an intron that no event holds has no row
    for length in LENGTHS:
        for copy in ("none", "other_intron"):
            where = {"annotation": "as_simulated", "copy": copy}
            assert count(length, "as_now", "rows", **where) == 0
            assert count(length, "as_now", "introns", **where) > 50
    assert (
        "The introns that no event holds (the group `none` of these tables) have no row." in readme
    )
    assert "Each sample has 384 such introns, sixteen for each of its 24 genes" in section
    seed_11 = [row for row in rows_of(76) if (row["seed"], row["condition"]) == ("11", "as_now")]
    assert sum(int(row["introns"]) for row in seed_11 if row["intron"] != "simulated") == 384
    tables = {
        "identical": {
            150: [992, 986, 540, 179, 13, 1, 0],
            76: [976, 968, 527, 173, 13, 1, 0],
            45: [800, 654, 307, 107, 8, 0, 0],
        },
        "parent_deletion": {150: [64, 64, 37, 16, 1, 0, 0], 76: [48, 39, 20, 10, 0, 0, 0]},
        diverged: {
            150: [480, 421, 249, 116, 37, 16, 10],
            76: [480, 281, 163, 72, 20, 7, 6],
            45: [480, 43, 19, 8, 0, 0, 0],
        },
    }
    for copy, by_length in tables.items():
        for length, expected in by_length.items():
            where = shifted(copy=copy) if copy is diverged else shifted(copy=copy, spanned="ten")
            found = [count(length, "as_now", "introns", **where)]
            found += [count(length, rule, **where) for rule in shown]
            assert found == expected, (copy, length)
            line = f"| {length} | {found[0]:,} | " + " | ".join(f"{n:,}" for n in found[1:]) + " |"
            assert line in section, line
    by_direction = {
        (150, "fewer"): [730, 730, 215, 31, 9, 6],
        (150, "more"): [742, 96, 96, 20, 8, 4],
        (76, "fewer"): [630, 630, 175, 20, 4, 2],
        (76, "more"): [661, 80, 80, 13, 4, 4],
        (45, "fewer"): [282, 282, 71, 5, 0, 0],
        (45, "more"): [428, 44, 44, 3, 0, 0],
    }
    for (length, direction), expected in by_direction.items():
        fewer = direction == "fewer"
        where = shifted(
            intron=lambda name, fewer=fewer: name != "simulated" and name.startswith(FEWER) == fewer
        )
        assert count(length, "as_now", "introns", **where) == 1920
        assert [count(length, rule, **where) for rule in shown] == expected
        line = f"| {length} | {direction} bases | " + " | ".join(map(str, expected)) + " |"
        assert line in section, line
        if fewer and length != 45:
            of_deletion = [
                count(length, rule, **where, copy="parent_deletion")
                for rule in ("as_now", NOMINATED)
            ]
            assert of_deletion == {150: [32, 32], 76: [16, 16]}[length]
    assert "(730 of 730, 630 of 630, and 282 of 282)" in section
    assert "at a form with fewer bases than the gene's transcript**" in section
    assert "still keeps 215, 175, and 71 of them" in section
    assert "Of the forms of the deletion in a parent it keeps 32 of 32 and 16 of 16." in section
    # what gapless_5 leaves, by the kind of copy and by the shift
    left = [count(length, "gapless_5", **shifted()) for length in LENGTHS]
    by_copy = [
        [count(length, "gapless_5", **shifted(copy=copy)) for copy in COPIES] for length in LENGTHS
    ]
    assert COPIES[:5] == (
        "identical",
        "diverged_95",
        "diverged_90",
        "diverged_85",
        "parent_deletion",
    )
    assert left == [17, 8, 0]
    assert by_copy == [[1, 2, 5, 9, 0, 0, 0], [1, 2, 2, 3, 0, 0, 0], [0] * 7]
    assert "**`gapless_5` leaves 17, 8, and 0 calls of 3,840.**" in section
    assert "The other 16 and 7 are at forms of a diverged copy: 2, 5, and 9" in section
    assert "and 2, 2, and 3 with pairs of 76" in section

    def by_shift(length: int, **more) -> list[int]:
        return [
            count(
                length,
                "gapless_5",
                **shifted(
                    intron=lambda name, size=size: (
                        name != "simulated" and name.endswith(f"_{size}")
                    ),
                    **more,
                ),
            )
            for size in stage.SHIFTED_BY
        ]

    assert (by_shift(150), by_shift(76)) == ([10, 5, 2, 0], [6, 1, 1, 0])
    assert by_shift(150, copy="identical") == by_shift(76, copy="identical") == [0, 0, 1, 0]
    assert "at a form of an identical copy, both 4 bases off" in section
    assert "10, 5, 2, and 0 with pairs of 150 bases for shifts of 1, 2, 4, and 8" in section
    assert "and 6, 1, 1, and 0 with pairs of 76" in section
    longer = [count(150, f"gapless_{flank}", **shifted()) for flank in (5, 6, 8, 10)]
    assert longer == [17, 15, 11, 10]
    assert "(17, 15, 11, and 10 calls at 5, 6, 8, and 10 with pairs of 150 bases)" in section
    assert "costs right calls (316, 313, 308, and 303)" in section
    # with the seventeen forms in the annotation: the introns of the gene's own
    # transcript, and all the forms
    with_forms = {"annotation": "with_shifted_forms", "intron": "simulated", "spanned": "ten"}
    for length, retro, deletion, forms in (
        (150, (329, 316), (9, 9), (1472, 17)),
        (76, (305, 295), (8, 8), (1291, 8)),
        (45, (227, 224), (5, 5), (710, 0)),
    ):
        pair = ("as_now", "gapless_5")
        assert tuple(count(length, rule, **with_forms, copy=retrocopy) for rule in pair) == retro
        found = tuple(count(length, rule, **with_forms, copy="parent_deletion") for rule in pair)
        assert found == deletion
        assert tuple(count(length, rule, **shifted()) for rule in pair) == forms
        cells = [f"{a:,} to {b:,}" for a, b in (retro, deletion, forms)]
        assert f"| {length} | " + " | ".join(cells) + " |" in section
        # and no intron of a gene's own transcript is called outside those
        everywhere = count(length, "as_now", annotation="with_shifted_forms", intron="simulated")
        assert everywhere == retro[0] + deletion[0]
    assert "takes 7 right calls before any rule (227 against 234" in section
    assert "`gapless_5` then takes 3 of the 227, and 5 of the 234" in section
    # what the reads are, as the simulator makes them
    assert "which is a substitution, one inserted base, or one deleted base" in section
    assert (
        "substitutions only, at" not in readme and "substitution errors in the reads" not in readme
    )
    source = (controls.REPO / "src/retrodetector/simulate.py").read_text()
    assert "A changed base is substituted, followed by an inserted base, or deleted" in source
    assert "kind = rng.randrange(3)" in source and "short_error_rate: float = 0.001" in source
    for said in (
        "does not have.** It is the control",
        "**it is a junction found in a parent, and no retrocopy.**",
        "counted as a call that disagrees with the transcript that the copy was made from",
        "**What the tables cannot tell apart:**",
        "**The numbers 95, 90, and 85 are the identities that were asked for.**",
        "**The column `spanning_molecules` is 0 at every shifted form,**",
    ):
        assert said in section, said
    assert "a boundary that no copy has" not in section


def test_the_shifted_forms_of_a_gene(tmp_path):
    gtf, out = tmp_path / "in.gtf", tmp_path / "out.gtf"
    gtf.write_text(controls.GTF)
    made = stage.add_shifted_forms(gtf, out)
    lines = out.read_text().splitlines()
    assert lines[:6] == controls.GTF.splitlines()

    def exons(name: str) -> list[tuple[int, int]]:
        found = [line.split("\t") for line in lines if f'transcript_id "{name}"' in line]
        return sorted((int(fields[3]), int(fields[4])) for fields in found)

    # the first intron of gene a is 201 to 300, and of gene b, on the other strand,
    # 2101 to 2130. Gene c has one exon and gets no form
    assert exons("ta.start_minus8") == [(101, 192), (301, 400), (1001, 1100)]
    assert exons("ta.start_plus1") == [(101, 201), (301, 400), (1001, 1100)]
    assert exons("ta.end_minus2") == [(101, 200), (299, 400), (1001, 1100)]
    assert exons("ta.end_plus4") == [(101, 200), (305, 400), (1001, 1100)]
    assert exons("tb.start_plus8") == [(2001, 2108), (2131, 2230)]
    assert exons("tb.end_minus1") == [(2001, 2100), (2130, 2230)]
    assert not [line for line in lines if '"tc.' in line]
    assert {line.split("\t")[6] for line in lines if '"tb.' in line} == {"-"}
    assert len(made) == 2 * 16 and len(lines) == 6 + 16 * 3 + 16 * 2
    assert {(entry["kind"], entry["size"]) for entry in made} == {
        (kind, size) for kind in stage.SHIFTED_KINDS for size in stage.SHIFTED_BY
    }
    by_name = {entry["transcript_id"]: entry for entry in made}
    assert by_name["ta.start_minus8"]["intron"] == ("chr1", 193, 300)
    assert by_name["ta.start_plus1"]["intron"] == ("chr1", 202, 300)
    assert by_name["ta.end_minus2"]["intron"] == ("chr1", 201, 298)
    assert by_name["ta.end_plus4"]["intron"] == ("chr1", 201, 304)
    assert by_name["tb.end_minus1"]["intron"] == ("chr1", 2101, 2129)
    assert {entry["made_from"] for entry in made if entry["gene_id"] == "a"} == {("chr1", 201, 300)}
    # every form has one intron that the gene's transcript does not have, and one only
    for entry in made:
        spans = exons(entry["transcript_id"])
        introns = {(a[1] + 1, b[0] - 1) for a, b in zip(spans, spans[1:], strict=False)}
        first = exons(entry["transcript_id"].split(".")[0])
        known = {(a[1] + 1, b[0] - 1) for a, b in zip(first, first[1:], strict=False)}
        assert introns - known == {entry["intron"][1:]}


def test_the_deletion_in_a_parent_and_a_truncated_copy_are_groups_of_their_own(tmp_path):
    """Made-up genes (review agent, 12 December 2026): one with a whole copy, one whose
    parent has lost an intron and has no copy, one with a truncated copy that does not
    hold the first intron, one with a diverged copy, and one with nothing. Each has ten
    pairs that span every junction that an event holds, and forms 1 base off of its
    first intron."""
    module = controls.load()
    genes = {"whole": 2, "deleted": 2, "truncated": 2, "diverged": 1, "nothing": 1}
    folder = tmp_path / "ref/annotation"
    folder.mkdir(parents=True)
    lines = ["gene_id\tcontig\tintron_start\tintron_end\ttranscript_id\tjunction_index"]
    added = []
    for number, (gene, introns) in enumerate(genes.items()):
        for index in range(1, introns + 1):
            start = 10_000 * number + 1_000 * index
            lines.append(f"{gene}\tchr1\t{start}\t{start + 99}\tt_{gene}\t{index}")
            if index == 1:
                for kind, by in (("start_minus", -1), ("end_plus", 1)):
                    name = f"t_{gene}.{kind}1"
                    intron = (start + min(by, 0), start + 99 + max(by, 0))
                    lines.append(f"{gene}\tchr1\t{intron[0]}\t{intron[1]}\t{name}\t1")
                    entry = {"gene_id": gene, "kind": kind, "size": 1, "transcript_id": name}
                    entry |= {"intron": ("chr1", *intron), "made_from": ("chr1", start, start + 99)}
                    added.append(entry)
    (folder / "annotation.junctions.tsv").write_text("\n".join(lines) + "\n")

    def event(label: str, kind: str, gene: str, *held: int) -> SimpleNamespace:
        junctions = tuple(SimpleNamespace(index=index) for index in held)
        return SimpleNamespace(
            label=label, kind=kind, transcript_id=f"t_{gene}", retained_junctions=junctions
        )

    events = [
        event("nonref_hom_full", "retrocopy", "whole", 1, 2),
        event("control_intron_deletion", "intron_deletion", "deleted", 1),
        event("nonref_het_5prime_truncated", "retrocopy", "truncated", 2),
        event(module.diverged_label(0.9), "retrocopy", "diverged", 1),
        event("control_dna_duplication", "dna_duplication", "nothing"),
    ]
    ten = {f"pair{n}" for n in range(10)}
    spanning = {
        (item.transcript_id, junction.index): {"copy": set(ten)}
        for item in events
        for junction in item.retained_junctions
    }
    spanning[("t_deleted", 1)] = {"haplotype": {f"pair{n}" for n in range(9)}}
    mapped = SimpleNamespace(
        root=tmp_path,
        simulation=SimpleNamespace(
            transcripts=[SimpleNamespace(transcript_id=f"t_{gene}") for gene in genes],
            events=events,
        ),
        mate_spanning=spanning,
        alternates=added,
    )

    def of(apart: bool) -> dict[tuple, tuple]:
        group, pairs = module.groups_of(mapped, apart)
        assert len(group) == 8 + 10 and set(group) == set(pairs)
        # by the gene and the first base of the intron, with the forms that end a base on
        # under 1001
        return {
            (key[0], int(key[2]) % 10_000 + (int(key[3]) % 100 == 0)): value
            for key, value in group.items()
        }

    apart, pooled = of(True), of(False)
    assert apart[("whole", 1000)] == ("simulated", "identical", "ten")
    assert apart[("whole", 2000)] == ("simulated", "identical", "ten")
    assert apart[("deleted", 1000)] == ("simulated", "parent_deletion", "fewer")
    assert apart[("deleted", 2000)] == ("simulated", "other_intron", "none")
    assert apart[("truncated", 1000)] == ("simulated", "other_intron", "none")
    assert apart[("truncated", 2000)] == ("simulated", "identical", "ten")
    assert apart[("diverged", 1000)] == ("simulated", "diverged_90", "ten")
    assert apart[("nothing", 1000)] == ("simulated", "none", "none")
    # a form has the group of the intron that it was made from
    for gene in genes:
        source = apart[(gene, 1000)]
        assert apart[(gene, 999)] == ("start_minus_1", *source[1:])
        assert apart[(gene, 1001)] == ("end_plus_1", *source[1:])
    assert sum(value[1] == "parent_deletion" for value in apart.values()) == 3
    assert sum(value[1] == "other_intron" for value in apart.values()) == 1 + 3
    # pooled, as the tables of 11 December are: the deletion is with the identical
    # copies, and an intron that no event holds is of no copy, whatever the gene has
    for key, value in apart.items():
        copy = {"parent_deletion": "identical", "other_intron": "none"}.get(value[1], value[1])
        assert pooled[key] == (value[0], copy, value[2]), key
    assert module.pooled("parent_deletion") == "identical"
    assert module.pooled("other_intron") == module.pooled("none") == "none"
    assert module.pooled("diverged_85") == "diverged_85"
    # an event of another kind with a junction is an error, and not an identical copy
    mapped.simulation.events.append(event("x", "dna_duplication", "nothing", 1))
    with pytest.raises(SystemExit, match="an event of the kind 'dna_duplication' has junctions"):
        module.groups_of(mapped, True)


def test_one_sample_comes_out_as_published():
    if stage.missing_tools():
        pytest.skip("needs bwa and samtools")
    module = controls.load()
    with tempfile.TemporaryDirectory() as folder:
        mapped = stage.map_reads(
            Path(folder) / "sample",
            11,
            alternates=stage.SHIFTED,
            short_read_length=76,
            diverged_copies=module.DIVERGED,
            diverged_indels=module.INDEL_SHARE,
        )
        copies: list[dict] = []
        found = module.measure(mapped, K, apart=True, copies=copies)
    published = {
        tuple(row[name] for name in KEYS[3:]): controls.numbers(row)
        for row in rows_of(76)
        if (row["seed"], row["annotation"]) == ("11", "with_shifted_forms")
    }
    assert set(found) == set(published)
    for key, counts in found.items():
        assert {name: counts[name] for name in module.COUNTS} == published[key], key
    # and its lines of the table of copies
    text = (FOLDER / "copies_76.tsv").read_text().splitlines()
    wanted = [line for line in text if line.startswith("76\t11\twith_shifted_forms\t")]
    made = [
        "\t".join(
            str({"read_length": 76, "seed": 11, **line}.get(name, "with_shifted_forms"))
            for name in module.COPY_COLUMNS
        )
        for line in copies
    ]
    assert made == wanted and len(made) > 100
