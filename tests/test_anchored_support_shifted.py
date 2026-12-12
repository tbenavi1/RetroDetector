"""The tables of the controls on pairs with the conditions ``gapless_K`` and with forms
of an intron 1 to 8 bases off, the forms themselves, and one sample of the tables."""

import tempfile
from collections import Counter
from pathlib import Path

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


def rows_of(length: int) -> list[dict[str, str]]:
    text = (FOLDER / f"shifted_forms_{length}.tsv").read_text()
    lines = [line for line in text.splitlines() if not line.startswith("#")]
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]


def count(length: int, condition: str, column: str = "called", **where) -> int:
    """A column added up over the totals of a read length that are as ``where`` says. A
    value that is a function is asked of the value of the row."""
    found = 0
    for row in rows_of(length):
        if (row["seed"], row["condition"]) != ("total", condition):
            continue
        if all(
            test(row[name]) if callable(test) else row[name] == test for name, test in where.items()
        ):
            found += int(row[column])
    return found


def eligible(copy=lambda copy: copy != "none") -> dict:
    return {"annotation": "as_simulated", "intron": "simulated", "copy": copy, "spanned": "ten"}


def shifted(**more) -> dict:
    return {"annotation": "with_shifted_forms", "intron": lambda name: name != "simulated", **more}


def test_the_tables_were_made_as_their_heads_say_and_the_totals_are_sums():
    for length in LENGTHS:
        head = (FOLDER / f"shifted_forms_{length}.tsv").read_text().splitlines()[:2]
        assert head[0].endswith(
            f"--seeds 11 12 13 14 15 16 17 18 19 20 --read-lengths {length} "
            "--annotations as_simulated with_shifted_forms --gapless 1 3 4 5 6 8 10"
        )
        assert "bwa Version: 0.7.17" in head[1] and "samtools 1.16.1" in head[1]
        rows = rows_of(length)
        assert {row["annotation"] for row in rows} == {"as_simulated", "with_shifted_forms"}
        assert list(dict.fromkeys(row["condition"] for row in rows)) == list(CONDITIONS)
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
    eleven conditions of before are the lines of ``controls_*.tsv``."""
    for length in LENGTHS:
        before = {
            tuple(row[name] for name in KEYS): controls.numbers(row)
            for row in controls.rows_of(length)
            if row["annotation"] == "as_simulated"
        }
        now = {
            tuple(row[name] for name in KEYS): controls.numbers(row)
            for row in rows_of(length)
            if row["annotation"] == "as_simulated" and row["condition"] in controls.CONDITIONS
        }
        assert now == before and len(now) > 500


def test_what_the_rules_cost_and_what_they_remove():
    readme = controls.README.read_text()
    section = readme.split("## One stretch without a gap, and forms 1 to 8 bases off")[1]
    rules = ("as_now", NOMINATED, HELD, "gapless_3", "gapless_4", "gapless_5", "gapless_6")
    rules += ("gapless_8", "gapless_10")
    right = {
        150: [338, 336, 335, 332, 327, 325, 322, 317, 312],
        76: [313, 313, 312, 310, 304, 303, 300, 296, 292],
        45: [239, 239, 239, 238, 236, 234, 233, 232, 231],
    }
    introns = {150: 339, 76: 324, 45: 277}
    for length in LENGTHS:
        assert count(length, "as_now", "introns", **eligible()) == introns[length]
        assert [count(length, rule, **eligible()) for rule in rules] == right[length]
        line = f"| {length} | {introns[length]} | " + " | ".join(map(str, right[length])) + " |"
        assert line in section, line
        # no intron outside the eligible set is called under any rule
        for rule in CONDITIONS:
            everywhere = count(length, rule, annotation="as_simulated")
            assert everywhere == count(length, rule, **eligible()), (length, rule)
    assert "**`gapless_5` costs 13, 10, and 5 right calls" in section
    identical = [
        tuple(count(length, rule, **eligible("identical")) for rule in ("as_now", "gapless_5"))
        for length in LENGTHS
    ]
    assert identical == [(254, 253), (239, 237), (193, 192)]
    assert "it keeps 253 of 254, 237 of 239, and 192 of 193 calls" in section
    molecules = [
        tuple(
            count(length, rule, "molecules", **eligible("identical"))
            for rule in ("as_now", "gapless_5")
        )
        for length in LENGTHS
    ]
    assert molecules == [(5673, 5639), (4711, 4689), (3329, 3307)]
    assert (
        "5,639 of 5,673, 4,689 of 4,711, and 3,307 of 3,329 molecules (99.3% to 99.5%)" in section
    )
    assert sorted(round(100 * left / now, 1) for now, left in molecules) == [99.3, 99.4, 99.5]
    diverged = [
        [count(150, rule, **eligible(copy)) for rule in ("as_now", HELD, "gapless_5")]
        for copy in ("diverged_95", "diverged_90", "diverged_85")
    ]
    assert diverged == [[33, 33, 31], [30, 30, 24], [21, 18, 17]]
    assert "33, 33, and 31 at 95% identity, 30, 30, and 24 at 90%, and 21, 18, and 17" in section
    assert [count(length, "aligned_10", **eligible()) for length in LENGTHS] == [325, 303, 233]
    assert "325, 303, and 234 against 325, 303, and 233" in section

    # the forms: 384 introns for a sample, of which 2,208 for a read length have no copy
    shown = ("as_now", NOMINATED, HELD, "gapless_3", "gapless_5", "gapless_10")
    for length in LENGTHS:
        assert count(length, "as_now", "introns", **shifted()) == 3840
        assert count(length, "as_now", "introns", **shifted(copy="none")) == 2208
        for rule in CONDITIONS:
            assert count(length, rule, **shifted(copy="none")) == 0
            assert count(length, rule, **shifted(spanned=lambda name: name != "ten")) <= 13
        of_diverged = shifted(copy=lambda copy: copy.startswith("diverged"))
        assert count(length, "as_now", "introns", **of_diverged) == 480
    assert "Each sample has 384 such introns, 3,840 for a read length" in section
    seed_11 = [row for row in rows_of(76) if (row["seed"], row["condition"]) == ("11", "as_now")]
    assert sum(int(row["introns"]) for row in seed_11 if row["intron"] != "simulated") == 384
    of_identical = {
        150: [1056, 1050, 577, 195, 14, 1, 0],
        76: [1024, 1007, 547, 183, 13, 1, 0],
        45: [800, 654, 307, 107, 8, 0, 0],
    }
    fewer_spanning = []
    for length in LENGTHS:
        where = shifted(copy="identical", spanned="ten")
        found = [count(length, "as_now", "introns", **where)]
        found += [count(length, rule, **where) for rule in shown]
        assert found == of_identical[length]
        line = f"| {length} | {found[0]:,} | " + " | ".join(f"{n:,}" for n in found[1:]) + " |"
        assert line in section, line
        where = shifted(copy="identical", spanned=lambda name: name != "ten")
        fewer_spanning.append(count(length, "as_now", "introns", **where))
    assert fewer_spanning == [96, 128, 352]
    assert "with 96, 128, and 352 more from one with fewer spanning pairs" in section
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
    assert "(730 of 730, 630 of 630, and 282 of 282)" in section
    assert "still keeps 215, 175, and 71 of them" in section
    # what gapless_5 leaves, by the kind of copy and by the shift
    left = [count(length, "gapless_5", **shifted()) for length in LENGTHS]
    of_identical_copies = [
        count(length, "gapless_5", **shifted(copy="identical")) for length in LENGTHS
    ]
    assert (left, of_identical_copies) == ([17, 8, 0], [1, 1, 0])
    assert "**`gapless_5` leaves 17, 8, and 0 calls of 3,840, and all but one of the 17" in section

    def by_shift(length: int) -> list[int]:
        return [
            count(
                length,
                "gapless_5",
                **shifted(
                    intron=lambda name, size=size: name != "simulated" and name.endswith(f"_{size}")
                ),
            )
            for size in stage.SHIFTED_BY
        ]

    assert (by_shift(150), by_shift(76)) == ([10, 5, 2, 0], [6, 1, 1, 0])
    assert "10, 5, 2, and 0 with pairs of 150 bases for shifts of 1, 2, 4, and 8" in section
    assert "and 6, 1, 1, and 0 with pairs of 76" in section
    longer = [count(150, f"gapless_{flank}", **shifted()) for flank in (5, 6, 8, 10)]
    assert longer == [17, 15, 11, 10]
    assert "(17, 15, 11, and 10 calls at 5, 6, 8, and 10 with pairs of 150 bases)" in section
    # mapping to seventeen forms, before any rule
    with_forms = {"annotation": "with_shifted_forms", "intron": "simulated", "spanned": "ten"}
    with_forms["copy"] = lambda copy: copy != "none"
    assert [count(length, "as_now", **with_forms) for length in LENGTHS] == [338, 313, 232]
    assert "338, 313, and 232, against 338, 313, and 239" in section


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
        found = module.measure(mapped, K)
    published = {
        tuple(row[name] for name in KEYS[3:]): controls.numbers(row)
        for row in rows_of(76)
        if (row["seed"], row["annotation"]) == ("11", "with_shifted_forms")
    }
    assert set(found) == set(published)
    for key, counts in found.items():
        assert {name: counts[name] for name in module.COUNTS} == published[key], key
