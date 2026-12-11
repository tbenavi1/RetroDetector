"""The published tables of the controls for read bases aligned at a junction, the other
forms of a gene that they use, and one sample of them."""

import importlib.util
import tempfile
from collections import Counter
from pathlib import Path

import pytest
import short_read_stage as stage

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "docs/dev/benchmarks/anchored_support.py"
FOLDER = REPO / "docs/dev/benchmarks/anchored_support"
README = FOLDER / "README.md"
LENGTHS = (150, 76, 45)
KEYS = ("read_length", "seed", "annotation", "intron", "copy", "spanned", "condition")
CONDITIONS = (
    "as_now",
    "aligned_1",
    "aligned_5",
    "aligned_10",
    "not_crossed",
    "boundary_aligned",
    "junction_held",
    "aligned_1_and_not_crossed",
    "aligned_5_and_not_crossed",
    "aligned_5_and_boundary_aligned",
    "aligned_5_and_junction_held",
)
OTHER_FORMS = ("extra_exon", "longer_exon", "shorter_exon")


def load():
    spec = importlib.util.spec_from_file_location(SCRIPT.stem, SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def rows_of(length: int) -> list[dict[str, str]]:
    text = (FOLDER / f"controls_{length}.tsv").read_text()
    lines = [line for line in text.splitlines() if not line.startswith("#")]
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]


def numbers(row: dict[str, str]) -> dict[str, int]:
    return {name: int(value) for name, value in row.items() if name not in KEYS}


def totals(length: int, annotation: str, condition: str) -> list[dict[str, str]]:
    return [
        row
        for row in rows_of(length)
        if (row["seed"], row["annotation"], row["condition"]) == ("total", annotation, condition)
    ]


def right(length: int, condition: str, copy: str | None = None) -> int:
    """Called introns that a copy holds with ten spanning pairs, as simulated."""
    return sum(
        int(row["called"])
        for row in totals(length, "as_simulated", condition)
        if row["spanned"] == "ten" and copy in (None, row["copy"])
    )


def of_copies(length: int, condition: str, annotation: str = "as_simulated") -> int:
    """Molecules that count and span the junction by the simulator."""
    return sum(
        int(row["spanning_molecules"])
        for row in totals(length, annotation, condition)
        if row["intron"] == "simulated"
    )


def no_copy_holds(length: int, condition: str, kind: str, column: str = "called") -> int:
    """Calls, or another count, at the introns that only another form of a gene has."""
    return sum(
        int(row[column])
        for row in totals(length, "with_alternates", condition)
        if row["intron"].startswith(kind)
    )


def test_the_tables_were_made_as_their_heads_say_and_the_totals_are_sums():
    for length in LENGTHS:
        head = (FOLDER / f"controls_{length}.tsv").read_text().splitlines()[:2]
        assert head[0].endswith(f"--seeds 11 12 13 14 15 16 17 18 19 20 --read-lengths {length}")
        assert "bwa Version: 0.7.17" in head[1] and "samtools 1.16.1" in head[1]
        rows = rows_of(length)
        assert {row["read_length"] for row in rows} == {str(length)}
        assert {row["annotation"] for row in rows} == {"as_simulated", "with_alternates"}
        assert list(dict.fromkeys(row["condition"] for row in rows)) == list(CONDITIONS)
        sums: dict[tuple, Counter] = {}
        given = {}
        for row in rows:
            key = tuple(row[name] for name in KEYS[2:])
            if row["seed"] == "total":
                given[key] = numbers(row)
            else:
                sums.setdefault(key, Counter()).update(numbers(row))
        assert {key: dict(counts) for key, counts in sums.items()} == given
        # every group has all eleven conditions, with the same introns on each
        by_group: dict[tuple, dict[str, int]] = {}
        for key, counts in given.items():
            by_group.setdefault(key[:4], {})[key[4]] = counts["introns"]
        for found in by_group.values():
            assert list(found) == list(CONDITIONS) and len(set(found.values())) == 1


def test_no_condition_adds_anything_anywhere():
    for length in LENGTHS:
        now = {}
        for row in rows_of(length):
            key = tuple(row[name] for name in KEYS[:6])
            if row["condition"] == "as_now":
                now[key] = numbers(row)
        for row in rows_of(length):
            base = now[tuple(row[name] for name in KEYS[:6])]
            for name, value in numbers(row).items():
                assert value <= base[name], (row, name)
            assert int(row["spanning_molecules"]) <= int(row["molecules"])
            assert int(row["counting_rows"]) <= int(row["rows"])


def test_the_groups_of_the_two_annotations():
    for length in LENGTHS:
        simulated = totals(length, "as_simulated", "as_now")
        assert {row["intron"] for row in simulated} == {"simulated"}
        # 849 introns of the first transcripts in ten samples, in both annotations
        assert sum(int(row["introns"]) for row in simulated) == 849
        others = totals(length, "with_alternates", "as_now")
        assert sum(int(row["introns"]) for row in others if row["intron"] == "simulated") == 849
        by_kind = Counter()
        for row in others:
            if row["intron"] != "simulated":
                kind, _, size = row["intron"].rpartition("_")
                by_kind[kind] += int(row["introns"])
                assert int(size) in (stage.ALTERNATE_EXONS if kind == "extra_exon" else (3, 6))
                # no copy holds a junction that only another form has
                assert row["spanning_molecules"] == "0"
        assert by_kind == {"extra_exon": 480, "longer_exon": 240, "shorter_exon": 240}
        # a gene without a copy has no row, in either annotation
        for annotation in ("as_simulated", "with_alternates"):
            for row in totals(length, annotation, "as_now"):
                if row["spanned"] == "none":
                    assert (row["rows"], row["called"]) == ("0", "0"), row


def test_what_the_conditions_cost():
    text = README.read_text()
    eligible = {
        length: sum(
            int(row["introns"])
            for row in totals(length, "as_simulated", "as_now")
            if row["spanned"] == "ten"
        )
        for length in LENGTHS
    }
    assert eligible == {150: 339, 76: 324, 45: 277}
    table = {
        150: (339, 338, 338, 336, 335, 325),
        76: (324, 313, 313, 313, 312, 303),
        45: (277, 239, 239, 239, 239, 233),
    }
    for length, line in table.items():
        assert f"| {length} | " + " | ".join(map(str, line)) + " |" in text
        assert right(length, "as_now") == line[1]
        for name in ("aligned_1", "aligned_5", "not_crossed"):
            assert right(length, name) == line[2]
            # and not one molecule of a copy
            assert of_copies(length, name) == of_copies(length, "as_now")
        for name in ("aligned_1_and_not_crossed", "aligned_5_and_not_crossed"):
            assert right(length, name) == line[2]
        for name in ("boundary_aligned", "aligned_5_and_boundary_aligned"):
            assert right(length, name) == line[3]
        for name in ("junction_held", "aligned_5_and_junction_held"):
            assert right(length, name) == line[4]
        assert right(length, "aligned_10") == line[5]
        # no intron outside the eligible set is called, under any condition
        for name in CONDITIONS:
            for row in totals(length, "as_simulated", name):
                assert row["spanned"] == "ten" or row["called"] == "0"
    now = [of_copies(length, "as_now") for length in LENGTHS]
    assert now == [7933, 6537, 4808]
    counted = [
        sum(int(row["molecules"]) for row in totals(length, "as_simulated", "as_now"))
        for length in LENGTHS
    ]
    assert counted == [7934, 6537, 4811]
    assert "1 of 7,934, 0 of 6,537, and 3 of 4,811" in text
    lost = [
        of_copies(length, "as_now") - of_copies(length, "boundary_aligned") for length in LENGTHS
    ]
    assert lost == [56, 15, 5] and "56 of 7,933" in text and "15 of 6,537" in text
    assert "5 of 4,808" in text and "rests on 76 molecules" in text
    lost = [of_copies(length, "as_now") - of_copies(length, "aligned_10") for length in LENGTHS]
    assert lost == [349, 213, 112] and "349, 213, and 112 molecules" in text
    by_copy = [right(150, "aligned_10", copy) for copy in ("identical", "diverged_95")]
    by_copy += [right(150, "aligned_10", copy) for copy in ("diverged_90", "diverged_85")]
    assert by_copy == [254, 31, 25, 15]
    assert [right(150, "as_now", f"diverged_{n}") for n in (95, 90, 85)] == [33, 30, 21]
    assert right(150, "boundary_aligned", "diverged_85") == 19
    assert "254 of 254 for identical copies, 31 of 33 at 95%, 25 of 30 at 90%, and 15 of 21" in text
    # the eligible introns that are not called now are of diverged copies
    for length in LENGTHS:
        identical = [
            row
            for row in totals(length, "as_simulated", "as_now")
            if (row["copy"], row["spanned"]) == ("identical", "ten")
        ]
        assert all(row["introns"] == row["called"] for row in identical)
    assert "1, 11, and 38" in text


def test_what_the_conditions_remove():
    text = README.read_text()
    table = {
        150: {
            "as_now": (166, 92, 93),
            "aligned_1": (67, 92, 93),
            "aligned_5": (9, 54, 93),
            "aligned_10": (0, 0, 91),
            "not_crossed": (142, 83, 93),
            "boundary_aligned": (24, 13, 92),
            "aligned_5_and_not_crossed": (4, 45, 93),
            "aligned_5_and_boundary_aligned": (2, 7, 92),
            "aligned_5_and_junction_held": (2, 7, 29),
        },
        76: {
            "as_now": (116, 85, 78),
            "aligned_1": (58, 85, 78),
            "aligned_5": (5, 48, 78),
            "aligned_10": (0, 0, 78),
            "not_crossed": (98, 76, 78),
            "boundary_aligned": (17, 13, 78),
            "aligned_5_and_not_crossed": (0, 39, 78),
            "aligned_5_and_boundary_aligned": (0, 7, 78),
            "aligned_5_and_junction_held": (0, 7, 27),
        },
        45: {
            "as_now": (21, 55, 16),
            "aligned_1": (21, 55, 16),
            "aligned_5": (3, 31, 16),
            "aligned_10": (0, 0, 16),
            "not_crossed": (18, 48, 16),
            "boundary_aligned": (3, 4, 16),
            "aligned_5_and_not_crossed": (0, 24, 16),
            "aligned_5_and_boundary_aligned": (0, 1, 16),
            "aligned_5_and_junction_held": (0, 1, 3),
        },
    }
    for length, lines in table.items():
        for name, expected in lines.items():
            found = tuple(no_copy_holds(length, name, kind) for kind in OTHER_FORMS)
            assert found == expected, (length, name)
            cells = [f"**{n}**" for n in expected] if name == "as_now" else map(str, expected)
            assert f"| {length} | `{name}` | " + " | ".join(cells) + " |" in text
        assert (
            no_copy_holds(length, "junction_held", "shorter_exon")
            == (lines["aligned_5_and_junction_held"][2])
        )
    assert "351 with pairs of 150 bases, 279 with 76, and 92 with 45" in text
    assert "from 93, 78, and 16 to 29, 27, and 3" in text
    assert "33, 27, and 10 of the 258, 201, and 76" in text
    assert "leave 9, 7, and 1 of 258, 201, and 76" in text
    assert "518 of 535 removed" in text and "519 of 722" in text
    for line in (
        "| 150 | 338, then 336 | 258, then 9 | 93, then 92 | 351, then 101 |",
        "| 76 | 312, then 312 | 201, then 7 | 78, then 78 | 279, then 85 |",
        "| 45 | 229, then 229 | 76, then 1 | 16, then 16 | 92, then 17 |",
    ):
        assert line in text
    assert "249 of 258, 194 of 201, and 75 of 76" in text
    assert "2 of 338, 0 of 313, and 0 of 239 right calls" in text
    # the longer exon of 3 bases under a minimum of five, and under the two tests together
    kept = [no_copy_holds(length, "aligned_5", "longer_exon_3") for length in LENGTHS]
    assert kept == [49, 43, 26] and "(49, 43, and 26 calls)" in text
    for name in ("boundary_aligned", "aligned_5_and_boundary_aligned", "junction_held"):
        kept = [no_copy_holds(length, name, "longer_exon_3") for length in LENGTHS]
        assert kept == [7, 7, 1]
    assert [
        no_copy_holds(length, "aligned_5_and_boundary_aligned", "longer_exon_6")
        for length in LENGTHS
    ] == [0, 0, 0]
    # the calls that do not stand beside an intron of a copy with ten spanning pairs
    beside = []
    made_from_ten = []
    for length in LENGTHS:
        others = [
            row
            for row in totals(length, "with_alternates", "as_now")
            if row["intron"] != "simulated"
        ]
        beside.append(sum(int(row["called"]) for row in others if row["spanned"] != "ten"))
        made_from_ten.append(sum(int(row["introns"]) for row in others if row["spanned"] == "ten"))
    assert beside == [0, 1, 2] and "all but 1 and 2 of those calls" in text
    assert made_from_ten == [394, 382, 328] and "394, 382, and 328 of the 960" in text
    # what mapping to up to four forms does before any condition
    with_forms = [of_copies(length, "as_now", "with_alternates") for length in LENGTHS]
    assert with_forms == [7933, 6473, 4594] and "7,933, 6,473, and 4,594" in text
    calls = [
        sum(
            int(row["called"])
            for row in totals(length, "with_alternates", "as_now")
            if (row["intron"], row["spanned"]) == ("simulated", "ten")
        )
        for length in LENGTHS
    ]
    assert calls == [338, 312, 229] and "338, 312, and 229 against 338, 313, and 239" in text


GTF = (
    'chr1\tsim\texon\t101\t200\t.\t+\t.\tgene_id "a"; transcript_id "ta";\n'
    'chr1\tsim\texon\t301\t400\t.\t+\t.\tgene_id "a"; transcript_id "ta";\n'
    'chr1\tsim\texon\t1001\t1100\t.\t+\t.\tgene_id "a"; transcript_id "ta";\n'
    'chr1\tsim\texon\t2131\t2230\t.\t-\t.\tgene_id "b"; transcript_id "tb";\n'
    'chr1\tsim\texon\t2001\t2100\t.\t-\t.\tgene_id "b"; transcript_id "tb";\n'
    'chr1\tsim\texon\t3001\t3100\t.\t+\t.\tgene_id "c"; transcript_id "tc";\n'
)


def test_the_other_forms_of_a_gene(tmp_path):
    gtf, out = tmp_path / "in.gtf", tmp_path / "out.gtf"
    gtf.write_text(GTF)
    made = stage.add_alternates(gtf, out)
    lines = out.read_text().splitlines()
    assert lines[:6] == GTF.splitlines()

    def exons(name: str) -> list[tuple[int, int]]:
        found = [line.split("\t") for line in lines if f'transcript_id "{name}"' in line]
        return [(int(fields[3]), int(fields[4])) for fields in found]

    # the first gene takes 3 bases and an exon of 6, the second 6 bases and one of 12
    assert exons("ta.longer") == [(101, 200), (298, 400), (1001, 1100)]
    assert exons("ta.shorter") == [(101, 200), (304, 400), (1001, 1100)]
    assert exons("ta.extra") == [(101, 200), (301, 400), (698, 703), (1001, 1100)]
    assert exons("tb.longer") == [(2001, 2100), (2125, 2230)]
    assert exons("tb.shorter") == [(2001, 2100), (2137, 2230)]
    # an intron of 30 bases has no room for an exon of 12 and 15 bases on each side
    assert exons("tb.extra") == [] and exons("tc.longer") == []
    assert {line.split("\t")[6] for line in lines if '"tb.' in line} == {"-"}
    assert [(entry["transcript_id"], entry["kind"], entry["size"]) for entry in made] == [
        ("ta.longer", "longer_exon", 3),
        ("ta.shorter", "shorter_exon", 3),
        ("ta.extra", "extra_exon", 6),
        ("ta.extra", "extra_exon", 6),
        ("tb.longer", "longer_exon", 6),
        ("tb.shorter", "shorter_exon", 6),
    ]
    assert [entry["intron"] for entry in made] == [
        ("chr1", 201, 297),
        ("chr1", 201, 303),
        ("chr1", 401, 697),
        ("chr1", 704, 1000),
        ("chr1", 2101, 2124),
        ("chr1", 2101, 2136),
    ]
    assert [entry["made_from"] for entry in made] == [
        ("chr1", 201, 300),
        ("chr1", 201, 300),
        ("chr1", 401, 1000),
        ("chr1", 401, 1000),
        ("chr1", 2101, 2130),
        ("chr1", 2101, 2130),
    ]
    assert {entry["gene_id"] for entry in made} == {"a", "b"}
    with pytest.raises(ValueError, match="two annotations"):
        stage.map_reads(tmp_path / "sample", 1, second_transcripts=True, alternates=True)


def test_one_sample_comes_out_as_published():
    if stage.missing_tools():
        pytest.skip("needs bwa and samtools")
    module = load()
    with tempfile.TemporaryDirectory() as folder:
        mapped = stage.map_reads(
            Path(folder) / "sample",
            11,
            alternates=True,
            short_read_length=76,
            diverged_copies=module.DIVERGED,
            diverged_indels=module.INDEL_SHARE,
        )
        found = module.measure(mapped)
    published = {
        tuple(row[name] for name in KEYS[3:]): numbers(row)
        for row in rows_of(76)
        if (row["seed"], row["annotation"]) == ("11", "with_alternates")
    }
    assert set(found) == set(published)
    for key, counts in found.items():
        assert {name: counts[name] for name in module.COUNTS} == published[key], key
