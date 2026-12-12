"""``docs/dev/benchmarks/direct_support.py``: the classes of a row at a junction, the
other annotated forms of an intron, the published tables, and one sample of them."""

import csv
import importlib.util
import re
from collections import Counter
from pathlib import Path

import pytest
import test_aligned_at_junction as aligned

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "docs/dev/benchmarks/direct_support.py"
FOLDER = REPO / "docs/dev/benchmarks/direct_support"
COMMAND = "# docs/dev/benchmarks/direct_support.py --seeds 11 12 13 14 15\n"
OFF = ("start_minus_8", "start_minus_4", "start_plus_4", "start_plus_8")
CALLS = ("with_10_reads_of_a_copy", "called_as_now", "called_boundary_aligned")
CALLS += ("called_junction_held", "called_gapless", "with_10_possible_shift")


def load(path: Path = SCRIPT):
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def published(name: str) -> list[dict[str, str]]:
    with open(FOLDER / name, newline="") as handle:
        assert handle.readline() == COMMAND
        assert handle.readline().startswith("# mappy ")
        return list(csv.DictReader(handle, delimiter="\t"))


def test_a_stretch_without_a_gap_that_holds_the_junction():
    gapless = load().gapless
    assert gapless("60M", 1, 20) == (20, 40)
    assert gapless("5S15M1X4M40M3S", 1, 20) == (20, 40)  # a substitution is no gap
    assert gapless("20M4I40M", 1, 20) == (0, 0)  # inserted between the two bases
    assert gapless("19M4I41M", 1, 20) == (1, 40)  # and one base before them
    assert gapless("15M4I45M", 1, 20) == (5, 40)
    assert gapless("20M4D36M", 1, 20) == (0, 0)
    assert gapless("21M2D39M", 1, 20) == (20, 1)
    assert gapless("10M2N10M", 1, 10) == (0, 0)
    assert gapless("60M", 30, 20) == (0, 0)  # the record begins after the junction
    assert gapless("20M", 1, 20) == (0, 0)  # and this one ends at it
    assert gapless("21M", 1, 20) == (20, 1)


def test_the_classes_are_those_of_run_014_with_direct_in_three():
    module = load()
    inspect = load(REPO / "docs/dev/run-specs/014/inspect_draw.py")
    measure = aligned.load().measure
    expected = {
        "200M": "gapless",
        "95M1X104M": "gapless",
        "97M2I103M": "held",  # an insertion three bases before the junction
        "100M3D97M": "possible_shift",
        "103M3D94M": "held",  # a deletion three bases after it
        "105M3D92M": "gapless",  # and one five bases after it
        "100M4I96M": "inserted",
        "96M4D100M": "possible_shift",
        "99M2D99M": "crossed",
        "99M2N99M": "crossed",
        "90M9D101M": "other",
        "100M8D92M": "other",
    }
    for cigar, name in expected.items():
        at = measure(cigar, 1, 100, 10)
        block = module.gapless(cigar, 1, 100)
        assert module.class_of(at, "elsewhere", block) == name, cigar
        assert module.class_of(at, "parent_with_intron", block) == "left_out"
        of_run_014 = inspect.class_of(at, "elsewhere")
        direct = name in ("gapless", "held", "inserted")
        assert of_run_014 == ("direct" if direct else name), cigar
    assert module.FLANK == inspect.FLANK == 5
    assert module.CLASSES[-4:] == inspect.CLASSES[-4:]


def test_the_other_forms_of_an_intron():
    module = load()

    def exon(start: int, end: int, strand: str, transcript: str) -> str:
        about = f'gene_id "g{transcript}"; transcript_id "{transcript}";'
        return f"chr1\tsim\texon\t{start}\t{end}\t.\t{strand}\t.\t{about}"

    gtf = "\n".join(
        [
            exon(101, 200, "+", "tx1"),
            exon(301, 400, "+", "tx1"),
            exon(501, 600, "+", "tx1"),
            exon(1101, 1200, "-", "tx2"),
            exon(1301, 1400, "-", "tx2"),
        ]
    )
    junctions = [
        {"transcript_id": "tx1", "junction_index": "1", "intron_start": "201"},
        {"transcript_id": "tx1", "junction_index": "2", "intron_start": "401"},
        {"transcript_id": "tx2", "junction_index": "1", "intron_start": "1201"},
    ]
    lines = module.other_forms(gtf, junctions, {"tx1": 2, "tx2": 1}).splitlines()
    assert len(lines) == 4 * 3 + 4 * 2
    ends: dict[str, list[tuple[str, str]]] = {}
    for line in lines:
        fields = line.split("\t")
        name = re.search(r'transcript_id "([^"]+)"', fields[8]).group(1)
        assert f'gene_id "g{name.split(".")[0]}"' in fields[8]
        ends.setdefault(name, []).append((fields[3], fields[4]))
    assert set(ends) == {f"{t}.{form}" for t in ("tx1", "tx2") for form in OFF}
    # the exon before the intron in the genome ends that many bases later, on either
    # strand, and nothing else moves
    assert ends["tx1.start_plus_4"] == [("101", "200"), ("301", "404"), ("501", "600")]
    assert ends["tx1.start_minus_8"] == [("101", "200"), ("301", "392"), ("501", "600")]
    assert ends["tx2.start_plus_8"] == [("1101", "1208"), ("1301", "1400")]
    assert ends["tx2.start_minus_4"] == [("1101", "1196"), ("1301", "1400")]
    with pytest.raises(SystemExit, match="no exon ends at 250"):
        module.other_forms(gtf, [{**junctions[0], "intron_start": "251"}], {"tx1": 1})
    short = gtf.replace("\t301\t400\t", "\t376\t400\t")
    with pytest.raises(SystemExit, match="too short for the shift"):
        module.other_forms(short, junctions, {"tx1": 2})


def totals(table, **where) -> list[dict[str, str]]:
    return [
        row
        for row in table
        if row["seed"] == "total" and all(row[name] == value for name, value in where.items())
    ]


def test_the_published_tables_and_what_the_readme_says_of_them():
    module = load()
    molecules, introns = published("molecules.tsv"), published("introns.tsv")
    assert tuple(molecules[0]) == module.MOLECULE_COLUMNS
    assert tuple(introns[0]) == module.INTRON_COLUMNS
    assert {row["scenario"] for row in introns} == set(module.SCENARIOS)
    # the total of a line is the sum of its seeds
    by_seed, by_total = Counter(), Counter()
    for row in molecules:
        key = (row["scenario"], row["form"], row["origin"], row["class"])
        (by_total if row["seed"] == "total" else by_seed)[key] += int(row["molecules"])
    assert by_seed == by_total
    assert {row["seed"] for row in molecules} == {"11", "12", "13", "14", "15", "total"}
    readme = (FOLDER / "README.md").read_text()

    def calls(scenario: str, forms: tuple[str, ...]) -> list[int]:
        rows = [r for r in totals(introns, scenario=scenario, copies="exact") if r["form"] in forms]
        assert len(rows) == len(forms)
        return [sum(int(row[name]) for row in rows) for name in CALLS]

    # exact copies, at their own boundary and at a boundary that no copy has
    assert calls("exact_copies", ("annotated",)) == [135, 135, 135, 135, 135, 0]
    assert calls("exact_copies_noisy_reads", ("annotated",)) == [130, 130, 130, 130, 129, 0]
    assert calls("exact_copies", OFF) == [160, 160, 82, 27, 1, 30]
    assert calls("exact_copies_noisy_reads", OFF) == [152, 152, 78, 26, 1, 29]
    for line in (
        "| The boundary of the copy | 0.2% changed | 135 of 135 | 135 | 135 | 135 |",
        "| The boundary of the copy | 3% changed | 130 of 130 | 130 | 130 | 129 |",
        "| A boundary 4 or 8 bases off | 0.2% changed | 160 of 160 | 82 | 27 | 1 |",
        "| A boundary 4 or 8 bases off | 3% changed | 152 of 152 | 78 | 26 | 1 |",
    ):
        assert line in readme, line
    # every form with fewer bases than the copy is called under the nominated condition
    assert calls("exact_copies", OFF[:2])[:3] == [80, 80, 80] and "All 80 such introns" in readme
    assert calls("exact_copies", ("start_minus_4",))[4] == 1
    # the class for a possible shift is at one of the four forms
    assert calls("exact_copies", ("start_plus_4",))[5] == 30
    assert "at 30 of the 40 introns" in readme and "none of the other 120" in readme

    def share(scenario: str) -> tuple[int, int, float, float, float]:
        rows = totals(molecules, scenario=scenario, form="annotated", origin="exact")
        count = Counter({row["class"]: int(row["molecules"]) for row in rows})
        every = sum(count.values())
        held = count["gapless"] + count["held"]
        shares = (count["gapless"], held, held + count["inserted"])
        return (count["gapless"], every, *(round(100 * n / every, 1) for n in shares))

    assert share("exact_copies") == (3582, 3624, 98.8, 99.7, 99.9)
    assert "3,582 of 3,624 reads of an exact copy are gapless there (98.8%)" in readme
    assert share("exact_copies_noisy_reads") == (3044, 3647, 83.5, 97.2, 98.2)
    assert "3,044 of 3,647 are (83.5%)" in readme
    assert "`junction_held` keeps 97.2% and `boundary_aligned` 98.2%" in readme
    # diverged copies at their own boundary
    kept = {
        row["copies"]: tuple(int(row[name]) for name in CALLS[1:5])
        for row in totals(introns, scenario="diverged_copies", form="annotated")
        if row["copies"] in ("0.9", "0.95", "0.99")
    }
    assert kept == {"0.9": (10, 10, 10, 9), "0.95": (14, 14, 14, 10), "0.99": (14, 14, 14, 14)}
    assert "9 of 10 keep their call at an identity of 0.9, 10 of 14 at 0.95, and 14 of 14" in readme
    assert "The two looser conditions keep all 38." in readme
    # no read without a copy of the junction counts anywhere
    without = [row for row in molecules if row["origin"] == module.NO_COPY]
    assert without and {row["class"] for row in without} == {"left_out"}
    # no condition can call an intron that is not called now, and each is narrower
    for row in introns:
        counts = [int(row[name]) for name in CALLS[1:5]]
        assert counts == sorted(counts, reverse=True), row


def test_one_sample_is_the_published_one(tmp_path):
    pytest.importorskip("mappy", reason="needs minimap2's Python module")
    module = load()
    molecules, introns = module.one_sample(tmp_path, 11, {})
    said = {
        (row["form"], row["origin"], row["class"]): int(row["molecules"])
        for row in published("molecules.tsv")
        if (row["scenario"], row["seed"]) == ("exact_copies", "11")
    }
    assert dict(molecules) == said
    for row in published("introns.tsv"):
        if (row["scenario"], row["seed"]) == ("exact_copies", "11"):
            for name in module.INTRON_COUNTS:
                assert introns[(row["form"], row["copies"], name)] == int(row[name]), (row, name)
