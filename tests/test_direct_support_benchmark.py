"""``docs/dev/benchmarks/direct_support.py``: the classes of a row at a junction, the
other annotated forms of an intron, the three published tables, and one sample of them."""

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
    spanning = published("spanning.tsv")
    assert tuple(molecules[0]) == module.MOLECULE_COLUMNS
    assert tuple(introns[0]) == module.INTRON_COLUMNS
    assert tuple(spanning[0]) == module.SPANNING_COLUMNS
    assert {row["scenario"] for row in introns} == set(module.SCENARIOS)
    # the total of a line is the sum of its seeds, in each of the three tables
    for table, keys, counts in (
        (molecules, ("scenario", "form", "origin", "class"), ("molecules",)),
        (introns, ("scenario", "form", "copies"), module.INTRON_COUNTS),
        (spanning, ("scenario", "form", "copy"), module.SPANNING_COUNTS),
    ):
        by_seed, by_total = Counter(), Counter()
        for row in table:
            for name in counts:
                key = (*(row[key] for key in keys), name)
                (by_total if row["seed"] == "total" else by_seed)[key] += int(row[name])
        assert by_seed == by_total, keys
        assert {row["seed"] for row in table} == {"11", "12", "13", "14", "15", "total"}
    readme = (FOLDER / "README.md").read_text()

    def calls(scenario: str, forms: tuple[str, ...]) -> list[int]:
        rows = [r for r in totals(introns, scenario=scenario, copies="exact") if r["form"] in forms]
        assert len(rows) == len(forms)
        return [sum(int(row[name]) for row in rows) for name in ("introns", *CALLS)]

    # exact copies, at their own boundary and at a boundary that no copy has
    assert calls("exact_copies", ("annotated",)) == [137, 135, 135, 135, 135, 135, 0]
    assert calls("exact_copies_noisy_reads", ("annotated",)) == [137, 130, 130, 130, 130, 129, 0]
    assert calls("exact_copies", OFF) == [160, 160, 160, 82, 27, 1, 30]
    assert calls("exact_copies_noisy_reads", OFF) == [160, 152, 152, 78, 26, 1, 29]
    for line in (
        "| 0.2% changed | Of the copy | 135 of 137 | 135 | 135 | 135 | 135 |",
        "| 0.2% changed | 4 or 8 bases off | 160 of 160 | 160 | 82 | 27 | 1 |",
        "| 3% changed | Of the copy | 130 of 137 | 130 | 130 | 130 | 129 |",
        "| 3% changed | 4 or 8 bases off | 152 of 160 | 152 | 78 | 26 | 1 |",
    ):
        assert line in readme, line
    # the columns are counts of their own, and the texts say so
    assert "**The columns are counted apart:**" in readme
    assert "**Each column is a count of its own.**" in SCRIPT.read_text()
    # the direction decides: forms with fewer bases than the copy, and forms with more
    fewer, more = calls("exact_copies", OFF[:2]), calls("exact_copies", OFF[2:])
    assert fewer[1:6] == [80, 80, 80, 25, 1] and more[1:6] == [80, 80, 2, 2, 0]
    assert "calls 80 of the 80 forms that have fewer bases than the copy, and 2 of the 80" in readme
    assert "`junction_held` calls 25 of the 80 forms with fewer bases and 2 of the 80" in readme
    assert "calls 1 and 0.** The 27 of `junction_held` include that 1." in readme
    assert calls("exact_copies", ("start_minus_4",))[5] == 1
    assert "four forms each of 40 pairs of a gene and a seed" in readme
    # the class for a possible shift is at one of the four forms
    assert calls("exact_copies", ("start_plus_4",))[6] == 30
    assert "at 30 of the 40 introns" in readme and "none of the other 120" in readme
    # one pair at a form with eight bases more has the class, below ten molecules
    (one,) = totals(
        molecules,
        scenario="exact_copies",
        form="start_plus_8",
        origin="exact",
        **{"class": "possible_shift"},
    )
    assert one["molecules"] == "1"
    plan = (REPO / "docs/dev/PLAN.md").read_text()
    assert "(30 of 40 introns), and one pair at a form with eight more has it" in plan

    def pairs(scenario: str, form: str = "annotated", copy: str = "exact") -> list[int]:
        (row,) = totals(spanning, scenario=scenario, form=form, copy=copy)
        return [int(row[name]) for name in module.SPANNING_COUNTS]

    def with_a_row(scenario: str) -> Counter:
        rows = totals(molecules, scenario=scenario, form="annotated", origin="exact")
        return Counter({row["class"]: int(row["molecules"]) for row in rows})

    # every pair of a read of an exact copy and a junction that it holds has a row, so
    # the pairs with a row are all the pairs, and the two tables agree
    for scenario, every, passing in (
        ("exact_copies", 3624, [3621, 3614, 3582]),
        ("exact_copies_noisy_reads", 3647, [3580, 3544, 3044]),
    ):
        assert pairs(scenario) == [every, every, every, *passing]
        count = with_a_row(scenario)
        held = count["gapless"] + count["held"]
        assert [held + count["inserted"], held, count["gapless"]] == passing
        assert sum(count.values()) == every and count["left_out"] == 0
        assert f"{every:,} of {every:,}" in readme
    without_a_row = [
        pairs(scenario, form)[0] - pairs(scenario, form)[1]
        for scenario in ("exact_copies", "exact_copies_noisy_reads")
        for form in OFF
    ]
    assert max(without_a_row) == 7 and "up to 7 of about a thousand pairs have no row" in readme
    # a pair never passes a rule without a row, and each rule is narrower than the last
    for row in spanning:
        counts = [int(row[name]) for name in module.SPANNING_COUNTS]
        assert counts == sorted(counts, reverse=True), row

    def shares(scenario: str) -> list[float]:
        every, *_rest, boundary, held, gapless = pairs(scenario)
        return [round(100 * count / every, 1) for count in (gapless, held, boundary)]

    assert shares("exact_copies") == [98.8, 99.7, 99.9]
    assert "3,582 of 3,624 (98.8%) pass `gapless` with 0.2% of the bases changed" in readme
    assert shares("exact_copies_noisy_reads") == [83.5, 97.2, 98.2]
    assert "3,044 of 3,647 (83.5%) pass, against 97.2% for `junction_held` and 98.2%" in readme
    assert "Among the pairs at annotated junctions where the read holds ten bases" in readme
    # diverged copies at their own boundary: what was kept, and no cause given
    kept = {
        row["copies"]: tuple(int(row[name]) for name in CALLS[1:5])
        for row in totals(introns, scenario="diverged_copies", form="annotated")
        if row["copies"] in ("0.9", "0.95", "0.99")
    }
    assert kept == {"0.9": (10, 10, 10, 9), "0.95": (14, 14, 14, 10), "0.99": (14, 14, 14, 14)}
    assert "`gapless` kept 33 of the 38 calls at junctions of diverged copies" in readme
    assert "9 of 10 at a target identity of 0.9, 10 of 14 at 0.95, and 14 of 14 at 0.99" in readme
    assert "The two looser conditions kept all 38." in readme
    assert "is one possible cause of a loss. The benchmark does not test that" in readme
    for text in (readme, (REPO / "docs/dev/PLAN.md").read_text()):
        assert "loses that junction under" not in text
    # the copy that loses its only call
    lost = [
        row
        for row in introns
        if (row["scenario"], row["seed"], row["copies"]) == ("diverged_copies", "14", "0.95")
    ]
    assert len(lost) == 5 and all(row["introns"] == "1" for row in lost)
    assert [row["called_gapless"] for row in lost] == ["0"] * 5
    (here,) = [row for row in lost if row["form"] == "annotated"]
    assert (here["called_as_now"], here["called_junction_held"]) == ("1", "1")
    of_it = [
        (row["class"], row["molecules"])
        for row in molecules
        if (row["scenario"], row["seed"], row["form"], row["origin"])
        == ("diverged_copies", "14", "annotated", "0.95")
    ]
    assert of_it == [("held", "31")]
    assert (
        "has one junction, with 31 pairs of the class `held` and none that is `gapless`" in readme
    )
    # what is left over was left out by the genome stage wherever it has a row
    without = [row for row in molecules if row["origin"] == module.NO_COPY]
    assert without and {row["class"] for row in without} == {"left_out"}
    left = {
        row["scenario"]: row["molecules"]
        for row in totals(molecules, form="annotated", origin=module.NO_COPY)
    }
    assert (left["exact_copies"], left["exact_copies_noisy_reads"]) == ("78", "99")
    assert "(78 at annotated junctions with 0.2% changed, 99 with 3%)" in readme
    # the gene that lost an intron is a control of its own
    (control,) = totals(introns, scenario="exact_copies", form="annotated", copies=module.CONTROL)
    assert [control[name] for name in ("introns", *CALLS[1:5])] == ["5", "3", "3", "3", "3"]
    assert "3 of its 5 introns are called at the annotated form under every rule" in readme
    # each rule is narrower than the last
    for row in introns:
        counts = [int(row[name]) for name in CALLS[1:5]]
        assert counts == sorted(counts, reverse=True), row


def test_one_sample_is_the_published_one(tmp_path):
    pytest.importorskip("mappy", reason="needs minimap2's Python module")
    module = load()
    molecules, introns, pairs = module.one_sample(tmp_path, 11, {})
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
    for row in published("spanning.tsv"):
        if (row["scenario"], row["seed"]) == ("exact_copies", "11"):
            for name in module.SPANNING_COUNTS:
                assert pairs[(row["form"], row["copy"], name)] == int(row[name]), (row, name)
