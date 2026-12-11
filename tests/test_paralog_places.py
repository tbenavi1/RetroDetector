"""The published tables of the paralog benchmark, and one sample of them."""

import importlib.util
import tempfile
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

import pytest
import short_read_stage as stage

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "docs/dev/benchmarks/paralog_places.py"
FOLDER = REPO / "docs/dev/benchmarks/paralog_places"
LENGTHS = (150, 76, 45)
IDENTITIES = ("0.99", "0.95", "0.9")
KEYS = ("read_length", "seed", "identity", "bwa", "places", "counted", "kind")
PACKAGE = "as_the_package"
ARMS = (("workflow", "records"), ("bwa_defaults", "records"), ("bwa_defaults", "records_and_tags"))


def load():
    spec = importlib.util.spec_from_file_location(SCRIPT.stem, SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def rows_of(read_length: int) -> list[dict[str, str]]:
    path = FOLDER / f"calls_{read_length}.tsv"
    lines = [line for line in path.read_text().splitlines() if not line.startswith("#")]
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]


def numbers(row: dict[str, str]) -> dict[str, int]:
    return {name: int(value) for name, value in row.items() if name not in KEYS}


def total(
    read_length: int, identity: str, bwa: str, places: str, kind: str, counted: str = PACKAGE
) -> dict[str, int]:
    (row,) = [
        row
        for row in rows_of(read_length)
        if (row["seed"], row["identity"], row["bwa"], row["places"], row["counted"], row["kind"])
        == ("total", identity, bwa, places, counted, kind)
    ]
    return numbers(row)


@pytest.mark.parametrize("read_length", LENGTHS)
def test_the_tables_were_made_as_their_heads_say_and_the_totals_are_sums(read_length):
    head = (FOLDER / f"calls_{read_length}.tsv").read_text().splitlines()[0]
    assert head.endswith(f"--seeds 11 12 13 14 15 --read-lengths {read_length}")
    sums: dict = {}
    for row in rows_of(read_length):
        assert row["read_length"] == str(read_length)
        if row["seed"] != "total":
            key = (row["identity"], row["bwa"], row["places"], row["kind"], row["counted"])
            sums.setdefault(key, Counter()).update(numbers(row))
    assert len(sums) == 3 * 2 * 2 * 4 * 5
    for (identity, bwa, places, kind, counted), counts in sums.items():
        assert counts == total(read_length, identity, bwa, places, kind, counted)


@pytest.mark.parametrize("read_length", LENGTHS)
def test_what_the_readme_says_of_every_sample(read_length):
    for row in rows_of(read_length):
        found = numbers(row)
        gene = row["kind"] == "gene_with_a_copy"
        # every called intron of a parent is eligible: none that the copy retains with
        # fewer than ten spanning pairs, and none that the copy does not hold
        assert found["retained_below_called"] == 0 and found["not_retained_called"] == 0
        assert found["called"] == (found["eligible_called"] if gene else found["called"])
        assert found["eligible"] == found["eligible_called"] + found["eligible_missed"]
        assert (found["eligible"] > 0) == gene
        # neither gene is called when neither has a copy
        if row["kind"] in ("gene_without_a_copy", "paralog_of_none"):
            assert found["called"] == 0
        # a place of an SA tag always had a record, and no place was named by two tags
        assert found["SA_places_without_a_record"] == 0 and found["XA_places_named_again"] == 0
        # no molecule had two mates that disagreed
        assert found["mates_disagree_by_edit"] == 0
        assert found["mates_disagree_by_edit_and_clips"] == 0
        # as the package counts, nothing is called and no molecule counts with the
        # records and not with the tags. Under a rule a tag can take a call away: the
        # place that it adds can be a better fit at another gene
        assert found["pairs_with_records_only"] == 0
        if row["counted"] == PACKAGE:
            assert found["called_with_records_only"] == 0
        if row["places"] == "records":
            assert all(found[name] == 0 for name in found if "_with_tags_" in name)
            assert found["called_with_records_too"] == 0
        else:
            assert (
                found["called"] == found["called_with_records_too"] + found["called_with_tags_only"]
            )
        if row["bwa"] == "workflow":
            # with the workflow's options bwa writes no XA tag, and the tags change nothing
            assert found["records_with_XA"] == 0 and found["XA_places_added"] == 0
            assert found["called_with_tags_only"] == 0 and found["pairs_with_tags_only"] == 0
        if row["counted"] != PACKAGE:
            assert all(found[name] == 0 for name in found if "_by_edit" in name)
            assert found["only_here"] == 0 and found["of_a_copy_there"] == 0
        else:
            fits = ("here_better", "alike", "elsewhere_better")
            for measure in ("edit", "edit_and_clips"):
                at_two = sum(found[f"{name}_by_{measure}"] for name in fits)
                assert found["only_here"] + at_two == found["molecules"]


# pairs, identity: eligible introns of the parents, then right and wrong calls with the
# workflow's options, with bwa's defaults, and with defaults and tags
QUOTED = {
    (150, "0.99"): (69, (69, 69), (66, 0), (69, 69)),
    (150, "0.95"): (69, (69, 67), (69, 0), (69, 13)),
    (150, "0.9"): (69, (69, 39), (69, 0), (69, 0)),
    (76, "0.99"): (56, (56, 56), (43, 0), (56, 56)),
    (76, "0.95"): (56, (56, 46), (56, 0), (56, 17)),
    (76, "0.9"): (56, (56, 17), (56, 0), (56, 1)),
    (45, "0.99"): (46, (46, 46), (28, 1), (46, 43)),
    (45, "0.95"): (46, (46, 27), (44, 0), (46, 10)),
    (45, "0.9"): (46, (46, 7), (46, 0), (46, 1)),
}
# with the workflow's options, the molecules that count at a paralog: all, those that fit
# their own gene better, alike, the paralog better, and those with no row at the gene
FITS = {
    (150, "0.99"): (1225, 960, 265, 0, 0),
    (150, "0.95"): (1190, 1186, 4, 0, 0),
    (150, "0.9"): (864, 864, 0, 0, 0),
    (76, "0.99"): (996, 454, 541, 1, 0),
    (76, "0.95"): (900, 870, 29, 1, 0),
    (76, "0.9"): (473, 470, 0, 0, 3),
    (45, "0.99"): (836, 299, 537, 0, 0),
    (45, "0.95"): (611, 534, 76, 1, 0),
    (45, "0.9"): (262, 256, 3, 0, 3),
}
# bwa's defaults, records and tags against records: introns of the parents called with
# both and with the tags only, of the paralogs with the tags only, and the pairs of a
# molecule and an intron that count, of a parent and of a paralog, with both and tags only
CHANGES = {
    (150, "0.99"): ((66, 3), 69, (1194, 31), (31, 1194)),
    (150, "0.95"): ((69, 0), 13, (1223, 2), (2, 294)),
    (150, "0.9"): ((69, 0), 0, (1225, 0), (0, 2)),
    (76, "0.99"): ((43, 13), 56, (857, 139), (139, 857)),
    (76, "0.95"): ((56, 0), 17, (993, 3), (3, 394)),
    (76, "0.9"): ((56, 0), 1, (996, 0), (0, 36)),
    (45, "0.99"): ((28, 18), 42, (633, 205), (205, 585)),
    (45, "0.95"): ((44, 2), 10, (817, 21), (21, 269)),
    (45, "0.9"): ((46, 0), 1, (838, 0), (0, 36)),
}
# the two rules with the workflow's options and records, by the edit distance and the
# clipped bases: right and wrong with ties for both, and with ties for neither
RULES = {
    (150, "0.99"): ((69, 13), (53, 0)),
    (150, "0.95"): ((69, 0), (68, 0)),
    (150, "0.9"): ((69, 0), (69, 0)),
    (76, "0.99"): ((56, 24), (19, 0)),
    (76, "0.95"): ((56, 1), (54, 0)),
    (76, "0.9"): ((56, 0), (56, 0)),
    (45, "0.99"): ((46, 25), (16, 0)),
    (45, "0.95"): ((46, 1), (40, 0)),
    (45, "0.9"): ((46, 0), (46, 0)),
}
# the cells that differ by the edit distance alone
BY_EDIT_ALONE = {
    (45, "0.95", "without_elsewhere_better"): (45, 1),
    (45, "0.9", "here_best"): (45, 0),
}


@pytest.mark.parametrize(("read_length", "identity"), sorted(QUOTED))
def test_the_numbers_that_the_readme_quotes(read_length, identity):
    eligible, *arms = QUOTED[(read_length, identity)]
    for (bwa, places), (right, wrong) in zip(ARMS, arms, strict=True):
        gene = total(read_length, identity, bwa, places, "gene_with_a_copy")
        paralog = total(read_length, identity, bwa, places, "paralog_of_it")
        assert (gene["eligible"], gene["eligible_called"], paralog["called"]) == (
            eligible,
            right,
            wrong,
        )
        # every wrong call has its partner called, with the one exception that is named
        lone = (read_length, identity, bwa, places) == (45, "0.99", "bwa_defaults", "records")
        assert paralog["called"] - paralog["called_with_its_pair"] == (1 if lone else 0)
        # the molecules at a paralog are pairs of the copy of its gene, but for two rows
        others = {(76, "0.9", "workflow"): 3, (45, "0.9", "workflow"): 3}
        assert paralog["molecules"] - paralog["of_a_copy_there"] == others.get(
            (read_length, identity, bwa), 0
        )
    fits = total(read_length, identity, "workflow", "records", "paralog_of_it")
    assert (
        fits["molecules"],
        fits["elsewhere_better_by_edit"],
        fits["alike_by_edit"],
        fits["here_better_by_edit"],
        fits["only_here"],
    ) == FITS[(read_length, identity)]
    # the clipped bases move at most two molecules of a row
    moved = sum(
        abs(fits[f"{name}_by_edit"] - fits[f"{name}_by_edit_and_clips"])
        for name in ("here_better", "alike", "elsewhere_better")
    )
    assert moved <= 4  # a molecule that moves is counted where it leaves and where it comes
    # with the workflow's options the two counts are the same in every column of calls
    with_tags = total(read_length, identity, "workflow", "records_and_tags", "paralog_of_it")
    same = {name: value for name, value in with_tags.items() if "_with_" not in name}
    assert same == {name: value for name, value in fits.items() if "_with_" not in name}

    both, paralogs_new, parent_pairs, paralog_pairs = CHANGES[(read_length, identity)]
    gene = total(read_length, identity, "bwa_defaults", "records_and_tags", "gene_with_a_copy")
    paralog = total(read_length, identity, "bwa_defaults", "records_and_tags", "paralog_of_it")
    assert (gene["called_with_records_too"], gene["called_with_tags_only"]) == both
    assert paralog["called_with_tags_only"] == paralogs_new
    assert (gene["pairs_with_records_too"], gene["pairs_with_tags_only"]) == parent_pairs
    assert (paralog["pairs_with_records_too"], paralog["pairs_with_tags_only"]) == paralog_pairs

    for rule, expected in zip(
        ("without_elsewhere_better", "here_best"), RULES[(read_length, identity)], strict=True
    ):
        for measure in ("edit_and_clips", "edit"):
            counted = f"{rule}_by_{measure}"
            gene = total(read_length, identity, "workflow", "records", "gene_with_a_copy", counted)
            paralog = total(read_length, identity, "workflow", "records", "paralog_of_it", counted)
            wanted = expected
            if measure == "edit":
                wanted = BY_EDIT_ALONE.get((read_length, identity, rule), expected)
            assert (gene["eligible_called"], paralog["called"]) == wanted
            assert gene["eligible"] == eligible


def test_a_call_at_an_intron_that_is_not_eligible_is_no_right_call():
    """The review's case: a parent with two introns, of which the copy retains the first
    alone. A call at the second is not counted as the call at the first would be."""
    module = load()
    kinds = module.KINDS
    first, second = ("g", "c", "1", "9"), ("g", "c", "20", "29")
    of_paralog = ("p", "c", "101", "109")
    truth = SimpleNamespace(
        introns={
            kinds[0]: {first, second},
            kinds[1]: {of_paralog},
            kinds[2]: set(),
            kinds[3]: set(),
        },
        eligible={first},
        retained={first},
        partner={first: of_paralog, second: None, of_paralog: first},
    )
    right = module.tally(truth, {first}, {first: 12})[kinds[0]]
    assert (right["eligible_called"], right["eligible_missed"], right["not_retained_called"]) == (
        1,
        0,
        0,
    )
    wrong = module.tally(truth, {second}, {second: 12})[kinds[0]]
    assert (wrong["called"], wrong["eligible_called"], wrong["eligible_missed"]) == (1, 0, 1)
    assert wrong["not_retained_called"] == 1 and wrong["molecules"] == 12
    # an intron that the copy retains and that fewer than ten pairs span
    truth.eligible = set()
    below = module.tally(truth, {first}, {})[kinds[0]]
    assert (below["eligible"], below["eligible_called"], below["retained_below_called"]) == (
        0,
        0,
        1,
    )
    # the paralog's intron is called with its partner only when the partner is called
    truth.eligible = {first}
    found = module.tally(truth, {first, of_paralog}, {})
    assert found[kinds[1]]["called_with_its_pair"] == 1
    assert found[kinds[0]]["called_with_its_pair"] == 1
    assert module.tally(truth, {of_paralog}, {})[kinds[1]]["called_with_its_pair"] == 0


def test_one_sample_comes_out_as_published():
    if stage.missing_tools():
        pytest.skip("needs bwa and samtools")
    module = load()
    identity = 0.95
    paralogs = tuple((label, identity) for label in module.ABSENT)
    paralogs += (("none", identity),) * module.WITHOUT_A_COPY
    with tempfile.TemporaryDirectory() as folder:
        mapped = stage.map_reads(
            Path(folder) / "sample",
            11,
            transcript_options=(),
            short_read_length=76,
            paralogs=paralogs,
        )
        found = module.measure(mapped)
    published = {
        (row["places"], row["counted"], row["kind"]): numbers(row)
        for row in rows_of(76)
        if (row["seed"], row["identity"], row["bwa"]) == ("11", "0.95", "bwa_defaults")
    }
    assert len(published) == 2 * 5 * 4
    assert set(found) == set(published)
    for key, counts in found.items():
        assert {name: counts[name] for name in (*module.COUNTS, *module.MAPPING)} == published[key]
