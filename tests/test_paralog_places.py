"""The published tables of the paralog benchmark, and one sample of them."""

import importlib.util
import tempfile
from collections import Counter
from pathlib import Path

import pytest
import short_read_stage as stage

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "docs/dev/benchmarks/paralog_places.py"
FOLDER = REPO / "docs/dev/benchmarks/paralog_places"
LENGTHS = (150, 76, 45)
KEYS = ("read_length", "seed", "identity", "bwa", "places", "kind")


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


def total(read_length: int, identity: str, bwa: str, places: str, kind: str) -> dict[str, int]:
    (row,) = [
        row
        for row in rows_of(read_length)
        if (row["seed"], row["identity"], row["bwa"], row["places"], row["kind"])
        == ("total", identity, bwa, places, kind)
    ]
    return {name: int(value) for name, value in row.items() if name not in KEYS}


@pytest.mark.parametrize("read_length", LENGTHS)
def test_the_tables_were_made_as_their_heads_say_and_the_totals_are_sums(read_length):
    head = (FOLDER / f"calls_{read_length}.tsv").read_text().splitlines()[0]
    assert head.endswith(f"--seeds 11 12 13 14 15 --read-lengths {read_length}")
    sums: dict = {}
    for row in rows_of(read_length):
        assert row["read_length"] == str(read_length)
        if row["seed"] != "total":
            key = (row["identity"], row["bwa"], row["places"], row["kind"])
            sums.setdefault(key, Counter()).update(
                {name: int(value) for name, value in row.items() if name not in KEYS}
            )
    assert len(sums) == 3 * 2 * 2 * 4
    for key, counts in sums.items():
        assert counts == total(read_length, *key)


# pairs, identity: introns of the parents with ten spanning pairs, then right and wrong
# calls with the workflow's options, with bwa's defaults, and with defaults and tags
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
# with the workflow's options: molecules at both genes, and where they fit better
FITS = {
    (150, "0.99"): (1225, 960, 265, 0),
    (150, "0.95"): (1190, 1186, 4, 0),
    (150, "0.9"): (864, 864, 0, 0),
    (76, "0.99"): (996, 454, 541, 1),
    (76, "0.95"): (900, 870, 29, 1),
    (76, "0.9"): (470, 470, 0, 0),
    (45, "0.99"): (836, 299, 537, 0),
    (45, "0.95"): (611, 534, 76, 1),
    (45, "0.9"): (259, 256, 3, 0),
}


@pytest.mark.parametrize(("read_length", "identity"), sorted(QUOTED))
def test_the_numbers_that_the_readme_quotes(read_length, identity):
    spanning, *arms = QUOTED[(read_length, identity)]
    names = (
        ("workflow", "records"),
        ("bwa_defaults", "records"),
        ("bwa_defaults", "records_and_tags"),
    )
    for (bwa, places), (right, wrong) in zip(names, arms, strict=True):
        gene = total(read_length, identity, bwa, places, "gene_with_a_copy")
        paralog = total(read_length, identity, bwa, places, "paralog_of_it")
        assert (gene["with_10_spanning"], gene["called"], paralog["called"]) == (
            spanning,
            right,
            wrong,
        )
    fits = total(read_length, identity, "workflow", "records", "paralog_of_it")
    assert (
        fits["also_at_the_gene"],
        fits["fits_the_gene_better"],
        fits["fits_both_alike"],
        fits["fits_the_paralog_better"],
    ) == FITS[(read_length, identity)]
    # with the workflow's options bwa writes no XA tag, and the tags change nothing
    with_tags = total(read_length, identity, "workflow", "records_and_tags", "paralog_of_it")
    assert fits["records_with_XA"] == 0 and with_tags == fits
    for bwa, places in (*names, ("workflow", "records_and_tags")):
        # neither gene is called when neither has a copy, and SA places always have a record
        for kind in ("gene_without_a_copy", "paralog_of_none"):
            found = total(read_length, identity, bwa, places, kind)
            assert found["called"] == 0 and found["molecules"] <= 1
            assert found["SA_places_without_a_record"] == 0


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
        (row["places"], row["kind"]): {
            name: int(value) for name, value in row.items() if name not in KEYS
        }
        for row in rows_of(76)
        if (row["seed"], row["identity"], row["bwa"]) == ("11", "0.95", "bwa_defaults")
    }
    assert len(published) == 8
    for key, counts in found.items():
        assert {name: counts[name] for name in (*module.COUNTS, *module.MAPPING)} == published[key]
