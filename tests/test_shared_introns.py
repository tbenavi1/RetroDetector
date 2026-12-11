"""Two transcripts that share an intron: the published tables and one sample of them."""

import importlib.util
import os
import tempfile
from collections import Counter
from pathlib import Path

import pytest
import short_read_stage as stage

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "docs/dev/benchmarks/shared_introns.py"
FOLDER = REPO / "docs/dev/benchmarks/shared_introns"
OTHER = REPO / "docs/dev/benchmarks/short_read_genome_evidence"
LENGTHS = (150, 76, 45)
KEYS = ("read_length", "seed", "arm", "kind")
SHARED = "shared_by_two_transcripts"


def load():
    spec = importlib.util.spec_from_file_location(SCRIPT.stem, SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def rows_of(path: Path) -> list[dict[str, str]]:
    lines = [line for line in path.read_text().splitlines() if not line.startswith("#")]
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]


def published(read_length: int, seed: str) -> dict[tuple[str, str], dict[str, int]]:
    return {
        (row["arm"], row["kind"]): {
            name: int(value) for name, value in row.items() if name not in KEYS
        }
        for row in rows_of(FOLDER / f"calls_{read_length}.tsv")
        if row["seed"] == seed
    }


@pytest.mark.parametrize(("on_the_second", "at_every"), [(0, 0), (1, 1), (10, 10)])
def test_a_junction_without_a_row_has_no_pair(on_the_second, at_every):
    """The case of the second review: ten spanning pairs with a row at the first of two
    junctions of an intron, and none, one, or ten of them with a row at the second."""
    spanning = {f"p{number}" for number in range(10)}
    second = {f"p{number}" for number in range(on_the_second)}
    assert load().pairs_at(spanning, [spanning, second]) == {
        "in_junction_evidence_at_the_intron": 10,
        "in_junction_evidence_most_at_one_junction": 10,
        "in_junction_evidence_at_every_junction": at_every,
    }
    assert set(load().pairs_at(spanning, []).values()) == {0}


@pytest.mark.parametrize("read_length", LENGTHS)
def test_the_tables_were_made_as_their_heads_say_and_the_totals_are_sums(read_length):
    path = FOLDER / f"calls_{read_length}.tsv"
    head = path.read_text().splitlines()[0]
    assert head.endswith(f"--seeds 11 12 13 14 15 --read-lengths {read_length}")
    sums: dict = {}
    for row in rows_of(path):
        assert row["read_length"] == str(read_length)
        if row["seed"] != "total":
            counts = sums.setdefault((row["arm"], row["kind"]), Counter())
            counts.update({name: int(value) for name, value in row.items() if name not in KEYS})
    assert sums == published(read_length, "total") and len(sums) == 6


@pytest.mark.parametrize("read_length", LENGTHS)
def test_the_control_is_the_other_benchmark(read_length):
    """With one transcript the introns, the calls, and the pairs are those of the
    benchmark of short pairs, which other code counts."""
    name = "rules_45.tsv" if read_length == 45 else "rules.tsv"
    (other,) = [
        row
        for row in rows_of(OTHER / name)
        if row["read_length"] == str(read_length)
        and row["seed"] == "total"
        and row["group"] == "absent_no_reference_copy"
        and row["rule"] == "genome_evidence, probe 10"
    ]
    here = published(read_length, "total")
    one = here[("one_transcript", "of_one_transcript")]
    assert here[("one_transcript", SHARED)]["introns"] == 0
    assert one["introns"] == int(other["junctions"]) == 74
    assert one["with_10_spanning"] == int(other["junctions_with_10_spanning"])
    assert one["called_by_a_junction"] == int(other["junctions_called"])
    assert one["called_by_the_intron"] == int(other["junctions_called"])
    assert one["spanning"] == int(other["spanning"])
    assert one["in_junction_evidence_at_the_intron"] == int(other["spanning_counted"])


@pytest.mark.parametrize(
    ("read_length", "with_ten", "pairs", "by_a_junction_with_defaults", "with_defaults"),
    [
        # with bwa's defaults: the pairs at the junction with the most, and at every junction
        (150, 52, 917, 24, (586, 0)),
        (76, 44, 768, 17, (490, 0)),
        (45, 32, 622, 10, (388, 0)),
    ],
)
def test_the_numbers_that_the_documents_quote(
    read_length, with_ten, pairs, by_a_junction_with_defaults, with_defaults
):
    """README.md of the benchmark, genome_evidence.rst, and PLAN.md."""
    here = published(read_length, "total")
    workflow, defaults = (
        here[("two_transcripts", SHARED)],
        here[("two_transcripts_bwa_defaults", SHARED)],
    )
    for arm in (workflow, defaults):
        assert (arm["introns"], arm["with_10_spanning"], arm["spanning"]) == (56, with_ten, pairs)
        # the row for the intron: every pair once, and a call wherever ten pairs span
        assert arm["in_junction_evidence_at_the_intron"] == pairs
        assert arm["called_by_the_intron"] == with_ten
    # the workflow's options: every pair is a molecule of both junctions
    assert workflow["called_by_a_junction"] == with_ten
    assert workflow["in_junction_evidence_most_at_one_junction"] == pairs
    assert workflow["in_junction_evidence_at_every_junction"] == pairs
    # bwa's defaults: the pairs are divided, and junctions lose their call
    assert defaults["called_by_a_junction"] == by_a_junction_with_defaults
    assert (
        defaults["in_junction_evidence_most_at_one_junction"],
        defaults["in_junction_evidence_at_every_junction"],
    ) == with_defaults
    # the introns of one transcript are the same in the two arms
    assert (
        here[("two_transcripts", "of_one_transcript")]
        == here[("two_transcripts_bwa_defaults", "of_one_transcript")]
    )
    assert here[("two_transcripts", "of_one_transcript")]["introns"] == 18


def test_the_introns_of_one_transcript_that_are_called():
    called = [
        published(length, "total")[("two_transcripts", "of_one_transcript")]["called_by_the_intron"]
        for length in LENGTHS
    ]
    assert called == [17, 13, 13]


def test_a_second_transcript_for_genes_of_three_exons(tmp_path):
    gtf = tmp_path / "a.gtf"
    line = 'c\ts\texon\t{}\t{}\t.\t+\t.\tgene_id "{}"; transcript_id "{}";'
    gtf.write_text(
        "\n".join(
            [line.format(1, 10, "g1", "t1"), line.format(21, 30, "g1", "t1")]
            + [line.format(start, start + 9, "g2", "t2") for start in (101, 201, 151)]
        )
        + "\n"
    )
    assert stage.add_second_transcripts(gtf, tmp_path / "b.gtf") == 1
    added = (tmp_path / "b.gtf").read_text().splitlines()[5:]
    # the gene of two exons gets none, and the other one loses its first exon in the genome
    assert [row.split("\t")[3] for row in added] == ["151", "201"]
    assert all('transcript_id "t2.b"' in row and 'gene_id "g2"' in row for row in added)


def test_the_published_table_holds_one_sample_with_the_defaults_of_bwa():
    """One sample of the arm where the pairs are divided, made again."""
    missing = stage.missing_tools()
    if missing:
        message = f"needs {' and '.join(missing)} on the PATH"
        if os.environ.get("RETRODETECTOR_REQUIRE_ALIGNERS"):
            pytest.fail(f"RETRODETECTOR_REQUIRE_ALIGNERS is set, and this {message}")
        pytest.skip(message)
    module = load()
    with tempfile.TemporaryDirectory() as folder:
        mapped = stage.map_reads(
            Path(folder) / "sample",
            11,
            second_transcripts=True,
            transcript_options=(),
            short_read_length=76,
        )
        found = module.measure(mapped)
    wanted = published(76, "11")
    for kind in module.KINDS:
        measured = {name: found[kind][name] for name in module.COLUMNS}
        assert measured == wanted[("two_transcripts_bwa_defaults", kind)]
    shared = wanted[("two_transcripts_bwa_defaults", SHARED)]
    assert shared["called_by_a_junction"] < shared["called_by_the_intron"]
