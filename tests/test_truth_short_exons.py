"""A gene with an exon of 9 bases, through both truth-set scripts with a real aligner.

Run 004 aligned the fly transcripts to the assembly they are annotated on. Of the 651
junctions that did not come out with their intron at their gene, 530 lie next to an
exon of fewer than 20 bases. This file builds the smallest genome that shows why, and
checks what the scripts make of it: the rows are written as the aligner shows them, the
junctions of the short exon are set aside, and a copy of the gene is still found
through its other junction.

The "reference" holds the gene. The "sample" holds the gene and a copy of the spliced
transcript, 6,000 bases away.
"""

from __future__ import annotations

import json
import random
import subprocess
import sys
from types import SimpleNamespace

import pytest
from assembly_truth import EQX, SCRIPT, flank_alignments, read_rows, run_locus_script
from conftest import ALL_CHAINS, sam_lines_from_minimap2

from retrodetector.annotation import prepare_annotation

EXONS = (300, 9, 300, 300)
ASIDE = "short_adjacent_exon"
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def bases(rng: random.Random, length: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


def build(root, seed: int, strand: str) -> str:
    """Write the two assemblies and the annotation, and return the spliced transcript."""
    rng = random.Random(seed)
    exons = [bases(rng, length) for length in EXONS]
    introns = ["GT" + bases(rng, 600) + "AG" for _ in EXONS[1:]]
    gene = exons[0] + "".join(
        intron + exon for intron, exon in zip(introns, exons[1:], strict=True)
    )
    transcript = "".join(exons)
    before, between, after = (bases(rng, 6000) for _ in range(3))
    placed = gene if strand == "+" else gene.translate(COMPLEMENT)[::-1]
    (root / "reference.fa").write_text(f">c\n{before}{placed}{between}{after}\n")
    copy = transcript + "A" * 30
    (root / "sample.fa").write_text(f">c\n{before}{placed}{between}{copy}{after}\n")
    # the exons as they lie on the forward strand
    lengths = EXONS if strand == "+" else EXONS[::-1]
    position, lines = len(before), []
    for number, length in enumerate(lengths):
        lines.append(
            f"c\tsim\texon\t{position + 1}\t{position + length}\t.\t{strand}\t.\t"
            'gene_id "g"; transcript_id "t";\n'
        )
        position += length + (len(introns[0]) if number < len(lengths) - 1 else 0)
    (root / "annotation.gtf").write_text("".join(lines))
    prepare_annotation(root / "reference.fa", root / "annotation.gtf", root / "ref")
    # the annotation must describe the gene as it was built: the transcript that
    # prepare-annotation splices from the genome is the one that is aligned below
    lines = (root / "ref/annotation/annotation.multiexon.fa").read_text().splitlines()
    assert "".join(lines[1:]) == transcript
    return transcript


def both_scripts(root, transcript: str) -> SimpleNamespace:
    """Junction rows and places of both assemblies, and each one's places in the other."""
    import mappy

    table = root / "ref/annotation/annotation.junctions.tsv"
    rows, places, alleles, summaries = {}, {}, {}, {}
    for name in ("reference", "sample"):
        # the seed setting of run 004, with every chain kept, as minimap2 -P
        aligner = mappy.Aligner(
            str(root / f"{name}.fa"),
            preset="splice",
            best_n=100,
            extra_flags=ALL_CHAINS | EQX,
            k=11,
            w=3,
        )
        reads = [SimpleNamespace(name="t", sequence=transcript.encode())]
        command = [sys.executable, str(SCRIPT), str(table), str(root / f"truth.{name}")]
        if name == "reference":
            command.append("--annotated-assembly")
        subprocess.run(
            command, input="".join(sam_lines_from_minimap2(aligner, reads)), text=True, check=True
        )
        rows[name] = read_rows(root / f"truth.{name}.junctions.tsv")
        done = run_locus_script(
            "places", root / f"truth.{name}.junctions.tsv", root / f"{name}.fa", root / name
        )
        assert done.returncode == 0, done.stderr
        places[name] = read_rows(root / f"{name}.places.tsv")
    for source, other in (("sample", "reference"), ("reference", "sample")):
        flanks = root / f"{source}.flanks.fa"
        if not places[source]:
            alleles[source] = []
            continue
        (root / "own.sam").write_text(flank_alignments(root / f"{source}.fa", flanks))
        (root / "other.sam").write_text(flank_alignments(root / f"{other}.fa", flanks))
        prefix = root / f"{source}_at_{other}"
        done = run_locus_script(
            "compare",
            root / f"{source}.places.tsv",
            prefix,
            "--own-sam",
            root / "own.sam",
            "--other-sam",
            root / "other.sam",
            "--source-assembly",
            root / f"{source}.fa",
            "--other-assembly",
            root / f"{other}.fa",
            "--other-junctions",
            root / f"truth.{other}.junctions.tsv",
            "--other-places",
            root / f"{other}.places.tsv",
        )
        assert done.returncode == 0, done.stderr
        alleles[source] = read_rows(root / f"{prefix}.alleles.tsv")
        summaries[source] = json.loads((root / f"{prefix}.summary.json").read_text())
    return SimpleNamespace(rows=rows, places=places, alleles=alleles, summaries=summaries)


# With these seeds the aligner does three different things with the 9 bases at the
# gene: it lays them beside the exon after them (the second junction then has no gap),
# beside the exon before them (the first junction has none), or it leaves them out (no
# row for either junction).
@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize(("seed", "without_gap"), [(0, "2"), (5, "1"), (3, None)])
def test_a_short_exon_at_the_gene_and_in_a_copy(tmp_path, seed, without_gap, strand):
    pytest.importorskip("mappy", reason="needs minimap2's Python module")
    found = both_scripts(tmp_path, build(tmp_path, seed, strand))

    # the gene, on the assembly it is annotated on
    at_gene = {row["junction_index"]: row for row in found.rows["reference"]}
    assert all(row["at_annotated_locus"] == "yes" for row in at_gene.values())
    third = at_gene["3"]
    assert (third["state"], third["set_aside"]) == ("intron_like", ".")
    assert (third["left_exon_short"], third["right_exon_short"]) == ("no", "no")
    # What the aligner shows for the two junctions of the short exon. None of these
    # rows is right, and one of them says that the gene has lost an intron.
    shown = {index: at_gene[index]["state"] for index in ("1", "2") if index in at_gene}
    if without_gap is None:
        assert shown == {}
    else:
        other = "2" if without_gap == "1" else "1"
        assert shown == {without_gap: "no_intron", other: "other_gap"}
        assert {at_gene[index]["set_aside"] for index in shown} == {ASIDE}
        assert at_gene["1"]["right_exon_short"] == at_gene["2"]["left_exon_short"] == "internal"
    # every place of the reference is that error, and every one is set aside
    assert len(found.places["reference"]) == (0 if without_gap is None else 1)
    assert {place["set_aside"] for place in found.places["reference"]} <= {ASIDE}
    assert {place["at_annotated_locus"] for place in found.places["reference"]} <= {"yes"}

    # the sample: the same at the gene, and the copy
    copies = [place for place in found.places["sample"] if place["set_aside"] == "."]
    (copy,) = copies
    assert (copy["members"], copy["members_set_aside"]) == ("t:1,2,3", "t:1,2")
    assert (copy["junctions"], copy["junctions_not_set_aside"]) == ("3", "1")
    assert len(found.places["sample"]) == len(found.places["reference"]) + 1
    in_copy = [row for row in found.rows["sample"] if int(row["left_position"]) > 14000]
    assert [(row["junction_index"], row["state"]) for row in in_copy] == [
        ("1", "no_intron"),
        ("2", "no_intron"),
        ("3", "no_intron"),
    ]
    assert [row["set_aside"] for row in in_copy] == [ASIDE, ASIDE, "."]

    # the copy is absent from the reference, and that is the one answer that counts
    by_place = {row["place_id"]: row for row in found.alleles["sample"]}
    assert (by_place[copy["place_id"]]["state"], by_place[copy["place_id"]]["set_aside"]) == (
        "empty",
        ".",
    )
    summary = found.summaries["sample"]
    assert summary["places_set_aside"] == len(found.places["reference"])
    counted = {state: count for state, count in summary["states_not_set_aside"].items() if count}
    assert counted == {"empty": 1}
    # The error at the gene is made in both assemblies, so its place is "occupied" in
    # the other one, in both directions. Without the rule these were places shared by
    # the two assemblies. With it they are on their lines and in no count.
    for source in ("sample", "reference"):
        errors = [row for row in found.alleles[source] if row["set_aside"] == ASIDE]
        assert len(errors) == len(found.places["reference"])
        assert {row["state"] for row in errors} <= {"occupied"}
    if found.alleles["reference"]:
        counted = found.summaries["reference"]["states_not_set_aside"]
        assert set(counted.values()) == {0}


# ---- the table of constructed genes by exon length

BENCHMARK = SCRIPT.parents[1] / "benchmarks/short_exons.py"


def load_benchmark():
    import importlib.util

    spec = importlib.util.spec_from_file_location("short_exons", BENCHMARK)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def published() -> tuple[list[int], dict[tuple, dict[str, int]]]:
    """The seeds of the published table, and its counts by introns, sites, k, w, and length."""
    lines = (BENCHMARK.parent / "short_exons/by_length.tsv").read_text().splitlines()
    seeds = [int(seed) for seed in lines[0].split("--seeds ")[1].split()]
    header = lines[2].split("\t")
    table = {}
    for line in lines[3:]:
        row = dict(zip(header, line.split("\t"), strict=True))
        key = (row["introns"], row["sites"], int(row["k"]), int(row["w"]), int(row["exon_length"]))
        table[key] = {name: int(row[name]) for name in header[5:]}
    return seeds, table


@pytest.mark.parametrize(
    "cell",
    [
        ("short", "consensus", 11, 3, 12),
        ("long", "consensus", 13, 5, 30),
        ("short", "bare", 11, 3, 20),
        ("long", "bare", 13, 5, 22),
    ],
)
def test_the_published_table_by_exon_length_holds_this_cell(tmp_path, cell):
    pytest.importorskip("mappy", reason="needs minimap2's Python module")
    benchmark = load_benchmark()
    seeds, table = published()
    introns, sites, k, w, length = cell
    counts = dict.fromkeys(benchmark.OUTCOMES, 0)
    for seed in seeds:
        counts[benchmark.outcome(seed, length, sites, introns, k, w, tmp_path)] += 1
    assert {"genomes": len(seeds), **counts} == table[cell]


LENGTHS_CITED = (12, 16, 18, 19, 20, 21, 22, 24, 26, 28, 30, 40)


def test_what_the_published_table_by_exon_length_is_cited_for():
    """The numbers in DESIGN.md, read from the table."""
    seeds, table = published()
    assert len(seeds) == 40 and len(table) == 2 * 2 * 2 * 14
    exact = {
        (introns, sites): [
            table[(introns, sites, 11, 3, length)]["both_exact"] for length in LENGTHS_CITED
        ]
        for introns in ("short", "long")
        for sites in ("consensus", "bare")
    }
    assert exact[("short", "consensus")] == [0, 4, 16, 26, 35, 34, 37, 39, 39, 40, 40, 40]
    assert exact[("short", "bare")] == [0, 0, 0, 1, 5, 12, 18, 29, 38, 37, 40, 40]
    assert exact[("long", "consensus")] == [0, 5, 18, 25, 33, 34, 37, 39, 40, 40, 40, 40]
    assert exact[("long", "bare")] == [0, 0, 0, 5, 5, 14, 14, 32, 38, 37, 39, 40]
    # in these runs, both junctions with an intron always meant both at the exact bases
    assert {counts["both_with_intron"] for counts in table.values()} == {0}
    # and the two seed settings gave the same counts on every line
    for (introns, sites, _k, _w, length), counts in table.items():
        assert counts == table[(introns, sites, 11, 3, length)]
    # every genome is in one of the outcomes
    for counts in table.values():
        assert sum(counts.values()) - counts["genomes"] == counts["genomes"]


def test_the_two_kinds_of_site_differ_in_the_site_alone():
    """The comparison of splice sites holds everything else the same."""
    benchmark = load_benchmark()
    for seed, length in ((0, 12), (1, 20), (7, 30)):
        for introns in ("short", "long"):
            bare = benchmark.build(seed, length, "bare", introns)
            consensus = benchmark.build(seed, length, "consensus", introns)
            # the same transcript, the same places, and genomes of the same length that
            # differ at 14 bases of each intron at most (GT and AG are in both)
            assert (bare[1], bare[3]) == (consensus[1], consensus[3])
            assert len(bare[0]) == len(consensus[0])
            differing = sum(a != b for a, b in zip(bare[0], consensus[0], strict=True))
            assert 0 < differing <= 28
        short, long = (benchmark.build(seed, length, "bare", kind) for kind in ("short", "long"))
        assert short[1] == long[1] and len(long[0]) > len(short[0])
    # where the junctions are is what the rows are compared with: on the forward
    # strand the base before the junction is the one before the intron
    genome, transcript, table, truth = benchmark.build(0, 12, "consensus", "short")
    first = table.splitlines()[1].split("\t")
    assert truth[0] == {
        "strand": "+",
        "left": int(first[6]) - 1,
        "right": int(first[7]) + 1,
        "gap": int(first[8]),
    }
    assert genome[truth[0]["left"] - 200 : truth[0]["left"]] == transcript[:200]
    assert genome[truth[0]["left"] : truth[0]["left"] + 6] == "GTAAGT"
    genome, transcript, table, truth = benchmark.build(1, 12, "consensus", "short")
    first = table.splitlines()[1].split("\t")
    assert (truth[0]["strand"], truth[0]["left"], truth[0]["right"]) == (
        "-",
        int(first[7]) + 1,
        int(first[6]) - 1,
    )


def test_a_failed_run_of_the_script_stops_the_benchmark(tmp_path, monkeypatch):
    """Found by the review agent: the result of the genome before could be read as the
    result of a genome for which the junction script had failed."""
    pytest.importorskip("mappy", reason="needs minimap2's Python module")
    benchmark = load_benchmark()
    assert benchmark.outcome(0, 30, "consensus", "short", 11, 3, tmp_path) == "both_exact"
    assert (tmp_path / "out.junctions.tsv").exists()
    monkeypatch.setattr(benchmark, "SCRIPT", tmp_path / "no_such_script.py")
    with pytest.raises(subprocess.CalledProcessError):
        benchmark.outcome(0, 12, "consensus", "short", 11, 3, tmp_path)
    # and the table of the genome before is gone
    assert not (tmp_path / "out.junctions.tsv").exists()
