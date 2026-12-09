#!/usr/bin/env python3
"""How short can an exon be before an aligner misplaces it at the gene itself?

Run 004 aligned the fly transcripts to the assembly they are annotated on. Of the 651
junctions that did not come out with their intron at their gene, 530 lie next to an
exon of fewer than 20 bases. ``docs/dev/truth-sets/assembly_junctions.py`` therefore sets
a junction aside when one of its two exons is that short. This script asks where the
trouble ends, on constructed genes, so that the length of 20 is not taken on trust.

Each genome is random sequence with one gene of three exons: 200 bases, ``L`` bases,
and 200 bases. There is no copy of the gene, so the only right answer is both
junctions with their introns. The spliced transcript is aligned to the genome with
mappy (preset ``splice``, every chain kept), the junction script reads the alignments
with ``--short-exon 0`` so that nothing is set aside, and the rows at the gene are
counted. Even seeds put the gene on the forward strand and odd seeds on the reverse.

    python docs/dev/benchmarks/short_exons.py --seeds $(seq 0 39) \\
        --out docs/dev/benchmarks/short_exons/by_length.tsv

``sites``
    ``bare``: each intron is GT, 300 to 900 random bases, and AG, as in the simulation
    of ``retrodetector simulate``. ``consensus``: each intron is GTAAGT, 50 to 150
    random bases, and TTTTCTTTTCAG, which is nearer to a real intron of the fly: short,
    with a splice site that an aligner's model of splice sites can recognize.
``both_with_intron``
    Genomes in which both junctions have one row, in the state ``intron_like``.
``a_junction_without_its_intron``
    Genomes with a ``no_intron`` row for one of the two junctions: the gene looks as if
    it had lost an intron. This is the error that makes a false place.
``no_row``
    Genomes without a row for either junction. The aligner left the exon out, and the
    junction script writes no row for a junction next to an exon that is not aligned.
``other``
    Anything else.

The unit is one genome. This is a constructed case and no estimate for a real genome:
it says how the outcome depends on the length of the exon and on the splice sites, and
nothing about how often either occurs.
"""

from __future__ import annotations

import argparse
import csv
import random
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

REPOSITORY = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPOSITORY / "tests"))

from assembly_truth import EQX, SCRIPT  # noqa: E402
from conftest import ALL_CHAINS, sam_lines_from_minimap2  # noqa: E402

LENGTHS = (4, 8, 12, 16, 18, 19, 20, 21, 22, 24, 26, 28, 30, 40)
SEEDS = ((11, 3), (13, 5))
OUTCOMES = ("both_with_intron", "a_junction_without_its_intron", "no_row", "other")
COMPLEMENT = str.maketrans("ACGT", "TGCA")
HEADER = (
    "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
    "intron_start\tintron_end\tintron_length\n"
)


def bases(rng: random.Random, length: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


def build(seed: int, length: int, sites: str) -> tuple[str, str, str]:
    """(genome, spliced transcript, junction table) for one gene."""
    rng = random.Random(f"{sites}:{length}:{seed}")
    strand = "+" if seed % 2 == 0 else "-"
    exons = [bases(rng, 200), bases(rng, length), bases(rng, 200)]
    if sites == "bare":
        introns = ["GT" + bases(rng, rng.randint(300, 900)) + "AG" for _ in range(2)]
    else:
        introns = ["GTAAGT" + bases(rng, rng.randint(50, 150)) + "TTTTCTTTTCAG" for _ in range(2)]
    gene = exons[0] + introns[0] + exons[1] + introns[1] + exons[2]
    before, after = bases(rng, 3000), bases(rng, 3000)
    placed = gene if strand == "+" else gene.translate(COMPLEMENT)[::-1]
    rows, position, offset = [], 0, 0
    for number, intron in enumerate(introns, start=1):
        position += len(exons[number - 1])
        offset += len(exons[number - 1])
        if strand == "+":
            start = len(before) + offset + 1
        else:
            start = len(before) + len(gene) - offset - len(intron) + 1
        end = start + len(intron) - 1
        rows.append(f"g\tt\t{number}\t{position}\tc\t{strand}\t{start}\t{end}\t{len(intron)}\n")
        offset += len(intron)
    return before + placed + after, "".join(exons), HEADER + "".join(rows)


def outcome(seed: int, length: int, sites: str, k: int, w: int, work: Path) -> str:
    import mappy

    genome, transcript, table = build(seed, length, sites)
    (work / "genome.fa").write_text(f">c\n{genome}\n")
    (work / "junctions.tsv").write_text(table)
    aligner = mappy.Aligner(
        str(work / "genome.fa"),
        preset="splice",
        best_n=100,
        extra_flags=ALL_CHAINS | EQX,
        k=k,
        w=w,
    )
    reads = [SimpleNamespace(name="t", sequence=transcript.encode())]
    sam = "".join(sam_lines_from_minimap2(aligner, reads))
    if not sam:
        return "no_row"
    command = [sys.executable, str(SCRIPT), str(work / "junctions.tsv"), str(work / "out")]
    subprocess.run([*command, "--annotated-assembly", "--short-exon", "0"], input=sam, text=True)
    with open(work / "out.junctions.tsv", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    states = sorted((row["junction_index"], row["state"]) for row in rows)
    if not states:
        return "no_row"
    if states == [("1", "intron_like"), ("2", "intron_like")]:
        return "both_with_intron"
    if any(state == "no_intron" for _index, state in states):
        return "a_junction_without_its_intron"
    return "other"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seeds", type=int, nargs="+", required=True)
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    import mappy

    lines = [
        f"# made by docs/dev/benchmarks/short_exons.py --seeds {' '.join(map(str, options.seeds))}",
        f"# mappy {mappy.__version__}, preset splice, every chain kept, --short-exon 0",
        "\t".join(("sites", "k", "w", "exon_length", "genomes", *OUTCOMES)),
    ]
    with tempfile.TemporaryDirectory() as folder:
        for sites in ("bare", "consensus"):
            for k, w in SEEDS:
                for length in LENGTHS:
                    counts = Counter(
                        outcome(seed, length, sites, k, w, Path(folder)) for seed in options.seeds
                    )
                    values = (sites, k, w, length, len(options.seeds))
                    values += tuple(counts[name] for name in OUTCOMES)
                    lines.append("\t".join(map(str, values)))
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    Path(options.out).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
