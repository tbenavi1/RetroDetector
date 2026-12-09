#!/usr/bin/env python3
"""How short can an exon be before an aligner misplaces it at the gene itself?

Run 004 aligned the fly transcripts to the assembly they are annotated on. Of the 651
junctions that did not come out with their intron at their gene, 530 lie next to an
exon of fewer than 20 bases. ``docs/dev/truth-sets/assembly_junctions.py`` therefore sets
a junction aside when one of its two exons is that short. This script looks at where
the trouble ends, on constructed genes, so that the length of 20 is not taken on trust.

Each genome is random sequence with one gene of three exons: 200 bases, ``L`` bases,
and 200 bases. There is no copy of the gene, so the only right answer is both
junctions with their introns, at the two bases where they were put. The spliced
transcript is aligned to the genome with mappy (preset ``splice``, every chain kept),
the junction script reads the alignments with ``--short-exon 0`` so that nothing is set
aside, and its rows are compared with where the junctions are. Even seeds put the gene
on the forward strand and odd seeds on the reverse.

    python docs/dev/benchmarks/short_exons.py --seeds $(seq 0 39) \\
        --out docs/dev/benchmarks/short_exons/by_length.tsv

Two things are varied besides the length of the exon, each with everything else held
the same. For one seed and one exon length, the exons, the sequence around the gene,
and the random bases inside the introns come from the same draws in all four
combinations.

``introns``
    ``short``: each intron has 50 to 150 bases. ``long``: 300 to 900. The first bases
    of a long intron are those of the short one.
``sites``
    ``bare``: the intron starts with GT and ends with AG, as in the simulation of
    ``retrodetector simulate``. ``consensus``: it starts with GTAAGT and ends with
    TTTTCTTTTCAG, a splice site that an aligner's model of splice sites can recognize.
    The two differ in those 14 bases and in nothing else.

One genome has one of these outcomes:

``both_exact``
    Each junction has one row, in the state ``intron_like``, on the strand of the gene,
    with a gap of exactly the intron, at exactly the two bases on either side of the
    intron, and not moved there by the script (``gap_shift`` 0).
``both_with_intron``
    Each junction has one row in the state ``intron_like``, and they are not both
    exact. The state allows a gap within 20% of the intron, or 20 bases, and a gap up
    to 10 transcript bases beside the junction, so this outcome says that the script
    saw an intron at each junction and not that the aligner put it in the right place.
``a_junction_without_its_intron``
    A ``no_intron`` row for one of the two junctions: the gene looks as if it had lost
    an intron. This is the error that makes a false place.
``no_row``
    No row for either junction. The aligner left the exon out, and the junction script
    writes no row for a junction next to an exon that is not aligned.
``other``
    Anything else.

The unit is one genome. These are constructed cases and no estimate for a real genome.
The table describes these runs: 40 genomes for each line, of one design. It says how
the outcome moved with the length of the exon in each of the four combinations, and
nothing about how often any of this occurs in an annotation.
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
INTRONS = {"short": (50, 150), "long": (300, 900)}
SITES = {"bare": ("GT", "AG"), "consensus": ("GTAAGT", "TTTTCTTTTCAG")}
OUTCOMES = (
    "both_exact",
    "both_with_intron",
    "a_junction_without_its_intron",
    "no_row",
    "other",
)
COMPLEMENT = str.maketrans("ACGT", "TGCA")
HEADER = (
    "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
    "intron_start\tintron_end\tintron_length\n"
)


def bases(rng: random.Random, length: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


def build(seed: int, length: int, sites: str, introns: str) -> tuple[str, str, str, list[dict]]:
    """(genome, spliced transcript, junction table, where the junctions are) for one gene.

    The last value has, for each junction, the strand and the assembly bases before and
    after the junction in the order of the transcript.
    """
    # one stream of draws for one seed and exon length, whatever the introns and sites
    rng = random.Random(f"{length}:{seed}")
    strand = "+" if seed % 2 == 0 else "-"
    exons = [bases(rng, 200), bases(rng, length), bases(rng, 200)]
    before, after = bases(rng, 3000), bases(rng, 3000)
    # the long intron, and how much of it the short one is
    inside = [bases(rng, INTRONS["long"][1]) for _ in range(2)]
    shares = [rng.random() for _ in range(2)]
    low, high = INTRONS[introns]
    start, end = SITES[sites]
    bodies = []
    for body, share in zip(inside, shares, strict=True):
        body = body[: low + round(share * (high - low))]
        bodies.append(start + body[len(start) : len(body) - len(end)] + end)
    gene = exons[0] + bodies[0] + exons[1] + bodies[1] + exons[2]
    placed = gene if strand == "+" else gene.translate(COMPLEMENT)[::-1]
    rows, truth, position, offset = [], [], 0, 0
    for number, intron in enumerate(bodies, start=1):
        position += len(exons[number - 1])
        offset += len(exons[number - 1])
        if strand == "+":
            first = len(before) + offset + 1
        else:
            first = len(before) + len(gene) - offset - len(intron) + 1
        last = first + len(intron) - 1
        rows.append(f"g\tt\t{number}\t{position}\tc\t{strand}\t{first}\t{last}\t{len(intron)}\n")
        sides = (first - 1, last + 1) if strand == "+" else (last + 1, first - 1)
        truth.append({"strand": strand, "left": sides[0], "right": sides[1], "gap": len(intron)})
        offset += len(intron)
    return before + placed + after, "".join(exons), HEADER + "".join(rows), truth


def outcome(seed: int, length: int, sites: str, introns: str, k: int, w: int, work: Path) -> str:
    import mappy

    genome, transcript, table, truth = build(seed, length, sites, introns)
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
    # Nothing of an earlier genome may be read as the result of this one: the output
    # of the last one is removed, and a run of the script that fails stops everything.
    written = work / "out.junctions.tsv"
    written.unlink(missing_ok=True)
    command = [sys.executable, str(SCRIPT), str(work / "junctions.tsv"), str(work / "out")]
    subprocess.run(
        [*command, "--annotated-assembly", "--short-exon", "0"],
        input=sam,
        text=True,
        check=True,
        capture_output=True,
    )
    with open(written, newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        return "no_row"
    states = sorted((row["junction_index"], row["state"]) for row in rows)
    if any(state == "no_intron" for _index, state in states):
        return "a_junction_without_its_intron"
    if states != [("1", "intron_like"), ("2", "intron_like")]:
        return "other"
    exact = all(
        (row["strand"], int(row["left_position"]), int(row["right_position"]), int(row["gap"]))
        == (wanted["strand"], wanted["left"], wanted["right"], wanted["gap"])
        and row["gap_shift"] == "0"
        for row, wanted in zip(
            sorted(rows, key=lambda row: row["junction_index"]), truth, strict=True
        )
    )
    return "both_exact" if exact else "both_with_intron"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seeds", type=int, nargs="+", required=True)
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    import mappy

    lines = [
        f"# made by docs/dev/benchmarks/short_exons.py --seeds {' '.join(map(str, options.seeds))}",
        f"# mappy {mappy.__version__}, preset splice, every chain kept, --short-exon 0",
        "\t".join(("introns", "sites", "k", "w", "exon_length", "genomes", *OUTCOMES)),
    ]
    with tempfile.TemporaryDirectory() as folder:
        for introns in INTRONS:
            for sites in SITES:
                for k, w in SEEDS:
                    for length in LENGTHS:
                        counts = Counter(
                            outcome(seed, length, sites, introns, k, w, Path(folder))
                            for seed in options.seeds
                        )
                        values = (introns, sites, k, w, length, len(options.seeds))
                        values += tuple(counts[name] for name in OUTCOMES)
                        lines.append("\t".join(map(str, values)))
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    Path(options.out).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
