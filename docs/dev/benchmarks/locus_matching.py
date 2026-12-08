"""Does the locus script say the right thing about the other assembly?

For each seed and each share of insertions and deletions, this simulates one genome and
sample with six diverged copies, finds the junctions without their introns in the
reference and in both haplotypes with ``docs/dev/truth-sets/assembly_junctions.py``,
and asks ``docs/dev/truth-sets/locus_alleles.py`` what each of the other two assemblies
holds at every place. The scripts are given the annotation, the assemblies, and
alignments. The comparison opens the simulation's own truth afterward. It uses the same
code as the test suite (``tests/assembly_truth.py``) and needs mappy. The published
tables were made with mappy 2.31.

    python docs/dev/benchmarks/locus_matching.py \\
        --seeds 11 12 13 14 15 $(seq 21 40) $(seq 61 100) \\
        --out docs/dev/benchmarks/locus_matching/places.tsv

    python docs/dev/benchmarks/locus_matching.py --seeds $(seq 101 110) \\
        --out docs/dev/benchmarks/locus_matching/held_out_seeds.tsv

Seeds 11 to 15, 21 to 40, and 61 to 100 were used while the script was written and
changed. Seeds 101 to 110 were run once, after the last change, and nothing was changed
afterward. Seeds 61 to 70, 71 to 80, 81 to 90, and 91 to 100 were held out for four
earlier versions of the script. Their results are in ``docs/dev/truth-sets/DESIGN.md``.

The flanks are aligned with every chain kept, as ``minimap2 -P`` does.

One row per seed, indel share, pair of assemblies, expected state, reported state,
reason, and destination, and a ``total`` over the seeds and pairs. The unit is one place
of the source assembly, looked up in one other assembly.

``expected``
    What the other assembly holds, from the simulation: ``occupied`` when it has the
    event too, ``empty`` when it lacks a copy, and ``with_introns`` when it has the
    introns that the source assembly lost at the gene. ``?`` for a place that holds
    junctions of no event or of more than one.
``reported`` and ``reason``
    The state and reason of the script. ``unknown`` and ``unresolved`` say that the
    script cannot tell. Any other state that differs from ``expected`` is wrong.
``destination``
    Whether the stretch of the other assembly that the script names is the right one:
    ``right`` when it lies on the same contig as the event in that assembly and holds at
    least half of it (the copy, the introns, or the two bases on either side of the
    point where the copy would be), ``wrong`` when it does not, and ``.`` when the
    script names no stretch. A state can
    agree with ``expected`` at the wrong place, for example at another copy of the same
    gene. Such a row is wrong.

The simulated contigs are about 70,000 bases long and hold some twenty events each
sample, and most events lie a few hundred bases after a gene. So a flank often runs
into the end of a contig, into another event, or into the last exon of a gene that has
a copy elsewhere, and then does not lie once. The share of unknown places says little
about a real genome.
"""

from __future__ import annotations

import argparse
import itertools
import sys
import tempfile
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tests"))

import assembly_truth  # noqa: E402

from retrodetector.annotation import prepare_annotation  # noqa: E402
from retrodetector.simulate import Scenario, write_simulation  # noqa: E402

IDENTITIES = (0.99, 0.95, 0.9, 0.85, 0.8, 0.75)
INDEL_SHARES = (0.0, 0.2)
COLUMNS = (
    "seed",
    "indel_share",
    "source",
    "other",
    "expected",
    "reported",
    "reason",
    "destination",
    "places",
)


def tally(simulation, root: Path) -> Counter:
    """(source, other, expected, reported, reason, destination) to a number of places,
    for one simulation."""
    places = {}
    for assembly in assembly_truth.ASSEMBLIES:
        assembly_truth.junction_rows(simulation, root, assembly)
        places[assembly] = assembly_truth.places_of(root, assembly)
    counts: Counter = Counter()
    for source, other in itertools.permutations(assembly_truth.ASSEMBLIES, 2):
        expected = assembly_truth.expected_alleles(simulation, source, other, places[source])
        for row in assembly_truth.alleles_at(root, source, other):
            _label, wanted, where = expected[row["place_id"]]
            found = assembly_truth.destination(row, where)
            counts[(source, other, wanted, row["state"], row["reason"], found)] += 1
    return counts


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--seeds", type=int, nargs="+", required=True)
    parser.add_argument("--out", type=Path, required=True)
    arguments = parser.parse_args()
    rows: dict[tuple, int] = {}
    for seed in arguments.seeds:
        for share in INDEL_SHARES:
            with tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                scenario = Scenario(
                    seed=seed,
                    long_depth=0,
                    short_depth=0,
                    diverged_copies=IDENTITIES,
                    diverged_indels=share,
                )
                simulation = write_simulation(scenario, root / "sim")
                prepare_annotation(
                    root / "sim/reference.fa", root / "sim/annotation.gtf", root / "ref"
                )
                for (source, other, *rest), number in tally(simulation, root).items():
                    rows[(str(seed), f"{share:g}", source, other, *rest)] = number
                    key = ("total", f"{share:g}", "all", "all", *rest)
                    rows[key] = rows.get(key, 0) + number
    lines = [
        "# made by docs/dev/benchmarks/locus_matching.py --seeds "
        + " ".join(str(seed) for seed in arguments.seeds),
        "\t".join(COLUMNS),
    ]
    for key in sorted(rows, key=lambda key: (key[0] == "total", key[0].zfill(6), *key[1:])):
        lines.append("\t".join((*key, str(rows[key]))))
    arguments.out.parent.mkdir(parents=True, exist_ok=True)
    arguments.out.write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
