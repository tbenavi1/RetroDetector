#!/usr/bin/env python3
"""Reads of the parent gene that support a junction: which rule leaves them out?

A read of the gene itself still holds every intron. With ``map-ont``, minimap2 can
extend the alignment of an exon a few bases past a junction, and the read then passes
the rule of the junction stage: 10 transcript bases covered on each side, and at most
10 inserted bases there. This script simulates samples at 30x long-read depth, aligns
the reads to the spliced transcripts and to the genome, and counts for each rule what
it keeps of the reads that truly span a junction of a copy, and what it lets through
of the reads that do not. It uses the same code as the test suite
(``tests/conftest.py``) and needs mappy, minimap2's Python module. The published table
was made with mappy 2.31.

    python docs/dev/benchmarks/parent_reads.py --seeds $(seq 11 20) \\
        --out docs/dev/benchmarks/parent_reads/rules.tsv

Rules:

``present``
    The rule of ``retrodetector junction-evidence``, which is that of the legacy
    script. The script stops if the two ever differ.
``reach_16``, ``reach_25``
    The alignment must cover that many transcript bases on each side of the junction.
``reach_25_unless_the_read_ends``
    The same, and a side with a shorter reach is accepted when at most 10 read bases
    are clipped on that side, so that a read which ends there still counts.
``genome_evidence, map-ont`` and ``genome_evidence, map-hifi``
    ``retrodetector genome-evidence`` with its defaults, on the reads aligned to the
    reference genome with that preset. A molecule counts unless its genome alignment
    shows that it holds the intron of the junction.

Scenarios: ``exact_copies`` is the panel of copies that are identical to their
parents. ``diverged_copies`` adds six copies at 99% to 75% identity, a fifth of whose
changes are insertions or deletions.

Columns, for one seed and as a ``total``:

``spanning`` counts (read, junction) for reads that cover at least 10 bases of a copy
on each side of a junction, and ``spanning_counted`` those that the rule counts.
``junctions_with_10_spanning`` are the junctions that a rule could call, and
``junctions_called_from_spanning`` those with 10 counted reads that span.
``not_spanning_counted`` counts (read, junction) for reads that the rule counts for a
junction they do not span, at ``junctions_with_reads_not_spanning`` junctions.
``junctions_whose_call_needs_them`` have 10 counted reads and fewer than 10 of them
span: the call depends on reads that do not span. Such a junction can have nine reads
that span and one that does not, so this is not the number of junctions that only such
reads support.
In these simulations a read that does not span is a read of the parent gene.

The simulated genome is random sequence, the simulated reads are short beside real
ones, and the reference holds every copy that is not labeled as absent from it. What a
rule does on real reads is another question, and
``docs/dev/benchmarks/parent_reads/README.md`` has what is known about it.
"""

from __future__ import annotations

import argparse
import csv
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tests"))
sys.path.insert(0, str(REPO / "src"))

import conftest  # noqa: E402

from retrodetector.genome_evidence import (  # noqa: E402
    CATEGORIES,
    NOT_COUNTED,
    write_genome_evidence,
)
from retrodetector.junction_evidence import write_junction_evidence  # noqa: E402

SCENARIOS = {
    "exact_copies": {},
    "diverged_copies": {
        "diverged_copies": (0.99, 0.95, 0.9, 0.85, 0.8, 0.75),
        "diverged_indels": 0.2,
    },
}
GENOME_PRESETS = ("map-ont", "map-hifi")
COUNTS = (
    "spanning",
    "spanning_counted",
    "junctions_with_10_spanning",
    "junctions_called_from_spanning",
    "not_spanning_counted",
    "junctions_with_reads_not_spanning",
    "junctions_whose_call_needs_them",
)
COLUMNS = ("scenario", "seed", "rule", *COUNTS)


def table(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def by_reach(rows: list[dict[str, str]], reach: int, unless_the_read_ends: bool) -> dict:
    """The reads that a rule on the transcript alignment counts, per junction."""
    counted = defaultdict(set)
    for row in rows:
        junction, start, end = (
            int(row[name]) for name in ("junction_position", "alignment_start", "alignment_end")
        )
        sides = (
            (junction - start + 1, int(row["left_clip"])),
            (end - junction, int(row["right_clip"])),
        )
        if all(
            covered >= reach or (unless_the_read_ends and clipped <= 10)
            for covered, clipped in sides
        ):
            counted[(row["transcript_id"], int(row["junction_index"]))].add(row["read_name"])
    return counted


def tally(counted: dict, spanning: dict, support: int) -> Counter:
    counts = Counter()
    for where, names in spanning.items():
        found = names & counted.get(where, set())
        counts["spanning"] += len(names)
        counts["spanning_counted"] += len(found)
        counts["junctions_with_10_spanning"] += len(names) >= support
        counts["junctions_called_from_spanning"] += len(found) >= support
    for where, names in counted.items():
        wrong = names - spanning.get(where, set())
        counts["not_spanning_counted"] += len(wrong)
        counts["junctions_with_reads_not_spanning"] += bool(wrong)
        counts["junctions_whose_call_needs_them"] += len(names) >= support > len(names - wrong)
    return counts


def one_sample(root: Path, seed: int, options: dict) -> dict[str, Counter]:
    import mappy

    run = conftest.map_long_reads(root, seed, **options)
    junctions = root / "ref/annotation/annotation.junctions.tsv"
    write_junction_evidence(run.sam_lines, junctions, root / "out", "tx")
    evidence = root / "out/tx/tx.junction_evidence.tsv"
    rows = table(evidence)
    spanning = {where: set().union(*origins.values()) for where, origins in run.spanning.items()}
    present = by_reach(rows, 10, False)
    if dict(present) != run.reported:
        raise SystemExit(f"seed {seed}: the junction stage and the legacy script differ")
    support = conftest.READ_SUPPORT
    found = {
        "present": tally(present, spanning, support),
        "reach_16": tally(by_reach(rows, 16, False), spanning, support),
        "reach_25": tally(by_reach(rows, 25, False), spanning, support),
        "reach_25_unless_the_read_ends": tally(by_reach(rows, 25, True), spanning, support),
    }
    for preset in GENOME_PRESETS:
        aligner = mappy.Aligner(str(root / "sim/reference.fa"), preset=preset)
        genome = conftest.sam_lines_from_minimap2(aligner, run.reads.values())
        write_genome_evidence(genome, junctions, evidence, root / "out", preset)
        best: dict = defaultdict(dict)
        for row in table(root / f"out/{preset}/{preset}.genome_evidence.tsv"):
            where = (row["transcript_id"], int(row["junction_index"]))
            rank = CATEGORIES.index(row["category"])
            best[where][row["read_name"]] = min(rank, best[where].get(row["read_name"], rank))
        counted = {
            where: {name for name, rank in names.items() if CATEGORIES[rank] != NOT_COUNTED}
            for where, names in best.items()
        }
        found[f"genome_evidence, {preset}"] = tally(counted, spanning, support)
    return found


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seeds", type=int, nargs="+", required=True)
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    import mappy

    lines = [
        "# made by docs/dev/benchmarks/parent_reads.py --seeds "
        + " ".join(map(str, options.seeds)),
        f"# mappy {mappy.__version__}, reads to transcripts with map-ont and every chain kept",
        "\t".join(COLUMNS),
    ]
    for scenario, changes in SCENARIOS.items():
        totals: dict[str, Counter] = defaultdict(Counter)
        for seed in options.seeds:
            with tempfile.TemporaryDirectory() as root:
                found = one_sample(Path(root), seed, changes)
            for rule, counts in found.items():
                totals[rule].update(counts)
                lines.append(
                    "\t".join(map(str, (scenario, seed, rule, *(counts[c] for c in COUNTS))))
                )
            print(scenario, seed, file=sys.stderr, flush=True)
        for rule, counts in totals.items():
            lines.append(
                "\t".join(map(str, (scenario, "total", rule, *(counts[c] for c in COUNTS))))
            )
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    Path(options.out).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
