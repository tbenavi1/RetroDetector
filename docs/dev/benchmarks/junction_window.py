#!/usr/bin/env python3
"""What a wider window around the junction costs on reads of known copies.

``retrodetector junction-evidence`` counts a record for a junction when it covers
``--junction-overhang`` transcript bases on each side and has at most
``--max-insertions`` read bases inserted inside those bases (10 and 10 by default). On
the real long reads of run 001, reads of a neighboring gene that holds an intron 10 to
20 bases from the junction pass that test (run 006, the review agent's draw). A wider
window would leave them out. This script measures the other side of that on simulated
long reads, where every read's origin is known: how many reads and calls of a true copy
a wider window loses.

    python docs/dev/benchmarks/junction_window.py --seeds 11 12 13 14 15 \\
        --out docs/dev/benchmarks/junction_window/windows.tsv

The reads are mapped to the transcripts once for a sample, with ``map-ont`` and every
chain kept as the workflow does, and the evidence stage runs on those alignments with
an overhang of 10, 25, 50, and 100. The insertion allowance stays 10.

One row for a scenario, a seed or ``total``, a kind of copy, and an overhang. The kinds
are ``exact`` (every copy of the panel, identical to its parent) and, in the scenario
with diverged copies, the requested identity of the copy (a fifth of its changes are
insertions and deletions). Per (read, junction), over the junctions that the copies of
the kind retain:

``spanning``
    Reads of the copy that hold at least 10 transcript bases on each side of the
    junction, whatever the overhang of the row.
``spanning_the_window``
    Those that hold at least the row's overhang on each side. A read that holds fewer
    cannot be counted with that overhang, however it aligns.
``counted``, ``counted_of_the_window``
    Reads of ``spanning`` and of ``spanning_the_window`` that the stage counts.
``junctions``, ``junctions_with_10_spanning``, ``junctions_with_10_spanning_the_window``,
``junctions_called``
    Junctions, those with 10 reads of each of the two kinds above, and those with 10
    counted reads of the copy.

The last column is not of a kind of copy and is repeated on the rows of a seed:
``not_spanning_counted`` are the (read, junction) that the stage counts for a read
that spans no copy there, over all junctions of the sample. They are reads of the
parent gene, which hold the intron.

The simulated genome has no gene families, so it has no neighbor with an intron of its
own. What a wider window removes of those is not measured here.
"""

from __future__ import annotations

import argparse
import csv
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tests"))

import conftest  # noqa: E402

from retrodetector.junction_evidence import write_junction_evidence  # noqa: E402
from retrodetector.simulate import diverged_label  # noqa: E402

OVERHANGS = (10, 25, 50, 100)
IDENTITIES = (0.99, 0.95, 0.9, 0.85, 0.8, 0.75)
SCENARIOS = {
    "exact_copies": {},
    "diverged_copies": {"diverged_copies": IDENTITIES, "diverged_indels": 0.2},
}
COUNTS = (
    "junctions",
    "junctions_with_10_spanning",
    "junctions_with_10_spanning_the_window",
    "junctions_called",
    "spanning",
    "spanning_the_window",
    "counted",
    "counted_of_the_window",
)
COLUMNS = ("scenario", "seed", "copies", "overhang", *COUNTS, "not_spanning_counted")
SUPPORT = conftest.READ_SUPPORT


def kinds_of(run) -> dict[str, list]:
    """The copies of a run by kind: ``exact``, and each requested identity."""
    diverged = {
        diverged_label(value): f"{value:g}" for value in run.simulation.scenario.diverged_copies
    }
    kinds = defaultdict(list)
    for label, event in run.events.items():
        if event.retained_junctions:
            kinds[diverged.get(label, "exact")].append(event)
    return kinds


def one_sample(root: Path, seed: int, options: dict) -> dict[tuple[str, int], Counter]:
    run = conftest.map_long_reads(root, seed, **options)
    junctions = root / "ref/annotation/annotation.junctions.tsv"
    # the reads of each copy that hold so many bases on each side of a junction
    holds: dict[tuple, dict[str, int]] = defaultdict(dict)
    for read in run.reads.values():
        for junction in read.junctions:
            where = (junction.transcript_id, junction.index, junction.origin)
            holds[where][read.name] = min(junction.left, junction.right)
    found = {}
    for overhang in OVERHANGS:
        name = f"w{overhang}"
        write_junction_evidence(run.sam_lines, junctions, root / "out", name, overhang)
        counted = defaultdict(set)
        with open(root / f"out/{name}/{name}.junction_evidence.tsv", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                counted[(row["transcript_id"], int(row["junction_index"]))].add(row["read_name"])
        wrong = sum(
            len(names - set().union(*run.spanning.get(where, {}).values()))
            for where, names in counted.items()
        )
        for kind, events in kinds_of(run).items():
            counts = Counter(not_spanning_counted=wrong)
            for event in events:
                for junction in event.retained_junctions:
                    where = (event.transcript_id, junction.index)
                    of_copy = holds.get((*where, event.event_id), {})
                    spanning = {read for read, bases in of_copy.items() if bases >= 10}
                    window = {read for read, bases in of_copy.items() if bases >= overhang}
                    here = counted.get(where, set())
                    counts["junctions"] += 1
                    counts["junctions_with_10_spanning"] += len(spanning) >= SUPPORT
                    counts["junctions_with_10_spanning_the_window"] += len(window) >= SUPPORT
                    counts["junctions_called"] += len(spanning & here) >= SUPPORT
                    counts["spanning"] += len(spanning)
                    counts["spanning_the_window"] += len(window)
                    counts["counted"] += len(spanning & here)
                    counts["counted_of_the_window"] += len(window & here)
            found[(kind, overhang)] = counts
    return found


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seeds", type=int, nargs="+", required=True)
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    import mappy

    lines = [
        "# made by docs/dev/benchmarks/junction_window.py --seeds "
        + " ".join(map(str, options.seeds)),
        f"# mappy {mappy.__version__}, reads to transcripts with map-ont and every chain kept",
        "\t".join(COLUMNS),
    ]
    for scenario, changes in SCENARIOS.items():
        totals: dict[tuple[str, int], Counter] = defaultdict(Counter)
        for seed in options.seeds:
            with tempfile.TemporaryDirectory() as root:
                found = one_sample(Path(root), seed, changes)
            for (kind, overhang), counts in found.items():
                totals[(kind, overhang)].update(counts)
                values = (*(counts[name] for name in COUNTS), counts["not_spanning_counted"])
                lines.append("\t".join(map(str, (scenario, seed, kind, overhang, *values))))
            print(scenario, seed, file=sys.stderr, flush=True)
        for (kind, overhang), counts in totals.items():
            values = (*(counts[name] for name in COUNTS), counts["not_spanning_counted"])
            lines.append("\t".join(map(str, (scenario, "total", kind, overhang, *values))))
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    Path(options.out).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
