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

One row for a scenario, a seed or ``total``, a kind, and an overhang.

**Three kinds are of copies,** and count an event and one of its junctions together:
``exact`` (the retrocopies of the panel, identical to their parents), in the scenario
with diverged copies the requested identity of a copy (a fifth of its changes are
insertions and deletions), and ``control_intron_deletion``, which is no retrocopy: the
parent gene itself has lost an intron on one haplotype. Its exons are joined, so its
reads rightly count for the junction, and they say nothing of a copy. It is kept
apart for that reason. Per (read, event, junction):

``spanning``
    Reads of the event that hold at least 10 bases of it on each side of the junction,
    by the simulator, whatever the overhang of the row.
``spanning_the_window``
    Those that hold at least the row's overhang on each side, by the simulator. The
    simulator counts bases of the copy, and the stage counts bases of the transcript
    that the alignment covers. For a copy with insertions and deletions the two differ
    by a few bases, and a read can be counted without being in this set.
``counted``, ``counted_of_the_window``
    Reads of ``spanning`` and of ``spanning_the_window`` that the stage counts.
``junctions``, ``junctions_with_10_spanning``, ``junctions_with_10_spanning_the_window``,
``junctions_called``
    Event-junctions, those with 10 reads of each of the two kinds above, and those
    with at least 10 counted reads **of that event**. This says what is kept of one
    copy. It is not what the detector calls: two events of the panel share a parent,
    and the detector adds up their reads.

**The fourth kind is the detector's own count,** ``every_junction``: one for each
junction of a transcript, with the reads of every origin together. ``spanning`` and
the columns of the window are the reads that span by the simulator, of any event.
``counted`` are all reads that the stage counts there, and ``junctions_called`` the
junctions with 10 of them. ``counted_of_the_window`` is left at zero.

The last column is repeated on the rows of a seed. ``not_spanning_counted`` are the
(read, junction) that the stage counts and that the simulator does not have among the
reads that span that junction by 10 bases, of any event, over all junctions of the
sample. Where such a read comes from is not asked here. The benchmark
``parent_reads.py`` looked at them with the genome stage.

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


CONTROL = "control_intron_deletion"
POOLED = "every_junction"


def kind_of(event, diverged: dict[str, str]) -> str | None:
    """The kind of an event with junctions: a retrocopy is ``exact`` or has its
    requested identity, and an intron deletion at the parent is the control."""
    if not event.retained_junctions:
        return None
    if event.kind == "retrocopy":
        return diverged.get(event.label, "exact")
    if event.kind == "intron_deletion":
        return CONTROL
    raise SystemExit(f"an event of the kind {event.kind!r} has junctions and no group here")


def kinds_of(run) -> dict[str, list]:
    """The events of a run by kind."""
    diverged = {
        diverged_label(value): f"{value:g}" for value in run.simulation.scenario.diverged_copies
    }
    kinds = defaultdict(list)
    for event in run.events.values():
        kind = kind_of(event, diverged)
        if kind is not None:
            kinds[kind].append(event)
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
        # the detector's own count: a junction of a transcript, reads of every origin
        pooled = Counter(not_spanning_counted=wrong)
        by_junction: dict[tuple, dict[str, int]] = defaultdict(dict)
        for (transcript, index, _origin), reads in holds.items():
            for read, bases in reads.items():
                where = by_junction[(transcript, index)]
                where[read] = max(bases, where.get(read, 0))
        for where in by_junction.keys() | counted.keys():
            reads = by_junction.get(where, {})
            spanning = {read for read, bases in reads.items() if bases >= 10}
            window = {read for read, bases in reads.items() if bases >= overhang}
            here = counted.get(where, set())
            pooled["junctions"] += 1
            pooled["junctions_with_10_spanning"] += len(spanning) >= SUPPORT
            pooled["junctions_with_10_spanning_the_window"] += len(window) >= SUPPORT
            pooled["junctions_called"] += len(here) >= SUPPORT
            pooled["spanning"] += len(spanning)
            pooled["spanning_the_window"] += len(window)
            pooled["counted"] += len(here)
        found[(POOLED, overhang)] = pooled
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
