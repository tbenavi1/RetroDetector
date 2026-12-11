#!/usr/bin/env python3
"""Short read pairs through the two evidence stages of the package, against the truth.

The legacy short-read stage leaves out every pair with a genome alignment in the span
of the parent gene. With that filter it calls no junction of a copy that the reference
lacks, when the parent has no copy in the reference
(``docs/dev/benchmarks/short_read_simulation``). This script asks what the package does
with the same pairs, without such a filter:

``junction_evidence``
    ``retrodetector junction-evidence``. A pair counts for a junction when the
    alignment of one of its mates to the transcript crosses it. The stage calls the
    junctions that say ``meets_min_support`` in its support table.
``genome_evidence, probe N`` and ``..., resolved``
    ``retrodetector genome-evidence`` on those pairs with ``--probe N``: the pairs that
    are not shown to hold the intron, and of those the pairs that are shown to lack it
    (``elsewhere`` or ``parent_without_intron``). The calls are ``meets_min_support``
    and ``resolved_meets_min_support`` of its support table.
``legacy, parent filter`` and ``legacy, no parent filter``
    The workflow's short-read stage, for comparison. It counts a pair from the ends of
    its two alignments, so it also counts pairs in which no mate crosses the junction.
    It calls a junction by its own rule: 10 reported pairs, of which one is strong.

``junctions_called`` is always the call of the stage itself, read from what the stage
wrote, and never made again here from the counted pairs.

It simulates one sample per seed at 30x, maps the pairs with bwa as the workflow does,
to the transcripts and to the genome, and counts for each rule and group of junctions.
It uses the same code as the test suite (``tests/short_read_stage.py``). ``bwa`` and
``samtools`` must be on the PATH. The published table was made with bwa 0.7.17 and
samtools 1.16.1.

    python docs/dev/benchmarks/short_read_genome_evidence.py --seeds 11 12 13 14 15 \\
        --read-lengths 150 76 --out docs/dev/benchmarks/short_read_genome_evidence/rules.tsv

``rules_45.tsv`` in the same folder was made with ``--read-lengths 45``.

Columns, for one seed and as a ``total``. The groups of junctions are those of
``short_read_stage.GROUPS``.

``junctions`` of the annotation in the group, and ``junctions_with_10_spanning``, those
with 10 pairs in which a mate holds at least 10 transcript bases of a copy on each side
of the junction. ``spanning`` counts (pair, junction) for such pairs and
``spanning_counted`` those that the rule counts. ``spanning_by_no_mate_counted`` are
counted pairs whose fragment spans the junction while neither mate has 10 bases on each
side of it. The junction then lies in the part between the mates that is not sequenced,
or a mate reads fewer than 10 bases across it. The tables do not tell the two apart.
``not_spanning_counted`` are counted pairs whose fragment does not span the junction,
and ``called_with_fewer_than_10_spanning_pairs`` are called junctions with fewer than 10
counted pairs that span by a mate or by the fragment. That last column does not say
which pairs a call needed: the legacy rule also asks for a strong pair, and a pair that
does not span can be that one.

The simulated genome is random sequence, without repeats or gene families. Its copies
are full-length or truncated, with the transcript sequence that they keep unchanged.
What a rule does on real short reads is another question.
"""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tests"))

import short_read_stage as stage  # noqa: E402

from retrodetector.genome_evidence import (  # noqa: E402
    CATEGORIES,
    NOT_COUNTED,
    RESOLVED,
    write_genome_evidence,  # noqa: E402
)
from retrodetector.junction_evidence import write_junction_evidence  # noqa: E402

COLUMNS = (
    "junctions",
    "junctions_with_10_spanning",
    "junctions_called",
    "spanning",
    "spanning_counted",
    "spanning_by_no_mate_counted",
    "not_spanning_counted",
    "called_with_fewer_than_10_spanning_pairs",
)
SUPPORT = stage.READ_SUPPORT


def table(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


LEGACY = {True: "legacy, parent filter", False: "legacy, no parent filter"}


def called_in(path: Path, column: str) -> set[tuple[str, int]]:
    """The junctions of a support table that say ``yes`` in a column."""
    return {
        (row["transcript_id"], int(row["junction_index"]))
        for row in table(path)
        if row[column] == "yes"
    }


def counted_pairs(mapped, probes: list[int], legacy=stage.junction_evidence) -> dict:
    """The pairs that each rule counts, per (transcript, junction index).

    ``legacy(mapped, parent_filter)`` runs the legacy stage. Under ``"calls"`` are the
    junctions that each stage calls itself, per rule: the flags of the support tables
    of the package, and the legacy stage's own rule. Under ``"groups"`` is the group of
    every junction.
    """
    work = mapped.work
    junctions = mapped.root / "ref/annotation/annotation.junctions.tsv"

    def sam(name: str, header: bool) -> list[str]:
        command = ["samtools", "view", *(["-h"] if header else []), f"{name}.sorted.bam"]
        done = subprocess.run(command, cwd=work, check=True, capture_output=True, text=True)
        return done.stdout.splitlines(True)

    out = mapped.root / "out"
    write_junction_evidence(sam("transcripts", True), junctions, out, "tx")
    evidence = out / "tx/tx.junction_evidence.tsv"
    counted = {"junction_evidence": defaultdict(set)}
    calls = {
        "junction_evidence": called_in(out / "tx/tx.junction_support.tsv", "meets_min_support")
    }
    for row in table(evidence):
        where = (row["transcript_id"], int(row["junction_index"]))
        counted["junction_evidence"][where].add(row["read_name"])
    genome = sam("genome", False)
    for probe in probes:
        write_genome_evidence(genome, junctions, evidence, out, f"probe{probe}", probe=probe)
        best: dict = {}
        for row in table(out / f"probe{probe}/probe{probe}.genome_evidence.tsv"):
            key = ((row["transcript_id"], int(row["junction_index"])), row["read_name"])
            best[key] = min(best.get(key, len(CATEGORIES)), CATEGORIES.index(row["category"]))
        kept, resolved = defaultdict(set), defaultdict(set)
        for (where, name), rank in best.items():
            if CATEGORIES[rank] != NOT_COUNTED:
                kept[where].add(name)
            if CATEGORIES[rank] in RESOLVED:
                resolved[where].add(name)
        counted[f"genome_evidence, probe {probe}"] = kept
        counted[f"genome_evidence, probe {probe}, resolved"] = resolved
        support = out / f"probe{probe}/probe{probe}.genome_support.tsv"
        calls[f"genome_evidence, probe {probe}"] = called_in(support, "meets_min_support")
        calls[f"genome_evidence, probe {probe}, resolved"] = called_in(
            support, "resolved_meets_min_support"
        )
    for parent_filter, name in LEGACY.items():
        run = legacy(mapped, parent_filter)
        counted[name] = {where: stage.supporting(run, where) for where in run.reported}
        calls[name] = {where for where in run.reported if stage.called(run, where)}
    counted["calls"] = calls
    counted["groups"] = stage.junction_groups(run)
    return counted


def tally(mapped, counted: dict) -> dict[tuple[str, str], Counter]:
    groups = counted.pop("groups")
    calls = counted.pop("calls")
    found: dict[tuple[str, str], Counter] = defaultdict(Counter)
    for rule, by_junction in counted.items():
        for where, group in groups.items():
            names = by_junction.get(where, set())
            is_called = where in calls[rule]
            by_mate = set().union(*mapped.mate_spanning.get(where, {}).values())
            by_fragment = set().union(*mapped.spanning.get(where, {}).values())
            here = found[(group, rule)]
            here["junctions"] += 1
            here["junctions_with_10_spanning"] += len(by_mate) >= SUPPORT
            here["junctions_called"] += is_called
            here["spanning"] += len(by_mate)
            here["spanning_counted"] += len(names & by_mate)
            here["spanning_by_no_mate_counted"] += len((names & by_fragment) - by_mate)
            here["not_spanning_counted"] += len(names - by_fragment)
            here["called_with_fewer_than_10_spanning_pairs"] += (
                is_called and len(names & by_fragment) < SUPPORT
            )
    return found


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seeds", type=int, nargs="+", required=True)
    parser.add_argument("--read-lengths", type=int, nargs="+", default=[150])
    parser.add_argument("--probes", type=int, nargs="+", default=[50, 20, 10, 5, 0])
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    missing = stage.missing_tools()
    if missing:
        raise SystemExit(f"needs {' and '.join(missing)} on the PATH")
    lines = []
    for length in options.read_lengths:
        totals: dict[tuple[str, str], Counter] = defaultdict(Counter)
        order: list[tuple[str, str]] = []
        with tempfile.TemporaryDirectory() as folder:
            for seed in options.seeds:
                mapped = stage.map_reads(
                    Path(folder) / f"seed{seed}", seed, short_read_length=length
                )
                found = tally(mapped, counted_pairs(mapped, options.probes))
                order = order or sorted(found, key=lambda key: list(stage.GROUPS).index(key[0]))
                for key in order:
                    totals[key].update(found[key])
                    lines.append([length, seed, *key, *(found[key][name] for name in COLUMNS)])
                print(f"read length {length}, seed {seed}", file=sys.stderr)
        for key in order:
            lines.append([length, "total", *key, *(totals[key][name] for name in COLUMNS)])
    tools = stage.versions()
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    with open(options.out, "w") as out:
        out.write(
            "# made by docs/dev/benchmarks/short_read_genome_evidence.py --seeds "
            + " ".join(map(str, options.seeds))
            + " --read-lengths "
            + " ".join(map(str, options.read_lengths))
            + " --probes "
            + " ".join(map(str, options.probes))
            + "\n"
        )
        out.write(f"# bwa {tools['bwa']}. {tools['samtools']}. {tools['htslib']}.\n")
        out.write("\t".join(("read_length", "seed", "group", "rule", *COLUMNS)) + "\n")
        for line in lines:
            out.write("\t".join(map(str, line)) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
