#!/usr/bin/env python3
"""Short read pairs when two transcripts of a gene share an intron: a call for a
junction of a transcript, and a call for the intron of the gene.

``retrodetector junction-evidence`` counts the molecules of each junction of each
transcript. ``bwa mem`` writes one record for a read and names its other places in an
``XA`` tag, which the package does not read. So when two transcripts share an intron,
the pairs of one copy can be divided between two rows, and neither row may reach the
minimum. ``retrodetector genome-evidence`` also writes one row for each intron of a
gene, with every molecule once (``genome_intron_support.tsv``).

This script measures both on simulated pairs. Every gene of three or more exons gets a
second transcript, without its first exon in the genome
(``tests/short_read_stage.add_second_transcripts``). The reads and the copies are those
of the first transcript, as in ``short_read_genome_evidence.py``, whose totals for one
transcript are the control here.

    python docs/dev/benchmarks/shared_introns.py --seeds 11 12 13 14 15 \\
        --read-lengths 76 --out docs/dev/benchmarks/shared_introns/calls_76.tsv

Three arms. ``one_transcript`` and ``two_transcripts`` map the pairs to the transcripts
as the workflow does, with ``-B 3 -D 0.0 -X 10.0 -h 1000``. With those options bwa
writes the place of a read on the other transcript as a supplementary record, which
the package reads. ``two_transcripts_bwa_defaults`` maps with the defaults of
``bwa mem``, which name the other place in an ``XA`` tag only.

One row for a read length, a seed or ``total``, an arm, and a kind of intron. The
introns are those of copies that the reference lacks, of parents with no copy in the reference
(``absent_no_reference_copy``), by whether two transcripts of the annotation share
them. ``introns`` is their number and ``with_10_spanning`` those with 10 pairs in which
a mate holds 10 transcript bases of a copy on each side.

The two columns of calls are read after ``genome-evidence``: ``called_by_a_junction``
have a junction of a transcript that meets the minimum in ``genome_support.tsv``, and
``called_by_the_intron`` meet it in ``genome_intron_support.tsv``.

The columns of pairs are counted before it, in the evidence table of
``junction-evidence``, and they sum over all the introns of the row, also those with
fewer than 10 pairs. ``spanning`` counts (pair, intron) for the pairs that span by a
mate. Of those, ``in_junction_evidence_at_the_intron`` have a row at any junction of
the intron, ``in_junction_evidence_most_at_one_junction`` have a row at the junction of
the intron that has the most of them, and ``in_junction_evidence_at_every_junction``
have a row at every junction of the intron.

``genome-evidence`` runs with ``--probe 10``. The simulated genome is random sequence
without repeats or gene families, and the second transcripts are made by one rule.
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

from retrodetector.genome_evidence import write_genome_evidence  # noqa: E402
from retrodetector.junction_evidence import write_junction_evidence  # noqa: E402

COLUMNS = (
    "introns",
    "with_10_spanning",
    "called_by_a_junction",
    "called_by_the_intron",
    "spanning",
    "in_junction_evidence_at_the_intron",
    "in_junction_evidence_most_at_one_junction",
    "in_junction_evidence_at_every_junction",
)
PROBE = 10
SUPPORT = stage.READ_SUPPORT
KINDS = ("of_one_transcript", "shared_by_two_transcripts")
# the arm, whether the annotation has second transcripts, and bwa's options for the transcripts
ARMS = (
    ("one_transcript", False, stage.TRANSCRIPT_BWA_OPTIONS),
    ("two_transcripts", True, stage.TRANSCRIPT_BWA_OPTIONS),
    ("two_transcripts_bwa_defaults", True, ()),
)


def table(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def pairs_at(spanning: set[str], at_junctions: list[set[str]]) -> dict[str, int]:
    """Of the pairs that span an intron, how many have a row at its junctions.

    ``at_junctions`` has one set of names for every junction that the annotation has for
    the intron, and an empty set for a junction without a row. A pair is at every
    junction only when no set lacks it, so one junction without a row makes that zero.
    """
    if not at_junctions:
        return dict.fromkeys(COLUMNS[5:], 0)
    return {
        "in_junction_evidence_at_the_intron": len(spanning & set().union(*at_junctions)),
        "in_junction_evidence_most_at_one_junction": max(
            len(spanning & names) for names in at_junctions
        ),
        "in_junction_evidence_at_every_junction": len(spanning.intersection(*at_junctions)),
    }


def measure(mapped) -> dict[str, Counter]:
    """Counts by the kind of intron, for one mapped sample."""
    work = mapped.work
    junctions = mapped.root / "ref/annotation/annotation.junctions.tsv"

    def sam(name: str, header: bool) -> list[str]:
        command = ["samtools", "view", *(["-h"] if header else []), f"{name}.sorted.bam"]
        done = subprocess.run(command, cwd=work, check=True, capture_output=True, text=True)
        return done.stdout.splitlines(True)

    out = mapped.root / "out"
    write_junction_evidence(sam("transcripts", True), junctions, out, "tx")
    evidence = out / "tx/tx.junction_evidence.tsv"
    write_genome_evidence(sam("genome", False), junctions, evidence, out, "g", probe=PROBE)
    intron_of, transcripts_of = {}, defaultdict(set)
    for row in table(junctions):
        intron = (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
        intron_of[(row["transcript_id"], int(row["junction_index"]))] = intron
        transcripts_of[intron].add(row["transcript_id"])
    by_junction: dict[tuple, set[str]] = defaultdict(set)
    for row in table(evidence):
        by_junction[(row["transcript_id"], int(row["junction_index"]))].add(row["read_name"])
    junction_calls = {
        intron_of[(row["transcript_id"], int(row["junction_index"]))]
        for row in table(out / "g/g.genome_support.tsv")
        if row["meets_min_support"] == "yes"
    }
    intron_calls = {
        (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
        for row in table(out / "g/g.genome_intron_support.tsv")
        if row["meets_min_support"] == "yes"
    }
    run = as_run(mapped)
    found = {kind: Counter() for kind in KINDS}
    for where, group in stage.junction_groups(run).items():
        if group != "absent_no_reference_copy":
            continue
        intron = intron_of[where]
        kind = KINDS[len(transcripts_of[intron]) > 1]
        spanning = set().union(*mapped.mate_spanning.get(where, {}).values())
        # every junction that the annotation has for the intron, also one with no row
        at_junctions = [
            by_junction.get(junction, set())
            for junction, its_intron in intron_of.items()
            if its_intron == intron
        ]
        here = found[kind]
        here["introns"] += 1
        here["with_10_spanning"] += len(spanning) >= SUPPORT
        here["called_by_a_junction"] += intron in junction_calls
        here["called_by_the_intron"] += intron in intron_calls
        here["spanning"] += len(spanning)
        here.update(pairs_at(spanning, at_junctions))
    return found


def as_run(mapped):
    """What ``stage.junction_groups`` reads of a run: the transcripts and the events."""
    simulation = mapped.simulation
    mapped.transcripts = {t.transcript_id: t for t in simulation.transcripts}
    mapped.events = {event.label: event for event in simulation.events}
    return mapped


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seeds", type=int, nargs="+", required=True)
    parser.add_argument("--read-lengths", type=int, nargs="+", default=[150])
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    missing = stage.missing_tools()
    if missing:
        raise SystemExit(f"needs {' and '.join(missing)} on the PATH")
    lines = []
    for length in options.read_lengths:
        totals: dict[tuple[str, str], Counter] = defaultdict(Counter)
        for seed in options.seeds:
            for annotation, second, transcript_options in ARMS:
                with tempfile.TemporaryDirectory() as folder:
                    mapped = stage.map_reads(
                        Path(folder) / "sample",
                        seed,
                        second_transcripts=second,
                        transcript_options=transcript_options,
                        short_read_length=length,
                    )
                    found = measure(mapped)
                for kind in KINDS:
                    totals[(annotation, kind)].update(found[kind])
                    lines.append(
                        [length, seed, annotation, kind, *(found[kind][name] for name in COLUMNS)]
                    )
            print(f"read length {length}, seed {seed}", file=sys.stderr)
        for (annotation, kind), counts in totals.items():
            lines.append([length, "total", annotation, kind, *(counts[name] for name in COLUMNS)])
    tools = stage.versions()
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    with open(options.out, "w") as out:
        out.write(
            "# made by docs/dev/benchmarks/shared_introns.py --seeds "
            + " ".join(map(str, options.seeds))
            + " --read-lengths "
            + " ".join(map(str, options.read_lengths))
            + "\n"
        )
        out.write(f"# bwa {tools['bwa']}. {tools['samtools']}. {tools['htslib']}.\n")
        out.write("\t".join(("read_length", "seed", "arm", "kind", *COLUMNS)) + "\n")
        for line in lines:
            out.write("\t".join(map(str, line)) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
