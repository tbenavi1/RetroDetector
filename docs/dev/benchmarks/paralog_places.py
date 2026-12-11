#!/usr/bin/env python3
"""Short read pairs of a copy whose parent gene has a close paralog: which gene is
called, with the places that ``bwa`` writes as records and with those it names only in
a tag.

Every sample has the panel of the simulator and eight paralogs at one identity
(``retrodetector simulate --paralog``): one for the parent of each of the five copies
that the reference lacks, and three for genes that have no copy. A paralog is a gene
of the reference with the exons of the other gene at that identity and introns of its
own. No paralog has a copy, so **every call for an intron of a paralog is a call for
the wrong parent.**

    python docs/dev/benchmarks/paralog_places.py --seeds 11 12 13 \\
        --read-lengths 76 --out docs/dev/benchmarks/paralog_places/calls_76.tsv

The pairs are mapped to the transcripts twice: with the workflow's options for
``bwa mem`` (``-B 3 -D 0.0 -X 10.0 -h 1000``), with which bwa writes the other place of
a read as a supplementary record, and with bwa's defaults, with which it names the
other place in an ``XA`` tag. Each mapping is then counted twice: with its records
(``records``), and with a record added for every place that only a tag has
(``records_and_tags``, by ``docs/dev/benchmarks/tag_places.py``). The stages are
``junction-evidence`` and ``genome-evidence --probe 10``, and a call is a row of
``genome_intron_support.tsv`` that meets the minimum of ten molecules.

One row for a read length, a seed or ``total``, an identity, the options of bwa, the
places counted, and a kind of gene:

``gene_with_a_copy``
    The parents of the five copies. ``introns`` are the introns that their copies
    retain, and ``with_10_spanning`` those with ten pairs in which a mate holds ten
    bases of the copy on each side. A call here is right.
``paralog_of_it``
    The paralogs of those five genes, with all their introns. A call here is for the
    wrong parent.
``gene_without_a_copy``, ``paralog_of_none``
    The three other genes and their paralogs. Neither has a copy, and a call is wrong.

``called`` and ``molecules`` are the introns that are called and the supporting
molecules over all introns of the row. For the two kinds of paralog, ``also_at_the_gene``
counts the (molecule, intron) that support the intron of the paralog and the intron at
the same place in the gene it was made from, and the next three columns say where
such a molecule fits better, by the smallest edit distance (``NM``) among its records
at each: ``fits_the_gene_better``, ``fits_both_alike``, ``fits_the_paralog_better``.

The last four columns are of the mapping and are repeated on its rows: the transcript
records, those with an ``XA`` tag, the places that were added from tags, and the
places of ``SA`` tags that no record has.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tests"))

import short_read_stage as stage  # noqa: E402

from retrodetector.genome_evidence import write_genome_evidence  # noqa: E402
from retrodetector.junction_evidence import write_junction_evidence  # noqa: E402

IDENTITIES = (0.99, 0.95, 0.9)
ABSENT = (
    "nonref_hom_full",
    "nonref_het_full",
    "nonref_het_5prime_truncated",
    "nonref_het_3prime_truncated",
    "nonref_het_near_parent",
)
WITHOUT_A_COPY = 3
OPTIONS = (("workflow", stage.TRANSCRIPT_BWA_OPTIONS), ("bwa_defaults", ()))
PLACES = ("records", "records_and_tags")
KINDS = ("gene_with_a_copy", "paralog_of_it", "gene_without_a_copy", "paralog_of_none")
COUNTS = (
    "introns",
    "with_10_spanning",
    "called",
    "molecules",
    "also_at_the_gene",
    "fits_the_gene_better",
    "fits_both_alike",
    "fits_the_paralog_better",
)
MAPPING = ("records", "records_with_XA", "XA_places_added", "SA_places_without_a_record")
COLUMNS = ("read_length", "seed", "identity", "bwa", "places", "kind", *COUNTS, *MAPPING)
PROBE = 10
SUPPORT = stage.READ_SUPPORT


def tag_places():
    path = REPO / "docs/dev/benchmarks/tag_places.py"
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def table(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def by_read(lines: list[str]) -> list[list[str]]:
    """The records of a SAM file, those of a read together, in the order of the names."""
    groups: dict[str, list[str]] = defaultdict(list)
    for line in lines:
        groups[line.split("\t", 1)[0]].append(line)
    return [groups[name] for name in sorted(groups)]


def edit_distance(line: str) -> int:
    return next(int(tag[5:]) for tag in line.rstrip("\n").split("\t")[11:] if tag[:5] == "NM:i:")


def measure(mapped) -> dict[tuple[str, str], Counter]:
    """Counts by the places counted and the kind of gene, for one mapped sample."""
    work, simulation = mapped.work, mapped.simulation
    junctions = mapped.root / "ref/annotation/annotation.junctions.tsv"

    def sam(name: str, header: bool) -> list[str]:
        command = ["samtools", "view", *(["-h"] if header else []), f"{name}.sorted.bam"]
        done = subprocess.run(command, cwd=work, check=True, capture_output=True, text=True)
        return done.stdout.splitlines(True)

    transcript_sam = sam("transcripts", True)
    head = [line for line in transcript_sam if line.startswith("@")]
    groups = by_read([line for line in transcript_sam if not line.startswith("@")])
    tags = Counter()
    with_tags: list[str] = []
    module = tag_places()
    for group in groups:
        with_tags += module.with_tag_places(group, tags, [])
    genome = sam("genome", False)

    kind_of, pair_of = {}, {}  # by gene, and the gene that a paralog was made from
    events = {event.label: event for event in simulation.events}
    for paralog in simulation.paralogs:
        with_copy = paralog.of_event != "none"
        kind_of[paralog.of_gene_id] = KINDS[0] if with_copy else KINDS[2]
        kind_of[paralog.gene_id] = KINDS[1] if with_copy else KINDS[3]
        pair_of[paralog.gene_id] = paralog.of_gene_id
    retained = {  # the junctions that the copies of the five parents retain
        (events[label].transcript_id, junction.index)
        for label in ABSENT
        for junction in events[label].retained_junctions
    }
    intron_of, index_of = {}, {}
    for row in table(junctions):
        intron = (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
        intron_of[(row["transcript_id"], row["junction_index"])] = intron
        index_of[intron] = row["junction_index"]  # one transcript for a gene here
    found = {}
    for places, body in (
        ("records", [line for group in groups for line in group]),
        (PLACES[1], with_tags),
    ):
        out = mapped.root / places
        write_junction_evidence([*head, *body], junctions, out, "tx")
        evidence = out / "tx/tx.junction_evidence.tsv"
        write_genome_evidence(genome, junctions, evidence, out, "g", probe=PROBE)
        # the smallest edit distance of a molecule's records at an intron
        best: dict[tuple, dict[str, int]] = defaultdict(dict)
        for row in table(evidence):
            where = intron_of[(row["transcript_id"], row["junction_index"])]
            distance = edit_distance(body[int(row["record_number"]) - 1])
            names = best[(where[0], index_of[where])]
            names[row["read_name"]] = min(distance, names.get(row["read_name"], distance))
        counts = {kind: Counter() for kind in KINDS}
        seen = set()
        for row in table(out / "g/g.genome_intron_support.tsv"):
            intron = (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
            kind = kind_of.get(row["gene_id"])
            if kind is None:
                continue
            seen.add(intron)
            counts[kind]["called"] += row["meets_min_support"] == "yes"
            counts[kind]["molecules"] += int(row["supporting_molecules"])
        for (transcript, index), intron in intron_of.items():
            kind = kind_of.get(intron[0])
            if kind is None:
                continue
            here = counts[kind]
            if kind == KINDS[0]:
                if (transcript, int(index)) not in retained:
                    continue
                spanning = set().union(
                    *mapped.mate_spanning.get((transcript, int(index)), {}).values()
                )
                here["with_10_spanning"] += len(spanning) >= SUPPORT
            here["introns"] += 1
            if intron[0] in pair_of:
                ours = best.get((intron[0], index), {})
                theirs = best.get((pair_of[intron[0]], index), {})
                for name in ours.keys() & theirs.keys():
                    here["also_at_the_gene"] += 1
                    if theirs[name] < ours[name]:
                        here["fits_the_gene_better"] += 1
                    elif theirs[name] == ours[name]:
                        here["fits_both_alike"] += 1
                    else:
                        here["fits_the_paralog_better"] += 1
        mapping = {
            "records": tags["records"],
            "records_with_XA": tags["records_with_XA"],
            "XA_places_added": tags["XA_places_added"],
            "SA_places_without_a_record": tags["SA_places_without_a_record"],
        }
        for kind in KINDS:
            counts[kind].update(mapping)
            found[(places, kind)] = counts[kind]
    return found


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seeds", type=int, nargs="+", required=True)
    parser.add_argument("--read-lengths", type=int, nargs="+", default=[76])
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    missing = stage.missing_tools()
    if missing:
        raise SystemExit(f"needs {' and '.join(missing)} on the PATH")
    lines = []
    for length in options.read_lengths:
        for identity in IDENTITIES:
            paralogs = tuple((label, identity) for label in ABSENT)
            paralogs += (("none", identity),) * WITHOUT_A_COPY
            totals: dict[tuple, Counter] = defaultdict(Counter)
            for seed in options.seeds:
                for name, bwa in OPTIONS:
                    with tempfile.TemporaryDirectory() as folder:
                        mapped = stage.map_reads(
                            Path(folder) / "sample",
                            seed,
                            transcript_options=bwa,
                            short_read_length=length,
                            paralogs=paralogs,
                        )
                        found = measure(mapped)
                    for (places, kind), counts in found.items():
                        totals[(name, places, kind)].update(counts)
                        values = [counts[column] for column in (*COUNTS, *MAPPING)]
                        lines.append([length, seed, f"{identity:g}", name, places, kind, *values])
                print(
                    f"read length {length}, identity {identity:g}, seed {seed}",
                    file=sys.stderr,
                    flush=True,
                )
            for (name, places, kind), counts in totals.items():
                values = [counts[column] for column in (*COUNTS, *MAPPING)]
                lines.append([length, "total", f"{identity:g}", name, places, kind, *values])
    tools = stage.versions()
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    with open(options.out, "w") as out:
        out.write(
            "# made by docs/dev/benchmarks/paralog_places.py --seeds "
            + " ".join(map(str, options.seeds))
            + " --read-lengths "
            + " ".join(map(str, options.read_lengths))
            + "\n"
        )
        out.write(f"# bwa {tools['bwa']}. {tools['samtools']}. {tools['htslib']}.\n")
        out.write("\t".join(COLUMNS) + "\n")
        for line in lines:
            out.write("\t".join(map(str, line)) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
