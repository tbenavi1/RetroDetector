"""Do the reads that support a junction still hold its intron?

    samtools view GENOME.bam | python intron_in_reads.py JUNCTIONS.tsv EVIDENCE.tsv \
        SUPPORT.tsv OUT_PREFIX [--max-reads 200]

This looks at the reads themselves. A read that supports a junction of a spliced
transcript should not contain the intron. Here each supporting read is looked up in the
alignments of the same reads to the genome. If one of its genome alignments covers the
intron of that junction at the parent gene, the read is sorted by what the alignment
shows there:

``intron_present``
    At least 20 bases of the intron (or the whole intron if it is shorter) are aligned.
    The read holds the intron. It comes from the gene itself, and its support for the
    junction is an artifact.
``intron_deleted``
    The alignment covers both ends of the intron and at least 80% of the intron is a
    deletion or a skip. The read lacks the intron at the parent locus.
``unclear``
    A genome alignment overlaps the intron and neither of the above holds.
``not_at_parent``
    No genome alignment of the read overlaps the intron. This is what a read of a
    copy elsewhere in the genome looks like.

A read with several genome alignments over the intron gets the first class in the
order above that any of them shows.

A read can be long enough to hold a copy and also the parent gene, when the two are
close together. Such a read is ``intron_present`` although it truly supports the copy.
Judge a junction by the majority of its reads, and look at near-parent cases one by one.

Only called junctions (``meets_min_support`` is ``yes``) are examined, with at most
``--max-reads`` supporting reads each, chosen in name order. JUNCTIONS.tsv must have
the columns ``contig``, ``intron_start``, and ``intron_end``.

Run it once to get the read names, then filter the genome BAM by them, which is much
faster than reading the whole file:

    python intron_in_reads.py JUNCTIONS.tsv EVIDENCE.tsv SUPPORT.tsv OUT_PREFIX --names-only
    samtools view -N OUT_PREFIX.read_names.txt GENOME.bam | python intron_in_reads.py ...

Output: ``OUT_PREFIX.junctions.tsv`` with the four counts per junction, and
``OUT_PREFIX.summary.json`` with totals.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import defaultdict

OPERATION = re.compile(r"(\d+)([MIDNSHP=X])")
CLASSES = ("intron_present", "intron_deleted", "unclear", "not_at_parent")


def classify(cigar: str, start: int, intron_start: int, intron_end: int) -> str | None:
    """Class of one genome alignment for one intron. None when they do not overlap."""
    position = start
    aligned = deleted = 0
    for length, operation in OPERATION.findall(cigar):
        length = int(length)
        if operation in "M=XDN":
            inside = max(
                0, min(position + length - 1, intron_end) - max(position, intron_start) + 1
            )
            if operation in "DN":
                deleted += inside
            else:
                aligned += inside
            position += length
    end = position - 1
    if end < intron_start or start > intron_end:
        return None
    size = intron_end - intron_start + 1
    if aligned >= min(20, size):
        return "intron_present"
    if start < intron_start and end > intron_end and deleted >= 0.8 * size:
        return "intron_deleted"
    return "unclear"


def table(path: str) -> list[dict]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("junctions")
    parser.add_argument("evidence")
    parser.add_argument("support")
    parser.add_argument("out_prefix")
    parser.add_argument("--max-reads", type=int, default=200)
    parser.add_argument("--names-only", action="store_true")
    args = parser.parse_args()

    called = {
        (row["transcript_id"], int(row["junction_index"]))
        for row in table(args.support)
        if row["meets_min_support"] == "yes"
    }
    introns = {}
    for row in table(args.junctions):
        key = (row["transcript_id"], int(row["junction_index"]))
        if key in called:
            introns[key] = (
                row["gene_id"],
                int(row["junction_position"]),
                row["contig"],
                int(row["intron_start"]),
                int(row["intron_end"]),
            )
    missing = called - set(introns)
    if missing:
        raise SystemExit(f"{len(missing)} called junctions are not in {args.junctions}")

    readers: dict[tuple, set[str]] = defaultdict(set)
    with open(args.evidence, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
            key = (row["transcript_id"], int(row["junction_index"]))
            if key in called and row["read_name"] != "*":
                readers[key].add(row["read_name"])
    chosen = {key: sorted(names)[: args.max_reads] for key, names in readers.items()}
    # read name -> junctions it was chosen for
    wanted: dict[str, list[tuple]] = defaultdict(list)
    for key, names in chosen.items():
        for name in names:
            wanted[name].append(key)
    with open(args.out_prefix + ".read_names.txt", "w") as handle:
        handle.write("".join(name + "\n" for name in sorted(wanted)))
    if args.names_only:
        print(f"{len(wanted)} read names for {len(chosen)} called junctions", file=sys.stderr)
        return

    rank = {name: number for number, name in enumerate(CLASSES)}
    found: dict[tuple, str] = {}  # (junction, read) -> best class seen
    records = 0
    for line in sys.stdin:
        if line.startswith("@"):
            continue
        fields = line.split("\t", 6)
        if len(fields) < 6 or fields[0] not in wanted or fields[5] == "*":
            continue
        records += 1
        for key in wanted[fields[0]]:
            _gene, _position, contig, intron_start, intron_end = introns[key]
            if fields[2] != contig:
                continue
            seen = classify(fields[5], int(fields[3]), intron_start, intron_end)
            if seen is not None and rank[seen] < rank[found.get((key, fields[0]), "not_at_parent")]:
                found[(key, fields[0])] = seen

    totals = dict.fromkeys(CLASSES, 0)
    junction_totals = {"junctions": 0, "mostly_intron_present": 0, "mostly_not_at_parent": 0}
    with open(args.out_prefix + ".junctions.tsv", "w") as out:
        out.write(
            "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tintron_start\t"
            "intron_end\tsupporting_reads\treads_examined\t" + "\t".join(CLASSES) + "\n"
        )
        for key in sorted(chosen):
            gene, position, contig, intron_start, intron_end = introns[key]
            counts = dict.fromkeys(CLASSES, 0)
            for name in chosen[key]:
                counts[found.get((key, name), "not_at_parent")] += 1
            for name, count in counts.items():
                totals[name] += count
            examined = len(chosen[key])
            junction_totals["junctions"] += 1
            junction_totals["mostly_intron_present"] += counts["intron_present"] > examined / 2
            junction_totals["mostly_not_at_parent"] += counts["not_at_parent"] > examined / 2
            out.write(
                "\t".join(
                    str(value)
                    for value in (
                        gene,
                        key[0],
                        key[1],
                        position,
                        contig,
                        intron_start,
                        intron_end,
                        len(readers[key]),
                        examined,
                        *counts.values(),
                    )
                )
                + "\n"
            )
    result = {
        "genome_records_of_chosen_reads": records,
        "read_junction_pairs": totals,
        **junction_totals,
    }
    with open(args.out_prefix + ".summary.json", "w") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
