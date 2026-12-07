"""Do the reads that support a junction still hold its intron?

    python intron_in_reads.py names JUNCTIONS.tsv EVIDENCE.tsv SUPPORT.tsv OUT_PREFIX
    samtools view -N OUT_PREFIX.read_names.txt GENOME.bam | \
        python intron_in_reads.py classify JUNCTIONS.tsv EVIDENCE.tsv SUPPORT.tsv OUT_PREFIX \
        [--reach REACH.junctions.tsv]

This looks at the reads themselves. A read that supports a junction of a spliced
transcript should not contain the intron. Here each supporting read is looked up in the
alignments of the same reads to the genome, and sorted by what those alignments show at
the intron of that junction, at the parent gene.

Classes of a read, for one junction:

``intron_present``
    A genome alignment has at least 20 bases of the intron aligned (or the whole intron
    if it is shorter), and at least 80% of the intron bases it covers are aligned. The
    read has a genome alignment that contains sequence of the annotated intron at the
    parent gene. That is what a read of the gene itself looks like, and it is
    consistent with its support for the junction being an artifact. It is not proof:
    the alignment need not reach an end of the intron, and this script does not check
    that the read bases which support the junction in the transcript alignment are the
    same bases that lie at the parent gene in the genome alignment.
``intron_deleted``
    A genome alignment covers both ends of the intron, at least 80% of the intron is a
    deletion or a skip, and fewer than 20 intron bases are aligned. The read lacks the
    intron and is aligned at the parent locus.
``conflicting``
    The evidence points both ways. Either one alignment has both many intron bases
    aligned and much of the intron deleted (for example ``120M980D100M`` over a
    1,000-base intron), or the read has one alignment of each of the two classes above.
    No conclusion about the intron is drawn from such a read.
``unclear``
    A genome alignment overlaps the intron and none of the above holds, for example an
    alignment that ends ten bases inside the intron.
``mapped_elsewhere``
    The read has genome alignments, and none overlaps the intron. This is what a read
    of a copy elsewhere in the genome looks like. It is evidence about where the read
    aligned, and not proof that a copy exists there.
``no_genome_alignment``
    No genome record of the read was in the input. Nothing is known about the read.

A read can be long enough to hold a copy and also the parent gene, when the two are
close together. Such a read is ``intron_present`` or ``conflicting`` although it truly
supports the copy. Look at near-parent cases one by one.

Only called junctions (``meets_min_support`` is ``yes``) are examined, with at most
``--max-reads`` supporting reads each, chosen in name order. JUNCTIONS.tsv must have
the columns ``contig``, ``intron_start``, and ``intron_end``. Every called junction
of SUPPORT.tsv must have named supporting reads in EVIDENCE.tsv. If one has none, the
two tables do not belong together, and both modes stop before writing anything.

``names`` writes ``OUT_PREFIX.read_names.txt`` and nothing else. ``classify`` reads
that file, and never writes it, so it is safe to use it for ``samtools view -N`` in the
same pipeline. ``classify`` stops with an error when the file does not match the reads
it would choose itself, and when the genome input holds no record of any chosen read.

Output of ``classify``:

``OUT_PREFIX.junctions.tsv``
    One row per called junction: the count of reads in each class, and ``majority``,
    the class of more than half of the reads examined, or ``none``.
``OUT_PREFIX.summary.json``
    Totals, and the number of junctions by majority class. With ``--reach`` (the
    ``junctions.tsv`` written by ``junction_reach.py`` for the same evidence table),
    also the number of junctions by group, by median reach (15 or less, or more), and
    by majority class. Every called junction is in exactly one cell.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

OPERATION = re.compile(r"(\d+)([MIDNSHP=X])")
CLASSES = (
    "intron_present",
    "intron_deleted",
    "conflicting",
    "unclear",
    "mapped_elsewhere",
    "no_genome_alignment",
)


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
    enough_aligned = aligned >= min(20, size)
    mostly_deleted = start < intron_start and end > intron_end and deleted >= 0.8 * size
    if enough_aligned and aligned >= 0.8 * (aligned + deleted):
        return "intron_present"
    if mostly_deleted and not enough_aligned:
        return "intron_deleted"
    if enough_aligned:
        return "conflicting"  # many intron bases aligned, and much of the intron missing
    return "unclear"


def combine(seen: set[str]) -> str:
    """Class of a read from the classes of its genome alignments over one intron."""
    if "conflicting" in seen or {"intron_present", "intron_deleted"} <= seen:
        return "conflicting"
    for name in ("intron_present", "intron_deleted", "unclear"):
        if name in seen:
            return name
    return "mapped_elsewhere"


def table(path: str) -> list[dict]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    parser.add_argument("mode", choices=("names", "classify"))
    parser.add_argument("junctions")
    parser.add_argument("evidence")
    parser.add_argument("support")
    parser.add_argument("out_prefix")
    parser.add_argument("--max-reads", type=int, default=200)
    parser.add_argument("--reach", help="junctions.tsv of junction_reach.py, for the cross table")
    args = parser.parse_args()
    names_path = Path(args.out_prefix + ".read_names.txt")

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
    without_evidence = sorted(called - set(readers))
    if without_evidence:
        examples = ", ".join(f"{t} junction {i}" for t, i in without_evidence[:5])
        raise SystemExit(
            f"{len(without_evidence)} of {len(called)} called junctions in {args.support} have "
            f"no named supporting read in {args.evidence}, for example {examples}. The two "
            "tables must come from the same junction-evidence run."
        )
    chosen = {key: sorted(readers[key])[: args.max_reads] for key in called}
    # read name -> junctions it was chosen for
    wanted: dict[str, list[tuple]] = defaultdict(list)
    for key, names in chosen.items():
        for name in names:
            wanted[name].append(key)

    if args.mode == "names":
        names_path.parent.mkdir(parents=True, exist_ok=True)
        with open(names_path, "w") as handle:
            handle.write("".join(name + "\n" for name in sorted(wanted)))
        print(f"{len(wanted)} read names for {len(chosen)} called junctions", file=sys.stderr)
        return

    # classify: the names file is read, never written
    try:
        listed = set(names_path.read_text().split("\n")) - {""}
    except OSError as error:
        raise SystemExit(
            f"cannot read {names_path}: {error}. Run the 'names' mode first."
        ) from None
    if listed != set(wanted):
        raise SystemExit(
            f"{names_path} has {len(listed)} names and this run would choose {len(wanted)}. "
            "Run the 'names' mode again with the same tables and --max-reads."
        )
    if sys.stdin.isatty():
        raise SystemExit("no SAM records on standard input")

    seen_reads: set[str] = set()
    found: dict[tuple, set[str]] = defaultdict(set)  # (junction, read) -> classes seen
    records = 0
    for line in sys.stdin:
        if line.startswith("@"):
            continue
        fields = line.split("\t", 6)
        if len(fields) < 6 or fields[0] not in wanted:
            continue
        if fields[2] == "*" or fields[5] == "*" or (fields[1].isdecimal() and int(fields[1]) & 4):
            continue  # an unmapped record says nothing about where the read aligns
        records += 1
        seen_reads.add(fields[0])
        for key in wanted[fields[0]]:
            _gene, _position, contig, intron_start, intron_end = introns[key]
            if fields[2] != contig:
                continue
            shown = classify(fields[5], int(fields[3]), intron_start, intron_end)
            if shown is not None:
                found[(key, fields[0])].add(shown)
    if wanted and not seen_reads:
        raise SystemExit(
            f"the genome input has no mapped record of any of the {len(wanted)} chosen reads. "
            "Did the command before the pipe fail?"
        )

    reach = {}
    if args.reach:
        for row in table(args.reach):
            reach[(row["transcript_id"], int(row["junction_index"]))] = row
        absent = set(chosen) - set(reach)
        if absent:
            raise SystemExit(f"{len(absent)} called junctions are not in {args.reach}")

    totals = dict.fromkeys(CLASSES, 0)
    majorities: Counter = Counter()
    cross: dict[str, Counter] = defaultdict(Counter)
    names_path.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out_prefix + ".junctions.tsv", "w") as out:
        out.write(
            "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tintron_start\t"
            "intron_end\tsupporting_reads\treads_examined\t" + "\t".join(CLASSES) + "\tmajority\n"
        )
        for key in sorted(chosen):
            gene, position, contig, intron_start, intron_end = introns[key]
            counts = dict.fromkeys(CLASSES, 0)
            for name in chosen[key]:
                if name not in seen_reads:
                    counts["no_genome_alignment"] += 1
                else:
                    counts[combine(found.get((key, name), set()))] += 1
            for name, count in counts.items():
                totals[name] += count
            examined = len(chosen[key])
            majority = next((n for n, c in counts.items() if c > examined / 2), "none")
            majorities[majority] += 1
            if reach:
                row = reach[key]
                short = float(row["median_reach"]) <= 15
                where = f"{row['group']}, median reach {'15 or less' if short else 'over 15'}"
                cross[where][majority] += 1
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
                        majority,
                    )
                )
                + "\n"
            )
    order = (*CLASSES, "none")
    result = {
        "chosen_reads": len(wanted),
        "chosen_reads_with_a_mapped_genome_record": len(seen_reads),
        "genome_records_of_chosen_reads": records,
        "read_junction_pairs": totals,
        "junctions": len(chosen),
        "junctions_by_majority": {name: majorities[name] for name in order},
    }
    if reach:
        result["junctions_by_group_reach_and_majority"] = {
            where: {"junctions": sum(counts.values()), **{name: counts[name] for name in order}}
            for where, counts in sorted(cross.items())
        }
    with open(args.out_prefix + ".summary.json", "w") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
