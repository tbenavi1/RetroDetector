#!/usr/bin/env python3
"""The new stage and the rule of run 003, on the same reads of each junction.

    python read_by_read.py INTRONS.junctions.tsv EVIDENCE.tsv GENOME.sam \\
        GENOME_EVIDENCE.tsv OUT_PREFIX [--max-reads 200]

Run 003 labeled each called junction by the class of more than half of its reads, among
at most 200 reads chosen in name order. ``retrodetector genome-evidence`` calls a
junction when ten molecules are left. Those are two decisions, and a junction can keep
ten molecules while most of its reads hold the intron. So the two rules are compared
here read by read, on the reads that run 003 looked at.

Run 003 kept no table of its reads, and its choice of reads is a rule: for every called
junction, the named supporting reads of the evidence table in name order, and the first
``--max-reads`` of them. This script makes that choice again and classes each chosen
read with the functions of run 003 itself (``../003/intron_in_reads.py``), from the same
genome records. It then checks its counts against the table of run 003, junction by
junction and class by class, and stops when one differs: the inputs would then not be
those of run 003.

``INTRONS.junctions.tsv``
    The table of run 003 (``docs/dev/run-reports/003/introns/``): the called junctions,
    where their introns lie, and the counts to check against.
``EVIDENCE.tsv``
    The evidence table of the same alignments. The one that run 006 makes again has
    the same rows as that of run 003.
``GENOME.sam``
    The genome records of the supporting reads, as SAM text.
``GENOME_EVIDENCE.tsv``
    The rows of ``retrodetector genome-evidence`` for that evidence table.

A read here is a read name, as in run 003. Its category in the new stage is that of its
rows for the junction, by the order of the stage: one row that counts is enough.

Two readings of one read for one junction are

``same``
    ``intron_present`` and ``parent_with_intron``, ``intron_deleted`` and
    ``parent_without_intron``, or ``mapped_elsewhere`` and ``elsewhere``.
``opposed``
    One says that the read holds the intron and the other that it does not:
    ``intron_present`` beside ``elsewhere`` or ``parent_without_intron``, or
    ``parent_with_intron`` beside ``mapped_elsewhere`` or ``intron_deleted``.
``other``
    Anything else: one of the two draws no conclusion, or they differ about the place
    and not about the intron.

Neither rule is truth, and ``same`` does not show that either is right.

``OUT_PREFIX.cross.tsv``
    The reads by class in run 003 and category in the new stage: for the junctions of
    which run 003 examined every read (``all_examined``), for those where it stopped at
    ``--max-reads`` (``capped``), and for both.
``OUT_PREFIX.junctions.tsv``
    One line per junction: its reads, whether all were examined, the majority of run
    003, the reads in each category of the new stage, and how many readings are the
    same, opposed, and other.
``OUT_PREFIX.opposed.tsv``
    Every opposed reading, with the row of the new stage that gave the category.
``OUT_PREFIX.for_review.tsv``
    Twenty of them to look at by hand, or fewer if there are fewer: ten where run 003
    says ``intron_present``, and ten where the new stage says ``parent_with_intron``.
    They are taken in the order of transcript, junction, and read name, one for a
    junction, and no read twice, so that they are twenty molecules at twenty junctions.
``OUT_PREFIX.summary.json``
    The totals.
``OUT_PREFIX.readings.tsv``
    Only with ``--all-readings``, which run specification 011 added: every reading, with
    the columns of the opposed ones and two more, whether it is ``same``, ``opposed``,
    or ``other``, and whether every read of its junction was examined. Its opposed
    lines are the lines of ``OUT_PREFIX.opposed.tsv``. Nothing else that the script
    writes changes with the option.

It needs Python 3.10 and nothing else.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

CATEGORIES = ("elsewhere", "parent_without_intron", "unclear", "not_aligned", "parent_with_intron")
SAME = {
    ("intron_present", "parent_with_intron"),
    ("intron_deleted", "parent_without_intron"),
    ("mapped_elsewhere", "elsewhere"),
}
OPPOSED = {
    ("intron_present", "elsewhere"),
    ("intron_present", "parent_without_intron"),
    ("mapped_elsewhere", "parent_with_intron"),
    ("intron_deleted", "parent_with_intron"),
}
SHOWN = (
    "record_number",
    "read_base_before",
    "read_base_after",
    "probe_before",
    "probe_after",
    "genome_before",
    "genome_after",
    "extra",
    "records",
    "record_before",
    "record_after",
    "intron_aligned",
    "intron_skipped",
    "explanations",
)
FOR_REVIEW = 10


def run_003():
    """The script of run 003, for its two functions and its classes."""
    path = Path(__file__).resolve().parents[1] / "003/intron_in_reads.py"
    spec = importlib.util.spec_from_file_location("intron_in_reads", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def table(path: str, needed: tuple[str, ...]) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = [name for name in needed if name not in (reader.fieldnames or ())]
        if missing:
            raise SystemExit(f"{path}: missing columns {', '.join(missing)}")
        return list(reader)


def reading(before: str, now: str) -> str:
    if (before, now) in SAME:
        return "same"
    return "opposed" if (before, now) in OPPOSED else "other"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("introns")
    parser.add_argument("evidence")
    parser.add_argument("genome_sam")
    parser.add_argument("genome_evidence")
    parser.add_argument("prefix")
    parser.add_argument("--max-reads", type=int, default=200)
    parser.add_argument("--all-readings", action="store_true")
    options = parser.parse_args()
    before = run_003()
    classes = before.CLASSES
    needed = ("gene_id", "transcript_id", "junction_index", "contig", "intron_start", "intron_end")
    counted = ("supporting_reads", "reads_examined", "majority", *classes)
    junctions = {
        (row["transcript_id"], row["junction_index"]): row
        for row in table(options.introns, (*needed, *counted))
    }
    # the reads that run 003 chose: in name order, the first of each junction
    readers: dict[tuple[str, str], set[str]] = defaultdict(set)
    for row in table(options.evidence, ("transcript_id", "junction_index", "read_name")):
        where = (row["transcript_id"], row["junction_index"])
        if where in junctions and row["read_name"] != "*":
            readers[where].add(row["read_name"])
    chosen = {}
    for where, row in junctions.items():
        names = sorted(readers[where])
        chosen[where] = names[: options.max_reads]
        if (len(names), len(chosen[where])) != (
            int(row["supporting_reads"]),
            int(row["reads_examined"]),
        ):
            raise SystemExit(
                f"{where[0]} junction {where[1]} has {len(names)} named reads in "
                f"{options.evidence}, of which {len(chosen[where])} are chosen, and "
                f"{options.introns} says {row['supporting_reads']} and {row['reads_examined']}. "
                "The evidence table or --max-reads is not that of run 003."
            )
    wanted: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for where, names in chosen.items():
        for name in names:
            wanted[name].append(where)
    # the class of run 003 for each of them, from the genome records
    seen: set[str] = set()
    shown: dict[tuple[tuple[str, str], str], set[str]] = defaultdict(set)
    with open(options.genome_sam) as handle:
        for line in handle:
            if line.startswith("@"):
                continue
            fields = line.split("\t", 6)
            if len(fields) < 6 or fields[0] not in wanted:
                continue
            if fields[2] == "*" or fields[5] == "*" or int(fields[1]) & 4:
                continue
            seen.add(fields[0])
            for where in wanted[fields[0]]:
                row = junctions[where]
                if fields[2] != row["contig"]:
                    continue
                start, end = int(row["intron_start"]), int(row["intron_end"])
                found = before.classify(fields[5], int(fields[3]), start, end)
                if found is not None:
                    shown[(where, fields[0])].add(found)
    earlier = {}
    for where, names in chosen.items():
        for name in names:
            earlier[(where, name)] = (
                before.combine(shown.get((where, name), set()))
                if name in seen
                else "no_genome_alignment"
            )
        counts = Counter(earlier[(where, name)] for name in names)
        row = junctions[where]
        if any(counts[name] != int(row[name]) for name in classes):
            mine = ", ".join(f"{name} {counts[name]}" for name in classes)
            raise SystemExit(
                f"{where[0]} junction {where[1]}: the reads class as {mine}, and "
                f"{options.introns} has other counts. The genome records are not those "
                "of run 003."
            )
    # the category of the new stage for the same reads
    rank = {name: number for number, name in enumerate(CATEGORIES)}
    best: dict[tuple[tuple[str, str], str], dict[str, str]] = {}
    columns = ("transcript_id", "junction_index", "read_name", "category", *SHOWN)
    for row in table(options.genome_evidence, columns):
        key = ((row["transcript_id"], row["junction_index"]), row["read_name"])
        if key not in earlier:
            continue
        if row["category"] not in rank:
            raise SystemExit(f"{options.genome_evidence}: unknown category {row['category']}")
        if key not in best or rank[row["category"]] < rank[best[key]["category"]]:
            best[key] = row
    absent = sorted(set(earlier) - set(best))
    if absent:
        (transcript, index), name = absent[0]
        raise SystemExit(
            f"{len(absent)} chosen reads have no row in {options.genome_evidence}, for "
            f"example {name} for {transcript} junction {index}. The table is not of this "
            "evidence."
        )
    cross: dict[tuple[str, str], Counter] = defaultdict(Counter)
    readings = Counter()
    opposed = []
    every = []
    with open(f"{options.prefix}.junctions.tsv", "x") as out:
        header = ("gene_id", "transcript_id", "junction_index", "supporting_reads")
        header += ("reads_examined", "examined", "majority_in_run_003", *CATEGORIES)
        out.write("\t".join((*header, "same", "opposed", "other")) + "\n")
        for where in sorted(chosen, key=lambda found: (found[0], int(found[1]))):
            row = junctions[where]
            examined = "all_examined" if len(readers[where]) == len(chosen[where]) else "capped"
            now = Counter()
            how = Counter()
            for name in chosen[where]:
                pair = (earlier[(where, name)], best[(where, name)]["category"])
                now[pair[1]] += 1
                how[reading(*pair)] += 1
                for group in (examined, "both"):
                    cross[(group, pair[0])][pair[1]] += 1
                if reading(*pair) == "opposed":
                    opposed.append((where, name, *pair))
                every.append((where, name, *pair, reading(*pair), examined))
            readings.update({(examined, name): count for name, count in how.items()})
            values = [row["gene_id"], *where, row["supporting_reads"], row["reads_examined"]]
            values += [examined, row["majority"], *(str(now[name]) for name in CATEGORIES)]
            values += [str(how[name]) for name in ("same", "opposed", "other")]
            out.write("\t".join(values) + "\n")
    with open(f"{options.prefix}.cross.tsv", "x") as out:
        out.write("\t".join(("junctions", "class_in_run_003", "reads", *CATEGORIES)) + "\n")
        for group in ("all_examined", "capped", "both"):
            for name in classes:
                counts = cross[(group, name)]
                values = [group, name, str(sum(counts.values()))]
                out.write("\t".join(values + [str(counts[c]) for c in CATEGORIES]) + "\n")
    start = ("gene_id", "transcript_id", "junction_index", "read_name")
    header = (*start, "class_in_run_003", "category", *SHOWN)
    opposed.sort(key=lambda found: (found[0][0], int(found[0][1]), found[1]))
    lines = []
    for where, name, earlier_class, category in opposed:
        row = best[(where, name)]
        values = [junctions[where]["gene_id"], *where, name, earlier_class, category]
        lines.append(values + [row[column] for column in SHOWN])
    with open(f"{options.prefix}.opposed.tsv", "x") as out:
        out.write("\t".join(header) + "\n")
        out.writelines("\t".join(line) + "\n" for line in lines)
    if options.all_readings:
        every.sort(key=lambda found: (found[0][0], int(found[0][1]), found[1]))
        with open(f"{options.prefix}.readings.tsv", "x") as out:
            out.write("\t".join((*header, "reading", "examined")) + "\n")
            for where, name, earlier_class, category, kind, examined in every:
                row = best[(where, name)]
                values = [junctions[where]["gene_id"], *where, name, earlier_class, category]
                values += [row[column] for column in SHOWN]
                out.write("\t".join([*values, kind, examined]) + "\n")
    # twenty molecules at twenty junctions, ten of each direction
    taken_junctions: set[tuple[str, str]] = set()
    taken_reads: set[str] = set()
    review = []
    for holds in ("run_003", "new_stage"):
        count = 0
        for line in lines:
            where, name = (line[1], line[2]), line[3]
            if (line[4] == "intron_present") != (holds == "run_003"):
                continue
            if count == FOR_REVIEW or where in taken_junctions or name in taken_reads:
                continue
            taken_junctions.add(where)
            taken_reads.add(name)
            review.append(line)
            count += 1
    with open(f"{options.prefix}.for_review.tsv", "x") as out:
        out.write("\t".join(header) + "\n")
        out.writelines("\t".join(line) + "\n" for line in review)
    groups = Counter(
        "all_examined" if len(readers[where]) == len(names) else "capped"
        for where, names in chosen.items()
    )
    summary = {
        "max_reads": options.max_reads,
        "junctions": len(chosen),
        "junctions_all_examined": groups["all_examined"],
        "junctions_capped": groups["capped"],
        "readings": len(earlier),
        "readings_by_kind": {
            group: {name: readings[(group, name)] for name in ("same", "opposed", "other")}
            for group in ("all_examined", "capped")
        },
        "opposed_run_003_says_intron_present": sum(line[4] == "intron_present" for line in lines),
        "opposed_new_stage_says_parent_with_intron": sum(
            line[5] == "parent_with_intron" for line in lines
        ),
        "for_review": len(review),
    }
    with open(f"{options.prefix}.summary.json", "x") as out:
        json.dump(summary, out, indent=2)
        out.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
