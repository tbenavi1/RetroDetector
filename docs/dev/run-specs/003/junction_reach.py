"""How far do supporting alignments reach past each junction?

    samtools view BAM | python junction_reach.py EVIDENCE.tsv SUPPORT.tsv OUT_PREFIX \
        [--same BEST.AS.same --diff BEST.AS.diff]

A read of a spliced copy aligns across a junction and on through the next exon. A read
of the parent gene that still holds the intron can also be counted, when the aligner
extends the alignment of one exon a few bases past the junction. Such an alignment
stops just beyond the junction. This script measures that.

For each supporting record and junction of the evidence table:

* *reach* is the number of transcript bases the alignment covers on its shorter side
  of the junction
* *indel bases* and *mismatches* are counted in that shorter stretch, from the CIGAR
  string of the record. Mismatches are known only when the CIGAR uses ``=`` and ``X``
  (minimap2 ``--eqx``), and are written as a dot otherwise.

The SAM records on standard input must be the ones that were given to
``junction-evidence``, in the same order, with or without a header. They are matched
to the evidence table by record number. Without standard input (a terminal), only
reach is reported.

Each molecule is represented by its record with the longest reach. Output:

``OUT_PREFIX.junctions.tsv``
    One row per junction with support: molecules, whether it is called, the median
    reach, the number of molecules that reach 15 bases or fewer, the medians of indel
    bases and mismatches, and the group of its gene.
``OUT_PREFIX.summary.json``
    Counts per group, and how many called junctions would stay called if only molecules
    reaching more than 15, 20, 30, or 50 bases were counted.

With ``--same`` and ``--diff`` (the legacy ``best.AS.same`` and ``best.AS.diff`` files
of the same sample), each gene is put in a group by where the legacy workflow found its
best read cluster: ``distant`` when any cluster is away from the parent gene,
``parent_only`` when all are at the parent, and ``none`` otherwise.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import statistics
import sys
from collections import defaultdict

OPERATION = re.compile(r"(\d+)([MIDNSHP=X])")
THRESHOLDS = (15, 20, 30, 50)


def stretch_counts(cigar: str, start: int, low: int, high: int) -> tuple[int, int | None]:
    """Indel bases and mismatches between transcript positions low and high, inclusive.

    An insertion counts when it lies between two bases of the stretch or at its edge.
    """
    position = start
    indel = mismatch = 0
    extended = "=" in cigar or "X" in cigar
    for length, operation in OPERATION.findall(cigar):
        length = int(length)
        if operation == "I":
            if low <= position <= high + 1:
                indel += length
        elif operation in "DN":
            indel += max(0, min(position + length - 1, high) - max(position, low) + 1)
            position += length
        elif operation in "M=X":
            if operation == "X":
                mismatch += max(0, min(position + length - 1, high) - max(position, low) + 1)
            position += length
    return indel, (mismatch if extended else None)


def genes_of(path: str | None) -> set[str]:
    if not path:
        return set()
    with open(path) as handle:
        return {line.split("\t", 1)[0] for line in handle if line.strip()}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("evidence")
    parser.add_argument("support")
    parser.add_argument("out_prefix")
    parser.add_argument("--same")
    parser.add_argument("--diff")
    args = parser.parse_args()
    same, diff = genes_of(args.same), genes_of(args.diff)
    grouped = bool(args.same or args.diff)

    # evidence rows by record number
    by_record: dict[int, list[dict]] = defaultdict(list)
    with open(args.evidence, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
            if row["read_name"] != "*":
                by_record[int(row["record_number"])].append(row)

    cigars: dict[int, str] = {}
    if not sys.stdin.isatty():
        number = 0
        for line in sys.stdin:
            if line.startswith("@") or not line.strip():
                continue
            number += 1
            if number in by_record:
                fields = line.split("\t", 6)
                row = by_record[number][0]
                if fields[0] != row["read_name"] or fields[2] != row["transcript_id"]:
                    raise SystemExit(
                        f"record {number} is {fields[0]} on {fields[2]}, and the evidence table "
                        f"has {row['read_name']} on {row['transcript_id']}. The SAM records "
                        "must be the ones given to junction-evidence, in the same order."
                    )
                cigars[number] = fields[5]
        missing = len(by_record) - len(cigars)
        if cigars and missing:
            raise SystemExit(f"{missing} supporting records are not in the SAM input")

    # the best record of each molecule at each junction
    best: dict[tuple, dict[tuple, tuple]] = defaultdict(dict)
    for number, rows in by_record.items():
        for row in rows:
            junction = int(row["junction_position"])
            start, end = int(row["alignment_start"]), int(row["alignment_end"])
            left, right = junction - start + 1, end - junction
            reach = min(left, right)
            indel = mismatch = None
            if number in cigars:
                low, high = (start, junction) if left <= right else (junction + 1, end)
                indel, mismatch = stretch_counts(cigars[number], start, low, high)
            key = (row["gene_id"], row["transcript_id"], int(row["junction_index"]), junction)
            molecule = (row["read_group"], row["read_name"])
            if molecule not in best[key] or reach > best[key][molecule][0]:
                best[key][molecule] = (reach, indel, mismatch)

    called = {}
    with open(args.support, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
            key = (row["transcript_id"], int(row["junction_index"]))
            called[key] = (row["meets_min_support"], row.get("junction_informative", ""))
    minimum = None
    summary_path = args.support.replace("junction_support.tsv", "junction_evidence.summary.json")
    try:
        with open(summary_path) as handle:
            minimum = json.load(handle)["min_support"]
    except (OSError, KeyError, ValueError):
        pass
    minimum = minimum or 10

    def group(gene: str) -> str:
        if not grouped:
            return "all"
        return "distant" if gene in diff else ("parent_only" if gene in same else "none")

    def median(values):
        values = [value for value in values if value is not None]
        return statistics.median(values) if values else "."

    summary: dict[str, dict] = defaultdict(
        lambda: {
            "junctions_with_support": 0,
            "called_junctions": 0,
            "called_with_median_reach_15_or_less": 0,
            **{f"still_called_counting_only_reach_over_{t}": 0 for t in THRESHOLDS},
        }
    )
    with open(args.out_prefix + ".junctions.tsv", "w") as out:
        out.write(
            "gene_id\ttranscript_id\tjunction_index\tjunction_position\tgroup\tmolecules\t"
            "meets_min_support\tjunction_informative\tmedian_reach\tmolecules_reach_15_or_less\t"
            "median_indel_bases\tmedian_mismatches\n"
        )
        for key in sorted(best):
            gene, transcript, index, position = key
            values = list(best[key].values())
            reaches = [value[0] for value in values]
            meets, informative = called.get((transcript, index), ("no", ""))
            name = group(gene)
            entry = summary[name]
            entry["junctions_with_support"] += 1
            if meets == "yes":
                entry["called_junctions"] += 1
                entry["called_with_median_reach_15_or_less"] += statistics.median(reaches) <= 15
                for threshold in THRESHOLDS:
                    entry[f"still_called_counting_only_reach_over_{threshold}"] += (
                        sum(reach > threshold for reach in reaches) >= minimum
                    )
            out.write(
                "\t".join(
                    str(value)
                    for value in (
                        gene,
                        transcript,
                        index,
                        position,
                        name,
                        len(values),
                        meets,
                        informative,
                        statistics.median(reaches),
                        sum(reach <= 15 for reach in reaches),
                        median(value[1] for value in values),
                        median(value[2] for value in values),
                    )
                )
                + "\n"
            )
    result = {
        "min_support": minimum,
        "cigars_read": len(cigars),
        "groups": dict(sorted(summary.items())),
    }
    with open(args.out_prefix + ".summary.json", "w") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
