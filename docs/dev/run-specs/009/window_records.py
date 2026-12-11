#!/usr/bin/env python3
"""Every supporting record of an evidence table, looked at with wider windows around
its junction.

    samtools view -h TX.bam | python window_records.py \\
        --evidence BASE.junction_evidence.tsv --out windows/records \\
        [--package 25=W25.junction_evidence.tsv ...] [--draw DRAW.tsv]

``BASE.junction_evidence.tsv`` is the table of ``retrodetector junction-evidence`` with
its defaults (an overhang of 10 and an allowance of 10 inserted bases), made from the
same alignments in the same order: a row is found again by the number of its record in
the input. The script stops when a row's record is not the record of that number.

For every row and every overhang (10, 25, 50, and 100 unless ``--overhangs`` says
otherwise) it works out what the evidence stage asks, each thing apart:

``span``
    ``yes`` when the record covers the overhang in transcript bases on each side of the
    junction. This is the first test of the stage.
``covered_left``, ``covered_right``
    Transcript bases of the window that lie inside the record. Both are the overhang
    when ``span`` is ``yes``. Otherwise the window is partial, and the next four
    columns are of the part that the record covers.
``aligned_left``, ``aligned_right``
    Read bases aligned to those transcript bases (``M``, ``=``, ``X``). Deleted and
    skipped transcript bases are covered and not aligned.
``inserted``
    Read bases inserted between two transcript bases of the window, as the stage counts
    them. The second test of the stage is that this is at most the allowance.
``largest_insertion``, ``largest_insertion_offset``
    The longest single insertion among them, and where it lies: after the transcript
    base that many bases behind the junction (``0`` is at the junction, negative is
    before it). A dot when there is none.
``passes``
    ``yes`` when ``span`` is ``yes`` and ``inserted`` is at most the allowance: what
    ``retrodetector junction-evidence --junction-overhang`` counts.

It writes:

``<out>.rows.tsv``
    One line for each row of the evidence table, with the columns above for each
    overhang (``span_25``, ``inserted_25``, and so on). Large. It stays on the cluster.
``<out>.summary.tsv``
    For each overhang: the rows, those with ``span``, those of them over the allowance,
    those that pass, the rows without ``span`` whose partial window is over the
    allowance, and the rows with an insertion of 20 bases or more in the window.
``<out>.span_only.w<N>.junction_evidence.tsv``
    For each overhang but 10: the lines of the evidence table whose record has ``span``,
    unchanged. ``retrodetector genome-evidence`` reads it as an evidence table. It is
    the rule "span alone", with the insertion test left as it was at 10 bases.
``<out>.draw.tsv``
    With ``--draw``: the lines of ``<out>.rows.tsv`` for the readings of that table,
    which are found by read, transcript, junction, and record number.
``<out>.summary.json``
    The settings, the counts of records, and for each ``--package`` table whether it
    is the same as what passes here. The same means: no row of the table twice, as
    many rows as pass here, the same rows by record number, read, transcript, and
    junction, and in every row the inserted and aligned bases of the window as they
    are worked out here. The evidence table itself is checked in the same way against
    the window of 10. The script ends with an error when a table is not the same.

It needs the ``retrodetector`` package for its CIGAR functions, and nothing else.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

from retrodetector.cigar import junction_window, parse_cigar, reference_length

OVERHANGS = (10, 25, 50, 100)
MEASURES = (
    "span",
    "covered_left",
    "covered_right",
    "aligned_left",
    "aligned_right",
    "inserted",
    "largest_insertion",
    "largest_insertion_offset",
    "passes",
)
KEYS = ("record_number", "read_name", "gene_id", "transcript_id", "junction_index")
ROW_KEY = ("record_number", "read_name", "transcript_id", "junction_index")
# the columns of an evidence table for its own window, and the measure that each is
WINDOW_COLUMNS = (
    ("window_inserted", "inserted"),
    ("window_aligned_left", "aligned_left"),
    ("window_aligned_right", "aligned_right"),
)
NEEDED = (*KEYS, "flag", "junction_position", "alignment_start", "alignment_end")
LARGE = 20  # an insertion of this many bases or more is counted in the summary


def largest_insertion(operations, position: int, junction: int, overhang: int):
    """The longest insertion that the stage counts in the window, and its offset."""
    window_start, window_end = junction - overhang + 1, junction + overhang
    last = position - 1
    best = None
    for length, code in operations:
        if code in "MDN=X":
            last += length
            if last >= window_end:
                break
        elif code == "I" and window_start <= last < window_end:
            # the first of the longest: the one nearest to the start of the record
            if best is None or length > best[0]:
                best = (length, last - junction)
    return best


def measure(operations, position: int, junction: int, overhang: int, allowance: int) -> dict:
    end = position + reference_length(operations) - 1
    span = position + overhang - 1 <= junction <= end - overhang
    window = junction_window(operations, position, junction, overhang)
    largest = largest_insertion(operations, position, junction, overhang)
    return {
        "span": "yes" if span else "no",
        "covered_left": max(0, min(junction, end) - max(position, junction - overhang + 1) + 1),
        "covered_right": max(0, min(end, junction + overhang) - max(position, junction + 1) + 1),
        "aligned_left": window.aligned_left,
        "aligned_right": window.aligned_right,
        "inserted": window.inserted,
        "largest_insertion": "." if largest is None else largest[0],
        "largest_insertion_offset": "." if largest is None else largest[1],
        "passes": "yes" if span and window.inserted <= allowance else "no",
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--evidence", type=Path, required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--overhangs", type=int, nargs="+", default=list(OVERHANGS))
    parser.add_argument("--max-insertions", type=int, default=10)
    parser.add_argument("--package", action="append", default=[], metavar="OVERHANG=TABLE")
    parser.add_argument("--draw", type=Path)
    options = parser.parse_args()
    overhangs = sorted(set(options.overhangs))
    packages = {}
    for item in options.package:
        overhang, _, path = item.partition("=")
        if not overhang.isdigit() or int(overhang) not in overhangs or not path:
            raise SystemExit(f"--package {item}: give OVERHANG=TABLE for one of the overhangs")
        packages[int(overhang)] = Path(path)

    with open(options.evidence, newline="") as handle:
        reader = csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(reader, None) or []
        missing = [name for name in NEEDED if name not in header]
        if missing:
            raise SystemExit(f"{options.evidence}: no column {', '.join(missing)}")
        at = {name: header.index(name) for name in NEEDED}
        lines = [line for line in reader]
    by_record: dict[int, list[int]] = defaultdict(list)
    for index, line in enumerate(lines):
        by_record[int(line[at["record_number"]])].append(index)

    measured: dict[int, dict[int, dict]] = {}
    records = 0
    for sam in sys.stdin:
        if sam.startswith("@") or not sam.strip():
            continue
        records += 1  # as the evidence stage numbers them
        if records not in by_record:
            continue
        columns = sam.rstrip("\r\n").split("\t")
        operations = parse_cigar(columns[5])
        position = int(columns[3])
        end = position + reference_length(operations) - 1
        for index in by_record[records]:
            line = lines[index]
            same = (
                columns[0] == line[at["read_name"]]
                and columns[1] == line[at["flag"]]
                and columns[2] == line[at["transcript_id"]]
                and position == int(line[at["alignment_start"]])
                and end == int(line[at["alignment_end"]])
            )
            if not same:
                raise SystemExit(
                    f"record {records} of the input is not the record of the evidence table "
                    f"({columns[0]} on {columns[2]} at {position}). The alignments must be "
                    "those the table was made from, in the same order."
                )
            junction = int(line[at["junction_position"]])
            measured[index] = {
                overhang: measure(operations, position, junction, overhang, options.max_insertions)
                for overhang in overhangs
            }
    absent = len(lines) - len(measured)
    if absent:
        raise SystemExit(f"{absent} row(s) of the evidence table have no record in the input")

    out = options.out
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    row_columns = [*KEYS, *(f"{name}_{overhang}" for overhang in overhangs for name in MEASURES)]
    counts: dict[int, Counter] = {overhang: Counter() for overhang in overhangs}
    passing: dict[int, dict[tuple, dict]] = {overhang: {} for overhang in overhangs}
    with open(f"{out}.rows.tsv", "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE)
        writer.writerow(row_columns)
        for index, line in enumerate(lines):
            values = [line[at[name]] for name in KEYS]
            for overhang in overhangs:
                found = measured[index][overhang]
                values += [found[name] for name in MEASURES]
                here = counts[overhang]
                over = found["inserted"] > options.max_insertions
                large = found["largest_insertion"] != "." and found["largest_insertion"] >= LARGE
                here["rows"] += 1
                here["with_span"] += found["span"] == "yes"
                here["with_span_over_the_allowance"] += found["span"] == "yes" and over
                here["pass"] += found["passes"] == "yes"
                here["without_span_over_the_allowance"] += found["span"] == "no" and over
                here["with_an_insertion_of_20_or_more"] += large
                if found["passes"] == "yes":
                    passing[overhang][tuple(line[at[name]] for name in ROW_KEY)] = found
            writer.writerow(values)
    names = (
        "rows",
        "with_span",
        "with_span_over_the_allowance",
        "pass",
        "without_span_over_the_allowance",
        "with_an_insertion_of_20_or_more",
    )
    with open(f"{out}.summary.tsv", "w") as handle:
        handle.write("\t".join(("overhang", *names)) + "\n")
        for overhang in overhangs:
            handle.write(
                "\t".join(map(str, (overhang, *(counts[overhang][n] for n in names)))) + "\n"
            )
    for overhang in overhangs:
        if overhang == 10:
            continue
        with open(f"{out}.span_only.w{overhang}.junction_evidence.tsv", "w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE)
            writer.writerow(header)
            writer.writerows(
                line
                for index, line in enumerate(lines)
                if measured[index][overhang]["span"] == "yes"
            )
    summary = {
        "evidence": str(options.evidence),
        "overhangs": overhangs,
        "max_insertions": options.max_insertions,
        "alignment_records": records,
        "rows": len(lines),
        "records_with_a_row": len(by_record),
        "same_rows_as_the_package": {},
    }
    differing = []
    compared = dict(packages)
    if 10 in overhangs:
        compared.setdefault(10, options.evidence)  # the evidence table against itself
    for overhang, path in sorted(compared.items()):
        with open(path, newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
            needed = (*ROW_KEY, *(column for column, _measure in WINDOW_COLUMNS))
            missing = [name for name in needed if name not in (reader.fieldnames or ())]
            if missing:
                raise SystemExit(f"{path}: no column {', '.join(missing)}")
            theirs = list(reader)
        ours = passing[overhang]
        keys = [tuple(row[name] for name in ROW_KEY) for row in theirs]
        distinct = set(keys)
        other_values = sum(
            1
            for key, row in zip(keys, theirs, strict=True)
            if key in ours
            and any(row[column] != str(ours[key][measure]) for column, measure in WINDOW_COLUMNS)
        )
        found = {
            "table": str(path),
            "rows_of_the_table": len(theirs),
            "rows_twice_in_the_table": len(keys) - len(distinct),
            "rows_that_pass_here": len(ours),
            "only_in_the_table": len(distinct - ours.keys()),
            "only_here": len(ours.keys() - distinct),
            "rows_with_other_inserted_or_aligned_bases": other_values,
        }
        found["same"] = (
            found["rows_of_the_table"] == found["rows_that_pass_here"]
            and not found["rows_twice_in_the_table"]
            and not found["only_in_the_table"]
            and not found["only_here"]
            and not other_values
        )
        summary["same_rows_as_the_package"][str(overhang)] = found
        if not found["same"]:
            differing.append(str(overhang))
    if options.draw is not None:
        with open(options.draw, newline="") as handle:
            wanted = [
                (
                    row["record_number"],
                    row["read_name"],
                    row["transcript_id"],
                    row["junction_index"],
                )
                for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
            ]
        where = {
            tuple(
                line[at[name]]
                for name in ("record_number", "read_name", "transcript_id", "junction_index")
            ): index
            for index, line in enumerate(lines)
        }
        lost = [key for key in wanted if key not in where]
        if lost:
            raise SystemExit(f"--draw: {len(lost)} reading(s) are not in the evidence table")
        with open(f"{out}.draw.tsv", "w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE)
            writer.writerow(["reading", *row_columns])
            for number, key in enumerate(wanted, start=1):
                line = lines[where[key]]
                values = [line[at[name]] for name in KEYS]
                for overhang in overhangs:
                    values += [measured[where[key]][overhang][name] for name in MEASURES]
                writer.writerow([number, *values])
        summary["readings_of_the_draw"] = len(wanted)
    Path(f"{out}.summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    if differing:
        raise SystemExit(
            f"what passes at an overhang of {', '.join(differing)} is not the same as the "
            f"package's table. See {out}.summary.json."
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
