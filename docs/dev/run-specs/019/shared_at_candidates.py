#!/usr/bin/env python3
"""Run specification 019: the shared support of the candidate introns of the ten events.

``docs/dev/benchmarks/between_genes.py compare`` writes one row for every intron of a
line that has a row in the intron table of the package. The rule for Tan et al. reports
those counts for the candidate introns of its events, **beside the result and deciding
nothing**, and says that a candidate without a row there is reported with zero in every
column.

    python shared_at_candidates.py --events assay_events.tsv --lines preflight.lines.tsv \\
        --shared compare --out score/tan-2016.shared.tsv

``--shared`` is a folder with ``<line>/<line>.between_genes.introns.tsv`` for every line
that has a usable run. The script copies, for every candidate intron of every event, the
row of that table for the intron of the event's parent gene, with the event, the line,
and whether the intron is eligible before it. ``in_the_table`` says whether the row was
there. **Every count is of the molecules that the package counts** (``as_now``, the
supporting molecules of the reference span), and ``counts_are_of`` says so in every
row: a count here can be more than the molecules of the intron under another condition,
and is no part of them. Where the row was not there, every count is 0, every answer is
``no``, and no other gene is named. A line without a usable run has ``.`` in every
column.

It ends with an error, and writes nothing, when a table of a usable line is missing or
has an intron of a gene twice. It selects by the place of the intron and by nothing
else, and it reads no result of the scoring.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

KEY = ("gene_id", "contig", "intron_start", "intron_end")
FIRST = ("event", "line", "gene_id", "intron", "eligible", "counts_are_of", "in_the_table")
POPULATION = "as_now"


def table(path: Path, needed: tuple[str, ...]) -> tuple[list[str], list[dict[str, str]]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [name for name in needed if name not in (reader.fieldnames or ())]
        if missing:
            raise SystemExit(f"{path}: no column {', '.join(missing)}")
        return list(reader.fieldnames or ()), list(reader)


def listed(value: str) -> list[str]:
    return [] if value in ("", ".") else value.split(";")


def empty(column: str) -> str:
    """What a column says of an intron that has no row: no molecule, no call, no gene."""
    if column in ("other_genes", "junction_informative"):
        return "."
    return "no" if column == "called" or column.startswith("meets_") else "0"


def collect(events: Path, lines: Path, shared: Path) -> tuple[list[str], list[list[str]]]:
    state = {row["line"]: row["state"] for row in table(lines, ("line", "state"))[1]}
    needed = ("event", "line", "gene_ids", "candidate_introns", "eligible_introns")
    rows_of: dict[str, dict[tuple[str, ...], dict[str, str]]] = {}
    columns: list[str] | None = None
    for line in sorted(state):
        if state[line] != "ok":
            continue
        path = shared / line / f"{line}.between_genes.introns.tsv"
        if not path.exists():
            raise SystemExit(f"{path} is missing, and line {line} has a usable run")
        header, rows = table(path, KEY)
        kept = [name for name in header if name not in KEY]
        if columns is not None and kept != columns:
            raise SystemExit(f"{path}: not the columns of the tables of the other lines")
        columns = kept
        rows_of[line] = {}
        for row in rows:
            key = tuple(row[name] for name in KEY)
            if rows_of[line].setdefault(key, row) is not row:
                raise SystemExit(f"{path}: {' '.join(key)} has two rows")
    if columns is None:
        raise SystemExit(f"{lines}: no line has a usable run")
    out: list[list[str]] = []
    for event in table(events, needed)[1]:
        line, eligible = event["line"], set(listed(event["eligible_introns"]))
        if line not in state:
            raise SystemExit(f"{lines}: no line {line}, which {event['event']} names")
        for intron in listed(event["candidate_introns"]):
            # an event with candidate introns has one gene
            gene = event["gene_ids"].split(";")[0]
            contig, place = intron.split(":")
            start, end = place.split("-")
            first = [event["event"], line, gene, intron, "yes" if intron in eligible else "no"]
            first.append(POPULATION)
            if line not in rows_of:
                out.append([*first, ".", *("." for _ in columns)])
                continue
            row = rows_of[line].get((gene, contig, start, end))
            out.append(
                [*first, "yes" if row else "no"]
                + [row[name] if row else empty(name) for name in columns]
            )
    return [*FIRST, *columns], out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--events", type=Path, required=True)
    parser.add_argument("--lines", type=Path, required=True)
    parser.add_argument("--shared", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    options = parser.parse_args()
    columns, rows = collect(options.events, options.lines, options.shared)
    with open(options.out, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)
    print(f"{len(rows)} candidate introns", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
