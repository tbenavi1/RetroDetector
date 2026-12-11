#!/usr/bin/env python3
"""Score the ten retrocopies of Tan et al. 2016 by the rule of ``scoring-rule.md``.

**Not to be run on a result of the nine lines before the rule is frozen.** Until then it
is run on made-up tables only (``tests/test_tan_2016_score.py``).

It reads, and aligns nothing:

``--events``
    ``assay_events.tsv`` of this folder: the ten events with their candidate and their
    eligible introns.
``--lines``
    ``preflight.lines.tsv`` of run specification 008: for each line whether it has a
    usable run, its depth, and the lengths of its mates. A line that says
    ``a_planned_run_failed`` ends the script: the preflight is then not complete.
``--support``
    A folder with the output of ``retrodetector genome-evidence`` for each line, run
    with the line as its prefix: ``<support>/<line>/<line>.genome_intron_support.tsv``.
    That table has one row for an intron of a gene, with every molecule once, in the
    first of the categories of its rows. This script counts nothing itself.

It writes four files:

``<out>.introns.tsv``
    For every candidate intron of every event, eligible or not: ``before`` (all
    molecules), ``supporting`` (all but ``parent_with_intron``), and ``resolved``. An
    intron with no row in the table of its line has three zeros.
``<out>.events.tsv``
    The result of every event at the cutoffs of 10, 5, and 2 supporting molecules:
    ``not_assessable`` (no eligible intron, or a line without a usable run), ``found``
    (an eligible intron has the cutoff or more), ``below_the_cutoff``, or ``zero``.
    The primary result is the one at 10.
``<out>.genes.tsv``
    The weaker table, never added to the others: for every parent gene of an event,
    the most supporting molecules at any intron of the gene in the table of the line.
``<out>.summary.json``
    How many events are found at each cutoff, out of ten and out of those that are
    assessable, with the version of the rule and the SHA-256 of every table read.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

RULE_VERSION = 0  # proposed and not frozen. The freeze record names the version scored.
PRIMARY = 10
CUTOFFS = (10, 5, 2)
INTRON_COLUMNS = (
    "event",
    "line",
    "gene_id",
    "intron",
    "eligible",
    "junction_informative",
    "before",
    "supporting",
    "resolved",
)
EVENT_COLUMNS = (
    "event",
    "line",
    "gene_ids",
    "eligibility",
    "eligibility_reason",
    "line_state",
    "depth_at_168_mb",
    "mate_lengths",
    "most_supporting_at_an_eligible_intron",
    *(f"result_at_{cutoff}" for cutoff in CUTOFFS),
)
GENE_COLUMNS = (
    "event",
    "line",
    "gene_id",
    "introns_with_support",
    "most_supporting_at_an_intron",
    "that_intron",
    *(f"reaches_{cutoff}" for cutoff in CUTOFFS),
)
USABLE = "ok"
NOT_USABLE = "no_usable_run"


def table(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def result(most: int | None, cutoff: int) -> str:
    """The result of an event. ``most`` is None when it cannot be assessed."""
    if most is None:
        return "not_assessable"
    if most >= cutoff:
        return "found"
    return "below_the_cutoff" if most > 0 else "zero"


def listed(value: str) -> list[str]:
    return [] if value in ("", ".") else value.split(";")


def score(events: Path, lines: Path, support: Path, out: str) -> dict:
    read = {str(events): sha256(events), str(lines): sha256(lines)}
    state = {row["line"]: row for row in table(lines)}
    failed = [name for name, row in state.items() if row["state"] not in (USABLE, NOT_USABLE)]
    if failed:
        raise SystemExit(
            f"{lines}: line(s) {', '.join(sorted(failed))} are neither {USABLE} nor "
            f"{NOT_USABLE}. The preflight is not complete, and nothing is scored."
        )
    of_line: dict[str, dict[tuple[str, str], dict[str, str]]] = {}
    of_gene: dict[str, dict[str, list[dict[str, str]]]] = {}
    intron_rows, event_rows, gene_rows = [], [], []
    for event in table(events):
        line = event["line"]
        if line not in state:
            raise SystemExit(f"{lines}: no line {line}, which {event['event']} needs")
        usable = state[line]["state"] == USABLE
        if usable and line not in of_line:
            path = support / line / f"{line}.genome_intron_support.tsv"
            if not path.exists():
                raise SystemExit(f"{path} is missing, and line {line} has a usable run")
            read[str(path)] = sha256(path)
            of_line[line], of_gene[line] = {}, {}
            for row in table(path):
                intron = f"{row['contig']}:{row['intron_start']}-{row['intron_end']}"
                if of_line[line].setdefault((row["gene_id"], intron), row) is not row:
                    raise SystemExit(f"{path}: {intron} of {row['gene_id']} has two rows")
                of_gene[line].setdefault(row["gene_id"], []).append(row)
        genes = event["gene_ids"].split(";")
        eligible = set(listed(event["eligible_introns"]))
        if (event["eligibility"] == "eligible") != bool(eligible):
            raise SystemExit(f"{events}: {event['event']} contradicts itself on eligibility")
        most = 0
        for intron in listed(event["candidate_introns"]):
            # an event with candidates has one gene: the chimera has none
            rows = [of_line.get(line, {}).get((gene, intron)) for gene in genes]
            rows = [row for row in rows if row is not None]
            counts = [
                sum(int(row[name]) for row in rows)
                for name in ("molecules", "supporting_molecules", "resolved_molecules")
            ]
            informative = ";".join(sorted({row["junction_informative"] for row in rows})) or "."
            is_eligible = intron in eligible
            if is_eligible:
                most = max(most, counts[1])
            intron_rows.append(
                [event["event"], line, ";".join(genes), intron, "yes" if is_eligible else "no"]
                + [informative, *(counts if usable else [".", ".", "."])]
            )
        assessable = usable and bool(eligible)
        event_rows.append(
            [
                event["event"],
                line,
                event["gene_ids"],
                event["eligibility"],
                event["eligibility_reason"],
                state[line]["state"],
                state[line]["depth_at_168_mb"],
                state[line]["mate_lengths"],
                most if assessable else ".",
                *(result(most if assessable else None, cutoff) for cutoff in CUTOFFS),
            ]
        )
        for gene in genes:
            rows = of_gene.get(line, {}).get(gene, [])
            best = max(rows, key=lambda row: int(row["supporting_molecules"]), default=None)
            top = int(best["supporting_molecules"]) if best else 0
            where = f"{best['contig']}:{best['intron_start']}-{best['intron_end']}" if best else "."
            gene_rows.append(
                [event["event"], line, gene, len(rows) if usable else ".", top if usable else "."]
                + [where if usable else "."]
                + [("yes" if top >= cutoff else "no") if usable else "." for cutoff in CUTOFFS]
            )
    summary = {
        "rule_version": RULE_VERSION,
        "primary_cutoff": PRIMARY,
        "events": len(event_rows),
        "assessable": sum(row[9] != "not_assessable" for row in event_rows),
        "found": {
            str(cutoff): sum(row[9 + index] == "found" for row in event_rows)
            for index, cutoff in enumerate(CUTOFFS)
        },
        "results_at_the_primary_cutoff": {
            name: sum(row[9] == name for row in event_rows)
            for name in ("found", "below_the_cutoff", "zero", "not_assessable")
        },
        "sha256_of_what_was_read": read,
    }
    for name, columns, rows in (
        ("introns", INTRON_COLUMNS, intron_rows),
        ("events", EVENT_COLUMNS, event_rows),
        ("genes", GENE_COLUMNS, gene_rows),
    ):
        with open(f"{out}.{name}.tsv", "w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(columns)
            writer.writerows(rows)
    Path(f"{out}.summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--events", type=Path, required=True)
    parser.add_argument("--lines", type=Path, required=True)
    parser.add_argument("--support", type=Path, required=True)
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    summary = score(options.events, options.lines, options.support, options.out)
    found, events = summary["found"][str(PRIMARY)], summary["events"]
    print(
        f"rule version {summary['rule_version']}: {found} of {events} events found at "
        f"{PRIMARY} molecules, {summary['assessable']} assessable",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
