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
    with the line as its prefix: ``<support>/<line>/<line>.genome_intron_support.tsv``
    and, beside it, ``<line>.genome_evidence.summary.json``. That table has one row for
    an intron of a gene, with every molecule once, in the first of the categories of its
    rows. This script counts nothing itself.

**It scores nothing unless every input is whole.** It ends with an error, and writes no
file, when:

- the events are not the ten of the rule (``T01`` to ``T10``, each once, in its line),
  an eligible intron is not among the candidates of its event, an event with a
  candidate has more than one gene, or ``eligibility`` and ``eligible_introns``
  disagree,
- the lines table does not have each of the nine lines exactly once, or a line is
  neither ``ok`` nor ``no_usable_run`` (the preflight is then not complete),
- a usable line has no support table or no summary of the run, the table lacks a
  column (also a table without any row must have its header), a count is not a number,
  the counts of a row do not add up, or an intron has two rows,
- a table does not have as many rows as the summary of its run says were written
  (``introns_with_support_before``), so a table that lost a row is no zero,
- the runs of the lines were not made alike, or not as the rule says: a probe of 10, a
  slack of 10, a minimum of 10, the insertion allowance of 10 as read from the summary
  of the evidence stage, uninformative junctions not counted, a window of 10 bases in
  the evidence stage, the junction table of the evidence stage by its digest, and
  genome alignments whose header has the sequences of the introns. A summary of a
  version of the package that does not write these is refused,
- the lines were not all run with one junction table, or ``--junctions-sha256`` is
  given and that table has another checksum, or they were not all run with one revision
  of the code, or ``--revision`` is given and it is another,
- the table of a line is not the one that the summary of its run says it wrote, by its
  digest, or the evidence table of the run was not the one that the evidence stage
  wrote, or either stage was run for another sample than the line or for none
  (``--sample``),
- a run does not say which revision of the code made it, or its two stages are of two
  revisions,
- the evidence of a line has reads of a read group that is not one of the runs that the
  lines table gives for the line (``runs_used``). A run of the line without any read in
  the evidence is no error,
- an eligible intron has a row that does not say ``junction_informative`` ``yes``. All
  nine are 62 to 311 bases long, so anything else means another junction table,
- ``--events-sha256`` or ``--lines-sha256`` is given and the file has another checksum.
  The freeze record gives both, and the scored run passes them.

A table with its header and no row is whole only when the summary of its run says
that no row was written. Every intron of that line then has zero.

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
    the most supporting molecules at an intron of the gene that the package can call,
    which is one that is not ``junction_informative`` ``no``. ``introns_with_support``
    counts such introns with at least one supporting molecule, and ``reaches_10`` is
    what ``meets_min_support`` of the package says at a minimum of ten. Introns that
    are too short to judge are counted apart and decide nothing
    (``uninformative_introns_with_support`` and the most molecules at one).
``<out>.summary.json``
    How many events are found at each cutoff, out of ten and out of those that are
    assessable, with the version of the rule, how the runs were made, and the SHA-256
    of every file read.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

RULE_VERSION = 0  # proposed and not frozen. The freeze record names the version scored.
# how the rule says the two stages are run: junction-evidence with its defaults, and
# genome-evidence with a probe of 10 and its other defaults
RULE_SETTINGS = {
    "probe": 10,
    "slack": 10,
    "min_support": 10,
    "max_insertions": 10,
    "max_insertions_from": "evidence summary",
    "count_uninformative_junctions": False,
    # the window of junction-evidence, which the genome stage carries from its summary
    "junction_overhang": 10,
    # the junction table of the genome stage is the file that the evidence was made
    # with, and the genome alignments have the sequences of its introns in their header
    "junction_table_check": "same_as_the_evidence",
    "reference_check": "contigs_and_lengths_in_the_header",
    # the evidence table is the one that the evidence stage wrote, by its digest
    "evidence_table_check": "same_as_its_summary",
}
PRIMARY = 10
CUTOFFS = (10, 5, 2)
# the ten events of the rule and their lines (events.tsv, from Table S4 of the paper)
EXPECTED_EVENTS = {
    "T01": "303",
    "T02": "399",
    "T03": "303",
    "T04": "714",
    "T05": "380",
    "T06": "859",
    "T07": "306",
    "T08": "437",
    "T09": "335",
    "T10": "427",
}
CATEGORIES = ("elsewhere", "parent_without_intron", "unclear", "not_aligned", "parent_with_intron")
COUNTS = (
    "molecules",
    *CATEGORIES,
    "supporting_molecules",
    "resolved_molecules",
    "unresolved_molecules",
)
SUPPORT_COLUMNS = (
    "gene_id",
    "contig",
    "intron_start",
    "intron_end",
    "intron_length",
    "junction_informative",
    *COUNTS,
)
EVENTS_NEEDED = (
    "event",
    "line",
    "gene_ids",
    "candidate_introns",
    "eligibility",
    "eligibility_reason",
    "eligible_introns",
)
LINES_NEEDED = ("line", "runs_used", "depth_at_168_mb", "mate_lengths", "state")
SETTINGS = (
    "retrodetector_version",
    "probe",
    "slack",
    "min_support",
    "max_insertions",
    "max_insertions_from",
    "count_uninformative_junctions",
    "junction_overhang",
    "junction_table_check",
    "reference_check",
    # one junction table for every line. --junctions-sha256 says which.
    "junction_table_sha256",
    "evidence_table_check",
    # one revision of the code for every line and for both stages. --revision says which.
    "code_revision",
    "evidence_code_revision",
)
# what a summary says of its own line, which differs from line to line: the sample that
# each of the two stages was run for, the digest of the table of introns that the run
# wrote, and the reads of each read group
OF_THE_LINE = ("sample", "evidence_sample", "intron_support_table_sha256", "reads_by_read_group")
ROWS_WRITTEN = "introns_with_support_before"  # one for each row of the table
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
    "that_intron_informative",
    *(f"reaches_{cutoff}" for cutoff in CUTOFFS),
    "uninformative_introns_with_support",
    "most_supporting_at_an_uninformative_intron",
)
USABLE = "ok"
NOT_USABLE = "no_usable_run"


def table(path: Path, needed: tuple[str, ...]) -> list[dict[str, str]]:
    """The rows of a table that has the needed columns, also when it has no row."""
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [name for name in needed if name not in (reader.fieldnames or ())]
        if missing:
            raise SystemExit(f"{path}: no column {', '.join(missing)}. Nothing is scored.")
        rows = list(reader)
    for number, row in enumerate(rows, start=2):
        if None in row or None in row.values():
            raise SystemExit(f"{path}, line {number}: not as many fields as the header")
    return rows


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def support_table(path: Path) -> list[dict[str, str]]:
    """The rows of a table of ``genome-evidence`` for introns, with every count checked."""
    rows = table(path, SUPPORT_COLUMNS)
    for number, row in enumerate(rows, start=2):
        where = f"{path}, line {number}"
        try:
            counts = {name: int(row[name]) for name in COUNTS}
            start, end, length = (
                int(row[name]) for name in ("intron_start", "intron_end", "intron_length")
            )
        except ValueError:
            raise SystemExit(f"{where}: a count or a position is not a whole number") from None
        if min(counts.values()) < 0 or length != end - start + 1:
            raise SystemExit(
                f"{where}: a negative count, or a length that is not that of the place"
            )
        if (
            counts["molecules"] != sum(counts[name] for name in CATEGORIES)
            or counts["supporting_molecules"] != counts["molecules"] - counts["parent_with_intron"]
            or counts["supporting_molecules"]
            != counts["resolved_molecules"] + counts["unresolved_molecules"]
            or counts["resolved_molecules"] != counts["elsewhere"] + counts["parent_without_intron"]
        ):
            raise SystemExit(f"{where}: the counts of the row do not add up")
        if row["junction_informative"] not in ("yes", "no", "unknown"):
            raise SystemExit(f"{where}: junction_informative is {row['junction_informative']!r}")
    return rows


def checked_events(path: Path) -> list[dict[str, str]]:
    events = table(path, EVENTS_NEEDED)
    found = [(row["event"], row["line"]) for row in events]
    if sorted(found) != sorted(EXPECTED_EVENTS.items()):
        raise SystemExit(
            f"{path}: not the ten events of the rule, each once and in its line. Nothing is scored."
        )
    for row in events:
        name = row["event"]
        candidates, eligible = listed(row["candidate_introns"]), listed(row["eligible_introns"])
        if len(set(candidates)) != len(candidates) or not set(eligible) <= set(candidates):
            raise SystemExit(f"{path}: an eligible intron of {name} is not among its candidates")
        if row["eligibility"] not in ("eligible", "not_eligible") or (
            row["eligibility"] == "eligible"
        ) != bool(eligible):
            raise SystemExit(f"{path}: {name} contradicts itself on eligibility")
        if candidates and len(row["gene_ids"].split(";")) != 1:
            raise SystemExit(f"{path}: {name} has candidate introns and more than one gene")
    return events


def checked_lines(path: Path) -> dict[str, dict[str, str]]:
    rows = table(path, LINES_NEEDED)
    names = [row["line"] for row in rows]
    if sorted(names) != sorted(set(EXPECTED_EVENTS.values())):
        raise SystemExit(
            f"{path}: not the nine lines of the rule, each exactly once. Nothing is scored."
        )
    failed = sorted(row["line"] for row in rows if row["state"] not in (USABLE, NOT_USABLE))
    if failed:
        raise SystemExit(
            f"{path}: line(s) {', '.join(failed)} are neither {USABLE} nor "
            f"{NOT_USABLE}. The preflight is not complete, and nothing is scored."
        )
    return {row["line"]: row for row in rows}


def settings_of(path: Path) -> tuple[dict, int, dict]:
    """How ``genome-evidence`` was run for a line, how many rows it wrote for introns,
    and what it says of its own line, from the summary beside its table."""
    if not path.exists():
        raise SystemExit(f"{path} is missing: the summary of the run of genome-evidence")
    try:
        summary = json.loads(path.read_text())
        found = {name: summary[name] for name in SETTINGS}
        written = summary[ROWS_WRITTEN]
        of_the_line = {name: summary[name] for name in OF_THE_LINE}
    except (ValueError, KeyError, TypeError):
        raise SystemExit(f"{path}: not a summary of genome-evidence with its settings") from None
    if not isinstance(written, int) or isinstance(written, bool) or written < 0:
        raise SystemExit(f"{path}: {ROWS_WRITTEN} is not a count")
    differing = [
        f"{name} is {found[name]!r} and not {wanted!r}"
        for name, wanted in RULE_SETTINGS.items()
        if found[name] != wanted or type(found[name]) is not type(wanted)
    ]
    if differing:
        raise SystemExit(
            f"{path}: this run was not made as the rule says: {', '.join(differing)}. "
            "Nothing is scored."
        )
    # Both stages of a line by one revision, which is known. The genome stage keeps
    # the revision of the evidence stage beside its own, and does not replace it.
    revision, of_evidence = found["code_revision"], found["evidence_code_revision"]
    if not isinstance(revision, str) or not revision:
        raise SystemExit(
            f"{path}: the run does not say which revision of the code made it "
            "(code_revision). A scored run names its revision. Nothing is scored."
        )
    if of_evidence != revision:
        raise SystemExit(
            f"{path}: genome-evidence was run by the revision {revision!r}, and "
            f"junction-evidence by {of_evidence!r}. Both stages of a scored run are of one "
            "revision. Nothing is scored."
        )
    return found, written, of_the_line


def result(most: int | None, cutoff: int) -> str:
    """The result of an event. ``most`` is None when it cannot be assessed."""
    if most is None:
        return "not_assessable"
    if most >= cutoff:
        return "found"
    return "below_the_cutoff" if most > 0 else "zero"


def listed(value: str) -> list[str]:
    return [] if value in ("", ".") else value.split(";")


def most_of(found: list[dict[str, str]]) -> dict[str, str] | None:
    """The intron with the most supporting molecules, and the lowest place among equals."""
    return min(
        found,
        key=lambda intron: (
            -int(intron["supporting_molecules"]),
            intron["contig"],
            int(intron["intron_start"]),
            int(intron["intron_end"]),
        ),
        default=None,
    )


def score(
    events: Path,
    lines: Path,
    support: Path,
    out: str,
    events_sha256: str | None = None,
    lines_sha256: str | None = None,
    junctions_sha256: str | None = None,
    revision: str | None = None,
) -> dict:
    read = {str(events): sha256(events), str(lines): sha256(lines)}
    for path, wanted in ((events, events_sha256), (lines, lines_sha256)):
        if wanted is not None and read[str(path)] != wanted.lower():
            raise SystemExit(f"{path} has the SHA-256 {read[str(path)]}, and not {wanted}")
    all_events = checked_events(events)
    state = checked_lines(lines)
    # every usable line is read and checked before anything is scored
    of_line: dict[str, dict[tuple[str, str], dict[str, str]]] = {}
    of_gene: dict[str, dict[str, list[dict[str, str]]]] = {}
    settings: dict[str, dict] = {}
    for line in sorted(state):
        if state[line]["state"] != USABLE:
            continue
        path = support / line / f"{line}.genome_intron_support.tsv"
        if not path.exists():
            raise SystemExit(f"{path} is missing, and line {line} has a usable run")
        beside = support / line / f"{line}.genome_evidence.summary.json"
        settings[line], written, of_the_line = settings_of(beside)
        read[str(path)], read[str(beside)] = sha256(path), sha256(beside)
        of_line[line], of_gene[line] = {}, {}
        rows = support_table(path)
        if len(rows) != written:
            # a table that lost a row, or all its rows, still has its header
            raise SystemExit(
                f"{path} has {len(rows)} row(s), and the summary of the run says that "
                f"{written} were written. Nothing is scored."
            )
        if of_the_line["intron_support_table_sha256"] != read[str(path)]:
            # as many rows, and another table: one of another run, or one that was changed
            raise SystemExit(
                f"{path} has the SHA-256 {read[str(path)]}, and the summary of the run says "
                f"that it wrote a table with {of_the_line['intron_support_table_sha256']}. "
                "Nothing is scored."
            )
        for stage, name in (
            ("genome-evidence", "sample"),
            ("junction-evidence", "evidence_sample"),
        ):
            if of_the_line[name] != line:
                # a table and its summary that were moved together from another line,
                # or evidence that was made for no named sample
                raise SystemExit(
                    f"{beside}: {stage} was run for the sample {of_the_line[name]!r}, and "
                    f"not for line {line!r}. Run both stages with --sample {line}. Nothing "
                    "is scored."
                )
        # A read group is a run. One that the preflight did not use for this line is not
        # of this line. A run of the line can be absent here: the summary counts the
        # reads of the evidence, and a run can have none that crosses a junction.
        groups = of_the_line["reads_by_read_group"]
        expected = {run for run in state[line]["runs_used"].split(";") if run != "."}
        if not isinstance(groups, dict) or set(groups) - expected:
            unexpected = sorted(set(groups) - expected) if isinstance(groups, dict) else groups
            raise SystemExit(
                f"{beside}: the evidence has reads of read group(s) {unexpected!r}, and the "
                f"runs of line {line} are {sorted(expected)!r} in the lines table. Nothing "
                "is scored."
            )
        for row in rows:
            intron = f"{row['contig']}:{row['intron_start']}-{row['intron_end']}"
            if of_line[line].setdefault((row["gene_id"], intron), row) is not row:
                raise SystemExit(f"{path}: {intron} of {row['gene_id']} has two rows")
            of_gene[line].setdefault(row["gene_id"], []).append(row)
    made = {json.dumps(found, sort_keys=True) for found in settings.values()}
    if len(made) > 1:
        raise SystemExit(
            f"{support}: the lines were not all run alike: " + " and ".join(sorted(made))
        )
    tables = {str(found["junction_table_sha256"]) for found in settings.values()}
    if junctions_sha256 is not None and tables - {junctions_sha256.lower()}:
        raise SystemExit(
            f"{support}: the junction table of the runs has the SHA-256 "
            f"{' and '.join(sorted(tables))}, and not {junctions_sha256}. Nothing is scored."
        )
    revisions = {str(found["code_revision"]) for found in settings.values()}
    if revision is not None and revisions - {revision}:
        raise SystemExit(
            f"{support}: the runs were made with the code revision "
            f"{' and '.join(sorted(revisions))}, and not {revision}. Nothing is scored."
        )
    intron_rows, event_rows, gene_rows = [], [], []
    for event in all_events:
        line = event["line"]
        usable = state[line]["state"] == USABLE
        genes = event["gene_ids"].split(";")
        eligible = set(listed(event["eligible_introns"]))
        most = 0
        for intron in listed(event["candidate_introns"]):
            # an event with candidates has one gene: the chimera has none
            row = of_line.get(line, {}).get((genes[0], intron))
            counts = [
                0 if row is None else int(row[name])
                for name in ("molecules", "supporting_molecules", "resolved_molecules")
            ]
            informative = "." if row is None else row["junction_informative"]
            is_eligible = intron in eligible
            if is_eligible and row is not None and informative != "yes":
                raise SystemExit(
                    f"line {line}: the eligible intron {intron} of {event['event']} has "
                    f"junction_informative {informative!r}. The junction table of this run "
                    "is not the one of the rule. Nothing is scored."
                )
            if is_eligible:
                most = max(most, counts[1])
            intron_rows.append(
                [event["event"], line, genes[0], intron, "yes" if is_eligible else "no"]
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
            if not usable:
                gene_rows.append([event["event"], line, gene] + ["."] * (len(GENE_COLUMNS) - 3))
                continue
            rows = [
                row for row in of_gene[line].get(gene, []) if int(row["supporting_molecules"]) > 0
            ]
            judged = [row for row in rows if row["junction_informative"] != "no"]
            short = [row for row in rows if row["junction_informative"] == "no"]

            best, best_short = most_of(judged), most_of(short)
            top = int(best["supporting_molecules"]) if best else 0
            where = f"{best['contig']}:{best['intron_start']}-{best['intron_end']}" if best else "."
            gene_rows.append(
                [event["event"], line, gene, len(judged), top, where]
                + [best["junction_informative"] if best else "."]
                + ["yes" if top >= cutoff else "no" for cutoff in CUTOFFS]
                + [len(short), int(best_short["supporting_molecules"]) if best_short else 0]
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
        "genome_evidence_was_run_with": json.loads(made.pop()) if made else None,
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
    parser.add_argument("--events-sha256", help="the checksum of --events in the freeze record")
    parser.add_argument("--lines-sha256", help="the checksum of --lines in the freeze record")
    parser.add_argument(
        "--junctions-sha256",
        help="the checksum of the junction table in the freeze record, which the summary "
        "of every run of genome-evidence must name",
    )
    parser.add_argument(
        "--revision",
        help="the revision of the code in the freeze record, which the summary of every "
        "run of genome-evidence must name (code_revision)",
    )
    options = parser.parse_args()
    summary = score(
        options.events,
        options.lines,
        options.support,
        options.out,
        options.events_sha256,
        options.lines_sha256,
        options.junctions_sha256,
        options.revision,
    )
    found, events = summary["found"][str(PRIMARY)], summary["events"]
    print(
        f"rule version {summary['rule_version']}: {found} of {events} events found at "
        f"{PRIMARY} molecules, {summary['assessable']} assessable",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
