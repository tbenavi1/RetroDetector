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
``--conditions``
    A folder with, for each line, what ``docs/dev/benchmarks/aligned_at_junction.py
    compare`` wrote for the rows of that run of ``genome-evidence``, with the line as its
    prefix: ``<conditions>/<line>/<line>.aligned.introns.tsv`` and, beside it,
    ``<line>.aligned.summary.json`` and ``<line>.records.summary.json``, which the two
    steps of that script write. That table has every row of the table above once
    more, with the molecules that still count when a row must pass a condition at the
    junction. Three counts are read from it, and no other: ``as_now`` (the count of the
    package, ``supporting``), ``aligned_5_and_boundary_aligned``, and ``gapless_5``.
    **The primary result is that of one of them,** ``PRIMARY_CONDITION`` below, which
    the freeze record names. The other two are reported beside it and are never added
    to it.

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
  The freeze record gives both, and the scored run passes them,
- a usable line has no table of conditions or no summary of it, the table does not have
  the rows of the support table of the line, each once, a row does not have the
  ``molecules``, the ``supporting`` molecules, and the ``junction_informative`` of the
  package's row (**the package's count and the script's ``as_now`` must be one
  number**), the three counts of a row are not in their order (``gapless_5`` is at
  most ``aligned_5_and_boundary_aligned``, which is at most ``as_now``: a row that
  passes the first passes the second), the comparison was made with another window
  than ten bases, another minimum than ten, or without one of the two conditions, or
  the sums of the table are not those of its summary,
- **the tables of a line are not one chain, by their digests:** the table of conditions
  is not the one that its summary says was written, it was not counted from the rows
  and the table of introns that the summary of ``genome-evidence`` says it wrote, its
  records are not those that the ``records`` step wrote from the evidence table of that
  run, or one of the two steps ran with another revision of the code than the stages.
  A table that was swapped, cut off, or left from another run is refused so.

``--shared``
    A folder with, for each line, what ``docs/dev/benchmarks/between_genes.py`` wrote:
    ``<shared>/<line>/<line>.between_genes.introns.tsv``, the summary beside it, and
    ``<line>.distances.summary.json``.

**The shared support of a line is checked like its conditions,** before anything is
scored: every column of the script, the introns of the package's table and no other,
each once, with the molecules, the supporting molecules, ``junction_informative``, and
the call of the package's row, counts that add up, and the same chain of digests and
one revision of the code. A table with its header and without its rows is refused.

**A table is named by a SHA-256 or it is not named.** Two summaries that both say
``null`` do not agree.

**The four pins of the freeze record are not optional:** ``--events-sha256``,
``--lines-sha256``, ``--junctions-sha256``, and ``--revision``.

A table with its header and no row is whole only when the summary of its run says
that no row was written. Every intron of that line then has zero.

**It writes five files, and no part of them is ever at the final path.** ``--out`` is a
folder that is not there yet. Every line is read and checked first. The files are then
written into a folder beside it that only its owner can read, and that folder gets the
name of ``--out`` in one step when all five are whole. An error or an interruption
before that step takes the private folder away. A process that is killed outright can
leave the private folder behind, under its own name, and it is then kept unopened. A
folder that is there already is never written into: a score is made once.

``<out>/tan-2016.introns.tsv``
    For every candidate intron of every event, eligible or not: ``before`` (all
    molecules), ``supporting`` (all but ``parent_with_intron``, which is ``as_now``),
    ``resolved``, and the supporting molecules under each of the two other conditions.
    An intron with no row in the table of its line has zeros. **``before`` and
    ``resolved`` are counts of the package:** of all molecules that cover the window,
    and of the supporting ones among them. ``resolved`` can be more than the molecules
    under another condition, and is no part of them.
``<out>/tan-2016.events.tsv``
    The result of every event under each of the three conditions at the cutoffs of 10,
    5, and 2 supporting molecules (``<condition>_at_<cutoff>``): ``not_assessable`` (no
    eligible intron, or a line without a usable run), ``found`` (an eligible intron has
    the cutoff or more under that condition), ``below_the_cutoff``, or ``zero``, with
    the most molecules that an eligible intron has under the condition
    (``most_<condition>``). ``primary_condition`` names the condition of the primary
    result, and ``primary_result`` is its result at 10.
``<out>/tan-2016.genes.tsv``
    The weaker table, never added to the others: for every parent gene of an event,
    the most supporting molecules at an intron of the gene that the package can call,
    which is one that is not ``junction_informative`` ``no``. ``introns_with_support``
    counts such introns with at least one supporting molecule, and ``reaches_10`` is
    what ``meets_min_support`` of the package says at a minimum of ten. Introns that
    are too short to judge are counted apart and decide nothing
    (``uninformative_introns_with_support`` and the most molecules at one). The table
    is of the package's count. The most molecules under each of the two other
    conditions at such an intron of the gene are given beside it
    (``most_<condition>_at_an_intron``), which need not be at the same intron.
``<out>/tan-2016.shared.tsv``
    The shared support of every candidate intron, beside the result and deciding
    nothing: the counts of ``between_genes.py compare`` for the intron of the event's
    parent gene. **Every count is of the molecules that the package counts**
    (``counts_are_of`` says ``as_now`` in every row), so a count here can be more than
    the molecules of the intron under another condition, and is no part of them. The
    table of a line has the introns of the package's table and no other, which is
    checked, so a candidate without a row there (``in_the_table`` ``no``) is absent
    from both and has zero in every count. The other genes are counted and not named
    (``other_genes_counted``, all of them, also where the table of the line lists
    five): their names stay in the table of the line.
``<out>/tan-2016.summary.json``
    How many events are found under each condition at each cutoff, out of ten and out
    of those that are assessable, with the condition of the primary result, the version
    of the rule, how the runs were made, and the SHA-256 of every file read.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

RULE_VERSION = 1  # the version that the freeze record names (freeze-record.md)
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
# The conditions at the junction, by their names in aligned_at_junction.py. The first is
# the count of the package. A row that passes a later one passes every earlier one.
PACKAGE = "as_now"
CONDITIONS = (PACKAGE, "aligned_5_and_boundary_aligned", "gapless_5")
# **The one switch:** the condition of the primary result, which the freeze record names.
PRIMARY_CONDITION = "aligned_5_and_boundary_aligned"
# how aligned_at_junction.py compare must have been run: the window of the evidence
# stage, the minimum of the rule, and a flank of five for both conditions
COMPARED_WITH = {"overhang": 10, "min_support": 10}
FLANK = 5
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
assert PRIMARY_CONDITION in CONDITIONS and PRIMARY in CUTOFFS


def column_of(condition: str) -> str:
    """The column of a condition in the table of aligned_at_junction.py compare."""
    return "supporting" if condition == PACKAGE else f"supporting_{condition}"


CONDITION_COLUMNS = (
    "gene_id",
    "contig",
    "intron_start",
    "intron_end",
    "junction_informative",
    "molecules",
    *(column_of(condition) for condition in CONDITIONS),
)
SUPPORT_COLUMNS = (
    "gene_id",
    "contig",
    "intron_start",
    "intron_end",
    "intron_length",
    "junction_informative",
    "meets_min_support",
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
OF_THE_LINE += ("rows_table_sha256", "evidence_table_sha256")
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
    *(column_of(condition) for condition in CONDITIONS[1:]),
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
    "primary_condition",
    "primary_result",
    *(
        name
        for condition in CONDITIONS
        for name in (
            f"most_{condition}",
            *(f"{condition}_at_{cutoff}" for cutoff in CUTOFFS),
        )
    ),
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
    *(f"most_{condition}_at_an_intron" for condition in CONDITIONS[1:]),
)
USABLE = "ok"
NOT_USABLE = "no_usable_run"
# The table of introns of ``between_genes.py compare``, whole: the place, what the
# package says of the intron, and the shared support by the two measures.
SHARED_MEASURES = ("edit", "edit_and_clips")
SHARED_CLASSES = ("here_better", "alike", "elsewhere_better", "mates_disagree")
SHARED_MEETS = ("meets_without_elsewhere_better", "meets_on_here_best")
SHARED_KEY = ("gene_id", "contig", "intron_start", "intron_end")
SHARED_COLUMNS = (
    *SHARED_KEY,
    "junction_informative",
    "molecules",
    "supporting",
    "called",
    "at_another_gene",
    "compared",
    "only_here",
    *(
        f"{name}_by_{measure}"
        for measure in SHARED_MEASURES
        for name in (*SHARED_CLASSES, *SHARED_MEETS)
    ),
    "other_genes_counted",
    "other_genes",
)
# ``other_genes`` names at most so many genes, with commas between them
OTHER_GENES_SHOWN = 5
SHARED_COUNTS = ("molecules", "supporting", "at_another_gene", "compared", "only_here")
SHARED_COUNTS += ("other_genes_counted",)
SHARED_COUNTS += tuple(
    f"{name}_by_{measure}" for measure in SHARED_MEASURES for name in SHARED_CLASSES
)
SHARED_ANSWERS = ("called",) + tuple(
    f"{name}_by_{measure}" for measure in SHARED_MEASURES for name in SHARED_MEETS
)
# what the candidates' table of shared support has: the counts and the answers, with
# the number of other genes (``other_genes_counted``, all of them, as the script counted
# them before it cut its list). The names stay in the table of the line.
SHARED_OUT = (
    "event",
    "line",
    "gene_id",
    "intron",
    "eligible",
    "counts_are_of",
    "in_the_table",
    *(name for name in SHARED_COLUMNS[4:] if name != "other_genes"),
)
# the files of a score, which are written together or not at all
STEM = "tan-2016"
FILES = ("introns.tsv", "events.tsv", "genes.tsv", "shared.tsv", "summary.json")
DIGEST = re.compile(r"[0-9a-f]{64}")


def is_digest(value) -> bool:
    """A SHA-256 as a tool writes it. Two summaries that both say nothing do not agree."""
    return isinstance(value, str) and DIGEST.fullmatch(value) is not None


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
        called = (
            counts["supporting_molecules"] >= RULE_SETTINGS["min_support"]
            and row["junction_informative"] != "no"
        )
        if row["meets_min_support"] != ("yes" if called else "no"):
            raise SystemExit(
                f"{where}: meets_min_support is {row['meets_min_support']!r} with "
                f"{counts['supporting_molecules']} supporting molecules and "
                f"junction_informative {row['junction_informative']!r}"
            )
    return rows


def place_of(row: dict[str, str]) -> tuple[str, str]:
    return row["gene_id"], f"{row['contig']}:{row['intron_start']}-{row['intron_end']}"


# what the summary of genome-evidence says of the tables of its run, and the name under
# which the two steps of aligned_at_junction.py say what they read
CHAIN = (
    ("the table of introns of the package", "intron_support_table_sha256", "compare"),
    ("the rows of genome-evidence", "rows_table_sha256", "compare"),
    ("the evidence table", "evidence_table_sha256", "records"),
)


def conditions_table(
    path: Path,
    beside: Path,
    support_rows: list[dict[str, str]],
    of_the_run: dict,
    records_step: Path,
) -> dict[tuple[str, str], dict[str, int]]:
    """The molecules of every intron of a line under each condition, from the table of
    ``aligned_at_junction.py compare``, checked against the rows of the package.
    ``of_the_run`` is the summary of ``genome-evidence`` for the line, and
    ``records_step`` the summary that the ``records`` step wrote."""
    for needed in (path, beside, records_step):
        if not needed.exists():
            raise SystemExit(
                f"{needed} is missing: the conditions at the junction of a line with a "
                "usable run. Nothing is scored."
            )
    try:
        summary = json.loads(beside.read_text())
        made = {name: summary[name] for name in COMPARED_WITH}
        flanks = {"aligned": list(summary["aligned"]), "gapless": list(summary["gapless"])}
        sums = {line["condition"]: line for line in summary["conditions"]}
        said = {
            condition: int(
                sums[condition][
                    "molecule_introns" if condition == PACKAGE else "molecule_introns_left"
                ]
            )
            for condition in CONDITIONS
        }
    except (ValueError, KeyError, TypeError):
        raise SystemExit(
            f"{beside}: not a summary of aligned_at_junction.py compare with the conditions "
            f"{', '.join(CONDITIONS)}. Run it with --gapless {FLANK}. Nothing is scored."
        ) from None
    try:
        steps = {"compare": summary, "records": json.loads(records_step.read_text())}
        said_read = {(step, name): steps[step][name] for _, name, step in CHAIN}
        said_read["compare", "records_table_sha256"] = summary["records_table_sha256"]
        said_read["records", "records_table_sha256"] = steps["records"]["records_table_sha256"]
        written = summary["introns_table_sha256"]
        revisions = {step: steps[step]["code_revision"] for step in steps}
        window = steps["records"]["overhang"]
    except (ValueError, KeyError, TypeError):
        raise SystemExit(
            f"{beside} and {records_step}: the two steps of aligned_at_junction.py do not "
            "say which tables they read and wrote, by their digests. Run a version that "
            "does. Nothing is scored."
        ) from None
    named = [written, *said_read.values(), *(of_the_run[name] for _, name, _ in CHAIN)]
    if not all(map(is_digest, named)):
        raise SystemExit(
            f"{beside} and {records_step}, or the summary of genome-evidence: a table is "
            "named by something that is no SHA-256. Two summaries that both name none do "
            "not agree. Nothing is scored."
        )
    if written != sha256(path):
        raise SystemExit(
            f"{path} has the SHA-256 {sha256(path)}, and the summary beside it says that it "
            f"wrote a table with {written}. Nothing is scored."
        )
    for what, name, step in CHAIN:
        if said_read[step, name] != of_the_run[name]:
            raise SystemExit(
                f"{beside if step == 'compare' else records_step}: the {step} step read "
                f"{what} with the SHA-256 {said_read[step, name]}, and the run of "
                f"genome-evidence for this line has {of_the_run[name]}. The tables are not "
                "of one run. Nothing is scored."
            )
    if said_read["compare", "records_table_sha256"] != said_read["records", "records_table_sha256"]:
        raise SystemExit(
            f"{beside}: the conditions were counted from a records table that is not the one "
            f"that {records_step} says was written. Nothing is scored."
        )
    wrong = sorted(
        step
        for step in steps
        if not revisions[step] or revisions[step] != of_the_run["code_revision"]
    )
    if wrong:
        raise SystemExit(
            f"{beside}: the {' and the '.join(wrong)} step ran with the code revision "
            f"{' and '.join(repr(revisions[step]) for step in wrong)}, and the stages with "
            f"{of_the_run['code_revision']!r}. Nothing is scored."
        )
    if window != COMPARED_WITH["overhang"]:
        raise SystemExit(
            f"{records_step}: the records were measured with a window of {window!r} bases, "
            f"and not {COMPARED_WITH['overhang']}. Nothing is scored."
        )
    if made != COMPARED_WITH or FLANK not in flanks["aligned"] or FLANK not in flanks["gapless"]:
        raise SystemExit(
            f"{beside}: the conditions were not counted as the rule says: {made!r} with the "
            f"flanks {flanks!r}, and not {COMPARED_WITH!r} with a flank of {FLANK} for both. "
            "Nothing is scored."
        )
    found: dict[tuple[str, str], dict[str, int]] = {}
    informative: dict[tuple[str, str], str] = {}
    for number, row in enumerate(table(path, CONDITION_COLUMNS), start=2):
        where, place = f"{path}, line {number}", place_of(row)
        try:
            counts = {condition: int(row[column_of(condition)]) for condition in CONDITIONS}
            everyone = int(row["molecules"])
        except ValueError:
            raise SystemExit(f"{where}: a count is not a whole number") from None
        if place in found:
            raise SystemExit(f"{where}: {place[1]} of {place[0]} has two rows")
        in_order = [everyone, *(counts[condition] for condition in CONDITIONS), 0]
        if in_order != sorted(in_order, reverse=True):
            raise SystemExit(
                f"{where}: the counts are not in their order. A row that passes a later "
                f"condition of {', '.join(CONDITIONS)} passes every earlier one. Nothing is "
                "scored."
            )
        found[place], informative[place] = (
            counts | {"molecules": everyone},
            row["junction_informative"],
        )
    of_the_package = {place_of(row): row for row in support_rows}
    if set(found) != set(of_the_package):
        raise SystemExit(
            f"{path} has {len(set(found) - set(of_the_package))} intron(s) that the support "
            f"table of the line does not have, and lacks "
            f"{len(set(of_the_package) - set(found))} of its introns. The two tables are not "
            "of one run. Nothing is scored."
        )
    for place, row in of_the_package.items():
        here = found[place]
        package = (int(row["molecules"]), int(row["supporting_molecules"]))
        if (here["molecules"], here[PACKAGE]) != package:
            raise SystemExit(
                f"{path}: {place[1]} of {place[0]} has {here['molecules']} molecules and "
                f"{here[PACKAGE]} that count, and the package counted {package[0]} and "
                f"{package[1]}. The count of the package and {PACKAGE} must be one number. "
                "Nothing is scored."
            )
        if informative[place] != row["junction_informative"]:
            raise SystemExit(
                f"{path}: junction_informative of {place[1]} of {place[0]} is not that of "
                "the package's row. Nothing is scored."
            )
    for condition in CONDITIONS:
        total = sum(counts[condition] for counts in found.values())
        if total != said[condition]:
            raise SystemExit(
                f"{path} has {total} molecules at an intron under {condition}, and the "
                f"summary beside it says {said[condition]}. Nothing is scored."
            )
    return found


SHARED_CHAIN = (
    ("the table of introns of the package", "intron_support_table_sha256", "compare"),
    ("the rows of genome-evidence", "rows_table_sha256", "compare"),
    ("the evidence table", "evidence_table_sha256", "compare"),
    ("the evidence table", "evidence_table_sha256", "distances"),
)


def shared_table(
    path: Path,
    beside: Path,
    distances_step: Path,
    support_rows: list[dict[str, str]],
    of_the_run: dict,
) -> dict[tuple[str, str], dict[str, str]]:
    """The shared support of every intron of a line, from the table of
    ``between_genes.py compare``, whole and checked against the rows of the package.
    A table that has its header and lost its rows is no table of zeros."""
    for needed in (path, beside, distances_step):
        if not needed.exists():
            raise SystemExit(
                f"{needed} is missing: the shared support of a line with a usable run. "
                "Nothing is scored."
            )
    try:
        steps = {
            "compare": json.loads(beside.read_text()),
            "distances": json.loads(distances_step.read_text()),
        }
        said_read = {(step, name): steps[step][name] for _, name, step in SHARED_CHAIN}
        for step in steps:
            said_read[step, "distances_table_sha256"] = steps[step]["distances_table_sha256"]
        written = steps["compare"]["introns_table_sha256"]
        revisions = {step: steps[step]["code_revision"] for step in steps}
        minimum = steps["compare"]["min_support"]
        said = (steps["compare"]["introns"], steps["compare"]["introns_called"])
    except (ValueError, KeyError, TypeError):
        raise SystemExit(
            f"{beside} and {distances_step}: the two steps of between_genes.py do not say "
            "which tables they read and wrote, by their digests. Run a version that does. "
            "Nothing is scored."
        ) from None
    named = [written, *said_read.values(), *(of_the_run[name] for _, name, _ in SHARED_CHAIN)]
    if not all(map(is_digest, named)):
        raise SystemExit(
            f"{beside} and {distances_step}, or the summary of genome-evidence: a table is "
            "named by something that is no SHA-256. Two summaries that both name none do "
            "not agree. Nothing is scored."
        )
    if written != sha256(path):
        raise SystemExit(
            f"{path} has the SHA-256 {sha256(path)}, and the summary beside it says that it "
            f"wrote a table with {written}. Nothing is scored."
        )
    for what, name, step in SHARED_CHAIN:
        if said_read[step, name] != of_the_run[name]:
            raise SystemExit(
                f"{beside if step == 'compare' else distances_step}: the {step} step read "
                f"{what} with the SHA-256 {said_read[step, name]}, and the run of "
                f"genome-evidence for this line has {of_the_run[name]}. The tables are not "
                "of one run. Nothing is scored."
            )
    if (
        said_read["compare", "distances_table_sha256"]
        != said_read["distances", "distances_table_sha256"]
    ):
        raise SystemExit(
            f"{beside}: the shared support was counted from a table of distances that is "
            f"not the one that {distances_step} says was written. Nothing is scored."
        )
    wrong = sorted(
        step
        for step in steps
        if not revisions[step] or revisions[step] != of_the_run["code_revision"]
    )
    if wrong:
        raise SystemExit(
            f"{beside}: the {' and the '.join(wrong)} step of between_genes.py ran with the "
            f"code revision {' and '.join(repr(revisions[step]) for step in wrong)}, and the "
            f"stages with {of_the_run['code_revision']!r}. Nothing is scored."
        )
    if minimum != RULE_SETTINGS["min_support"]:
        raise SystemExit(
            f"{beside}: the shared support was counted with a minimum of {minimum!r}, and "
            f"not {RULE_SETTINGS['min_support']}. Nothing is scored."
        )
    with open(path, newline="") as handle:
        header = tuple(next(csv.reader(handle, delimiter="\t"), ()))
    if header != SHARED_COLUMNS:
        raise SystemExit(
            f"{path}: not the columns of between_genes.py compare, all of them and in their "
            "order. Nothing is scored."
        )
    found: dict[tuple[str, str], dict[str, str]] = {}
    for number, row in enumerate(table(path, SHARED_COLUMNS), start=2):
        where, place = f"{path}, line {number}", place_of(row)
        if place in found:
            raise SystemExit(f"{where}: {place[1]} of {place[0]} has two rows")
        try:
            counts = {name: int(row[name]) for name in SHARED_COUNTS}
        except ValueError:
            raise SystemExit(f"{where}: a count is not a whole number") from None
        compared_by = [
            sum(counts[f"{name}_by_{measure}"] for name in SHARED_CLASSES)
            for measure in SHARED_MEASURES
        ]
        if (
            min(counts.values()) < 0
            or counts["supporting"] > counts["molecules"]
            # a supporting molecule is compared within a mate or is only here, and one
            # that is compared has a row at another gene
            or counts["compared"] + counts["only_here"] != counts["supporting"]
            or not counts["compared"] <= counts["at_another_gene"] <= counts["supporting"]
            or any(total != counts["compared"] for total in compared_by)
            or any(row[name] not in ("yes", "no") for name in SHARED_ANSWERS)
            # the other genes: none without a molecule at another gene, at least one with
            # such a molecule, and as many names in the list as there are, up to five
            or (counts["other_genes_counted"] > 0) != (counts["at_another_gene"] > 0)
            or len(named_genes(row["other_genes"]))
            != min(counts["other_genes_counted"], OTHER_GENES_SHOWN)
        ):
            raise SystemExit(f"{where}: the counts of the row do not add up")
        found[place] = row
    of_the_package = {place_of(row): row for row in support_rows}
    if set(found) != set(of_the_package):
        raise SystemExit(
            f"{path} has {len(set(found) - set(of_the_package))} intron(s) that the support "
            f"table of the line does not have, and lacks "
            f"{len(set(of_the_package) - set(found))} of its introns. The two tables are not "
            "of one run. Nothing is scored."
        )
    for place, row in of_the_package.items():
        here = found[place]
        if (
            here["molecules"],
            here["supporting"],
            here["junction_informative"],
            here["called"],
        ) != (
            row["molecules"],
            row["supporting_molecules"],
            row["junction_informative"],
            row["meets_min_support"],
        ):
            raise SystemExit(
                f"{path}: {place[1]} of {place[0]} has {here['molecules']} molecules, "
                f"{here['supporting']} that count, junction_informative "
                f"{here['junction_informative']!r}, and called {here['called']!r}, and the "
                f"package's table has {row['molecules']}, {row['supporting_molecules']}, "
                f"{row['junction_informative']!r}, and {row['meets_min_support']!r}. Nothing "
                "is scored."
            )
    called = sum(row["called"] == "yes" for row in found.values())
    if said != (len(found), called):
        raise SystemExit(
            f"{path} has {len(found)} introns, of which {called} are called, and the "
            f"summary beside it says {said[0]} and {said[1]}. Nothing is scored."
        )
    return found


def named_genes(value: str) -> list[str]:
    """The entries of ``other_genes`` as ``between_genes.py`` writes them: ``gene:count``
    with commas between them, or ``.`` for none. The lists of the events table have
    semicolons, and are read by ``listed``."""
    return [] if value in ("", ".") else value.split(",")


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


def line_of(
    support: Path, conditions: Path, shared: Path, line: str, runs_used: str
) -> SimpleNamespace:
    """Everything that is read for one line, checked: how its run of ``genome-evidence``
    was made (``settings``), the rows of its table by intron (``by_place``) and by gene
    (``by_gene``), the molecules of every intron under each condition (``under``), the
    shared support of every intron (``shared``), and the SHA-256 of every file read
    (``read``). ``runs_used`` is what the lines table
    gives for the line. It ends with an error when a table is not whole or the tables
    are not of one run."""
    path = support / line / f"{line}.genome_intron_support.tsv"
    if not path.exists():
        raise SystemExit(f"{path} is missing, and line {line} has a usable run")
    beside = support / line / f"{line}.genome_evidence.summary.json"
    settings, written, of_the_line = settings_of(beside)
    by_place: dict[tuple[str, str], dict[str, str]] = {}
    by_gene: dict[str, list[dict[str, str]]] = {}
    read = {str(path): sha256(path), str(beside): sha256(beside)}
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
    expected = {run for run in runs_used.split(";") if run != "."}
    if not isinstance(groups, dict) or set(groups) - expected:
        unexpected = sorted(set(groups) - expected) if isinstance(groups, dict) else groups
        raise SystemExit(
            f"{beside}: the evidence has reads of read group(s) {unexpected!r}, and the "
            f"runs of line {line} are {sorted(expected)!r} in the lines table. Nothing "
            "is scored."
        )
    for row in rows:
        intron = f"{row['contig']}:{row['intron_start']}-{row['intron_end']}"
        if by_place.setdefault((row["gene_id"], intron), row) is not row:
            raise SystemExit(f"{path}: {intron} of {row['gene_id']} has two rows")
        by_gene.setdefault(row["gene_id"], []).append(row)
    compared = conditions / line / f"{line}.aligned.introns.tsv"
    its_summary = conditions / line / f"{line}.aligned.summary.json"
    records_step = conditions / line / f"{line}.records.summary.json"
    under = conditions_table(compared, its_summary, rows, of_the_line | settings, records_step)
    between = shared / line / f"{line}.between_genes.introns.tsv"
    of_between = shared / line / f"{line}.between_genes.summary.json"
    distances_step = shared / line / f"{line}.distances.summary.json"
    with_others = shared_table(between, of_between, distances_step, rows, of_the_line | settings)
    for found in (compared, its_summary, records_step, between, of_between, distances_step):
        read[str(found)] = sha256(found)
    return SimpleNamespace(
        settings=settings,
        by_place=by_place,
        by_gene=by_gene,
        under=under,
        shared=with_others,
        read=read,
    )


def tsv(columns, rows) -> str:
    return "".join("\t".join(map(str, line)) + "\n" for line in (columns, *rows))


def refuse_a_second_score(out: Path) -> None:
    if out.exists() or out.is_symlink():
        raise SystemExit(
            f"{out} is there already. A score is written once, into a folder that this "
            "script makes, and is never written again. Nothing is scored."
        )
    if not out.parent.is_dir():
        raise SystemExit(f"{out.parent} is no folder. Nothing is scored.")


def publish(out: Path, texts: dict[str, str]) -> None:
    """All files of a score at ``out``, or no ``out``. They are written into a folder
    beside it that only its owner can read, and the folder gets its name in one step
    when every file is whole. It stays private through that step, and is opened to
    readers after it. An error or an interruption that this process sees takes the
    folder away again. **A process that is killed outright can leave it behind,** under
    its own name and never under that of ``out``: such a folder is kept as it is, and
    not opened, for the review that the stop of the run asks for."""
    staging = Path(tempfile.mkdtemp(prefix=f".{out.name}.not-published-", dir=out.parent))
    try:
        for name, text in texts.items():
            with open(staging / name, "w") as handle:
                handle.write(text)
                handle.flush()
                os.fsync(handle.fileno())
        refuse_a_second_score(out)
        os.rename(staging, out)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    # the score is whole and at its path: now others may read it
    os.chmod(out, 0o755)


def score(
    events: Path,
    lines: Path,
    support: Path,
    conditions: Path,
    shared: Path,
    out: Path,
    events_sha256: str,
    lines_sha256: str,
    junctions_sha256: str,
    revision: str,
) -> dict:
    out = Path(out)
    refuse_a_second_score(out)
    read = {str(events): sha256(events), str(lines): sha256(lines)}
    for path, wanted in ((events, events_sha256), (lines, lines_sha256)):
        if read[str(path)] != wanted.lower():
            raise SystemExit(f"{path} has the SHA-256 {read[str(path)]}, and not {wanted}")
    all_events = checked_events(events)
    state = checked_lines(lines)
    # every usable line is read and checked before anything is scored
    of_line: dict[str, dict[tuple[str, str], dict[str, str]]] = {}
    under: dict[str, dict[tuple[str, str], dict[str, int]]] = {}
    with_others: dict[str, dict[tuple[str, str], dict[str, str]]] = {}
    of_gene: dict[str, dict[str, list[dict[str, str]]]] = {}
    settings: dict[str, dict] = {}
    for line in sorted(state):
        if state[line]["state"] != USABLE:
            continue
        found = line_of(support, conditions, shared, line, state[line]["runs_used"])
        settings[line], of_line[line], of_gene[line] = found.settings, found.by_place, found.by_gene
        under[line], with_others[line] = found.under, found.shared
        read.update(found.read)
    made = {json.dumps(found, sort_keys=True) for found in settings.values()}
    if len(made) > 1:
        raise SystemExit(
            f"{support}: the lines were not all run alike: " + " and ".join(sorted(made))
        )
    tables = {str(found["junction_table_sha256"]) for found in settings.values()}
    if tables - {junctions_sha256.lower()}:
        raise SystemExit(
            f"{support}: the junction table of the runs has the SHA-256 "
            f"{' and '.join(sorted(tables))}, and not {junctions_sha256}. Nothing is scored."
        )
    revisions = {str(found["code_revision"]) for found in settings.values()}
    if revisions - {revision}:
        raise SystemExit(
            f"{support}: the runs were made with the code revision "
            f"{' and '.join(sorted(revisions))}, and not {revision}. Nothing is scored."
        )
    intron_rows, event_rows, gene_rows, shared_rows = [], [], [], []
    for event in all_events:
        line = event["line"]
        usable = state[line]["state"] == USABLE
        genes = event["gene_ids"].split(";")
        eligible = set(listed(event["eligible_introns"]))
        most = dict.fromkeys(CONDITIONS, 0)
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
            # an intron without a row in the table of the package has none here either
            here = under.get(line, {}).get((genes[0], intron), dict.fromkeys(CONDITIONS, 0))
            counts += [here[condition] for condition in CONDITIONS[1:]]
            if is_eligible:
                for condition in CONDITIONS:
                    most[condition] = max(most[condition], here[condition])
            first = [event["event"], line, genes[0], intron, "yes" if is_eligible else "no"]
            intron_rows.append([*first, informative, *(counts if usable else ["."] * len(counts))])
            # The shared support of the candidate, as the package counts its molecules.
            # The table of the line has the introns of the package's table and no other,
            # so a candidate without a row is absent from both, and has none.
            with_other = with_others.get(line, {}).get((genes[0], intron))
            copied = [name for name in SHARED_COLUMNS[4:] if name != "other_genes"]
            if not usable:
                shared_rows.append([*first, PACKAGE, ".", *("." for _ in copied)])
            elif with_other is None:
                nothing = [
                    "." if name == "junction_informative" else "no" if name in SHARED_ANSWERS else 0
                    for name in copied
                ]
                shared_rows.append([*first, PACKAGE, "no", *nothing])
            else:
                shared_rows.append([*first, PACKAGE, "yes", *(with_other[name] for name in copied)])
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
                PRIMARY_CONDITION,
                result(most[PRIMARY_CONDITION] if assessable else None, PRIMARY),
                *(
                    value
                    for condition in CONDITIONS
                    for value in (
                        most[condition] if assessable else ".",
                        *(
                            result(most[condition] if assessable else None, cutoff)
                            for cutoff in CUTOFFS
                        ),
                    )
                ),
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
                + [
                    max((under[line][place_of(row)][condition] for row in judged), default=0)
                    for condition in CONDITIONS[1:]
                ]
            )
    at = {name: index for index, name in enumerate(EVENT_COLUMNS)}
    summary = {
        "rule_version": RULE_VERSION,
        "primary_condition": PRIMARY_CONDITION,
        "primary_cutoff": PRIMARY,
        "events": len(event_rows),
        "assessable": sum(row[at["primary_result"]] != "not_assessable" for row in event_rows),
        # never added to each other: three counts of the same reads
        "found": {
            condition: {
                str(cutoff): sum(
                    row[at[f"{condition}_at_{cutoff}"]] == "found" for row in event_rows
                )
                for cutoff in CUTOFFS
            }
            for condition in CONDITIONS
        },
        "primary_results": {
            name: sum(row[at["primary_result"]] == name for row in event_rows)
            for name in ("found", "below_the_cutoff", "zero", "not_assessable")
        },
        "conditions_were_counted_with": COMPARED_WITH | {"flank": FLANK},
        "genome_evidence_was_run_with": json.loads(made.pop()) if made else None,
        "sha256_of_what_was_read": read,
    }
    texts = {
        f"{STEM}.{name}.tsv": tsv(columns, rows)
        for name, columns, rows in (
            ("introns", INTRON_COLUMNS, intron_rows),
            ("events", EVENT_COLUMNS, event_rows),
            ("genes", GENE_COLUMNS, gene_rows),
            ("shared", SHARED_OUT, shared_rows),
        )
    }
    texts[f"{STEM}.summary.json"] = json.dumps(summary, indent=2) + "\n"
    assert sorted(texts) == sorted(f"{STEM}.{name}" for name in FILES)
    publish(out, texts)
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--events", type=Path, required=True)
    parser.add_argument("--lines", type=Path, required=True)
    parser.add_argument("--support", type=Path, required=True)
    parser.add_argument("--conditions", type=Path, required=True)
    parser.add_argument("--shared", type=Path, required=True)
    parser.add_argument(
        "--out", type=Path, required=True, help="a folder that is not there yet, for the score"
    )
    pinned = {"required": True}
    parser.add_argument(
        "--events-sha256", help="the checksum of --events in the freeze record", **pinned
    )
    parser.add_argument(
        "--lines-sha256", help="the checksum of --lines in the freeze record", **pinned
    )
    parser.add_argument(
        "--junctions-sha256",
        **pinned,
        help="the checksum of the junction table in the freeze record, which the summary "
        "of every run of genome-evidence must name",
    )
    parser.add_argument(
        "--revision",
        **pinned,
        help="the revision of the code in the freeze record, which the summary of every "
        "run of genome-evidence must name (code_revision)",
    )
    options = parser.parse_args()
    summary = score(
        options.events,
        options.lines,
        options.support,
        options.conditions,
        options.shared,
        options.out,
        options.events_sha256,
        options.lines_sha256,
        options.junctions_sha256,
        options.revision,
    )
    found, events = summary["primary_results"]["found"], summary["events"]
    print(
        f"rule version {summary['rule_version']}: {found} of {events} events found at "
        f"{PRIMARY} molecules under {PRIMARY_CONDITION}, {summary['assessable']} assessable",
        file=sys.stderr,
    )
    for condition in CONDITIONS:
        if condition != PRIMARY_CONDITION:
            beside = summary["found"][condition][str(PRIMARY)]
            print(f"beside it, and never added: {beside} under {condition}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
