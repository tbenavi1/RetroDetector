#!/usr/bin/env python3
"""Summarize one table of ``docs/dev/truth-sets/assembly_junctions.py`` for run 004.

    python junction_table_summary.py JUNCTIONS.tsv ROWS.junctions.tsv OUT_PREFIX

``JUNCTIONS.tsv`` is the junction table of ``retrodetector prepare-annotation`` and
``ROWS.junctions.tsv`` the table that ``assembly_junctions.py`` wrote for one assembly.
Writes ``OUT_PREFIX.summary.json`` and, for the annotated assembly, also
``OUT_PREFIX.control.tsv``. It needs Python 3.10 and nothing else.

**The control at the annotated genes.** On the assembly that the annotation belongs to,
the truth is known for every junction: at its own gene it lies with its intron, at the
annotated coordinates. So that table (made with ``--annotated-assembly``) shows how often
the script and the aligner get a real splice site right. Every junction of the junction
table gets one outcome, from its rows at the annotated gene. A row is at the gene when
the junction script says so for that row (``at_annotated_locus``): its own block lies at
the annotated intron of its junction, on the annotated contig and strand. Another row of
the same alignment can lie in a copy far away, and is then a candidate:

``exact``
    A row with the intron at the annotated coordinates, on the annotated contig and
    strand.
``exact_after_shift``
    The same, where the aligner had placed the intron beside the junction or split it,
    and the script moved it back (``gap_shift`` is not 0).
``intron_elsewhere_in_gene``
    A row with an intron, at other coordinates within the gene.
``uninformative``
    The annotated intron is no longer than the allowed gap, and the row says so.
``no_intron_at_gene``
    Rows at the gene, and none of them with the intron: at least one says that the
    intron is missing. On the annotated assembly that is wrong, unless the annotation
    and the assembly disagree. These are the cases to look at first.
``other_gap_at_gene``
    Rows at the gene, all of them in the state ``other_gap``.
``no_row_at_gene``
    No row at the gene.

The first outcome in this order that fits is taken. ``also_without_intron_at_gene``
counts junctions with an ``exact`` outcome that have a row without the intron at the gene
as well. ``distinct_introns`` gives the same outcomes per annotated intron, since
transcripts of one gene share junctions: an intron takes the first outcome in the order
above that any of its transcripts has. ``OUT_PREFIX.control.tsv`` lists every junction
whose outcome is not ``exact``, with its rows at the gene.

**The candidates.** Rows without the intron that do not lie at the annotated gene (on an
assembly without annotation: all rows without the intron). The summary counts them, the
junctions, transcripts, and genes they belong to, and the stretches of the assembly they
lie in (``block_start`` to ``block_end``, with stretches that overlap counted as one),
and gives the stretches by the best identity of an alignment in them, and the rows by the
identity of their weaker flank, as the junction script measured it for its threshold
(``left_identity`` and ``right_identity``, with flank bases beyond a jump of the alignment
counted as differences). These are counts of
what the search reports. Nothing here says that a candidate is a retrocopy.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path

OUTCOMES = (
    "exact",
    "exact_after_shift",
    "intron_elsewhere_in_gene",
    "uninformative",
    "no_intron_at_gene",
    "other_gap_at_gene",
    "no_row_at_gene",
)
IDENTITY_BANDS = (0.99, 0.95, 0.90, 0.85, 0.80, 0.75)
CONTROL_COLUMNS = (
    "outcome",
    "gene_id",
    "transcript_id",
    "junction_index",
    "contig",
    "strand",
    "intron_start",
    "intron_end",
    "intron_length",
    "rows_at_gene",
)
ROW_COLUMNS = {
    "gene_id",
    "transcript_id",
    "junction_index",
    "contig",
    "strand",
    "left_position",
    "right_position",
    "gap",
    "gap_shift",
    "state",
    "left_identity",
    "right_identity",
    "block_start",
    "block_end",
    "alignment_identity",
    "at_annotated_locus",
}


def read_table(path: str, needed: set[str]):
    """The rows of a tab-separated table with a header, one at a time."""
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = needed - set(reader.fieldnames or ())
        if missing:
            raise SystemExit(f"{path}: missing columns {', '.join(sorted(missing))}")
        yield from reader


def band(identity: float) -> str:
    """The name of the identity band that a value lies in."""
    for low in IDENTITY_BANDS:
        if identity >= low:
            return f"{low:.2f}_and_above"
    return f"under_{IDENTITY_BANDS[-1]:.2f}"


def outcome_of(junction: dict, rows: list[dict]) -> str:
    """The outcome of one annotated junction, from its rows at the annotated gene."""
    wanted = {int(junction["intron_start"]) - 1, int(junction["intron_end"]) + 1}
    states = {row["state"] for row in rows}
    exact = [
        row
        for row in rows
        if row["state"] == "intron_like"
        and row["contig"] == junction["contig"]
        and row["strand"] == junction["strand"]
        and {int(row["left_position"]), int(row["right_position"])} == wanted
    ]
    if any(row["gap_shift"] == "0" for row in exact):
        return "exact"
    if exact:
        return "exact_after_shift"
    if "intron_like" in states:
        return "intron_elsewhere_in_gene"
    if "uninformative" in states:
        return "uninformative"
    if "no_intron" in states:
        return "no_intron_at_gene"
    if "other_gap" in states:
        return "other_gap_at_gene"
    return "no_row_at_gene"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("junctions", help="junction table of prepare-annotation")
    parser.add_argument("rows", help="table of assembly_junctions.py for one assembly")
    parser.add_argument("prefix", help="start of the output file names")
    options = parser.parse_args()

    needed = {
        "gene_id",
        "transcript_id",
        "junction_index",
        "contig",
        "strand",
        "intron_start",
        "intron_end",
        "intron_length",
    }
    annotated = {
        (row["transcript_id"], row["junction_index"]): row
        for row in read_table(options.junctions, needed)
    }
    if not annotated:
        raise SystemExit(f"{options.junctions}: no junctions")

    counts: Counter = Counter()
    states: Counter = Counter()
    at_gene: dict[tuple, list[dict]] = {}
    answers = set()
    candidate_keys: dict[str, set] = {name: set() for name in ("junctions", "transcripts", "genes")}
    blocks: list[tuple] = []  # contig, first base, last base, identity of the alignment
    weaker_flank: Counter = Counter()
    for row in read_table(options.rows, ROW_COLUMNS):
        key = (row["transcript_id"], row["junction_index"])
        if key not in annotated:
            raise SystemExit(
                f"{options.rows}: junction {key[1]} of {key[0]} is not in {options.junctions}. "
                "Do the two tables belong together?"
            )
        counts["rows"] += 1
        states[row["state"]] += 1
        answers.add(row["at_annotated_locus"])
        if row["at_annotated_locus"] == "yes":
            at_gene.setdefault(key, []).append(row)
            counts[f"rows_at_gene_{row['state']}"] += 1
            continue
        if row["state"] != "no_intron":
            counts[f"rows_away_{row['state']}"] += 1
            continue
        counts["candidate_rows"] += 1
        counts["candidate_rows_with_a_shifted_gap"] += row["gap_shift"] != "0"
        candidate_keys["junctions"].add(key)
        candidate_keys["transcripts"].add(key[0])
        candidate_keys["genes"].add(row["gene_id"])
        identity = float(row["alignment_identity"]) if row["alignment_identity"] != "." else -1.0
        blocks.append((row["contig"], int(row["block_start"]), int(row["block_end"]), identity))
        if row["left_identity"] != ".":
            # the two values that the junction script applied its threshold to
            weaker = min(float(row["left_identity"]), float(row["right_identity"]))
            weaker_flank[f"{int(weaker * 10 + 1e-9) / 10:.1f}"] += 1
    if not counts["rows"]:
        raise SystemExit(f"{options.rows}: no rows")
    if len(answers - {"."}) and "." in answers:
        raise SystemExit(f"{options.rows}: at_annotated_locus is filled in some rows only")

    summary: dict = {
        "junction_table": options.junctions,
        "rows_table": options.rows,
        "annotated_junctions": len(annotated),
        "rows": counts["rows"],
        "rows_by_state": dict(sorted(states.items())),
    }
    if answers != {"."}:
        outcomes: Counter = Counter()
        also_without: int = 0
        by_intron: dict[tuple, int] = {}
        with open(f"{options.prefix}.control.tsv", "w") as out:
            out.write("\t".join(CONTROL_COLUMNS) + "\n")
            for key, junction in annotated.items():
                rows = at_gene.get(key, [])
                outcome = outcome_of(junction, rows)
                outcomes[outcome] += 1
                intron = tuple(
                    junction[c] for c in ("contig", "strand", "intron_start", "intron_end")
                )
                rank = OUTCOMES.index(outcome)
                by_intron[intron] = min(by_intron.get(intron, rank), rank)
                if outcome == "exact":
                    also_without += any(row["state"] == "no_intron" for row in rows)
                    continue
                described = ";".join(
                    f"{row['state']}:{row['left_position']}-{row['right_position']}"
                    f":gap={row['gap']}:shift={row['gap_shift']}"
                    for row in rows
                )
                values = (outcome, *(junction[c] for c in CONTROL_COLUMNS[1:-1]), described or ".")
                out.write("\t".join(values) + "\n")
        introns = Counter(OUTCOMES[rank] for rank in by_intron.values())
        summary["control_at_annotated_genes"] = {
            "junctions": {name: outcomes[name] for name in OUTCOMES},
            "also_without_intron_at_gene": also_without,
            "distinct_introns": {name: introns[name] for name in OUTCOMES},
            "rows_at_gene_by_state": {
                state: counts[f"rows_at_gene_{state}"] for state in sorted(states)
            },
        }
    # stretches that overlap are one stretch, as transcripts of one gene align to one copy
    stretches: list[list] = []  # contig, last base, best identity, rows
    for contig, first, last, identity in sorted(blocks):
        if stretches and stretches[-1][0] == contig and first <= stretches[-1][1]:
            previous = stretches[-1]
            previous[1:] = [max(previous[1], last), max(previous[2], identity), previous[3] + 1]
        else:
            stretches.append([contig, last, identity, 1])
    by_identity = Counter(
        band(identity) if identity >= 0 else "not_known" for _c, _l, identity, _r in stretches
    )
    sizes = Counter(min(rows, 5) for *_, rows in stretches)
    summary["candidates"] = {
        "meaning": "rows without the intron that do not lie at the annotated gene"
        if answers != {"."}
        else "rows without the intron (the assembly has no annotation)",
        "rows": counts["candidate_rows"],
        "rows_with_a_shifted_gap": counts["candidate_rows_with_a_shifted_gap"],
        "junctions": len(candidate_keys["junctions"]),
        "transcripts": len(candidate_keys["transcripts"]),
        "genes": len(candidate_keys["genes"]),
        "stretches": len(stretches),
        "stretches_by_alignment_identity": {
            name: by_identity[name]
            for name in (
                *(f"{low:.2f}_and_above" for low in IDENTITY_BANDS),
                "under_0.75",
                *(["not_known"] if by_identity["not_known"] else []),
            )
        },
        "stretches_by_rows_in_them": {
            ("5_or_more" if number == 5 else str(number)): sizes[number] for number in sorted(sizes)
        },
        "rows_by_identity_of_the_weaker_flank": dict(sorted(weaker_flank.items())),
        "rows_in_other_states_that_are_not_at_the_annotated_gene": {
            state: counts[f"rows_away_{state}"]
            for state in sorted(states)
            if state != "no_intron" and counts[f"rows_away_{state}"]
        },
    }
    Path(f"{options.prefix}.summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    json.dump({key: summary[key] for key in ("rows", "rows_by_state")}, sys.stderr)
    print(file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
