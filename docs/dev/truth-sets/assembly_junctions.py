#!/usr/bin/env python3
"""Where does an assembly hold a transcript's junctions, with and without their introns?

    minimap2 -a -x splice --eqx -P ASSEMBLY.fa TRANSCRIPTS.fa \\
        | python assembly_junctions.py JUNCTIONS.tsv OUT_PREFIX [--annotated-assembly]

This is the first step of a truth set that uses no reads. The spliced transcripts of an
annotation are aligned to an assembly, and every alignment is examined at each annotated
junction it covers. At a retrocopy the two exons lie side by side on the assembly. At the
parent gene, or at a duplicate of it that kept its introns, they lie an intron apart.

JUNCTIONS.tsv is the junction table of ``retrodetector prepare-annotation``. The SAM
records must be alignments of the transcripts in that table, as queries, to the assembly.
``-P`` keeps every chain, so that a diverged copy is not dropped for scoring less than
the parent. ``--eqx`` marks matches and mismatches, which the identity columns need.
Without it they hold a dot.

Output, ``OUT_PREFIX.junctions.tsv``: one row for each junction that an alignment covers
on both sides, and for each place on the assembly where it does. Terms:

*flank*
    The ``--flank`` transcript bases on each side of the junction (30 by default, fewer
    at a transcript end). ``left_aligned`` and ``right_aligned`` count how many of them
    this alignment aligns, and ``left_matches`` and ``right_matches`` how many of those
    are equal to the assembly. A row is written when each side has at least
    ``--min-aligned`` aligned bases (20 by default, or the whole flank if that is
    shorter). Left is before the junction in transcript order.

    A flank that is longer than the exon next to the junction reaches into the exon
    beyond. Each of the two exons that meet at the junction must itself be aligned: of
    the flank bases that lie in it, the share that ``--min-aligned`` is of ``--flank``
    (4 of the 5 bases of a 5-base exon by default). Otherwise an alignment that leaves
    a short exon out would show both of its junctions without their introns. A junction
    next to an exon without enough aligned bases gets no row.

*gap*
    The assembly bases between the last aligned transcript base before the junction
    and the first one after it. ``unaligned`` counts transcript bases between those two
    that the alignment leaves out.

*state*
    ``no_intron`` when the gap is at most ``--max-gap`` (10 by default). ``intron_like``
    when it is larger and within 20% of the annotated intron, or within 20 bases.
    ``other_gap`` otherwise.

*junction_informative*
    ``no`` when the annotated intron is itself no longer than ``--max-gap``, so that a
    small gap cannot show that it is missing.

``alignment_*`` columns describe the whole alignment, and are repeated on each of its
rows: its number in the input, its place on the assembly, the transcript bases it
covers, its identity at aligned bases, and how many of its junctions are in each state.
A copy has only ``no_intron`` junctions, and the parent gene only ``intron_like`` ones.

``at_annotated_locus`` says whether the alignment overlaps the annotated introns of its
own transcript. It is filled only with ``--annotated-assembly``, which states that the
assembly is the one the annotation belongs to. For any other assembly it is a dot.

``OUT_PREFIX.summary.json`` holds the settings and counts.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
COLUMNS = (
    "gene_id",
    "transcript_id",
    "junction_index",
    "junction_position",
    "intron_length",
    "junction_informative",
    "contig",
    "strand",
    "left_position",
    "right_position",
    "gap",
    "unaligned",
    "state",
    "left_aligned",
    "left_matches",
    "right_aligned",
    "right_matches",
    "alignment",
    "alignment_start",
    "alignment_end",
    "alignment_transcript_start",
    "alignment_transcript_end",
    "alignment_aligned_bases",
    "alignment_identity",
    "alignment_no_intron",
    "alignment_intron_like",
    "alignment_other_gap",
    "at_annotated_locus",
)


def read_junctions(path: str) -> dict[str, list[dict]]:
    """Junction rows per transcript, in transcript order."""
    needed = {
        "gene_id",
        "transcript_id",
        "junction_index",
        "junction_position",
        "contig",
        "intron_start",
        "intron_end",
        "intron_length",
    }
    by_transcript: dict[str, list[dict]] = defaultdict(list)
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = needed - set(reader.fieldnames or ())
        if missing:
            raise SystemExit(f"{path} lacks the columns {', '.join(sorted(missing))}")
        for row in reader:
            for column in ("junction_index", "junction_position", "intron_start", "intron_end"):
                row[column] = int(row[column])
            row["intron_length"] = int(row["intron_length"])
            by_transcript[row["transcript_id"]].append(row)
    for rows in by_transcript.values():
        rows.sort(key=lambda row: row["junction_position"])
    if not by_transcript:
        raise SystemExit(f"{path} has no junctions")
    return dict(by_transcript)


def segments(cigar: str, position: int, reverse: bool) -> tuple[list[tuple], int]:
    """The aligned stretches of one alignment, in transcript coordinates.

    Returns (stretches, transcript length). Each stretch is (first transcript base, last
    transcript base, assembly position of the first transcript base, step, kind). The
    assembly position of transcript base t in a stretch is position + step * (t - first).
    Kind is "=", "X", or "M". Clipped bases count toward the transcript length, so the
    input must not be trimmed.
    """
    operations = [(int(length), kind) for length, kind in CIGAR.findall(cigar)]
    if not operations or sum(len(a) + 1 for a, _ in CIGAR.findall(cigar)) != len(cigar):
        raise ValueError(f"cannot read the CIGAR string {cigar[:50]!r}")
    length = sum(n for n, kind in operations if kind in "MIS=XH")
    found = []
    query, target = 0, position  # query bases consumed, next assembly position
    for n, kind in operations:
        if kind in "M=X":
            if reverse:
                # the stretch covers query bases query+1 .. query+n of the reversed
                # transcript, which are transcript bases length-query-n+1 .. length-query
                found.append((length - query - n + 1, length - query, target + n - 1, -1, kind))
            else:
                found.append((query + 1, query + n, target, 1, kind))
            query += n
            target += n
        elif kind in "ISH":
            query += n
        elif kind in "DN":
            target += n
    found.sort()
    return found, length


def flank_counts(stretches: list[tuple], starts: list[int], low: int, high: int) -> tuple[int, int]:
    """(aligned bases, bases marked equal) among transcript bases low..high."""
    aligned = equal = 0
    index = max(bisect_right(starts, low) - 1, 0)
    while index < len(stretches) and stretches[index][0] <= high:
        first, last, _position, _step, kind = stretches[index]
        overlap = min(last, high) - max(first, low) + 1
        if overlap > 0:
            aligned += overlap
            equal += overlap if kind == "=" else 0
        index += 1
    return aligned, equal


def exon_share(bases: int, options) -> int:
    """Aligned bases needed among the flank bases that lie in the exon at the junction:
    the share that --min-aligned is of --flank, rounded up."""
    return -(-bases * options.min_aligned // options.flank)


def junction_rows(stretches: list[tuple], length: int, junctions: list[dict], options) -> list:
    """What one alignment shows at each junction of its transcript that it covers."""
    starts = [stretch[0] for stretch in stretches]
    ends = [stretch[1] for stretch in stretches]
    marked = any(stretch[4] != "M" for stretch in stretches)
    positions = [junction["junction_position"] for junction in junctions]
    rows = []
    for number, junction in enumerate(junctions):
        before = junction["junction_position"]
        if not 1 <= before < length:
            raise ValueError(
                f"junction {junction['junction_index']} of {junction['transcript_id']} lies at "
                f"base {before}, and the aligned sequence has {length} bases. Do the "
                "transcripts and the junction table belong together?"
            )
        # the last aligned transcript base up to the junction, and the first one after it
        left_index = bisect_right(starts, before) - 1
        right_index = bisect_left(ends, before + 1)
        if left_index < 0 or right_index >= len(stretches):
            continue
        left = stretches[left_index]
        right = stretches[right_index]
        left_base = min(before, left[1])
        right_base = max(before + 1, right[0])
        left_position = left[2] + left[3] * (left_base - left[0])
        right_position = right[2] + right[3] * (right_base - right[0])
        flank_low = max(1, before - options.flank + 1)
        flank_high = min(length, before + options.flank)
        left_aligned, left_equal = flank_counts(stretches, starts, flank_low, before)
        right_aligned, right_equal = flank_counts(stretches, starts, before + 1, flank_high)
        if left_aligned < min(options.min_aligned, before - flank_low + 1):
            continue
        if right_aligned < min(options.min_aligned, flank_high - before):
            continue
        # each of the two exons that meet here must itself be aligned. A flank reaches
        # across a short exon into the next one, and an alignment that leaves the short
        # exon out would otherwise show both of its junctions without their introns.
        exon_low = max(flank_low, positions[number - 1] + 1 if number else 1)
        exon_high = min(
            flank_high, positions[number + 1] if number + 1 < len(positions) else length
        )
        if flank_counts(stretches, starts, exon_low, before)[0] < exon_share(
            before - exon_low + 1, options
        ) or flank_counts(stretches, starts, before + 1, exon_high)[0] < exon_share(
            exon_high - before, options
        ):
            continue
        gap = abs(right_position - left_position) - 1
        intron = junction["intron_length"]
        if gap <= options.max_gap:
            state = "no_intron"
        elif abs(gap - intron) <= max(20, 0.2 * intron):
            state = "intron_like"
        else:
            state = "other_gap"
        rows.append(
            {
                "gene_id": junction["gene_id"],
                "transcript_id": junction["transcript_id"],
                "junction_index": junction["junction_index"],
                "junction_position": before,
                "intron_length": intron,
                "junction_informative": "no" if intron <= options.max_gap else "yes",
                "left_position": left_position,
                "right_position": right_position,
                "gap": gap,
                "unaligned": right_base - left_base - 1,
                "state": state,
                "left_aligned": left_aligned,
                "left_matches": left_equal if marked else ".",
                "right_aligned": right_aligned,
                "right_matches": right_equal if marked else ".",
            }
        )
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("junctions", help="junction table of prepare-annotation")
    parser.add_argument("prefix", help="start of the two output file names")
    parser.add_argument("--flank", type=int, default=30, help="transcript bases looked at per side")
    parser.add_argument("--min-aligned", type=int, default=20, help="aligned bases needed per side")
    parser.add_argument("--max-gap", type=int, default=10, help="largest gap that is no intron")
    parser.add_argument(
        "--annotated-assembly",
        action="store_true",
        help="the assembly is the one the annotation belongs to",
    )
    options = parser.parse_args()
    if not 1 <= options.min_aligned <= options.flank or options.max_gap < 0:
        parser.error("need 1 <= --min-aligned <= --flank, and --max-gap of 0 or more")
    junctions = read_junctions(options.junctions)
    spans = {
        transcript_id: (
            rows[0]["contig"],
            min(row["intron_start"] for row in rows),
            max(row["intron_end"] for row in rows),
        )
        for transcript_id, rows in junctions.items()
    }
    counts: Counter = Counter()
    states: Counter = Counter()
    seen = set()
    with open(f"{options.prefix}.junctions.tsv", "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for line in sys.stdin:
            if line.startswith("@"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 11:
                raise SystemExit(f"SAM record {counts['records'] + 1} has fewer than 11 columns")
            counts["records"] += 1
            name, flag, contig, position, cigar = fields[0], int(fields[1]), *fields[2:4], fields[5]
            if flag & 4 or cigar == "*":
                counts["unmapped_records"] += 1
                continue
            if name not in junctions:
                counts["records_of_transcripts_not_in_the_junction_table"] += 1
                continue
            try:
                stretches, length = segments(cigar, int(position), bool(flag & 16))
                rows = junction_rows(stretches, length, junctions[name], options)
            except ValueError as error:
                raise SystemExit(f"SAM record {counts['records']}: {error}") from None
            counts["alignments"] += 1
            if not rows:
                counts["alignments_covering_no_junction"] += 1
                continue
            aligned = sum(last - first + 1 for first, last, *_ in stretches)
            equal = sum(last - first + 1 for first, last, _p, _s, kind in stretches if kind == "=")
            marked = any(kind != "M" for *_, kind in stretches)
            target_positions = [
                position + step * (base - first)
                for first, last, position, step, _kind in stretches
                for base in (first, last)
            ]
            start, end = min(target_positions), max(target_positions)
            by_state = Counter(row["state"] for row in rows)
            annotated_contig, first_intron, last_intron = spans[name]
            if not options.annotated_assembly:
                at_locus = "."
            elif contig == annotated_contig and start <= last_intron and end >= first_intron:
                at_locus = "yes"
            else:
                at_locus = "no"
            shared = {
                "contig": contig,
                "strand": "-" if flag & 16 else "+",
                "alignment": counts["records"],
                "alignment_start": start,
                "alignment_end": end,
                "alignment_transcript_start": stretches[0][0],
                "alignment_transcript_end": max(stretch[1] for stretch in stretches),
                "alignment_aligned_bases": aligned,
                "alignment_identity": f"{equal / aligned:.4f}" if marked else ".",
                "alignment_no_intron": by_state["no_intron"],
                "alignment_intron_like": by_state["intron_like"],
                "alignment_other_gap": by_state["other_gap"],
                "at_annotated_locus": at_locus,
            }
            for row in rows:
                key = (name, row["junction_index"], contig, row["left_position"], row["gap"])
                if key in seen:
                    counts["rows_already_seen_in_another_alignment"] += 1
                    continue
                seen.add(key)
                states[row["state"]] += 1
                out.write("\t".join(str({**row, **shared}[column]) for column in COLUMNS) + "\n")
    if not counts["records"]:
        raise SystemExit("no SAM records on standard input")
    summary = {
        "flank": options.flank,
        "min_aligned": options.min_aligned,
        "max_gap": options.max_gap,
        "annotated_assembly": options.annotated_assembly,
        "transcripts_in_the_junction_table": len(junctions),
        **{name: counts[name] for name in sorted(counts)},
        "rows": sum(states.values()),
        "rows_by_state": dict(sorted(states.items())),
    }
    with open(f"{options.prefix}.summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
