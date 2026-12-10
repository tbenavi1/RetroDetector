#!/usr/bin/env python3
"""Where does an assembly hold a transcript's junctions, with and without their introns?

    minimap2 -a -x splice -k 9 -w 3 --eqx -P ASSEMBLY.fa TRANSCRIPTS.fa \\
        | python assembly_junctions.py JUNCTIONS.tsv OUT_PREFIX [--annotated-assembly]

This is the first step of a truth set that uses no reads. The spliced transcripts of an
annotation are aligned to an assembly, and every alignment is examined at each annotated
junction it covers. At a retrocopy the two exons lie side by side on the assembly. At the
parent gene, or at a duplicate of it that kept its introns, they lie an intron apart.

JUNCTIONS.tsv is the junction table of ``retrodetector prepare-annotation``. The SAM
records must be alignments of the transcripts in that table, as queries, to the assembly.
``-P`` keeps every chain, so that a diverged copy is not dropped for scoring less than
the parent. Small seeds (``-k 9 -w 3``) find diverged copies that the default seeds
miss. ``--eqx`` marks matches and mismatches, which the identity columns and the
identity threshold need. Without it the columns hold a dot and the threshold is not
applied.

Output, ``OUT_PREFIX.junctions.tsv``: one row for each junction that an alignment covers
on both sides, and for each place on the assembly where it does: each contig, strand,
and pair of positions on either side of the junction. When several alignments show the
same one, one row is kept, and which one does not depend on the order of the records:
a row with the gap at the junction itself before one where the gap was moved to it,
then the row with the better weaker flank, then the one of the longer alignment. Terms:

*flank*
    The ``--flank`` transcript bases on each side of the junction (30 by default, fewer
    at a transcript end). ``left_aligned`` and ``right_aligned`` count how many of them
    this alignment aligns, and ``left_matches`` and ``right_matches`` how many of those
    are equal to the assembly. ``left_edits`` and ``right_edits`` count the differences
    in the flank: mismatches, flank bases the alignment leaves out, and assembly bases
    it skips inside the flank. The gap of the junction itself is not an edit, and
    neither is the gap at a neighboring junction that the flank reaches across. The
    local identity of a side, with insertions and deletions counted, is
    matches / (matches + edits). Left is before the junction in transcript order.

    A flank ends early at a skip of more than ``--max-gap`` assembly bases that belongs
    to no junction. Beyond it the transcript is aligned to another place, which happens
    when the aligner joins exons of the gene with a copy nearby on the same strand.

    A row is written when each side has at least ``--min-aligned`` aligned bases (20 by
    default, or the whole flank at a transcript end if that is shorter) and a local
    identity of at least ``--min-flank-identity`` (0.6 by default). An alignment can run
    on past the end of a copy into sequence that only resembles the transcript, and the
    identity keeps such a stretch from being reported as a junction. For this threshold
    the flank bases that lie beyond a jump count as differences, so a flank that was
    cut short needs matching bases for six tenths of its full length. ``left_edits`` and
    ``right_edits`` do not count them. ``left_identity`` and ``right_identity`` are the
    two values that the threshold was applied to, with those bases counted.

    A flank that is longer than the exon next to the junction reaches into the exon
    beyond. Each of the two exons that meet at the junction must itself be aligned: of
    the flank bases that lie in it, the share that ``--min-aligned`` is of ``--flank``
    (4 of the 5 bases of a 5-base exon by default). Otherwise an alignment that leaves
    a short exon out would show both of its junctions without their introns. A junction
    next to an exon without enough aligned bases gets no row.

*block*
    ``block_start`` and ``block_end`` give the stretch of the assembly around the
    junction that the alignment covers without a skip of more than ``--max-gap`` bases.
    For a junction without its intron in a copy, this is the copy as far as it is
    aligned. For a junction with its intron, it runs from the start of the exon before
    the intron to the end of the exon after it. An alignment can join exons of the gene
    with a copy elsewhere, so the stretch that the whole alignment covers
    (``alignment_start`` to ``alignment_end``) can be much longer than the copy.

*exon lengths*
    ``left_exon_length`` and ``right_exon_length`` are the lengths of the two exons that
    meet at the junction. A flank that is longer than its exon reaches across the next
    junction, so a short exon is judged together with its neighbor.

*set aside*
    An aligner cannot place an exon of a few bases by itself. It leaves the exon out,
    or it lays its bases directly beside a neighboring exon, inside the intron. At the
    gene itself, one junction of such an exon then shows no gap and the other one a gap
    as long as both introns together. The first of the two looks like a junction that
    has lost its intron, and it is none.

    So a junction next to a short exon is set aside. Each of its two exons is asked by
    its kind: an ``internal`` exon, with a junction on both sides, is short below
    ``--short-exon`` bases (22 by default), and a ``terminal`` exon, the first or last
    one of its transcript, below ``--short-terminal-exon`` bases (20 by default). The
    row is written as for any other junction, with the state that the alignment shows,
    and ``set_aside`` is ``short_adjacent_exon``. On all other rows it is a dot.
    ``left_exon_short`` and ``right_exon_short`` say which exon it is: ``no``,
    ``internal``, or ``terminal``. Left and right are in transcript order, as
    everywhere, so the columns do not depend on the strand.

    The two lengths come from the control of run 005 on the fly annotation, where the
    junctions next to an internal exon of 20 or 21 bases were wrong 28 times in 228 and
    those next to a terminal exon of that length never in 90 (``README.md``).

    Before 10 December 2026 the script had ``--short-exon`` alone, for every exon, and
    run 005 was made with its default of 20. A command line of that time keeps its
    meaning: when only ``--short-exon N`` is given, N holds for every exon. So
    ``--short-exon 20`` is the rule of run 005, and ``--short-exon 0`` sets nothing
    aside. With only ``--short-terminal-exon T``, an internal exon is short below 22.
    The summary names both lengths as they were used.

    Whether a junction is set aside depends on the annotation alone: on the lengths of
    its two exons, and on nothing that an alignment shows. It is therefore the same
    junction in every assembly, and the same whether the row is right or wrong. A row
    that is set aside is not evidence for a copy and not evidence against one. A copy
    is still found through its other junctions.

*gap*
    The assembly bases between the last aligned transcript base before the junction
    and the first one after it. ``unaligned`` counts transcript bases between those two
    that the alignment leaves out.

    An aligner does not always place an intron at the annotated junction. It can place
    it a few bases to the side, at the price of mismatches, where the sequence looks
    more like a splice site, and it can split it in two. So a skip of more than
    ``--max-gap`` assembly bases that lies within ``--max-shift`` transcript bases of the
    junction (10 by default), and nearer to it than to any other junction, is added to
    the gap. ``gap_shift`` then says where the largest such skip lies, in transcript
    bases from the junction, negative when before it. The two positions are those the
    junction would have with the gap moved to it. ``gap_shift`` is 0 for a gap at the
    junction.

*state*
    ``no_intron`` when the gap is at most ``--max-gap`` (10 by default). ``intron_like``
    when it is larger and within 20% of the annotated intron, or within 20 bases.
    ``other_gap`` otherwise, which says that this alignment cannot tell.

    ``uninformative`` when the annotated intron is itself no longer than ``--max-gap``.
    A small gap cannot show that such an intron is missing, so the junction is in none
    of the other states, in the rows and in every count. ``junction_informative`` is
    ``no`` on these rows and ``yes`` on all others.

``alignment_*`` columns describe the whole alignment, and are repeated on each of its
rows: its number in the input, its place on the assembly, the transcript bases it
covers, its identity at aligned bases, and how many of its junctions are in each state.
A copy has only ``no_intron`` junctions, and the parent gene only ``intron_like`` ones,
apart from uninformative junctions in both. The four counts by state include the rows
that are set aside. ``alignment_set_aside`` says how many of the rows those are, and
``alignment_no_intron_not_set_aside`` how many rows without their intron are left
without them.

``at_annotated_locus`` says whether this row lies where its own junction is annotated:
on the annotated contig and strand, with a block (``block_start`` to ``block_end``) that
reaches the annotated intron of this junction or a base next to it. It is decided for
each row, and not for the alignment, since one alignment can join exons of the gene
with a copy far away. It is filled only with ``--annotated-assembly``, which states that
the assembly is the one the annotation belongs to. For any other assembly it is a dot.

``OUT_PREFIX.per_junction.tsv`` has one row for every junction of the junction table,
also for those that no alignment covers: whether it is informative, the number of
places found in each state, the lengths of its two exons, and whether it is set aside.
The exon lengths come from the columns ``left_exon_length`` and ``right_exon_length`` of
the junction table when it has them, as the tables of ``prepare-annotation`` do. Use
such a table. Whether a junction is set aside then follows from the table alone, and
is the same for every assembly.

For an older table the lengths come from the SAM records, which give the length of
the transcript: from the CIGAR of an alignment, or from the sequence of a record
without one. The last exon of a transcript that has neither is not known, and is a
dot. Its junction is then ``unknown`` in ``set_aside`` unless the exon before it is
short, and the summary counts such junctions apart (``junctions_set_aside_unknown``).
With such a table the count of junctions that are set aside can differ between
assemblies, which is why it should not be used where counts are compared.
A junction for which no place without its intron was found is not thereby known to have
none. The search can miss a copy, and an assembly can lack it.

``OUT_PREFIX.summary.json`` holds the settings and counts, among them the number of
places that were left out for the identity of a flank. Every count of rows and of
junctions is given for all of them and again for those that are not set aside
(``rows_by_state_not_set_aside``, ``junctions_with_a_place_without_the_intron_not_set_aside``).

All thresholds are trial settings, chosen on simulated genomes. They are compared in
``docs/dev/benchmarks/truth_alignment_settings.py``.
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
# The lengths below which an exon counts as short, for an exon with a junction on both
# sides and for the first or last exon of a transcript (run 005, README.md).
SHORT_EXON = 22
SHORT_TERMINAL_EXON = 20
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
    "gap_shift",
    "unaligned",
    "state",
    "left_aligned",
    "left_matches",
    "left_edits",
    "right_aligned",
    "right_matches",
    "right_edits",
    "left_identity",
    "right_identity",
    "left_exon_length",
    "right_exon_length",
    "left_exon_short",
    "right_exon_short",
    "set_aside",
    "block_start",
    "block_end",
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
    "alignment_uninformative",
    "alignment_set_aside",
    "alignment_no_intron_not_set_aside",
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
        "strand",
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
            for column in ("left_exon_length", "right_exon_length"):
                # tables written before these columns existed do not have them
                row[column] = int(row[column]) if row.get(column) else None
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


def breaks_of(stretches: list[tuple], positions: list[int], options) -> list[dict]:
    """The places where the alignment skips assembly bases or leaves transcript bases out.

    One entry for each pair of consecutive stretches that do not follow each other on the
    assembly or in the transcript. ``owner`` says which junction a break belongs to:

    * the number of the first annotated junction that lies in the break, so between
      the aligned bases on its two sides
    * for a skip of more than ``--max-gap`` assembly bases with no junction in it, the
      number of the nearest junction, when that is at most ``--max-shift`` transcript
      bases away. ``shift`` then says how far, and to which side. An aligner can place
      an intron a few bases to the side of the annotated junction, at the price of
      mismatches, when the sequence there looks more like a splice site.
    * None otherwise. Such a break is a difference between the transcript and the
      assembly, and counts among the edits of the flank it lies in.
    """
    found = []
    for (first, last, position, step, _), (next_first, _l, next_position, _s, _k) in zip(
        stretches, stretches[1:], strict=False
    ):
        left_position = position + step * (last - first)
        skip = abs(next_position - left_position) - 1
        if skip == 0 and next_first == last + 1:
            continue
        entry = {
            "last": last,
            "next_first": next_first,
            "skip": skip,
            "left_position": left_position,
            "right_position": next_position,
            "step": step,
            "owner": None,
            "shift": 0,
        }
        index = bisect_left(positions, last)
        if index < len(positions) and positions[index] < next_first:
            entry["owner"] = index
        elif skip > options.max_gap and positions:
            # the nearest junction, in transcript bases. The break lies after base
            # ``last`` and before base ``next_first``, and holds no junction.
            shifts = [
                (last - junction if last > junction else next_first - 1 - junction)
                for junction in positions
            ]
            nearest = min(range(len(positions)), key=lambda number: abs(shifts[number]))
            if abs(shifts[nearest]) <= options.max_shift:
                entry["owner"] = nearest
                entry["shift"] = shifts[nearest]
        found.append(entry)
    return found


def flank_skips(breaks: list[dict], low: int, high: int) -> int:
    """Assembly bases skipped between aligned transcript bases low..high, in breaks that
    belong to no junction."""
    return sum(
        entry["skip"]
        for entry in breaks
        if entry["owner"] is None and entry["last"] >= low and entry["next_first"] <= high
    )


def flank_within_one_place(breaks: list[dict], low: int, high: int, before: int, max_gap: int):
    """Shorten the flanks low..before and before+1..high at a large skip that belongs to
    no junction.

    Beyond such a skip the transcript is aligned to another place on the assembly, so
    those bases say nothing about this one. This happens when the aligner joins exons of
    the gene with a copy that lies nearby on the same strand.
    """
    for entry in breaks:
        if entry["owner"] is not None or entry["skip"] <= max_gap:
            continue
        if low <= entry["last"] and entry["next_first"] <= before:
            low = max(low, entry["next_first"])
        elif before + 1 <= entry["last"] and entry["next_first"] <= high:
            high = min(high, entry["last"])
    return low, high


def short_limits(options) -> tuple[int, int]:
    """The lengths below which an internal and a terminal exon count as short.

    Settings that name one length are those of a run from before the two kinds were told
    apart, when ``short_exon`` held for every exon. They are read as that run was made,
    whatever the length: 24 is 24 for an internal and for a terminal exon. The defaults
    of the command line are not applied here. ``main`` applies them to its own options.
    """
    terminal = getattr(options, "short_terminal_exon", None)
    return options.short_exon, options.short_exon if terminal is None else terminal


def short_exons(left: int | None, right: int | None, first: bool, last: bool, options) -> dict:
    """The three columns that say whether a junction lies next to a short exon.

    ``left`` and ``right`` are the lengths of the exons before and after the junction,
    in transcript order, and None when one is not known. ``first`` and ``last`` say
    whether the junction is the first or the last one of its transcript, which makes
    the exon before it, or after it, an end of the transcript.
    """

    internal_limit, terminal_limit = short_limits(options)

    def kind(length: int | None, terminal: bool) -> str:
        limit = terminal_limit if terminal else internal_limit
        if length is None:
            # an exon has at least one base, so with a limit of 0 or 1 none is short,
            # and that is known without its length
            return "no" if limit <= 1 else "."
        if length >= limit:
            return "no"
        return "terminal" if terminal else "internal"

    kinds = kind(left, first), kind(right, last)
    if any(found in ("internal", "terminal") for found in kinds):
        aside = "short_adjacent_exon"
    elif "." in kinds:
        # one exon is not short and the length of the other one is not known
        aside = "unknown"
    else:
        aside = "."
    return {"left_exon_short": kinds[0], "right_exon_short": kinds[1], "set_aside": aside}


def exon_share(bases: int, options) -> int:
    """Aligned bases needed among the flank bases that lie in the exon at the junction:
    the share that --min-aligned is of --flank, rounded up."""
    return -(-bases * options.min_aligned // options.flank)


def junction_rows(
    stretches: list[tuple],
    length: int,
    junctions: list[dict],
    options,
    left_out: list[dict] | None = None,
) -> list:
    """What one alignment shows at each junction of its transcript that it covers.

    Returns (rows, number of junctions left out for the identity of a flank).

    ``left_out``, when a list is given, receives one entry for each junction that gets
    no row from this alignment: the number of the junction, the first requirement that
    was not met, and what was measured up to there: the two positions, the gap, and
    ``gap_shift`` as a row would have had them, so with a gap that the aligner placed
    beside the junction moved to it. The requirements are asked in this
    order: ``not_covered`` (the alignment has no aligned transcript base on one side of
    the junction), ``flank_not_aligned`` (fewer than ``--min-aligned`` aligned bases in
    a flank), ``exon_not_aligned`` (one of the two exons at the junction is not aligned
    itself), and ``flank_identity`` (a flank under ``--min-flank-identity``). The list
    changes nothing about the rows. It is there for a diagnosis that must apply these
    rules and not a copy of them.
    """

    def note(junction: dict, requirement: str, **measured) -> None:
        if left_out is not None:
            entry = {"junction_index": junction["junction_index"], "requirement": requirement}
            left_out.append({**entry, **measured})

    starts = [stretch[0] for stretch in stretches]
    ends = [stretch[1] for stretch in stretches]
    marked = any(stretch[4] != "M" for stretch in stretches)
    positions = [junction["junction_position"] for junction in junctions]
    for junction in junctions:
        if not 1 <= junction["junction_position"] < length:
            raise ValueError(
                f"junction {junction['junction_index']} of {junction['transcript_id']} lies at "
                f"base {junction['junction_position']}, and the aligned sequence has {length} "
                "bases. Do the transcripts and the junction table belong together?"
            )
    breaks = breaks_of(stretches, positions, options)
    # the stretches of the assembly that the alignment covers without a skip of more
    # than --max-gap bases: the number of the block that each aligned stretch lies in,
    # and the first and last assembly base of each block
    block_of = [0]
    for (first, last, position, step, _), following in zip(stretches, stretches[1:], strict=False):
        jump = abs(following[2] - (position + step * (last - first))) - 1 > options.max_gap
        block_of.append(block_of[-1] + jump)
    blocks: dict[int, list[int]] = {}
    for number, (first, last, position, step, _) in zip(block_of, stretches, strict=True):
        blocks.setdefault(number, []).extend((position, position + step * (last - first)))
    rows = []
    below = 0
    for number, junction in enumerate(junctions):
        before = junction["junction_position"]
        # the last aligned transcript base up to the junction, and the first one after it
        left_index = bisect_right(starts, before) - 1
        right_index = bisect_left(ends, before + 1)
        if left_index < 0 or right_index >= len(stretches):
            note(junction, "not_covered")
            continue
        left = stretches[left_index]
        right = stretches[right_index]
        left_base = min(before, left[1])
        right_base = max(before + 1, right[0])
        left_position = left[2] + left[3] * (left_base - left[0])
        right_position = right[2] + right[3] * (right_base - right[0])
        flank_low = max(1, before - options.flank + 1)
        flank_high = min(length, before + options.flank)
        # near a transcript end a flank is shorter, and fewer aligned bases are asked for
        needed = (
            min(options.min_aligned, before - flank_low + 1),
            min(options.min_aligned, flank_high - before),
        )
        whole_flank = (flank_low, flank_high)
        flank_low, flank_high = flank_within_one_place(
            breaks, flank_low, flank_high, before, options.max_gap
        )
        # flank bases that lie beyond a jump of the alignment, on each side
        beyond = (flank_low - whole_flank[0], whole_flank[1] - flank_high)
        left_aligned, left_equal = flank_counts(stretches, starts, flank_low, before)
        right_aligned, right_equal = flank_counts(stretches, starts, before + 1, flank_high)
        gap = abs(right_position - left_position) - 1
        shift = 0
        # a skip that the aligner placed to the side of this junction is its gap too. The
        # aligner can also split an intron in two, with a few aligned bases in between.
        beside = [entry for entry in breaks if entry["owner"] == number and entry["shift"]]
        if beside:
            # where the junction would lie with the gap moved to it: the positions of the
            # first piece and of the last one, carried over to the annotated junction
            pieces = sorted(
                (
                    entry["last"],
                    entry["left_position"] + entry["step"] * (before - entry["last"]),
                    entry["right_position"] + entry["step"] * (before + 1 - entry["next_first"]),
                )
                for entry in beside
            )
            if gap > options.max_gap:
                pieces = sorted([*pieces, (left_base, left_position, right_position)])
            shift = max(beside, key=lambda entry: entry["skip"])["shift"]
            gap += sum(entry["skip"] for entry in beside)
            left_position, right_position = pieces[0][1], pieces[-1][2]
        # what a junction without a row is described by. The two positions are those
        # that its row would have had, with a gap beside the junction moved to it.
        measured = {
            "left_position": left_position,
            "right_position": right_position,
            "gap": gap,
            "gap_shift": shift,
            "left_aligned": left_aligned,
            "right_aligned": right_aligned,
        }
        if left_aligned < needed[0] or right_aligned < needed[1]:
            note(junction, "flank_not_aligned", **measured)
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
            note(junction, "exon_not_aligned", **measured)
            continue
        # differences in each flank: flank bases that are not marked equal (mismatched or
        # left out), and assembly bases skipped inside the flank
        left_edits = (before - flank_low + 1 - left_equal) + flank_skips(breaks, flank_low, before)
        right_edits = (flank_high - before - right_equal) + flank_skips(
            breaks, before + 1, flank_high
        )
        identities = (".", ".")
        if marked:
            # flank bases beyond a jump count against the identity. The stretch before
            # a jump can be a few tens of bases that only resemble the transcript, and
            # among so few bases chance alone reaches a fair identity.
            identities = (
                left_equal / (left_equal + left_edits + beyond[0]),
                right_equal / (right_equal + right_edits + beyond[1]),
            )
            if min(identities) < options.min_flank_identity:
                below += 1
                note(
                    junction,
                    "flank_identity",
                    **measured,
                    left_identity=identities[0],
                    right_identity=identities[1],
                )
                continue
        intron = junction["intron_length"]
        if intron <= options.max_gap:
            # with or without such an intron the gap is small, so it shows nothing
            state = "uninformative"
        elif gap <= options.max_gap:
            state = "no_intron"
        elif abs(gap - intron) <= max(20, 0.2 * intron):
            state = "intron_like"
        else:
            state = "other_gap"
        left_exon = before - (positions[number - 1] if number else 0)
        right_exon = (positions[number + 1] if number + 1 < len(positions) else length) - before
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
                "gap_shift": shift,
                "unaligned": right_base - left_base - 1,
                "state": state,
                "left_aligned": left_aligned,
                "left_matches": left_equal if marked else ".",
                "left_edits": left_edits if marked else ".",
                "right_aligned": right_aligned,
                "right_matches": right_equal if marked else ".",
                "right_edits": right_edits if marked else ".",
                "left_identity": f"{identities[0]:.4f}" if marked else ".",
                "right_identity": f"{identities[1]:.4f}" if marked else ".",
                "block_start": min(blocks[block_of[left_index]] + blocks[block_of[right_index]]),
                "block_end": max(blocks[block_of[left_index]] + blocks[block_of[right_index]]),
                "left_exon_length": left_exon,
                "right_exon_length": right_exon,
                **short_exons(
                    left_exon, right_exon, number == 0, number + 1 == len(positions), options
                ),
            }
        )
    return rows, below


def without_number(line: str) -> list[str]:
    """The values of a row, without the number of its record in the input."""
    fields = line.split("\t")
    del fields[COLUMNS.index("alignment")]
    return fields


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("junctions", help="junction table of prepare-annotation")
    parser.add_argument("prefix", help="start of the three output file names")
    parser.add_argument("--flank", type=int, default=30, help="transcript bases looked at per side")
    parser.add_argument("--min-aligned", type=int, default=20, help="aligned bases needed per side")
    parser.add_argument("--max-gap", type=int, default=10, help="largest gap that is no intron")
    parser.add_argument(
        "--max-shift",
        type=int,
        default=10,
        help="transcript bases by which the gap may lie to the side of the junction",
    )
    parser.add_argument(
        "--min-flank-identity",
        type=float,
        default=0.6,
        help="lowest matches / (matches + edits) of a flank",
    )
    parser.add_argument(
        "--short-exon",
        type=int,
        help="a junction next to an internal exon of fewer bases than this is set aside "
        f"(default: {SHORT_EXON}). Given without --short-terminal-exon, it holds for every "
        "exon, as it did before the two kinds were told apart",
    )
    parser.add_argument(
        "--short-terminal-exon",
        type=int,
        help="the same for the first and the last exon of a transcript "
        f"(default: {SHORT_TERMINAL_EXON}, or --short-exon when only that is given)",
    )
    parser.add_argument(
        "--annotated-assembly",
        action="store_true",
        help="the assembly is the one the annotation belongs to",
    )
    options = parser.parse_args()
    if not 1 <= options.min_aligned <= options.flank or options.max_gap < 0:
        parser.error("need 1 <= --min-aligned <= --flank, and --max-gap of 0 or more")
    if options.max_shift < 0 or not 0 <= options.min_flank_identity <= 1:
        parser.error("need --max-shift of 0 or more, and --min-flank-identity from 0 to 1")
    if (options.short_exon or 0) < 0 or (options.short_terminal_exon or 0) < 0:
        parser.error("need --short-exon and --short-terminal-exon of 0 or more")
    # Neither given: the two defaults. Only --short-exon: that length for every exon, as
    # the option meant before there were two. Only --short-terminal-exon: the default
    # for an internal exon beside it.
    if options.short_exon is None:
        if options.short_terminal_exon is None:
            options.short_terminal_exon = SHORT_TERMINAL_EXON
        options.short_exon = SHORT_EXON
    options.short_terminal_exon = short_limits(options)[1]
    junctions = read_junctions(options.junctions)
    annotated = {
        (transcript_id, row["junction_index"]): row
        for transcript_id, rows in junctions.items()
        for row in rows
    }
    counts: Counter = Counter()
    states: Counter = Counter()
    places: dict[tuple, Counter] = defaultdict(Counter)
    # one row for each junction at each place, strand, and pair of positions. Among
    # several alignments that show the same one, the row that is kept does not depend
    # on the order of the records.
    kept: dict[tuple, tuple] = {}
    # the length of each transcript, as its alignments give it
    lengths: dict[str, int] = {}
    for line in sys.stdin:
        if line.startswith("@"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 11:
            raise SystemExit(f"SAM record {counts['records'] + 1} has fewer than 11 columns")
        counts["records"] += 1
        name, flag, contig, position, cigar = fields[0], int(fields[1]), *fields[2:4], fields[5]

        def measured(length: int, name: str = name) -> None:
            """Note the length of a transcript, and refuse one that the table contradicts."""
            last = junctions[name][-1]
            if last["right_exon_length"] is not None:
                listed = last["junction_position"] + last["right_exon_length"]
                if listed != length:
                    raise SystemExit(
                        f"SAM record {counts['records']}: {name} has {length} bases here and "
                        f"{listed} in the junction table. The alignments must be of the "
                        "transcripts that the table was written for."
                    )
            lengths[name] = length

        if flag & 4 or cigar == "*":
            counts["unmapped_records"] += 1
            # a record without an alignment still holds the transcript, and so its length
            if name in junctions and fields[9] != "*":
                measured(len(fields[9]))
            continue
        if name not in junctions:
            counts["records_of_transcripts_not_in_the_junction_table"] += 1
            continue
        try:
            stretches, length = segments(cigar, int(position), bool(flag & 16))
            rows, below = junction_rows(stretches, length, junctions[name], options)
        except ValueError as error:
            raise SystemExit(f"SAM record {counts['records']}: {error}") from None
        measured(length)
        counts["alignments"] += 1
        counts["places_left_out_for_the_identity_of_a_flank"] += below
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
        strand = "-" if flag & 16 else "+"
        shared = {
            "contig": contig,
            "strand": strand,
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
            "alignment_uninformative": by_state["uninformative"],
            "alignment_set_aside": sum(row["set_aside"] != "." for row in rows),
            "alignment_no_intron_not_set_aside": sum(
                row["state"] == "no_intron" and row["set_aside"] == "." for row in rows
            ),
        }
        for row in rows:
            # each row for itself: one alignment can hold a junction at the gene
            # and another one of the same transcript in a copy far away
            own = annotated[(name, row["junction_index"])]
            if not options.annotated_assembly:
                row["at_annotated_locus"] = "."
            elif (
                contig == own["contig"]
                and strand == own["strand"]
                and row["block_start"] <= own["intron_end"] + 1
                and row["block_end"] >= own["intron_start"] - 1
            ):
                row["at_annotated_locus"] = "yes"
            else:
                row["at_annotated_locus"] = "no"
            key = (
                name,
                row["junction_index"],
                contig,
                strand,
                row["left_position"],
                row["right_position"],
            )
            values = {**row, **shared}
            line = "\t".join(str(values[column]) for column in COLUMNS)
            # a gap at the junction itself before one that was moved to it, then the
            # better flanks, then the longer alignment
            weaker = 0.0
            if marked:
                weaker = min(float(values[f"{side}_identity"]) for side in ("left", "right"))
            rank = (row["gap_shift"] == 0, weaker, aligned)
            if key in kept:
                counts["rows_already_seen_in_another_alignment"] += 1
                old_rank, old_line = kept[key]
                # what is left after the rank differs in little but the number of the
                # record, which is left out of the comparison
                if rank < old_rank or (
                    rank == old_rank and without_number(line) <= without_number(old_line)
                ):
                    continue
            kept[key] = (rank, line)
    if not counts["records"]:
        raise SystemExit("no SAM records on standard input")
    transcript, index, state, aside = (
        COLUMNS.index(column)
        for column in ("transcript_id", "junction_index", "state", "set_aside")
    )
    kept_states: Counter = Counter()
    with open(f"{options.prefix}.junctions.tsv", "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for _rank, line in kept.values():
            fields = line.split("\t")
            states[fields[state]] += 1
            kept_states[fields[state]] += fields[aside] == "."
            places[(fields[transcript], int(fields[index]))][fields[state]] += 1
            out.write(line + "\n")
    kinds = ("no_intron", "intron_like", "other_gap", "uninformative")
    with open(f"{options.prefix}.per_junction.tsv", "w") as out:
        header = ("gene_id", "transcript_id", "junction_index", "intron_length")
        exons = ("left_exon_length", "right_exon_length")
        short = ("left_exon_short", "right_exon_short", "set_aside")
        columns = (
            *header,
            "junction_informative",
            *(f"places_{kind}" for kind in kinds),
            *exons,
            *short,
        )
        out.write("\t".join(columns) + "\n")
        for transcript_id, rows in junctions.items():
            ends = [0, *(row["junction_position"] for row in rows), lengths.get(transcript_id)]
            for number, row in enumerate(rows, start=1):
                found = places.get((transcript_id, row["junction_index"]), Counter())
                informative = row["intron_length"] > options.max_gap
                # the junction table says how long the two exons are. An older table does
                # not, and the alignments do, but for the last exon of a transcript that
                # has no alignment.
                left, right = row["left_exon_length"], row["right_exon_length"]
                if left is None:
                    left = ends[number] - ends[number - 1]
                if right is None and ends[number + 1] is not None:
                    right = ends[number + 1] - ends[number]
                flags = short_exons(left, right, number == 1, number == len(rows), options)
                values = (
                    *(row[column] for column in header),
                    "yes" if informative else "no",
                    *(found[kind] for kind in kinds),
                    "." if left is None else left,
                    "." if right is None else right,
                    *(flags[column] for column in short),
                )
                out.write("\t".join(str(value) for value in values) + "\n")
                counted = flags["set_aside"] == "."
                counts["junctions"] += 1
                counts["junctions_uninformative"] += not informative
                counts["junctions_set_aside"] += flags["set_aside"] == "short_adjacent_exon"
                counts["junctions_set_aside_unknown"] += flags["set_aside"] == "unknown"
                counts["junctions_without_a_row"] += not found
                counts["junctions_with_a_place_without_the_intron"] += found["no_intron"] > 0
                counts["junctions_with_a_place_without_the_intron_not_set_aside"] += (
                    counted and found["no_intron"] > 0
                )
    summary = {
        "flank": options.flank,
        "min_aligned": options.min_aligned,
        "max_gap": options.max_gap,
        "max_shift": options.max_shift,
        "min_flank_identity": options.min_flank_identity,
        "short_exon": options.short_exon,
        "short_terminal_exon": options.short_terminal_exon,
        "annotated_assembly": options.annotated_assembly,
        "transcripts_in_the_junction_table": len(junctions),
        **{name: counts[name] for name in sorted(counts)},
        "rows": sum(states.values()),
        "rows_by_state": dict(sorted(states.items())),
        "rows_set_aside": sum(states.values()) - sum(kept_states.values()),
        "rows_by_state_not_set_aside": {
            name: kept_states[name] for name in sorted(states) if kept_states[name]
        },
    }
    with open(f"{options.prefix}.summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
