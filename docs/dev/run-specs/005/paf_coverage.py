#!/usr/bin/env python3
"""How much of each query sequence is aligned to a base of a target, from a PAF file.

    python paf_coverage.py ALIGNMENTS.paf QUERIES.fa OUT.tsv [--not-itself]

``ALIGNMENTS.paf`` is written by ``minimap2 -c``, which adds the CIGAR string of each
alignment as the tag ``cg``. ``QUERIES.fa`` names every query, so that a query without
any alignment gets a line too. It needs Python 3.10 and nothing else.

**A query base is covered when an alignment sets a target base opposite it**, as a
match or a mismatch. The bases of an insertion in the query lie inside an alignment
and have no target base opposite them, so they are not covered. A query of 1,000 bases
with 200 bases that the target lacks in its middle is covered for 0.8 of its length,
though one alignment spans all of it. That is the number to ask of when the question
is whether a sequence is a copy of a target.

One line per query: its length, the number and the share of its bases that are covered
by any target (``covered_bases`` and ``covered``), and the number of targets. Then two
targets, which can differ:

*the target that covers the most bases* (``best_target``)
    The bases it covers alone (``best_target_covered_bases``, and as a share
    ``best_target_covered``), the bases that its alignments span from their first query
    base to their last, insertions included (``best_target_spanned_bases`` and
    ``best_target_spanned``), and two identities of its alignments together.
    ``best_target_identity`` is matching bases over pairs of aligned bases, so it
    describes the bases that are covered and no others.
    ``best_target_identity_with_gaps`` is matching bases over alignment columns, in
    which every base of an insertion or a deletion is a column.
*the target whose alignments span the most bases* (``widest_target``)
    With ``widest_target_spanned_bases`` and ``widest_target_spanned``. A target that
    spans all of a query around a long insertion can cover fewer of its bases than a
    second target does, so the span of the first target above is not the widest span.

``other_targets`` names up to five more targets that cover a tenth of the query or
more, with their shares. ``--not-itself`` leaves out alignments of a sequence to
itself, for a file aligned to itself.

**The threshold is asked of the counts, not of the printed shares.** A share is printed
with four decimals, and 8,187 of 9,097 bases, which is 89.997%, prints as ``0.9000``.
``covered_90_by_one_target`` is ``yes`` when ten times the bases that the best target
covers are at least nine times the length of the query, in whole numbers, and
``spanned_90_by_one_target`` the same for the widest target. Count with these two
columns. ``--share`` sets another threshold as a fraction, such as ``4/5``, and the two
columns keep their names.

**What the aligner does not write is not counted.** With the presets for assemblies,
minimap2 2.31 takes the seeds at the end of a chain away before it aligns when a long
gap separates them from the rest, and then writes one part of the alignment and not
the other: an element with 300 bases more or fewer in its middle came out as half an
alignment. ``--no-end-flt`` keeps those seeds, and the same sequences were then aligned
in full across the gap. Make the file with it. A short or much diverged piece of an
element is still not found, and the shares here are then too low.
"""

from __future__ import annotations

import argparse
import re
import sys
from fractions import Fraction

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def covered(intervals: list[tuple[int, int]]) -> int:
    """The number of bases in the union of half-open intervals."""
    total, reach = 0, -1
    for start, end in sorted(intervals):
        if end > reach:
            total += end - max(start, reach)
            reach = end
    return total


def aligned_stretches(start: int, end: int, strand: str, cigar: str) -> list[tuple[int, int]]:
    """The stretches of the query that have a target base opposite them, as half-open
    intervals on the query as it was given.

    A PAF line gives the query stretch on the query's own strand, and the CIGAR string
    in the order of the target. For an alignment to the reverse strand the string
    therefore runs from the end of the query stretch to its start.
    """
    operations = [(int(count), kind) for count, kind in CIGAR.findall(cigar)]
    if not operations or sum(len(str(count)) + 1 for count, _ in operations) != len(cigar):
        raise ValueError(f"cannot read the CIGAR string {cigar[:50]!r}")
    stretches = []
    used = 0
    for count, kind in operations:
        if kind in "M=X":
            if strand == "+":
                stretches.append((start + used, start + used + count))
            else:
                stretches.append((end - used - count, end - used))
            used += count
        elif kind == "I":
            used += count
        elif kind not in "DN":
            raise ValueError(f"a PAF line with the operation {kind} in its CIGAR string")
    if used != end - start:
        raise ValueError(
            f"the CIGAR string covers {used} query bases, and the line says {end - start}"
        )
    return stretches


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("paf")
    parser.add_argument("queries")
    parser.add_argument("out")
    parser.add_argument("--not-itself", action="store_true")
    parser.add_argument("--share", type=Fraction, default=Fraction(9, 10))
    options = parser.parse_args()
    if not 0 < options.share <= 1:
        parser.error("--share is a fraction above 0 and at most 1, such as 9/10")
    lengths: dict[str, int] = {}
    name = None
    with open(options.queries) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                lengths[name] = 0
            elif name is not None:
                lengths[name] += len(line.strip())
    # per query and target: the aligned stretches, the spans, matches, and columns
    hits: dict[str, dict[str, dict]] = {name: {} for name in lengths}
    with open(options.paf) as handle:
        for number, line in enumerate(handle, start=1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                raise SystemExit(f"{options.paf}: a line with fewer than 12 fields")
            query, target = fields[0], fields[5]
            if query not in lengths:
                raise SystemExit(f"{options.paf}: {query} is not in {options.queries}")
            if options.not_itself and query == target:
                continue
            cigars = [field[5:] for field in fields[12:] if field.startswith("cg:Z:")]
            if not cigars:
                raise SystemExit(
                    f"{options.paf}: line {number} has no cg tag. The alignments must be "
                    "made with minimap2 -c."
                )
            start, end = int(fields[2]), int(fields[3])
            try:
                stretches = aligned_stretches(start, end, fields[4], cigars[0])
            except ValueError as error:
                raise SystemExit(f"{options.paf}: line {number}: {error}") from None
            found = hits[query].setdefault(
                target, {"aligned": [], "spans": [], "matches": 0, "pairs": 0, "columns": 0}
            )
            found["aligned"] += stretches
            found["spans"].append((start, end))
            found["matches"] += int(fields[9])
            found["pairs"] += sum(last - first for first, last in stretches)
            found["columns"] += int(fields[10])
    columns = (
        "query",
        "length",
        "covered_bases",
        "covered",
        "targets",
        "best_target",
        "best_target_covered_bases",
        "best_target_covered",
        "covered_90_by_one_target",
        "best_target_spanned_bases",
        "best_target_spanned",
        "best_target_identity",
        "best_target_identity_with_gaps",
        "widest_target",
        "widest_target_spanned_bases",
        "widest_target_spanned",
        "spanned_90_by_one_target",
        "other_targets",
    )

    def share(bases: int, length: int) -> str:
        return f"{bases / length:.4f}" if length else "."

    def reaches(bases: int, length: int) -> str:
        """Whether a count of bases is the asked share of the query, in whole numbers."""
        if not length:
            return "."
        return (
            "yes" if bases * options.share.denominator >= options.share.numerator * length else "no"
        )

    with open(options.out, "w") as out:
        out.write("\t".join(columns) + "\n")
        for query, length in lengths.items():
            by_target = hits[query]
            every = [stretch for found in by_target.values() for stretch in found["aligned"]]
            bases = {target: covered(found["aligned"]) for target, found in by_target.items()}
            spans = {target: covered(found["spans"]) for target, found in by_target.items()}
            ranked = sorted(bases, key=lambda target: (-bases[target], target))
            values = [query, length, covered(every), share(covered(every), length)]
            values.append(len(by_target))
            if ranked:
                best = ranked[0]
                widest = min(spans, key=lambda target: (-spans[target], target))
                found = by_target[best]
                others = [
                    f"{t}:{bases[t] / length:.2f}" for t in ranked[1:6] if 10 * bases[t] >= length
                ]
                values += [
                    best,
                    bases[best],
                    share(bases[best], length),
                    reaches(bases[best], length),
                    spans[best],
                    share(spans[best], length),
                    f"{found['matches'] / found['pairs']:.4f}",
                    f"{found['matches'] / found['columns']:.4f}",
                    widest,
                    spans[widest],
                    share(spans[widest], length),
                    reaches(spans[widest], length),
                    ",".join(others) or ".",
                ]
            else:
                values += [".", 0, share(0, length), reaches(0, length), 0, share(0, length)]
                values += [".", ".", ".", 0, share(0, length), reaches(0, length), "."]
            out.write("\t".join(map(str, values)) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
