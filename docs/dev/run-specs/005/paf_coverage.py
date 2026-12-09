#!/usr/bin/env python3
"""How much of each query sequence its alignments cover, from a PAF file.

    python paf_coverage.py ALIGNMENTS.paf QUERIES.fa OUT.tsv [--not-itself]

``ALIGNMENTS.paf`` is written by ``minimap2 -c``. ``QUERIES.fa`` names every query, so
that a query without any alignment gets a line too. It needs Python 3.10 and nothing
else.

One line per query: its length, the share of its bases that at least one alignment
covers (``covered``), the number of targets, and for the target that covers the most of
its bases (``best_target``) the share covered by that target alone and the identity of
its alignments together, as matching bases over alignment columns. ``other_targets``
names up to five more targets that cover a tenth of the query or more, with their
shares. ``--not-itself`` leaves out alignments of a sequence to itself, for a file
aligned to itself.
"""

from __future__ import annotations

import argparse
import sys


def covered(intervals: list[tuple[int, int]]) -> int:
    """The number of bases in the union of half-open intervals."""
    total, reach = 0, -1
    for start, end in sorted(intervals):
        if end > reach:
            total += end - max(start, reach)
            reach = end
    return total


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("paf")
    parser.add_argument("queries")
    parser.add_argument("out")
    parser.add_argument("--not-itself", action="store_true")
    options = parser.parse_args()
    lengths: dict[str, int] = {}
    name = None
    with open(options.queries) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                lengths[name] = 0
            elif name is not None:
                lengths[name] += len(line.strip())
    hits: dict[str, dict[str, list[tuple]]] = {name: {} for name in lengths}
    with open(options.paf) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                raise SystemExit(f"{options.paf}: a line with fewer than 12 fields")
            query, target = fields[0], fields[5]
            if query not in lengths:
                raise SystemExit(f"{options.paf}: {query} is not in {options.queries}")
            if options.not_itself and query == target:
                continue
            hit = (int(fields[2]), int(fields[3]), int(fields[9]), int(fields[10]))
            hits[query].setdefault(target, []).append(hit)
    columns = (
        "query",
        "length",
        "covered",
        "targets",
        "best_target",
        "best_target_covered",
        "best_target_identity",
        "other_targets",
    )
    with open(options.out, "w") as out:
        out.write("\t".join(columns) + "\n")
        for query, length in lengths.items():
            by_target = hits[query]
            every = [(start, end) for found in by_target.values() for start, end, *_ in found]
            shares = {
                target: covered([(start, end) for start, end, *_ in found]) / length
                for target, found in by_target.items()
            }
            ranked = sorted(shares, key=lambda target: (-shares[target], target))
            best = ranked[0] if ranked else "."
            identity = "."
            if ranked:
                matches = sum(hit[2] for hit in by_target[best])
                identity = f"{matches / sum(hit[3] for hit in by_target[best]):.4f}"
            others = [f"{t}:{shares[t]:.2f}" for t in ranked[1:6] if shares[t] >= 0.1]
            values = (
                query,
                length,
                f"{covered(every) / length:.4f}" if length else ".",
                len(by_target),
                best,
                f"{shares[best]:.4f}" if ranked else ".",
                identity,
                ",".join(others) or ".",
            )
            out.write("\t".join(map(str, values)) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
