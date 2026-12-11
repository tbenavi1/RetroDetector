#!/usr/bin/env python3
"""Which junctions keep their call with a wider window, by what runs 003 and 006 said
of them.

    python by_window.py --classes REPORT006/compare/probe50.junctions.tsv \\
        --support cli:10=G10.genome_support.tsv cli:25=G25.genome_support.tsv \\
                  span_only:25=S25.genome_support.tsv ... \\
        --out compare/windows

``--classes`` is the table of run 006 with one line for each junction that run 003
called (1,501): ``majority_in_run_003`` is the class of more than half of its examined
reads, and ``still_called`` says whether ``genome-evidence`` at a probe of 50 kept its
call with the window of 10 bases.

Each ``--support`` is a support table of ``retrodetector genome-evidence`` under a name
of the form ``rule:overhang``. A junction that has no line in a table has no molecule
left there: it counts as not called, with zero, and is never left out.

Four things are checked, and the script ends with an error when one fails:

- ``cli:10`` must be given, and it must say for every junction what ``still_called``
  says. The window of 10 bases is the run that is made again.
- No table may call a junction that is not among those of ``--classes``.
- **A wider window can only take molecules away.** With the same allowance, the same
  probe, and the same reads, every row of a wider window is a row of a narrower one,
  and one supporting row is enough for a molecule. So within a rule, no junction of any
  table may have more supporting molecules with a wider window than with a narrower
  one, and none may be called that the narrower one does not call. The rule
  ``span_only`` starts from ``cli:10``.
- **The package's rule can only take away from "span alone".** For the same window,
  no junction may have more supporting molecules under ``cli`` than under
  ``span_only``.

A junction without a line is zero in all of these.

``<out>.junctions.tsv``
    One line for each junction of ``--classes``: the two columns of runs 003 and 006
    kept apart (``majority_in_run_003`` and ``kept_by_run_006``), and for each table
    the supporting molecules and whether the junction meets the minimum.
``<out>.by_class.tsv``
    One line for each pair of ``majority_in_run_003`` and ``kept_by_run_006``, and a
    line ``all`` for each majority and for everything: the junctions and their genes,
    and for each table the junctions that are called and the genes with a called
    junction.

**This table describes.** Neither run 003's majority nor run 006's stage is truth, and
a junction that loses its call with a wider window is not thereby shown to be wrong.
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

CLASS_COLUMNS = (
    "gene_id",
    "transcript_id",
    "junction_index",
    "majority_in_run_003",
    "still_called",
)
SUPPORT_COLUMNS = ("transcript_id", "junction_index", "supporting_molecules", "meets_min_support")
BASE = "cli:10"


def table(path: Path, needed: tuple[str, ...]) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = [name for name in needed if name not in (reader.fieldnames or ())]
        if missing:
            raise SystemExit(f"{path}: no column {', '.join(missing)}")
        return list(reader)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--classes", type=Path, required=True)
    parser.add_argument("--support", nargs="+", required=True, metavar="RULE:OVERHANG=TABLE")
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    classes = table(options.classes, CLASS_COLUMNS)
    known = {(row["transcript_id"], row["junction_index"]) for row in classes}
    if len(known) != len(classes):
        raise SystemExit(f"{options.classes}: a junction is listed twice")
    names, support = [], {}
    for item in options.support:
        name, _, path = item.partition("=")
        rule, _, overhang = name.partition(":")
        if not rule or not overhang.isdigit() or not path or name in support:
            raise SystemExit(f"--support {item}: give RULE:OVERHANG=TABLE, each name once")
        rows = {}
        for row in table(Path(path), SUPPORT_COLUMNS):
            where = (row["transcript_id"], row["junction_index"])
            if where in rows:
                raise SystemExit(f"{path}: a junction is listed twice")
            rows[where] = row
            if row["meets_min_support"] == "yes" and where not in known:
                raise SystemExit(
                    f"{path}: {where[0]} junction {where[1]} is called and is not a junction "
                    f"of {options.classes}. A wider window can only take rows away."
                )
        names.append(name)
        support[name] = rows
    if BASE not in support:
        raise SystemExit(f"--support must have {BASE}, the window that is made again")
    differing = [
        f"{row['transcript_id']} junction {row['junction_index']}"
        for row in classes
        if support[BASE]
        .get((row["transcript_id"], row["junction_index"]), {})
        .get("meets_min_support", "no")
        != row["still_called"]
    ]
    if differing:
        raise SystemExit(
            f"{BASE} does not say what run 006 said for {len(differing)} junction(s), "
            f"first {differing[0]}. The window of 10 bases was not made again."
        )

    def molecules(name: str, where: tuple[str, str]) -> int:
        row = support[name].get(where)
        return int(row["supporting_molecules"]) if row else 0

    def is_called(name: str, where: tuple[str, str]) -> bool:
        row = support[name].get(where)
        return row is not None and row["meets_min_support"] == "yes"

    def never_more(wider: str, narrower: str, why: str) -> None:
        for where in support[wider]:
            more = molecules(wider, where) > molecules(narrower, where)
            if more or (is_called(wider, where) and not is_called(narrower, where)):
                raise SystemExit(
                    f"{where[0]} junction {where[1]} has {molecules(wider, where)} supporting "
                    f"molecule(s) in {wider} and {molecules(narrower, where)} in {narrower}. "
                    f"{why}"
                )

    by_rule: dict[str, list[int]] = defaultdict(list)
    for name in names:
        rule, _, overhang = name.partition(":")
        by_rule[rule].append(int(overhang))
    for rule, overhangs in by_rule.items():
        # every rule starts from the window of 10 bases of the package
        chain = [BASE] + [
            f"{rule}:{overhang}" for overhang in sorted(overhangs) if f"{rule}:{overhang}" != BASE
        ]
        for narrower, wider in zip(chain, chain[1:], strict=False):
            never_more(wider, narrower, "A wider window can only take molecules away.")
    for overhang in by_rule.get("cli", []):
        if f"span_only:{overhang}" in support:
            never_more(
                f"cli:{overhang}",
                f"span_only:{overhang}",
                "The package's rule can only take away from the rule 'span alone'.",
            )

    groups: dict[tuple[str, str], dict] = defaultdict(
        lambda: {
            "junctions": 0,
            "genes": set(),
            "called": defaultdict(int),
            "called_genes": defaultdict(set),
        }
    )
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    with open(f"{options.out}.junctions.tsv", "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        head = [
            "gene_id",
            "transcript_id",
            "junction_index",
            "majority_in_run_003",
            "kept_by_run_006",
        ]
        for name in names:
            head += [f"supporting_molecules_{name}", f"called_{name}"]
        writer.writerow(head)
        for row in classes:
            where = (row["transcript_id"], row["junction_index"])
            values = [row["gene_id"], *where, row["majority_in_run_003"], row["still_called"]]
            keys = [
                (row["majority_in_run_003"], row["still_called"]),
                (row["majority_in_run_003"], "all"),
                ("all", "all"),
            ]
            for key in keys:
                groups[key]["junctions"] += 1
                groups[key]["genes"].add(row["gene_id"])
            for name in names:
                found = support[name].get(where)
                called = found is not None and found["meets_min_support"] == "yes"
                values += [
                    found["supporting_molecules"] if found else "0",
                    "yes" if called else "no",
                ]
                if called:
                    for key in keys:
                        groups[key]["called"][name] += 1
                        groups[key]["called_genes"][name].add(row["gene_id"])
            writer.writerow(values)
    with open(f"{options.out}.by_class.tsv", "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        head = ["majority_in_run_003", "kept_by_run_006", "junctions", "genes"]
        for name in names:
            head += [f"called_{name}", f"genes_called_{name}"]
        writer.writerow(head)
        for key in sorted(groups, key=lambda k: (k[0] == "all", k[0], k[1] == "all", k[1])):
            group = groups[key]
            values = [*key, group["junctions"], len(group["genes"])]
            for name in names:
                values += [group["called"][name], len(group["called_genes"][name])]
            writer.writerow(values)
    return 0


if __name__ == "__main__":
    sys.exit(main())
