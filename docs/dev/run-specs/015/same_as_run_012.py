#!/usr/bin/env python3
"""Check the tables of ``aligned_at_junction.py compare --gapless`` against themselves,
and against the tables of an earlier run of the same rows without ``--gapless``.

    python same_as_run_012.py --now long/aligned \\
        --before docs/dev/run-reports/012/long/aligned

``--now`` and ``--before`` are what was given as ``--out`` to the two runs. It prints
one line for each thing that holds, and stops with a message at the first that does
not. **It counts nothing again from records or rows.** It reads tables only.

Against the earlier run (left out without ``--before``):

1. every line of its ``.conditions.tsv`` is a line of the new one, in every column.
2. its ``.introns.tsv`` has the same introns in the same order, and every column of it
   has the same values in the new one. An earlier run whose report has no intron table
   is not compared in this, and the script says so.
3. its ``.kinds.tsv`` is the new one, byte for byte.

Of the new tables themselves:

4. the line of ``gapless_1`` is that of ``junction_held`` in every column.
5. with a longer stretch, ``gapless_K`` leaves no more rows, molecules, introns, or
   genes, and none of them leaves more than ``as_now``. Where the tables have both,
   ``gapless_5`` leaves no more than ``aligned_5_and_junction_held``.
6. the rows of ``.breakdown.tsv`` are all rows, and its rows that count are all the
   rows that count. Its molecules of the class ``gapless`` are those that
   ``gapless_K`` leaves for the K of the breakdown, and its molecules without those
   that are ``left_out`` are the molecules that count now. For a K of 5, its rows of
   ``gapless`` and ``gap_beside`` together are the rows that
   ``aligned_5_and_junction_held`` leaves.
7. in ``.genes.tsv`` the introns called under each condition add up to those of
   ``.conditions.tsv``, and the genes with one that is called are its genes.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

LEFT = ("rows_left", "counting_rows_left", "molecule_introns_left")
LEFT += ("introns_called_left", "genes_called_left")
HELD = "aligned_5_and_junction_held"


def table(path: str) -> tuple[list[str], list[dict[str, str]]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        return list(reader.fieldnames or ()), list(reader)


def stop(message: str) -> None:
    raise SystemExit(f"does not hold: {message}")


def holds(message: str) -> None:
    print(f"holds: {message}")


def against(now: str, before: str) -> None:
    _names, new = table(now + ".conditions.tsv")
    names, old = table(before + ".conditions.tsv")
    by_name = {line["condition"]: line for line in new}
    for line in old:
        other = by_name.get(line["condition"])
        if other is None:
            stop(f"the condition {line['condition']} of {before} is not in {now}")
        for name in names:
            if line[name] != other[name]:
                stop(
                    f"{line['condition']}: {name} is {other[name]} in {now} and "
                    f"{line[name]} in {before}"
                )
    holds(f"the {len(old)} conditions of {before} have the same line in {now}")
    if not Path(before + ".introns.tsv").exists():
        print(f"not compared: {before} has no intron table")
    else:
        same_introns(now, before)
    if Path(now + ".kinds.tsv").read_bytes() != Path(before + ".kinds.tsv").read_bytes():
        stop(f"{now}.kinds.tsv is not {before}.kinds.tsv")
    holds("the two tables of kinds are the same, byte for byte")


def same_introns(now: str, before: str) -> None:
    new_names, new = table(now + ".introns.tsv")
    names, old = table(before + ".introns.tsv")
    if len(new) != len(old):
        stop(f"{len(new)} introns in {now} and {len(old)} in {before}")
    absent = [name for name in names if name not in new_names]
    if absent:
        stop(f"{now}.introns.tsv has no column {absent[0]}")
    for number, (line, other) in enumerate(zip(old, new, strict=True), start=2):
        for name in names:
            if line[name] != other[name]:
                stop(
                    f"line {number} of the intron tables: {name} is {other[name]} and {line[name]}"
                )
    holds(f"the {len(old)} introns of {before} have the same {len(names)} columns in {now}")


def of_itself(now: str) -> None:
    names, lines = table(now + ".conditions.tsv")
    by_name = {line["condition"]: line for line in lines}
    summary = json.loads(Path(now + ".summary.json").read_text())
    flanks = summary.get("gapless")
    if not flanks:
        stop(f"{now}.summary.json has no gapless conditions")
    if 1 in flanks:
        for name in names[1:]:
            if by_name["gapless_1"][name] != by_name["junction_held"][name]:
                stop(f"gapless_1 and junction_held differ in {name}")
        holds("the line of gapless_1 is that of junction_held")
    chain = ["as_now", *(f"gapless_{flank}" for flank in flanks)]
    for wider, narrower in zip(chain, chain[1:], strict=False):
        for name in LEFT:
            if int(by_name[narrower][name]) > int(by_name[wider][name]):
                stop(f"{narrower} leaves more than {wider} in {name}")
    holds(f"each of {', '.join(chain[1:])} leaves no more than the one before it")
    if 5 in flanks and HELD in by_name:
        for name in LEFT:
            if int(by_name["gapless_5"][name]) > int(by_name[HELD][name]):
                stop(f"gapless_5 leaves more than {HELD} in {name}")
        holds(f"gapless_5 leaves no more than {HELD}")
    now_line = by_name["as_now"]
    flank = summary["breakdown_flank"]
    classes = {line["class"]: line for line in table(now + ".breakdown.tsv")[1]}

    def total(name: str, *without: str) -> int:
        return sum(int(line[name]) for kind, line in classes.items() if kind not in without)

    for name, column in (("rows", "rows"), ("counting_rows", "counting_rows")):
        if total(name) != int(now_line[column]):
            stop(f"the {name} of the breakdown are {total(name)}, of {now_line[column]}")
    kept = by_name[f"gapless_{flank}"]["molecule_introns_left"] if flank in flanks else None
    if kept is not None and classes["gapless"]["molecule_introns"] != kept:
        stop(f"{classes['gapless']['molecule_introns']} gapless molecules, and {kept} left")
    if total("molecule_introns", "left_out") != int(now_line["molecule_introns"]):
        stop("the molecules of the breakdown that count are not those that count now")
    said = f"the breakdown has all {now_line['rows']} rows and the molecules that count now"
    if flank == 5 and HELD in by_name:
        both = int(classes["gapless"]["rows"]) + int(classes["gap_beside"]["rows"])
        if both != int(by_name[HELD]["rows_left"]):
            stop(f"{both} rows are gapless or have a gap beside, and {HELD} leaves others")
        said += f", and its two classes that pass {HELD} are the rows that it leaves"
    holds(said)
    columns, genes = table(now + ".genes.tsv")
    for column in columns[2:]:
        name = "as_now" if column == "called" else column[len("called_") :]
        introns = sum(int(gene[column]) for gene in genes)
        with_one = sum(int(gene[column]) > 0 for gene in genes)
        found = (str(introns), str(with_one))
        if found != (by_name[name]["introns_called_left"], by_name[name]["genes_called_left"]):
            stop(f"{name}: {introns} introns of {with_one} genes in the table of genes")
    holds(f"the table of genes has the introns and the genes of all {len(columns) - 2} conditions")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--now", required=True)
    parser.add_argument("--before")
    options = parser.parse_args()
    if options.before:
        against(options.now, options.before)
    of_itself(options.now)
    return 0


if __name__ == "__main__":
    sys.exit(main())
