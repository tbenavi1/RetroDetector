#!/usr/bin/env python3
"""Check the tables of ``aligned_at_junction.py compare --gapless`` against themselves,
and against the tables of an earlier run of the same rows without ``--gapless``.

    python same_as_run_012.py --now long/aligned \\
        --before docs/dev/run-reports/012/long/aligned

``--now`` and ``--before`` are what was given as ``--out`` to the two runs. It prints
one line for each thing that holds, and stops with a message at the first that does
not. With ``--gapless-as`` it does the comparison of point 11 and nothing else. **It
counts nothing again from records or rows.** It reads tables only.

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
6. ``.breakdown.tsv`` has each of the nine classes once. Its rows are all rows, and its
   rows that count are all the rows that count. Its molecules of the class ``gapless``
   are those that ``gapless_K`` leaves for the K of the breakdown, and its molecules
   without those that are ``left_out`` are the molecules that count now. For a K of 5,
   its rows of ``gapless`` and ``gap_beside`` together are the rows that
   ``aligned_5_and_junction_held`` leaves.
7. in ``.genes.tsv`` the introns called under each condition add up to those of
   ``.conditions.tsv``, and the genes with one that is called are its genes.
8. at every intron of ``.introns.tsv``, a longer stretch leaves no more molecules, no
   ``gapless_K`` leaves more than count now, and ``gapless_5`` leaves no more than
   ``aligned_5_and_junction_held``.
9. the rows of ``.gaps.tsv`` of each of its two classes are the rows that count of
   that class in ``.breakdown.tsv``, and no run of it ends at clipped bases or at the
   end of an alignment. A row of the evidence stage covers the whole window, so such a
   line would mean that the tables are not what they are taken to be.
10. where the comparison was given a list of introns (``--gap-introns``): **the introns
    of ``.intron_breakdown.tsv`` are those of the list, each with every one of the nine
    classes once,** so a table without one of them, or with its header alone, stops
    the script. The introns of ``.intron_gaps.tsv`` are those of the list too. For
    every listed intron its classes add up to the molecules of the intron in
    ``.introns.tsv``, those without ``left_out`` to the molecules that count now, and
    ``gapless`` is what ``gapless_K`` leaves there for the K of the breakdown. No line
    of ``.intron_gaps.tsv`` has more molecules than rows. The list is read from
    ``--listed``, or without it from the path that the summary of the run gives. A
    gene is found with or without ``--gene-prefix``, as the comparison finds it.

``--gapless K ...`` gives the K that were planned. The new tables must then have
exactly those, each on one line, and so must both runs of point 11.

``--gapless-as OTHER`` compares the ``gapless_K`` lines of two runs of the same
records on two sets of rows, as steps D and E of run specification 015 are:

11. the two have the same ``gapless_K``, in both directions. Each leaves the same rows
    that count, molecules, introns, and genes in both, and loses more molecules than in
    the other by exactly as many as count now more than there.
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
# the classes of the breakdown, as ``aligned_at_junction.py`` writes them
CLASSES = ("gapless", "crossed", "one_boundary_base", "no_boundary_base")
CLASSES += ("inserted_at_boundary", "inadequate_flank", "gap_beside", "mixed", "left_out")
WHERE = ("gene_id", "contig", "intron_start", "intron_end")


def table(path: str) -> tuple[list[str], list[dict[str, str]]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        return list(reader.fieldnames or ()), list(reader)


def stop(message: str) -> None:
    raise SystemExit(f"does not hold: {message}")


def holds(message: str) -> None:
    print(f"holds: {message}")


def conditions_of(prefix: str) -> tuple[list[str], dict[str, dict[str, str]]]:
    """The lines of a table of conditions by name, each name once."""
    names, lines = table(prefix + ".conditions.tsv")
    by_name = {line["condition"]: line for line in lines}
    if len(by_name) != len(lines):
        stop(f"{prefix}.conditions.tsv has a condition on more than one line")
    return names, by_name


def gapless_of(prefix: str, by_name: dict, planned: list[int] | None) -> list[str]:
    """The gapless conditions of a table, which must be the planned ones if any are."""
    found = [name for name in by_name if name.startswith("gapless_")]
    if planned is not None and sorted(found) != sorted(f"gapless_{flank}" for flank in planned):
        stop(
            f"{prefix}.conditions.tsv has {', '.join(found) or 'no gapless condition'}, and "
            f"the K that were planned are {', '.join(map(str, planned))}"
        )
    return found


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


def of_itself(now: str, planned: list[int] | None, listed: str | None, prefix: str) -> None:
    names, by_name = conditions_of(now)
    summary = json.loads(Path(now + ".summary.json").read_text())
    flanks = summary.get("gapless")
    if not flanks:
        stop(f"{now}.summary.json has no gapless conditions")
    if planned is not None and flanks != sorted(planned):
        stop(f"{now}.summary.json has the K {flanks}, and those planned are {sorted(planned)}")
    if sorted(gapless_of(now, by_name, planned)) != sorted(f"gapless_{flank}" for flank in flanks):
        stop(f"{now}.conditions.tsv does not have the gapless conditions of its summary")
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
    of_class = table(now + ".breakdown.tsv")[1]
    classes = {line["class"]: line for line in of_class}
    if sorted(line["class"] for line in of_class) != sorted(CLASSES):
        stop(f"{now}.breakdown.tsv does not have each of the {len(CLASSES)} classes once")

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
    names, introns = table(now + ".introns.tsv")
    chain = ["supporting", *(f"supporting_gapless_{flank}" for flank in flanks)]
    held = f"supporting_{HELD}"
    for number, line in enumerate(introns, start=2):
        counts = [int(line[name]) for name in chain]
        if counts != sorted(counts, reverse=True):
            stop(f"line {number} of {now}.introns.tsv: a longer stretch leaves more molecules")
        if 5 in flanks and held in names and int(line["supporting_gapless_5"]) > int(line[held]):
            stop(f"line {number} of {now}.introns.tsv: gapless_5 leaves more than {HELD}")
    holds(f"at each of the {len(introns)} introns a longer stretch leaves no more molecules")
    by_gap = {"inadequate_flank": 0, "gap_beside": 0}
    for line in table(now + ".gaps.tsv")[1]:
        by_gap[line["class"]] += int(line["counting_rows"])
        if set(line["ends_with"].split("/")) - {"I", "D", "N"}:
            stop(
                f"{line['counting_rows']} rows of the class {line['class']} have a run that "
                f"ends with {line['ends_with']}, within the window of the evidence stage"
            )
    for name, count in by_gap.items():
        if count != int(classes[name]["counting_rows"]):
            stop(f"{count} rows of {name} in the table of gaps, and others in the breakdown")
    holds("the table of gaps has the rows that count of its two classes, and no run ends at a clip")
    listed = listed or summary.get("gap_introns")
    if not listed:
        print(f"not compared: {now} has no listed introns")
        return
    if not Path(listed).exists():
        stop(f"the list of introns {listed} is not there: give it with --listed")

    def plain(line: dict[str, str]) -> tuple:
        gene = line["gene_id"]
        gene = gene[len(prefix) :] if prefix and gene.startswith(prefix) else gene
        return (gene, *(line[name] for name in WHERE[1:]))

    wanted = [plain(line) for line in table(listed)[1]]
    if not wanted or len(set(wanted)) != len(wanted):
        stop(f"{listed} has no intron, or one of them twice")
    for name in ("intron_breakdown", "intron_gaps"):
        if not Path(f"{now}.{name}.tsv").exists():
            stop(f"{now}.{name}.tsv is not there, and the run was given {listed}")
    by_intron = {tuple(line[name] for name in WHERE): line for line in introns}
    found: dict[tuple, dict[str, int]] = {}
    as_listed: dict[tuple, list[str]] = {}
    for line in table(now + ".intron_breakdown.tsv")[1]:
        of_intron = found.setdefault(tuple(line[name] for name in WHERE), {})
        of_intron[line["class"]] = int(line["molecules"])
        as_listed.setdefault(plain(line), []).append(line["class"])
    for name, sites in (
        ("intron_breakdown", set(as_listed)),
        ("intron_gaps", {plain(line) for line in table(now + ".intron_gaps.tsv")[1]}),
    ):
        absent = [intron for intron in wanted if intron not in sites]
        if absent:
            stop(
                f"{now}.{name}.tsv does not have {' '.join(absent[0])} of {listed}"
                + (f", nor {len(absent) - 1} more" if len(absent) > 1 else "")
            )
        others = sorted(sites - set(wanted))
        if others:
            stop(f"{now}.{name}.tsv has {' '.join(others[0])}, which {listed} does not list")
    for intron, of_site in as_listed.items():
        if sorted(of_site) != sorted(CLASSES):
            stop(
                f"{now}.intron_breakdown.tsv: {' '.join(intron)} does not have each of the "
                f"{len(CLASSES)} classes once"
            )
    for intron, counts in found.items():
        line = by_intron.get(intron)
        if line is None:
            stop(f"{' '.join(intron)} is in the breakdown by intron and not in the intron table")
        everyone = sum(counts.values())
        expected = [int(line["molecules"]), int(line["supporting"])]
        by_class = [everyone, everyone - counts["left_out"]]
        if f"supporting_gapless_{flank}" in names:
            expected.append(int(line[f"supporting_gapless_{flank}"]))
            by_class.append(counts["gapless"])
        if by_class != expected:
            stop(
                f"{' '.join(intron)}: {by_class} molecules, that count, and gapless by class, "
                f"and {expected} in the intron table"
            )
    for line in table(now + ".intron_gaps.tsv")[1]:
        if int(line["molecules_with_such_a_row"]) > int(line["rows"]):
            stop(f"{now}.intron_gaps.tsv: more molecules than rows on a line")
    holds(
        f"each of the {len(wanted)} listed introns has the {len(CLASSES)} classes once, on "
        f"{len(wanted) * len(CLASSES)} lines, and they add up to its molecules"
    )


def same_gapless(now: str, other: str, planned: list[int] | None) -> None:
    for prefix in (now, other):
        if not Path(prefix + ".conditions.tsv").exists():
            stop(f"{prefix}.conditions.tsv is not there, and both runs have to be finished")
    here, there = conditions_of(now)[1], conditions_of(other)[1]
    names = gapless_of(now, here, planned)
    if not names or sorted(names) != sorted(gapless_of(other, there, planned)):
        stop(f"{now} and {other} do not have the same gapless conditions")
    more = int(here["as_now"]["molecule_introns"]) - int(there["as_now"]["molecule_introns"])
    for name in names:
        for column in ("counting_rows_left", *LEFT[2:]):
            if here[name][column] != there[name][column]:
                stop(
                    f"{name}: {column} is {here[name][column]} in {now} and "
                    f"{there[name][column]} in {other}"
                )
        lost = int(here[name]["molecule_introns_lost"]) - int(there[name]["molecule_introns_lost"])
        if lost != more:
            stop(f"{name}: {lost} more molecules lost than in {other}, and {more} more count now")
    holds(
        f"each of the {len(names)} gapless conditions leaves in {now} what it leaves in "
        f"{other}, and loses {more} more molecules, as many as count now more"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--now", required=True)
    parser.add_argument("--before")
    parser.add_argument("--gapless-as")
    parser.add_argument("--gapless", type=int, nargs="+", metavar="K")
    parser.add_argument("--listed")
    parser.add_argument("--gene-prefix", default="Dmel_")
    options = parser.parse_args()
    if options.gapless_as:
        same_gapless(options.now, options.gapless_as, options.gapless)
        return 0
    if options.before:
        against(options.now, options.before)
    of_itself(options.now, options.gapless, options.listed, options.gene_prefix)
    return 0


if __name__ == "__main__":
    sys.exit(main())
