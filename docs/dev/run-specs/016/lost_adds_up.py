#!/usr/bin/env python3
"""Check the tables of ``aligned_at_junction.py compare --lost`` against the other
tables of the same run, and those against the run before.

    python lost_adds_up.py --now long/aligned \\
        --before docs/dev/run-reports/015/long/aligned \\
        --lost gapless_1:gapless_3 gapless_1:gapless_5

``--now`` and ``--before`` are what was given as ``--out`` to the two runs. It prints
one line for each thing that holds, and stops with a message at the first that does
not. **It counts nothing again from records or rows.** It reads tables only.

Against the run before (left out without ``--before``):

1. each of its tables of conditions, kinds, genes, introns, junctions, the breakdown,
   the gaps, and the two tables of the listed introns is the new one, byte for byte.
   The new run differs from it in ``--lost`` alone, which changes none of them.

Of the new tables themselves:

2. the pairs of rules of ``.lost.tsv`` are those of the summary, and those of
   ``--lost`` when that is given.
3. for each pair, **no intron of ``.introns.tsv`` has more molecules under the second
   rule than under the first,** called or not, and the introns of ``.lost.tsv`` are
   the introns that are called under the rule to start from, each once. The counts
   cannot show that the molecules under the second rule are among those under the
   first. The step that made the tables checks that.
4. on every line: the support under both rules and whether the junction is
   informative are those of ``.introns.tsv``, the molecules lost are the first less
   the second, the intron is called under the second rule when that support reaches
   the minimum of the run, and the molecules with the top break alone, with it and
   others, and without it add up to the molecules lost. ``with_top`` is the first two
   together, and the share and its class follow from the counts. A line without a
   lost molecule has no break and no share.
5. for each line with lost molecules, ``.lost_breaks.tsv`` has as many breaks as the
   line says, each once. The break with the most molecules is the top one of the
   line, with the molecules that have it alone and with others, and as many breaks
   have that number as ``tied`` says. No break has more molecules than are lost, more
   with it alone than with it, or more molecules than rows. **The molecules with more
   than one break are those lost less those with one break alone, M.** No break is
   on more than M of them, and the breaks are on them at least 2 M times in all.
6. every break is on a side that the run knows, is ended by an insertion, a deletion,
   or a skip, and has a run under the K of its rule. **A run on a side is not shorter
   than the rule to start from allows:** its flank for a ``gapless_K``, and 1 for a
   rule that asks for a read base at each of the two bases at the junction. Bases
   inserted at the junction have a run of 0, and are not there when the rule to start
   from leaves out rows with such bases. A run that ends at clipped bases or at the
   end of an alignment would mean that the tables are not what they are taken to be.

It then prints lines that begin with ``counted:``, for each pair: the introns, those
that lose the call, and the molecules lost at each of the two, and then, for the
introns that lose the call and for those that keep it, how many have the top break on
90% or more of the lost molecules, on 50% to under 90%, and on fewer, how many of each
are ties, and how many lose no molecule and have no share.

Last, for each pair, lines that begin with ``example:``: up to ten introns that lose
the call, the five with the most molecules lost and then, of the others, up to five
with the lowest share by the counts. Where two are equal, the first by gene, contig,
first base, and last base is taken.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

SAME = ("conditions", "kinds", "genes", "introns", "junctions", "breakdown", "gaps")
SAME += ("intron_breakdown", "intron_gaps")
WHERE = ("gene_id", "contig", "intron_start", "intron_end")
SIDES = ("junction", "left", "right")
TOP = ("top_side", "top_ends_with", "top_length", "top_run")
SHARE_CLASSES = ("90_or_more", "50_to_90", "under_50", "no_loss")


def share_class(with_top: int, gone: int) -> str:
    if not gone:
        return SHARE_CLASSES[3]
    if 10 * with_top >= 9 * gone:
        return SHARE_CLASSES[0]
    return SHARE_CLASSES[1] if 2 * with_top >= gone else SHARE_CLASSES[2]


def least_run(rule: str) -> int:
    """The shortest run on a side that a row passing this rule can have."""
    least = 0
    for part in rule.split("_and_"):
        kind, _, number = part.rpartition("_")
        if kind == "gapless" and number.isdigit():
            least = max(least, int(number))
        elif part in ("boundary_aligned", "junction_held"):
            least = max(least, 1)
    return least


def no_insertion_at_the_junction(rule: str) -> bool:
    """Whether a row with read bases inserted at the junction fails this rule."""
    return any(
        part == "junction_held" or part.startswith("gapless_") for part in rule.split("_and_")
    )


def table(path: str) -> tuple[list[str], list[dict[str, str]]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        return list(reader.fieldnames or ()), list(reader)


def stop(message: str) -> None:
    raise SystemExit(f"does not hold: {message}")


def holds(message: str) -> None:
    print(f"holds: {message}")


def against(now: str, before: str) -> None:
    for name in SAME:
        old, new = Path(f"{before}.{name}.tsv"), Path(f"{now}.{name}.tsv")
        if not old.exists():
            stop(f"{old} is not there")
        if not new.exists() or old.read_bytes() != new.read_bytes():
            stop(f"{new} is not {old}")
    holds(f"the {len(SAME)} tables of {before} are those of {now}, byte for byte")


def place(line: dict[str, str]) -> tuple:
    """Where an intron is, to put introns that are equal in a count in one order."""
    return (line["gene_id"], line["contig"], int(line["intron_start"]), int(line["intron_end"]))


def column(rule: str, what: str) -> str:
    return what if rule == "as_now" else f"{what}_{rule}"


def of_itself(now: str, planned: list[str] | None) -> None:
    summary = json.loads(Path(now + ".summary.json").read_text())
    pairs = summary.get("lost")
    if not pairs:
        stop(f"{now}.summary.json has no pairs of rules for --lost")
    if planned is not None and pairs != planned:
        stop(f"{now} was made with --lost {' '.join(pairs)}, and not {' '.join(planned)}")
    minimum = summary["min_support"]
    names, introns = table(now + ".introns.tsv")
    by_intron = {tuple(line[name] for name in WHERE): line for line in introns}
    _names, lines = table(now + ".lost.tsv")
    of_pair: dict[str, list[dict[str, str]]] = {pair: [] for pair in pairs}
    for line in lines:
        pair = f"{line['from']}:{line['to']}"
        if pair not in of_pair:
            stop(f"{now}.lost.tsv has the rules {pair}, which the summary does not")
        of_pair[pair].append(line)
    holds(f"the table of lost molecules has the {len(pairs)} pairs of rules of the run")
    for pair, of_rules in of_pair.items():
        start, end = pair.split(":")
        for rule in (start, end):
            if column(rule, "supporting") not in names:
                stop(f"{now}.introns.tsv has no column of {rule}")
        for intron, line in by_intron.items():
            more = int(line[column(end, "supporting")]) - int(line[column(start, "supporting")])
            if more > 0:
                stop(
                    f"{' '.join(intron)}: {more} more molecules under {end} than under "
                    f"{start}, which is then not the stricter rule"
                )
        wanted = {
            intron for intron, line in by_intron.items() if line[column(start, "called")] == "yes"
        }
        found = Counter(tuple(line[name] for name in WHERE) for line in of_rules)
        if set(found) != wanted or len(of_rules) != len(wanted):
            stop(
                f"{pair}: {len(of_rules)} lines of {len(found)} introns, and {len(wanted)} "
                f"introns are called under {start}"
            )
    holds(
        "for each pair, no intron has more molecules under the second rule, and the lines "
        "are the introns called under the first, each once"
    )
    flank_of = {pair: int(pair.split("_")[-1]) for pair in pairs}
    with_lost = {}
    for number, line in enumerate(lines, start=2):
        at = f"line {number} of {now}.lost.tsv"
        intron = tuple(line[name] for name in WHERE)
        other = by_intron[intron]
        first, second = int(line["supporting_from"]), int(line["supporting_to"])
        expected = (
            other[column(line["from"], "supporting")],
            other[column(line["to"], "supporting")],
        )
        if (str(first), str(second)) != expected:
            stop(f"{at}: the support is {first} and {second}, and {expected} in the intron table")
        gone = int(line["lost"])
        if gone != first - second or gone < 0:
            stop(f"{at}: {gone} molecules lost of {first} and {second}")
        if line["junction_informative"] != other["junction_informative"]:
            stop(f"{at}: junction_informative is not that of the intron table")
        informative = other["junction_informative"] != "no"
        calls = ("yes" if first >= minimum and informative else "no",)
        calls += ("yes" if second >= minimum and informative else "no",)
        if (line["called_from"], line["called_to"]) != calls or calls[0] != "yes":
            stop(
                f"{at}: called {line['called_from']} and {line['called_to']}, with {first} "
                f"and {second} molecules"
            )
        if line["called_to"] != other[column(line["to"], "called")]:
            stop(f"{at}: called_to is not that of the intron table")
        parts = [int(line[name]) for name in ("only_top", "top_and_others", "without_top")]
        if sum(parts) != gone or min(parts) < 0:
            stop(f"{at}: {parts} molecules by the top break, and {gone} lost")
        with_top = parts[0] + parts[1]
        share = f"{with_top / gone:.4f}" if gone else "."
        expected = (str(with_top), share, share_class(with_top, gone))
        if (line["with_top"], line["share_with_top"], line["share_class"]) != expected:
            stop(f"{at}: the share with the top break is not {' '.join(expected)}")
        breaks, tied = int(line["breaks"]), int(line["tied"])
        if gone == 0:
            if (breaks, tied) != (0, 0) or {line[name] for name in TOP} != {"."}:
                stop(f"{at}: no molecule is lost, and a break is named")
            continue
        if breaks < 1 or not 1 <= tied <= breaks or parts[0] + parts[1] < 1:
            stop(f"{at}: {gone} molecules lost, {breaks} breaks, {tied} tied")
        with_lost[(line["from"], line["to"], *intron)] = line
    holds(f"on each of the {len(lines)} lines the support, the loss, and the calls add up")
    _names, break_lines = table(now + ".lost_breaks.tsv")
    of_line: dict[tuple, list[dict[str, str]]] = {}
    for number, line in enumerate(break_lines, start=2):
        at = f"line {number} of {now}.lost_breaks.tsv"
        key = (line["from"], line["to"], *(line[name] for name in WHERE))
        if key not in with_lost:
            stop(f"{at}: a break where no molecule is lost")
        of_line.setdefault(key, []).append(line)
        flank = flank_of[f"{line['from']}:{line['to']}"]
        run, length = int(line["run"]), int(line["length"])
        if line["side"] not in SIDES or line["ends_with"] not in ("I", "D", "N"):
            stop(f"{at}: a break on the side {line['side']} ended by {line['ends_with']}")
        if length < 1 or not 0 <= run < flank:
            stop(f"{at}: a length of {length} and a run of {run}, for a flank of {flank}")
        if line["side"] == "junction":
            if (line["ends_with"], run) != ("I", 0) or no_insertion_at_the_junction(line["from"]):
                stop(f"{at}: bases inserted at the junction where there can be none")
        elif run < least_run(line["from"]):
            stop(f"{at}: a run of {run} on a side, of rows that pass {line['from']}")
        molecules, alone = int(line["molecules"]), int(line["molecules_with_only_it"])
        if not 0 <= alone <= molecules <= int(line["rows"]) or molecules < 1:
            stop(f"{at}: {alone} molecules with it alone, {molecules} with it, {line['rows']} rows")
    for key, line in with_lost.items():
        said = " ".join(key)
        of_intron = of_line.get(key, [])
        named = [
            tuple(item[name] for name in ("side", "ends_with", "length", "run"))
            for item in of_intron
        ]
        if len(of_intron) != int(line["breaks"]) or len(set(named)) != len(named):
            stop(f"{said}: {len(of_intron)} lines of breaks, and the line says {line['breaks']}")
        gone = int(line["lost"])
        counts = [int(item["molecules"]) for item in of_intron]
        most = max(counts)
        top = tuple(line[name] for name in TOP)
        (of_top,) = [item for item, name in zip(of_intron, named, strict=True) if name == top] or [
            None
        ]
        if of_top is None or int(of_top["molecules"]) != most:
            stop(f"{said}: the top break is not the one with the most molecules")
        if counts.count(most) != int(line["tied"]):
            stop(
                f"{said}: {counts.count(most)} breaks have {most} molecules, and tied is "
                f"{line['tied']}"
            )
        if most != int(line["only_top"]) + int(line["top_and_others"]):
            stop(f"{said}: {most} molecules have the top break, and the line says otherwise")
        if of_top["molecules_with_only_it"] != line["only_top"]:
            stop(f"{said}: the molecules with the top break alone differ in the two tables")
        alone = sum(int(item["molecules_with_only_it"]) for item in of_intron)
        several = gone - alone  # the lost molecules with more than one break
        beside = [
            int(item["molecules"]) - int(item["molecules_with_only_it"]) for item in of_intron
        ]
        if several < 0 or max(beside) > several or sum(beside) < 2 * several:
            stop(
                f"{said}: {several} lost molecules have more than one break, and the breaks "
                f"are beside another on {beside} of them"
            )
        if most > gone or alone > gone or sum(counts) < gone:
            stop(
                f"{said}: {gone} molecules lost, {sum(counts)} on the lines of breaks, "
                f"{alone} with one break alone"
            )
    holds(
        f"the {len(break_lines)} lines of breaks are those of the {len(with_lost)} lines with "
        "lost molecules, and no run ends at a clip"
    )
    for pair, of_rules in of_pair.items():
        by_call = {"no": [], "yes": []}
        for line in of_rules:
            by_call[line["called_to"]].append(line)
        gone = {name: sum(int(line["lost"]) for line in found) for name, found in by_call.items()}
        print(
            f"counted: {pair}: {len(of_rules)} introns, {len(by_call['no'])} lose the call, "
            f"{gone['no'] + gone['yes']} molecules lost, {gone['no']} at introns that lose "
            f"the call and {gone['yes']} at introns that keep it"
        )
        for name, said in (("no", "lose"), ("yes", "keep")):
            classes = Counter(line["share_class"] for line in by_call[name])
            ties = Counter(line["share_class"] for line in by_call[name] if int(line["tied"]) > 1)
            shares = ", ".join(
                f"{classes[key]} {key}" + (f" ({ties[key]} tied)" if ties[key] else "")
                for key in SHARE_CLASSES
            )
            print(
                f"counted: {pair}, the {len(by_call[name])} introns that {said} the call: {shares}"
            )
    for pair, of_rules in of_pair.items():
        gone = [line for line in of_rules if line["called_to"] == "no"]
        most = sorted(gone, key=lambda line: (-int(line["lost"]), place(line)))[:5]
        others = [line for line in gone if line not in most]
        lowest = sorted(
            others,
            key=lambda line: (Fraction(int(line["with_top"]), int(line["lost"])), place(line)),
        )[:5]
        for said, lines_of in (("most molecules lost", most), ("lowest share", lowest)):
            for line in lines_of:
                top = " ".join(line[name] for name in TOP)
                print(
                    f"example: {pair}, {said}: {' '.join(line[name] for name in WHERE)}: "
                    f"{line['lost']} of {line['supporting_from']} lost, {line['with_top']} "
                    f"with the top break ({line['share_with_top']}), which is {top}, "
                    f"tied {line['tied']}"
                )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--now", required=True)
    parser.add_argument("--before")
    parser.add_argument("--lost", nargs="+", metavar="RULE:GAPLESS_K")
    options = parser.parse_args()
    if options.before:
        against(options.now, options.before)
    of_itself(options.now, options.lost)
    return 0


if __name__ == "__main__":
    sys.exit(main())
