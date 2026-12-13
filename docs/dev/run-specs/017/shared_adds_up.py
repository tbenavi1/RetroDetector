#!/usr/bin/env python3
"""Check the tables of ``shared_loss.py`` against each other and against the tables of
the runs before.

    python shared_adds_up.py --now long/shared \\
        --before docs/dev/run-reports/015/long/aligned \\
        --lost docs/dev/run-reports/016/long/aligned.lost.tsv \\
        --pairs as_now:gapless_5 gapless_1:gapless_5

``--now`` is what was given as ``--out`` to ``shared_loss.py``, ``--before`` what was
given to ``aligned_at_junction.py compare`` in the run that wrote the support of every
intron under every rule, and ``--lost`` the table of ``compare --lost``. It prints one
line for each thing that holds, and stops with a message at the first that does not.
**It counts nothing again from records or rows.** It reads tables only, so it cannot
show that a set is the right set. It shows that every number that follows from another
number does.

For each pair of rules:

1. the lines of ``.shared_introns.tsv`` are the introns that the first rule calls in
   the tables before, each once and in their order, with the support under both rules.
   The molecules lost are the first less the second, and for a pair of rules that
   ``--lost`` has, the number of that table.
2. on every line the molecules lost here alone and at another intron add up to those
   lost, and no count is above the one that contains it.
3. ``.shared_pairs.tsv``: both introns have a line, the sizes are those of the lines,
   what is in either is the two sizes less what is in both, and the two sets are the
   same exactly when what is in both is the size of each. An intron overlaps as many
   others as it has lines here.
4. the introns with the same set, and the components, are those that the pairs give.
   ``.shared_components.tsv`` has for each component what the lines of its introns and
   of its pairs add up to. Its union is no smaller than its largest set or than the
   sum less the overlaps, and no larger than the sum. What is in all of its sets is 0
   when two of them share nothing, no more than the smallest overlap, and no less than
   the union leaves room for. Of two sets it is what the pair has in both, the union
   of three follows from their overlaps, and when all sets are the same set, the union
   and what is in all are its size.
5. ``.shared_molecules.tsv`` adds up to the molecules lost, and with the number of
   introns of each line, to the sizes of the loss sets. The molecules lost are the
   unions of the components and the loss sets of the introns that overlap no other.
6. ``.shared_genes.tsv``: the genes are those with an intron that the first rule
   calls, with the calls of the tables before. A gene loses its last call when the
   second rule calls none of its introns. The genes that share a lost molecule with
   it are the genes of the introns that its introns overlap.
7. every count of ``.shared.tsv`` is what the other tables give.

With ``--groups``, a group is checked against the lines of its introns and pairs in
the same way, and a group whose introns are all in another has its whole union in the
union of the other. What two groups have in both unions is no more than the loss sets
of the introns that are in both groups and the overlaps of their other introns leave
room for, so two groups with no intron in common and no overlap have nothing.

No count of any table is under zero.

With ``--draw``, the draw as it was taken is checked against the table that it was made
from, line for line. Every pair of ``.draw_pairs.tsv`` is two lines of the draw, once,
with the sizes of their loss sets and no more in both than the smaller. **The rule of
the draw is then applied here again with those pairs,** and every line must come out as
the table has it: what became of it, its place in the order of taking, what it was
passed over for, and how many lines share a molecule with it. No two lines taken have
one gene, one interval, or one summary. Between two lines of one pair of rules, what is
shared is what ``.shared_pairs.tsv`` has, and nothing where that table has no line.
**Two things are beyond the tables:** what two lines of two pairs of rules share, and
how many molecules a line shares with several lines between them, each counted once,
which the pairs bound and do not always give. ``shared_loss.py`` asks both of the sets
before it lets them go.

It then prints lines that begin with ``counted:``. The last of them set the genes
that lose their last call from two rules to the same rule side by side, by the names
of the genes: how many lose it from both, and how many from one or the other.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from itertools import combinations

INTRON = ("gene_id", "contig", "intron_start", "intron_end")
FIRST = tuple(f"first_{name}" for name in INTRON)
SECOND = tuple(f"second_{name}" for name in INTRON)
AS_NOW = "as_now"
NEGATIVE = re.compile(r"-[0-9.]+")
# the counts of .shared.tsv that the lines of .shared_molecules.tsv add up to
BY_MOLECULE = ("molecules_lost", "molecule_introns_lost")
BY_MOLECULE += ("molecule_introns_lost_where_the_call_is_lost",)
BY_MOLECULE += ("molecule_introns_lost_where_the_call_is_kept",)
BY_MOLECULE += ("molecules_lost_where_a_call_is_lost", "molecules_lost_where_a_call_is_kept")
BY_MOLECULE += ("molecules_lost_at_both", "molecules_lost_at_one_intron")
BY_MOLECULE += ("molecules_lost_at_more_introns", "molecules_lost_in_more_genes")
BY_MOLECULE += ("molecules_lost_that_count_elsewhere",)
DRAW_OWN = ("status", "stratum", "rank", "long_lost_line", "sha256")
AFTER = ("taken", "taken_with_shared_molecules", "passed_over", "not_reached")
COUNTED = ("introns_called_from", "introns_losing_the_call", "molecule_introns_lost")
COUNTED += ("molecules_lost", "molecules_lost_at_more_introns", "molecules_lost_in_more_genes")
COUNTED += ("overlapping_pairs", "same_sets", "introns_in_same_sets", "components")
COUNTED += ("introns_in_components", "genes_called_from", "genes_losing_the_last_call")
COUNTED += ("losing_genes_sharing_with_a_losing_gene", "losing_genes_sharing_with_a_gene")
COUNTED += ("losing_genes_with_a_lost_molecule_kept_in_the_gene",)
COUNTED += ("losing_genes_with_support_left",)


def read(path: str) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def need(holds: bool, message: str) -> None:
    if not holds:
        raise SystemExit(f"does not hold: {message}")


def order(intron: tuple) -> tuple:
    return (intron[0], intron[1], int(intron[2]), int(intron[3]))


def number(line: dict[str, str], name: str) -> int:
    return int(line[name])


def label(line: dict[str, str], name: str) -> int | None:
    return None if line[name] == "." else int(line[name])


def numbered(found: dict[tuple, object], introns: list[tuple]) -> dict[tuple, int]:
    """Number the classes of ``found`` from 1 in the order of their first intron."""
    numbers: dict[object, int] = {}
    return {i: numbers.setdefault(found[i], len(numbers) + 1) for i in introns if i in found}


def of_sets(members: list[tuple], lines: dict, both: dict, least_of_all: bool) -> dict:
    """What the lines of some introns and of their pairs give for them together."""
    overlaps = [both.get(pair, 0) for pair in combinations(members, 2)]
    some = [size for size in overlaps if size]
    sets = Counter(
        lines[i]["same_set"] if lines[i]["same_set"] != "." else ("alone", i)
        for i in members
        if number(lines[i], "lost")
    )
    least = (min(overlaps) if least_of_all else min(some, default=0)) if overlaps else 0
    return {
        "introns": len(members),
        "intervals": len({i[1:] for i in members}),
        "genes": len({i[0] for i in members}),
        "lose_the_call": sum(lines[i]["called_to"] == "no" for i in members),
        "keep_the_call": sum(lines[i]["called_to"] == "yes" for i in members),
        "lost_sum": sum(number(lines[i], "lost") for i in members),
        "distinct_sets": len(sets) + any(not number(lines[i], "lost") for i in members),
        "largest_same_set": max(sets.values(), default=0),
        "pairs": len(overlaps),
        "pairs_overlapping": len(some),
        "smallest_overlap": least,
        "largest_overlap": max(overlaps, default=0),
    }


def check_sets(line: dict, members: list[tuple], lines: dict, both: dict, whole: bool, name: str):
    wanted = of_sets(members, lines, both, whole)
    for column, value in wanted.items():
        need(number(line, column) == value, f"{name}: {column} is {line[column]}, not {value}")
    sizes = [number(lines[i], "lost") for i in members]
    union, in_all = number(line, "lost_union"), number(line, "lost_in_all")
    overlaps = [both.get(pair, 0) for pair in combinations(members, 2)]
    need(max(sizes, default=0) <= union <= sum(sizes), f"{name}: the union")
    need(union >= sum(sizes) - sum(overlaps), f"{name}: the union is under the sum less overlaps")
    need(0 <= in_all <= min(sizes, default=0), f"{name}: more in all sets than in the smallest")
    if overlaps:
        need(in_all <= min(overlaps), f"{name}: more in all sets than in two of them")
    # a molecule that is not in all of the sets is in all but one at most
    least = sum(sizes) - (len(members) - 1) * union
    need(not members or in_all >= least, f"{name}: fewer in all sets than the union leaves")
    if len(members) == 2:
        need(union == sum(sizes) - overlaps[0], f"{name}: the union of two")
        need(in_all == overlaps[0], f"{name}: what is in both of two sets")
    if len(members) == 3:
        three = sum(sizes) - sum(overlaps) + in_all
        need(
            union == three,
            f"{name}: the union of three is {union}, and their overlaps give {three}",
        )
    if members and wanted["distinct_sets"] == 1:
        need(
            union == in_all == sizes[0],
            f"{name}: one set, and a union or an overlap of another size",
        )


def check_pair(options, start: str, end: str, tables: dict, before: dict) -> dict[str, int]:
    said = f"{start} to {end}"
    minimum = options.min_support

    def of_pair(name: str) -> list[dict[str, str]]:
        return [line for line in tables[name] if (line["from"], line["to"]) == (start, end)]

    def support(row: dict[str, str], rule: str) -> int:
        return int(row["supporting" if rule == AS_NOW else f"supporting_{rule}"])

    # 1. the introns
    called = [
        intron
        for intron, row in before["introns"].items()
        if row["junction_informative"] != "no" and support(row, start) >= minimum
    ]
    found = of_pair("shared_introns")
    lines = {tuple(line[name] for name in INTRON): line for line in found}
    need(len(lines) == len(found), f"{said}: an intron has two lines")
    need(list(lines) == sorted(called, key=order), f"{said}: the introns called under {start}")
    lost_before = {
        tuple(line[name] for name in INTRON): number(line, "lost")
        for line in options.lost_lines
        if (line["from"], line["to"]) == (start, end)
    }
    need(not lost_before or set(lost_before) == set(lines), f"{said}: the introns of --lost")
    for intron, line in lines.items():
        row, where = before["introns"][intron], f"{said}, {' '.join(intron)}"
        lost = number(line, "lost")
        need(number(line, "supporting_from") == support(row, start), f"{where}: supporting_from")
        need(number(line, "supporting_to") == support(row, end), f"{where}: supporting_to")
        need(lost == support(row, start) - support(row, end), f"{where}: lost")
        need(lost_before.get(intron, lost) == lost, f"{where}: lost is not that of --lost")
        called_to = "yes" if support(row, end) >= minimum else "no"
        need(line["called_to"] == called_to, f"{where}: called_to")
        # 2. the line
        alone, another = number(line, "lost_here_alone"), number(line, "lost_at_another_intron")
        need(alone + another == lost, f"{where}: alone and at another intron")
        need(number(line, "lost_at_another_gene") <= another, f"{where}: at another gene")
        kept = number(line, "kept_elsewhere")
        need(number(line, "kept_in_the_gene") <= kept <= lost, f"{where}: kept elsewhere")
    print(f"holds: {said}: {len(lines)} introns called under {start}, with their support")
    if lost_before:
        print(f"holds: {said}: the molecules lost at each are those of --lost")

    # 3. the pairs
    both: dict[tuple, int] = {}
    partners: dict[tuple, list[tuple]] = defaultdict(list)
    for line in of_pair("shared_pairs"):
        one, two = tuple(line[name] for name in FIRST), tuple(line[name] for name in SECOND)
        where = f"{said}, {' '.join(one)} and {' '.join(two)}"
        need(one in lines and two in lines and order(one) < order(two), f"{where}: the introns")
        need((one, two) not in both, f"{where}: two lines")
        sizes = (number(lines[one], "lost"), number(lines[two], "lost"))
        need((number(line, "lost_first"), number(line, "lost_second")) == sizes, f"{where}: sizes")
        shared = both[(one, two)] = number(line, "in_both")
        need(1 <= shared <= min(sizes), f"{where}: in both")
        need(number(line, "in_either") == sum(sizes) - shared, f"{where}: in either")
        need((line["same_set"] == "yes") == (shared == sizes[0] == sizes[1]), f"{where}: same set")
        need((line["same_gene"] == "yes") == (one[0] == two[0]), f"{where}: same gene")
        need((line["same_interval"] == "yes") == (one[1:] == two[1:]), f"{where}: same interval")
        calls = (lines[one]["called_to"], lines[two]["called_to"])
        need((line["called_to_first"], line["called_to_second"]) == calls, f"{where}: the calls")
        partners[one].append(two)
        partners[two].append(one)
    for intron, line in lines.items():
        where = f"{said}, {' '.join(intron)}"
        shared = [both.get((intron, o), both.get((o, intron), 0)) for o in partners[intron]]
        need(number(line, "overlapping_introns") == len(shared), f"{where}: overlapping introns")
        another = number(line, "lost_at_another_intron")
        need(max(shared, default=0) <= another <= sum(shared), f"{where}: lost at another intron")
        elsewhere = sum(
            s for s, o in zip(shared, partners[intron], strict=True) if o[0] != intron[0]
        )
        need(number(line, "lost_at_another_gene") <= elsewhere, f"{where}: lost at another gene")
    print(f"holds: {said}: {len(both)} pairs of introns that share a lost molecule")

    # 4. the same sets and the components
    same: dict[tuple, tuple] = {}
    for intron in lines:
        twins = [
            o
            for o in partners[intron]
            if number(lines[o], "lost")
            == both.get((intron, o), both.get((o, intron)))
            == number(lines[intron], "lost")
        ]
        if twins:
            same[intron] = min([intron, *twins], key=order)
    labels = numbered(same, list(lines))
    sizes = Counter(labels.values())
    for intron, line in lines.items():
        where = f"{said}, {' '.join(intron)}"
        need(label(line, "same_set") == labels.get(intron), f"{where}: same_set")
        size = sizes[labels[intron]] if intron in labels else None
        need(label(line, "same_set_introns") == size, f"{where}: same_set_introns")
    reach: dict[tuple, tuple] = {}
    for intron in lines:
        if intron in reach or not partners[intron]:
            continue
        reach[intron], waiting = intron, [intron]
        while waiting:
            for other in partners[waiting.pop()]:
                if other not in reach:
                    reach[other] = intron
                    waiting.append(other)
    components = numbered(reach, list(lines))
    for intron, line in lines.items():
        need(label(line, "component") == components.get(intron), f"{said}: a component")
    members: dict[int, list[tuple]] = defaultdict(list)
    for intron, component in components.items():
        members[component].append(intron)
    found = of_pair("shared_components")
    need([number(line, "component") for line in found] == sorted(members), f"{said}: components")
    for line in found:
        component = number(line, "component")
        check_sets(line, members[component], lines, both, False, f"{said}, component {component}")
    print(f"holds: {said}: {len(sizes)} same sets and {len(members)} components, by the pairs")

    # 5. the molecules
    kinds = of_pair("shared_molecules")
    keys = [tuple(line[name] for name in list(line)[2:-1]) for line in kinds]
    need(len(set(keys)) == len(keys), f"{said}: a kind of molecule has two lines")
    by = Counter(dict.fromkeys(BY_MOLECULE, 0))
    for line in kinds:
        lose, keep = (
            number(line, "introns_losing_the_call"),
            number(line, "introns_keeping_the_call"),
        )
        many, genes, kept = (
            number(line, "molecules"),
            number(line, "genes"),
            number(line, "kept_at_introns"),
        )
        need(many > 0 and lose + keep > 0 and 1 <= genes <= lose + keep, f"{said}: a kind")
        need(number(line, "kept_in_a_gene_of_its_loss") <= kept, f"{said}: kept in a gene")
        by["molecules_lost"] += many
        by["molecule_introns_lost"] += many * (lose + keep)
        by["molecule_introns_lost_where_the_call_is_lost"] += many * lose
        by["molecule_introns_lost_where_the_call_is_kept"] += many * keep
        by["molecules_lost_where_a_call_is_lost"] += many * (lose > 0)
        by["molecules_lost_where_a_call_is_kept"] += many * (keep > 0)
        by["molecules_lost_at_both"] += many * (lose > 0 and keep > 0)
        by["molecules_lost_at_one_intron"] += many * (lose + keep == 1)
        by["molecules_lost_at_more_introns"] += many * (lose + keep > 1)
        by["molecules_lost_in_more_genes"] += many * (genes > 1)
        by["molecules_lost_that_count_elsewhere"] += many * (kept > 0)
    losing = [i for i, line in lines.items() if line["called_to"] == "no"]
    keeping = [i for i, line in lines.items() if line["called_to"] == "yes"]
    for name, introns in (
        ("molecule_introns_lost", list(lines)),
        ("molecule_introns_lost_where_the_call_is_lost", losing),
        ("molecule_introns_lost_where_the_call_is_kept", keeping),
    ):
        total = sum(number(lines[i], "lost") for i in introns)
        need(by[name] == total, f"{said}: {name} is {by[name]} by molecule and {total} by intron")
    alone = sum(number(line, "lost_here_alone") for line in lines.values())
    need(by["molecules_lost_at_one_intron"] == alone, f"{said}: the molecules lost at one intron")
    # a molecule is lost in one component, or at one intron that overlaps no other
    joined = sum(number(line, "lost_union") for line in of_pair("shared_components"))
    apart = sum(number(line, "lost") for intron, line in lines.items() if intron not in components)
    need(
        by["molecules_lost"] == joined + apart,
        f"{said}: {by['molecules_lost']} molecules lost, and the components with the introns "
        f"that overlap no other have {joined + apart}",
    )
    print(f"holds: {said}: {by['molecules_lost']} molecules lost, which add up to the loss sets")

    # 6. the genes
    genes = {line["gene_id"]: line for line in of_pair("shared_genes")}
    of_gene: dict[str, list[tuple]] = defaultdict(list)
    for intron in lines:
        of_gene[intron[0]].append(intron)
    need(list(genes) == sorted(of_gene), f"{said}: the genes called under {start}")
    left: dict[str, int] = defaultdict(int)
    for intron, row in before["introns"].items():
        if row["junction_informative"] != "no":
            left[intron[0]] = max(left[intron[0]], support(row, end))
    loses = {gene: line["loses_the_last_call"] == "yes" for gene, line in genes.items()}
    for gene, line in genes.items():
        row, where = before["genes"][gene], f"{said}, {gene}"
        calls = [
            int(row["called" if rule == AS_NOW else f"called_{rule}"]) for rule in (start, end)
        ]
        need(number(line, "introns") == int(row["introns"]), f"{where}: introns")
        need([number(line, "called_from"), number(line, "called_to")] == calls, f"{where}: calls")
        need(calls[0] == len(of_gene[gene]), f"{where}: the introns called under {start}")
        kept = sum(lines[i]["called_to"] == "yes" for i in of_gene[gene])
        need(calls[1] == kept, f"{where}: the introns called under {end}")
        need(loses[gene] == (calls[1] == 0), f"{where}: loses the last call")
    for gene, line in genes.items():
        where = f"{said}, {gene}"
        sizes_here = [number(lines[i], "lost") for i in of_gene[gene]]
        union = number(line, "lost_union")
        need(number(line, "lost_sum") == sum(sizes_here), f"{where}: lost_sum")
        need(max(sizes_here) <= union <= sum(sizes_here), f"{where}: lost_union")
        need(number(line, "kept_in_the_gene") <= union, f"{where}: kept in the gene")
        need(number(line, "most_supporting_to") == left[gene], f"{where}: most_supporting_to")
        need(not loses[gene] or left[gene] < minimum, f"{where}: support left")
        others = {o[0] for i in of_gene[gene] for o in partners[i]} - {gene}
        need(number(line, "genes_sharing") == len(others), f"{where}: genes_sharing")
        losing_others = sum(loses[other] for other in others)
        need(number(line, "losing_genes_sharing") == losing_others, f"{where}: losing genes")
        with_gene = number(line, "shared_with_a_gene")
        need(number(line, "shared_with_a_losing_gene") <= with_gene <= union, f"{where}: shared")
        need((with_gene > 0) == bool(others), f"{where}: shared with a gene")
        with_losing = number(line, "shared_with_a_losing_gene") > 0
        need(with_losing == bool(losing_others), f"{where}: shared with a losing gene")
    lost_genes = [line for gene, line in genes.items() if loses[gene]]
    print(f"holds: {said}: {len(genes)} genes called, {len(lost_genes)} lose their last call")

    # 7. the totals
    wanted = dict(by) | {
        "introns_called_from": len(lines),
        "introns_losing_the_call": len(losing),
        "introns_keeping_the_call": len(keeping),
        "introns_with_a_lost_molecule": sum(number(line, "lost") > 0 for line in lines.values()),
        "overlapping_pairs": len(both),
        "pairs_with_the_same_set": sum(
            labels.get(one) is not None and labels.get(one) == labels.get(two) for one, two in both
        ),
        "introns_overlapping_another": sum(bool(partners[i]) for i in lines),
        "same_sets": len(sizes),
        "introns_in_same_sets": len(labels),
        "components": len(members),
        "introns_in_components": len(components),
        "genes_called_from": len(genes),
        "genes_losing_the_last_call": len(lost_genes),
        "losing_genes_sharing_with_a_losing_gene": sum(
            number(line, "losing_genes_sharing") > 0 for line in lost_genes
        ),
        "losing_genes_sharing_with_a_gene": sum(
            number(line, "genes_sharing") > 0 for line in lost_genes
        ),
        "losing_genes_with_a_lost_molecule_kept_in_the_gene": sum(
            number(line, "kept_in_the_gene") > 0 for line in lost_genes
        ),
        "losing_genes_with_support_left": sum(
            number(line, "most_supporting_to") > 0 for line in lost_genes
        ),
    }
    totals = {line["count"]: number(line, "value") for line in of_pair("shared")}
    need(len(totals) == len(of_pair("shared")), f"{said}: a count is there twice")
    need(set(totals) == set(wanted), f"{said}: the counts of .shared.tsv")
    for name, value in wanted.items():
        need(
            totals[name] == value, f"{said}: {name} is {totals[name]}, and the tables give {value}"
        )
    print(f"holds: {said}: the {len(totals)} counts of .shared.tsv")

    # the groups
    if options.groups:
        listed: dict[str, list[tuple]] = defaultdict(list)
        for line in read(options.groups):
            listed[line["group"]].append(tuple(line[name] for name in INTRON))
        found = {line["group"]: line for line in of_pair("shared_groups")}
        need(list(found) == list(listed), f"{said}: the groups")
        for group, line in found.items():
            here = sorted((i for i in listed[group] if i in lines), key=order)
            need(number(line, "listed") == len(listed[group]), f"{said}, {group}: listed")
            missing = len(listed[group]) - len(here)
            need(number(line, "not_called_from") == missing, f"{said}, {group}: not called")
            check_sets(line, here, lines, both, True, f"{said}, group {group}")
        group_pairs = of_pair("shared_group_pairs")
        need(
            [(line["first"], line["second"]) for line in group_pairs]
            == list(combinations(listed, 2)),
            f"{said}: the pairs of groups",
        )
        for line in group_pairs:
            one, two = line["first"], line["second"]
            in_both = set(listed[one]) & set(listed[two])
            unions = (number(found[one], "lost_union"), number(found[two], "lost_union"))
            need(number(line, "introns_in_both") == len(in_both), f"{said}: {one} and {two}")
            said_unions = (number(line, "union_first"), number(line, "union_second"))
            need(said_unions == unions, f"{said}: the unions of {one} and {two}")
            least = max((number(lines[i], "lost") for i in in_both if i in lines), default=0)
            # every two introns, one of each group, once
            twos = {frozenset((a, b)) for a in listed[one] for b in listed[two] if a != b}
            across = [both.get(tuple(sorted(two_, key=order)), 0) for two_ in twos]
            shared = number(line, "in_both_unions")
            need(
                max(least, max(across, default=0)) <= shared <= min(unions), f"{said}: {one}, {two}"
            )
            # a molecule of both unions is lost at an intron of both groups, or at one
            # intron of each, which overlap: with no intron in both and no overlap, none
            most = sum(number(lines[i], "lost") for i in in_both if i in lines) + sum(across)
            need(
                shared <= most,
                f"{said}: {one} and {two} have {shared} in both unions, and the introns "
                f"and their overlaps leave room for {most}",
            )
            # a group whose introns are all in the other has its whole union in it
            for inner, outer, union in ((one, two, unions[0]), (two, one, unions[1])):
                if set(listed[inner]) <= set(listed[outer]):
                    need(shared == union, f"{said}: {inner} is in {outer}, and not its union")
        print(f"holds: {said}: {len(found)} groups, by the lines of their introns and pairs")
    return totals


def check_draw(options, pairs: list[tuple[str, str]], tables: dict) -> None:
    """The draw as it was taken, against the table that it was made from, the pairs of
    its lines that share a molecule, and the rule of the draw applied here again."""
    drawn, made = read(options.draw), read(f"{options.now}.draw.tsv")
    need(len(drawn) == len(made), "the draw: as many lines as the table that it was made from")
    lost = {
        (line["from"], line["to"], *(line[name] for name in INTRON)): line["lost"]
        for line in tables["shared_introns"]
    }
    keys = []
    for before, line in zip(drawn, made, strict=True):
        where = f"the draw, {line['stratum']} {line['rank']}"
        need(all(line[name] == value for name, value in before.items()), f"{where}: the line")
        need((line["from"], line["to"]) in pairs, f"{where}: its pair of rules is not counted")
        keys.append((line["from"], line["to"], *(line[name] for name in INTRON)))
        need(lost.get(keys[-1]) == line["lost"], f"{where}: the molecules lost at the intron")
        need(line["after"] in AFTER, f"{where}: {line['after']}")
    need(len(set(keys)) == len(keys), "the draw: an intron is twice under one pair of rules")
    index_of = {(line["stratum"], line["rank"]): index for index, line in enumerate(made)}
    need(len(index_of) == len(made), "the draw: a rank is twice in a stratum")
    size = [number(line, "lost") for line in made]

    # the pairs of lines that share a molecule
    sharing: dict[tuple[int, int], int] = {}
    both_taken: dict[tuple[int, int], str] = {}
    for line in read(f"{options.now}.draw_pairs.tsv"):
        one = index_of.get((line["first_stratum"], line["first_rank"]))
        two = index_of.get((line["second_stratum"], line["second_rank"]))
        where = "the draw, the pair " + " ".join(list(line.values())[:4])
        need(one is not None and two is not None, f"{where}: no two lines of the draw")
        need(one < two, f"{where}: one line twice, or not in the order of the draw")
        need((one, two) not in sharing, f"{where}: there twice")
        sizes = (number(line, "lost_first"), number(line, "lost_second"))
        need(sizes == (size[one], size[two]), f"{where}: the sizes are not those of the lines")
        sharing[(one, two)] = number(line, "in_both")
        need(1 <= sharing[(one, two)] <= min(sizes), f"{where}: in_both is {line['in_both']}")
        both_taken[(one, two)] = line["both_taken"]

    def shared(one: int, two: int) -> int:
        return sharing.get((min(one, two), max(one, two)), 0)

    # the rule of the draw, applied again with those pairs
    columns = list(drawn[0])
    summary = [
        tuple(line[name] for name in columns if name not in (*DRAW_OWN, *INTRON)) for line in drawn
    ]
    place = [tuple(line[name] for name in INTRON[1:]) for line in drawn]

    def unlike(index: int, others: list[int]) -> list[str]:
        gene = made[index]["gene_id"]
        why = [("gene", any(made[other]["gene_id"] == gene for other in others))]
        why += [("interval", any(place[other] == place[index] for other in others))]
        why += [("summary", any(summary[other] == summary[index] for other in others))]
        return [name for name, flag in why if flag]

    after = ["not_reached"] * len(made)
    partners: dict[int, list[int]] = {}
    passed = ["."] * len(made)
    taken: list[int] = []
    short = {}
    for stratum in dict.fromkeys(line["stratum"] for line in drawn):
        ranked = sorted(
            (index for index, line in enumerate(drawn) if line["stratum"] == stratum),
            key=lambda index: int(drawn[index]["rank"]),
        )
        wanted = sum(drawn[index]["status"] == "initial" for index in ranked)
        start, seen, waiting = len(taken), [], []
        for index in ranked:
            if len(taken) - start == wanted:
                break
            seen.append(index)
            alike = unlike(index, taken)
            with_those = [other for other in taken if shared(index, other)]
            if not alike and not with_those:
                after[index], partners[index] = "taken", []
                taken.append(index)
            elif not alike:
                waiting.append(index)
        for index in waiting:
            if len(taken) - start == wanted:
                break
            if not unlike(index, taken):
                after[index] = "taken_with_shared_molecules"
                partners[index] = [other for other in taken if shared(index, other)]
                taken.append(index)
        for index in seen:
            if index not in taken:
                partners[index] = [other for other in taken if shared(index, other)]
                reasons = unlike(index, taken) + ["shares"] * bool(partners[index])
                after[index], passed[index] = "passed_over", "+".join(reasons)
        short[stratum] = (len(taken) - start, wanted)
    order = {index: turn for turn, index in enumerate(taken, 1)}
    wanted_pairs = set()
    for index, line in enumerate(made):
        where = f"the draw, {line['stratum']} {line['rank']}"
        need(line["after"] == after[index], f"{where}: the rule gives {after[index]}")
        need(line["taken_order"] == str(order.get(index, ".")), f"{where}: taken_order")
        need(line["passed_over_for"] == passed[index], f"{where}: passed over for {passed[index]}")
        if after[index] == "not_reached":
            unseen = (line["shares_with"], line["shared_molecules"]) == (".", ".")
            need(unseen, f"{where}: not reached, and looked at")
            continue
        with_those = partners[index]
        wanted_pairs |= {(min(index, other), max(index, other)) for other in with_those}
        need(number(line, "shares_with") == len(with_those), f"{where}: shares_with")
        # each molecule once, which the pairs bound and do not always give
        sizes = [shared(index, other) for other in with_those]
        low, high = max(sizes, default=0), min(size[index], sum(sizes))
        need(low <= number(line, "shared_molecules") <= high, f"{where}: shared_molecules")
    need(wanted_pairs == set(sharing), "the draw: a pair of lines that the rule did not ask about")
    for (one, two), flag in both_taken.items():
        where = f"the draw, the pair of lines {one + 2} and {two + 2}"
        need(flag == ("yes" if one in order and two in order else "no"), f"{where}: both_taken")
    # with a line of its own pair of rules, what is shared is what .shared_pairs.tsv has,
    # and nothing where that table has no line
    of_introns = {}
    for line in tables["shared_pairs"]:
        ends = [tuple(line[name] for name in names) for names in (FIRST, SECOND)]
        of_introns[(line["from"], line["to"], frozenset(ends))] = number(line, "in_both")
    reach = {}
    for stratum in short:
        reach[stratum] = len([o for o in taken if made[o]["stratum"] == stratum]) + (
            max(reach.values(), default=0)
        )
    for index, line in enumerate(made):
        if after[index] == "not_reached":
            continue
        # the lines that it was set against: those taken before it, or by the end of its stratum
        limit = order[index] - 1 if index in order else reach[line["stratum"]]
        for other in taken[:limit]:
            if other == index or keys[other][:2] != keys[index][:2]:
                continue
            ends = frozenset((keys[index][2:], keys[other][2:]))
            in_table = of_introns.get((*keys[index][:2], ends), 0)
            where = f"the draw, {line['stratum']} {line['rank']} and "
            where += f"{made[other]['stratum']} {made[other]['rank']}"
            here = shared(index, other)
            need(here == in_table, f"{where}: {here} shared, and .shared_pairs.tsv has {in_table}")
    # what the lines taken must not have in common, asked of them directly
    for name, values in (
        ("gene", [line["gene_id"] for line in made]),
        ("interval", place),
        ("summary", summary),
    ):
        of_taken = [values[index] for index in taken]
        need(len(set(of_taken)) == len(of_taken), f"the draw: two lines taken have one {name}")
    for stratum, (here, wanted) in short.items():
        less = "" if here == wanted else f", of {wanted} asked for"
        print(f"counted: the draw: {stratum}: {here} taken{less}")
    with_shared = sum(value == "taken_with_shared_molecules" for value in after)
    print(
        f"holds: the draw: {len(made)} lines as drawn, {len(taken)} taken by its rule, "
        f"{with_shared} of them with molecules shared with a line taken before"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--now", required=True)
    parser.add_argument("--before", required=True)
    parser.add_argument("--lost")
    parser.add_argument("--pairs", nargs="+", required=True)
    parser.add_argument("--groups")
    parser.add_argument("--draw")
    parser.add_argument("--min-support", type=int, default=10)
    options = parser.parse_args()
    options.lost_lines = read(options.lost) if options.lost else []
    names = ["shared", "shared_introns", "shared_pairs", "shared_components"]
    names += ["shared_molecules", "shared_genes"]
    names += ["shared_groups", "shared_group_pairs"] if options.groups else []
    tables = {name: read(f"{options.now}.{name}.tsv") for name in names}
    # a count is a whole number that is not under zero, in every table
    for name in [*names, *(["draw", "draw_pairs"] if options.draw else [])]:
        for line in tables.get(name) or read(f"{options.now}.{name}.tsv"):
            under = [column for column, value in line.items() if NEGATIVE.fullmatch(value or "")]
            need(not under, f".{name}.tsv: {', '.join(under)} under zero")
    before = {
        "introns": {
            tuple(row[name] for name in INTRON): row
            for row in read(f"{options.before}.introns.tsv")
        },
        "genes": {row["gene_id"]: row for row in read(f"{options.before}.genes.tsv")},
    }
    pairs = [tuple(said.split(":")) for said in options.pairs]
    need(len(set(pairs)) == len(pairs), "a pair of rules is given twice")
    for name in names:
        found = list(dict.fromkeys((line["from"], line["to"]) for line in tables[name]))
        need(set(found) <= set(pairs), f".{name}.tsv has a pair of rules that was not asked for")
    need(
        list(dict.fromkeys((line["from"], line["to"]) for line in tables["shared"])) == pairs,
        "the pairs of rules of .shared.tsv are not those of --pairs, in their order",
    )
    counted = {}
    for start, end in pairs:
        counted[(start, end)] = check_pair(options, start, end, tables, before)
    if options.draw:
        check_draw(options, pairs, tables)
    for (start, end), totals in counted.items():
        for name in COUNTED:
            print(f"counted: {start} to {end}: {name}: {totals[name]}")
    # the genes that lose their last call, from two rules to one, by their names
    last: dict[tuple[str, str], set[str]] = defaultdict(set)
    for line in tables["shared_genes"]:
        if line["loses_the_last_call"] == "yes":
            last[(line["from"], line["to"])].add(line["gene_id"])
    for (one, end), (two, other_end) in combinations(pairs, 2):
        if end == other_end:
            both, either = last[(one, end)] & last[(two, end)], last[(one, end)] | last[(two, end)]
            print(
                f"counted: genes that lose their last call to {end}, from {one} and from {two}: "
                f"{len(both)} from both, {len(either)} from one or the other"
            )
    for end in dict.fromkeys(end for _start, end in pairs):
        others = [start for start, to in pairs if to == end and start != AS_NOW]
        if (AS_NOW, end) in pairs and len(others) > 1:
            alone = last[(AS_NOW, end)] - set().union(*(last[(start, end)] for start in others))
            print(
                f"counted: genes that lose their last call to {end} from {AS_NOW}, and from "
                f"none of {' and '.join(others)}: {len(alone)}"
            )
    print("every check holds", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
