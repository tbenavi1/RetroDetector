#!/usr/bin/env python3
"""The molecules that a stricter rule takes away, each counted once: at how many
introns and genes one molecule is lost, which introns lose the same molecules, and the
genes that lose their last call.

``aligned_at_junction.py compare --lost`` counts, for a rule to start from and a
``gapless_K``, the molecules that an intron loses. Added over introns, those are
**molecules at an intron**: a molecule with rows at five introns is counted five times.
The review agent asked for the molecules themselves (12 December 2026), because introns
whose numbers are alike may have lost the very same molecules, and then they are not
that many observations. **This script describes. It changes no count and no call of the
package, and it proposes no rule.**

    python shared_loss.py --records records.tsv --rows g.genome_evidence.tsv \\
        --introns g.genome_intron_support.tsv --gapless 1 3 5 \\
        --pairs as_now:gapless_5 gapless_1:gapless_5 --out shared/aligned

reads the records table of ``aligned_at_junction.py records`` and the two tables of the
genome stage, and counts as ``compare`` counts. A molecule is a read group and a read
name, and an intron is a gene, a contig, and the first and last base. **Each pair of
rules is counted apart, and the tables hold counts alone:** no read name is written.

For a pair of rules, the **loss set** of an intron that is called under the first rule
is the set of molecules that count there under the first rule and not under the second.
An intron that the first rule does not call has no loss set and no line. An intron
**loses the call** when the second rule does not call it, and **keeps** it otherwise.
A gene is **called** under a rule when one of its introns is, and **loses its last
call** when it is called under the first rule and not under the second.

``.shared.tsv``
    the totals of a pair of rules, a count on a line. ``molecule_introns_lost`` adds
    the sizes of the loss sets, and ``molecules_lost`` is the size of their union.
``.shared_introns.tsv``
    a line for every intron that the first rule calls. ``lost_here_alone`` are its lost
    molecules that are in no other loss set, and ``lost_at_another_intron`` the others.
    ``lost_at_another_gene`` are those in the loss set of an intron of another gene.
    ``kept_elsewhere`` are its lost molecules that still count under the second rule at
    another intron, called or not, and ``kept_in_the_gene`` those that do at another
    intron of the same gene. ``overlapping_introns`` are the other introns whose loss
    set has a molecule of this one. ``same_set`` numbers the introns that have exactly
    the same loss set, with how many they are, and ``component`` numbers the introns
    that are joined by overlaps, directly or through others. ``.`` where there is none.
``.shared_pairs.tsv``
    a line for every two introns whose loss sets have a molecule in common: the sizes
    of the two, of what is in both, and of what is in either.
``.shared_components.tsv``
    a line for every component of two introns or more: its introns, its distinct
    genomic intervals (two genes can have one interval), its genes, the sum of the
    sizes of its loss sets, their union, and the molecules that are in all of them.
    **A chain of overlaps need not have a molecule in common,** and ``lost_in_all``
    says whether this one has. Two introns have the same set when each has every lost
    molecule of the other. ``distinct_sets`` counts the sets that differ, the empty
    set among them when an intron lost nothing, and ``largest_same_set`` is the most
    introns with one set that is not empty.
``.shared_molecules.tsv``
    the lost molecules by where they are lost: at how many introns that lose the call
    and that keep it, in how many genes, at how many introns they still count under
    the second rule, and at how many of those in a gene that they are lost in.
``.shared_genes.tsv``
    a line for every gene that the first rule calls: its calls under both rules, the
    union of the loss sets of its introns, how many of those molecules still count
    under the second rule at an intron of the gene, the largest support that an
    informative intron of the gene has left, and the other genes that share a lost
    molecule with it, with those among them that lose their last call.

``--groups TABLE`` names groups of introns (``group``, ``gene_id``, ``contig``,
``intron_start``, ``intron_end``) and writes for each pair of rules and group what
``.shared_components.tsv`` has for a component, as ``.shared_groups.tsv``, with the
smallest overlap over all pairs of the group, which is 0 when two of its introns share
nothing. ``.shared_group_pairs.tsv`` sets the unions of every two groups side by side.

``--draw TABLE`` applies a ranked draw of introns to the loss sets (review agent, 12
December 2026). The table has ``status`` (``initial`` or ``reserve``), ``stratum``,
``rank``, ``from``, ``to``, the intron, and what a line of ``.lost.tsv`` says of it.
**The draw prefers sites that lost different molecules, and records any sharing that
it accepts in its second pass.** The strata are taken in the order of the table and
the ranks of a stratum in ascending order, until as many are taken as the stratum has
lines with ``initial``. The lines after that are ``not_reached``. A line is passed over
when a line taken before it, in any stratum, has its gene, its interval, or the same
summary outside the gene and the place, which is how the draw was made, and **when its
loss set shares a molecule with the loss set of a line taken before it.** When a
stratum ends before it is full, the lines that were passed over for shared molecules
alone are asked again in ascending rank: **shared molecules no longer keep a line out,
and the gene, the interval, and the summary still do,** against every line taken by
then. A stratum that is still not full stays short, and the script says so.

``.draw.tsv`` has every line of the draw with what became of it: ``after``, the place
of a taken line in the order of taking (``taken_order``), and for a line that was
passed over, everything that it has of the lines taken by the end of its stratum
(``passed_over_for``: its conflicts when the stratum closed). ``shares_with`` and
``shared_molecules`` are how many lines have a molecule of its loss set, and how many
of its molecules they have between them, each counted once: for a taken line the lines
taken before it, and for a line passed over the lines taken by the end of its stratum.
``.draw_pairs.tsv`` has those pairs of lines, with the sizes of the two sets and of
what is in both. Its lines with ``both_taken`` are the overlap among the lines that are
taken.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import sys
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
INTRON = ("gene_id", "contig", "intron_start", "intron_end")
TOTALS = (
    "introns_called_from",
    "introns_losing_the_call",
    "introns_keeping_the_call",
    "introns_with_a_lost_molecule",
    "molecule_introns_lost",
    "molecule_introns_lost_where_the_call_is_lost",
    "molecule_introns_lost_where_the_call_is_kept",
    "molecules_lost",
    "molecules_lost_where_a_call_is_lost",
    "molecules_lost_where_a_call_is_kept",
    "molecules_lost_at_both",
    "molecules_lost_at_one_intron",
    "molecules_lost_at_more_introns",
    "molecules_lost_in_more_genes",
    "molecules_lost_that_count_elsewhere",
    "overlapping_pairs",
    "pairs_with_the_same_set",
    "introns_overlapping_another",
    "same_sets",
    "introns_in_same_sets",
    "components",
    "introns_in_components",
    "genes_called_from",
    "genes_losing_the_last_call",
    "losing_genes_sharing_with_a_losing_gene",
    "losing_genes_sharing_with_a_gene",
    "losing_genes_with_a_lost_molecule_kept_in_the_gene",
    "losing_genes_with_support_left",
)
INTRON_COLUMNS = ("from", "to", *INTRON, "supporting_from", "supporting_to", "lost")
INTRON_COLUMNS += ("called_to", "lost_here_alone", "lost_at_another_intron")
INTRON_COLUMNS += ("lost_at_another_gene", "kept_elsewhere", "kept_in_the_gene")
INTRON_COLUMNS += ("overlapping_introns", "same_set", "same_set_introns", "component")
FIRST = tuple(f"first_{name}" for name in INTRON)
SECOND = tuple(f"second_{name}" for name in INTRON)
PAIR_COLUMNS = ("from", "to", *FIRST, *SECOND, "lost_first", "lost_second", "in_both")
PAIR_COLUMNS += ("in_either", "same_set", "same_gene", "same_interval", "called_to_first")
PAIR_COLUMNS += ("called_to_second",)
SET_COLUMNS = ("introns", "intervals", "genes", "lose_the_call", "keep_the_call", "lost_sum")
SET_COLUMNS += ("lost_union", "lost_in_all", "distinct_sets", "largest_same_set", "pairs")
SET_COLUMNS += ("pairs_overlapping", "smallest_overlap", "largest_overlap")
COMPONENT_COLUMNS = ("from", "to", "component", *SET_COLUMNS)
GROUP_COLUMNS = ("from", "to", "group", "listed", "not_called_from", *SET_COLUMNS)
GROUP_PAIR_COLUMNS = ("from", "to", "first", "second", "introns_in_both", "union_first")
GROUP_PAIR_COLUMNS += ("union_second", "in_both_unions")
MOLECULE_COLUMNS = ("from", "to", "introns_losing_the_call", "introns_keeping_the_call")
MOLECULE_COLUMNS += ("genes", "kept_at_introns", "kept_in_a_gene_of_its_loss", "molecules")
GENE_COLUMNS = ("from", "to", "gene_id", "introns", "called_from", "called_to")
GENE_COLUMNS += ("loses_the_last_call", "lost_sum", "lost_union", "kept_in_the_gene")
GENE_COLUMNS += ("most_supporting_to", "genes_sharing", "losing_genes_sharing")
GENE_COLUMNS += ("shared_with_a_gene", "shared_with_a_losing_gene")
# of a line of a draw, what is neither the draw's own nor the gene and the place
DRAW_OWN = ("status", "stratum", "rank", "long_lost_line", "sha256")
DRAW_ADDED = ("after", "taken_order", "passed_over_for", "shares_with", "shared_molecules")
DRAW_PAIR_COLUMNS = ("first_stratum", "first_rank", "second_stratum", "second_rank")
DRAW_PAIR_COLUMNS += ("lost_first", "lost_second", "in_both", "both_taken")
PASSED = ("gene", "interval", "summary", "shares")


def script(name: str):
    path = HERE / f"{name}.py"
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules.setdefault(path.stem, module)
    spec.loader.exec_module(module)
    return module


def yes(flag: bool) -> str:
    return "yes" if flag else "no"


def order(intron: tuple) -> tuple:
    return (intron[0], intron[1], int(intron[2]), int(intron[3]))


def of_sets(members: list[tuple], gone: dict, keeps: dict, least_of_all: bool) -> list:
    """The values of ``SET_COLUMNS`` for some introns with loss sets. The smallest
    overlap is over the pairs that overlap, or over all pairs with ``least_of_all``."""
    sets = [gone[intron] for intron in members]
    overlaps = [len(one & two) for one, two in combinations(sets, 2)]
    some = [size for size in overlaps if size]
    least = (min(overlaps) if least_of_all else min(some, default=0)) if overlaps else 0
    same = Counter(found for found in sets if found)
    return [
        len(members),
        len({intron[1:] for intron in members}),
        len({intron[0] for intron in members}),
        sum(not keeps[intron] for intron in members),
        sum(keeps[intron] for intron in members),
        sum(map(len, sets)),
        len(frozenset().union(*sets)),
        len(frozenset.intersection(*sets)) if sets else 0,
        len(set(sets)),
        max(same.values(), default=0),
        len(overlaps),
        len(some),
        least,
        max(overlaps, default=0),
    ]


class Losses:
    """The loss sets of one pair of rules."""

    def __init__(self, start: str, end: str, found, informative: dict, minimum: int):
        self.start, self.end = start, end
        of_start, self.of_end = found.counting[start], found.counting[end]
        for intron in sorted(set(of_start) | set(self.of_end)):
            if not self.of_end.get(intron, set()) <= of_start.get(intron, set()):
                raise SystemExit(
                    f"{' '.join(intron)}: a molecule counts under {end} and not under "
                    f"{start}, so {end} is not a stricter rule than {start}"
                )
        self.called = sorted(
            (
                intron
                for intron, flag in informative.items()
                if flag and len(of_start.get(intron, ())) >= minimum
            ),
            key=order,
        )
        self.from_ = {intron: len(of_start[intron]) for intron in self.called}
        self.to = {intron: len(self.of_end.get(intron, ())) for intron in self.called}
        self.keeps = {intron: self.to[intron] >= minimum for intron in self.called}
        self.gone = {
            intron: frozenset(of_start[intron] - self.of_end.get(intron, set()))
            for intron in self.called
        }
        # where every lost molecule is lost, and where it still counts
        self.lost_at: dict[tuple, list[tuple]] = defaultdict(list)
        for intron in self.called:
            for molecule in self.gone[intron]:
                self.lost_at[molecule].append(intron)
        self.kept_at: dict[tuple, list[tuple]] = defaultdict(list)
        for intron in sorted(self.of_end, key=order):
            for molecule in self.of_end[intron]:
                if molecule in self.lost_at:
                    self.kept_at[molecule].append(intron)


def count(pair: Losses, informative: dict, tables: dict) -> None:
    """Add the lines of one pair of rules to every table."""
    head = [pair.start, pair.end]
    gone, keeps, lost_at, kept_at = pair.gone, pair.keeps, pair.lost_at, pair.kept_at
    both: Counter = Counter()
    for introns in lost_at.values():
        both.update(combinations(introns, 2))
    partners: dict[tuple, set] = defaultdict(set)
    for one, two in both:
        partners[one].add(two)
        partners[two].add(one)
    # the introns with exactly the same loss set, and those joined by overlaps
    by_set: dict[frozenset, list[tuple]] = defaultdict(list)
    for intron in pair.called:
        if gone[intron]:
            by_set[gone[intron]].append(intron)
    same_set = {}
    for number, members in enumerate((m for m in by_set.values() if len(m) > 1), 1):
        same_set |= {intron: (number, len(members)) for intron in members}
    component: dict[tuple, int] = {}
    components: list[list[tuple]] = []
    for intron in pair.called:
        if intron in component or intron not in partners:
            continue
        members, reach = [], [intron]
        component[intron] = len(components) + 1
        while reach:
            here = reach.pop()
            members.append(here)
            for other in partners[here]:
                if other not in component:
                    component[other] = len(components) + 1
                    reach.append(other)
        components.append(sorted(members, key=order))

    for intron in pair.called:
        lost = gone[intron]
        alone = sum(len(lost_at[molecule]) == 1 for molecule in lost)
        values = [*head, *intron, pair.from_[intron], pair.to[intron], len(lost)]
        values += [yes(keeps[intron]), alone, len(lost) - alone]
        values += [sum(any(o[0] != intron[0] for o in lost_at[m]) for m in lost)]
        values += [sum(molecule in kept_at for molecule in lost)]
        values += [sum(any(o[0] == intron[0] for o in kept_at.get(m, ())) for m in lost)]
        values += [len(partners.get(intron, ())), *same_set.get(intron, (".", "."))]
        values += [component.get(intron, ".")]
        tables["shared_introns"].append(values)
    for one, two in sorted(both, key=lambda found: (order(found[0]), order(found[1]))):
        either = len(gone[one]) + len(gone[two]) - both[(one, two)]
        values = [*head, *one, *two, len(gone[one]), len(gone[two]), both[(one, two)], either]
        values += [yes(gone[one] == gone[two]), yes(one[0] == two[0]), yes(one[1:] == two[1:])]
        tables["shared_pairs"].append([*values, yes(keeps[one]), yes(keeps[two])])
    for number, members in enumerate(components, 1):
        tables["shared_components"].append([*head, number, *of_sets(members, gone, keeps, False)])
    kinds: Counter = Counter()
    for molecule, introns in lost_at.items():
        genes = {intron[0] for intron in introns}
        kept = kept_at.get(molecule, ())
        kinds[
            (
                sum(not keeps[intron] for intron in introns),
                sum(keeps[intron] for intron in introns),
                len(genes),
                len(kept),
                sum(intron[0] in genes for intron in kept),
            )
        ] += 1
    for kind in sorted(kinds):
        tables["shared_molecules"].append([*head, *kind, kinds[kind]])

    # the genes
    introns_of: dict[str, list[tuple]] = defaultdict(list)
    for intron in informative:
        introns_of[intron[0]].append(intron)
    called_of: dict[str, list[tuple]] = defaultdict(list)
    for intron in pair.called:
        called_of[intron[0]].append(intron)
    union_of = {gene: frozenset().union(*(gone[i] for i in called_of[gene])) for gene in called_of}
    loses = {gene: not any(keeps[intron] for intron in called_of[gene]) for gene in called_of}
    genes_of = {molecule: {i[0] for i in introns} for molecule, introns in lost_at.items()}
    sharing: dict[str, set] = defaultdict(set)
    for genes in genes_of.values():
        if len(genes) > 1:
            for gene in genes:
                sharing[gene] |= genes - {gene}
    gene_lines = []
    for gene in sorted(called_of):
        union = union_of[gene]
        left = max(
            (len(pair.of_end.get(i, ())) for i in introns_of[gene] if informative[i]), default=0
        )
        others = sharing.get(gene, set())
        values = [*head, gene, len(introns_of[gene]), len(called_of[gene])]
        values += [sum(keeps[intron] for intron in called_of[gene]), yes(loses[gene])]
        values += [sum(len(gone[intron]) for intron in called_of[gene]), len(union)]
        values += [sum(any(o[0] == gene for o in kept_at.get(m, ())) for m in union), left]
        values += [len(others), sum(loses[other] for other in others)]
        values += [sum(len(genes_of[molecule]) > 1 for molecule in union)]
        values += [sum(any(loses[o] for o in genes_of[m] - {gene}) for m in union)]
        gene_lines.append(dict(zip(GENE_COLUMNS, values, strict=True)))
        tables["shared_genes"].append(values)

    losing = [intron for intron in pair.called if not keeps[intron]]
    keeping = [intron for intron in pair.called if keeps[intron]]
    at_lost = {molecule for intron in losing for molecule in gone[intron]}
    at_kept = {molecule for intron in keeping for molecule in gone[intron]}
    lost_genes = [line for line in gene_lines if line["loses_the_last_call"] == "yes"]
    totals = dict.fromkeys(TOTALS, 0)
    totals |= {
        "introns_called_from": len(pair.called),
        "introns_losing_the_call": len(losing),
        "introns_keeping_the_call": len(keeping),
        "introns_with_a_lost_molecule": sum(bool(gone[intron]) for intron in pair.called),
        "molecule_introns_lost": sum(len(gone[intron]) for intron in pair.called),
        "molecule_introns_lost_where_the_call_is_lost": sum(len(gone[i]) for i in losing),
        "molecule_introns_lost_where_the_call_is_kept": sum(len(gone[i]) for i in keeping),
        "molecules_lost": len(lost_at),
        "molecules_lost_where_a_call_is_lost": len(at_lost),
        "molecules_lost_where_a_call_is_kept": len(at_kept),
        "molecules_lost_at_both": len(at_lost & at_kept),
        "molecules_lost_at_one_intron": sum(len(i) == 1 for i in lost_at.values()),
        "molecules_lost_at_more_introns": sum(len(i) > 1 for i in lost_at.values()),
        "molecules_lost_in_more_genes": sum(len(genes) > 1 for genes in genes_of.values()),
        "molecules_lost_that_count_elsewhere": len(kept_at),
        "overlapping_pairs": len(both),
        "pairs_with_the_same_set": sum(gone[one] == gone[two] for one, two in both),
        "introns_overlapping_another": len(partners),
        "same_sets": len({number for number, _size in same_set.values()}),
        "introns_in_same_sets": len(same_set),
        "components": len(components),
        "introns_in_components": len(component),
        "genes_called_from": len(called_of),
        "genes_losing_the_last_call": len(lost_genes),
        "losing_genes_sharing_with_a_losing_gene": sum(
            line["losing_genes_sharing"] > 0 for line in lost_genes
        ),
        "losing_genes_sharing_with_a_gene": sum(line["genes_sharing"] > 0 for line in lost_genes),
        "losing_genes_with_a_lost_molecule_kept_in_the_gene": sum(
            line["kept_in_the_gene"] > 0 for line in lost_genes
        ),
        "losing_genes_with_support_left": sum(
            line["most_supporting_to"] > 0 for line in lost_genes
        ),
    }
    for name in TOTALS:
        tables["shared"].append([*head, name, totals[name]])


def read_groups(path: str, informative: dict) -> dict[str, list[tuple]]:
    groups: dict[str, list[tuple]] = defaultdict(list)
    with open(path, newline="") as handle:
        for line in csv.DictReader(handle, delimiter="\t"):
            intron = tuple(line[name] for name in INTRON)
            if intron not in informative:
                raise SystemExit(f"{path}: {' '.join(intron)} is no intron of the support table")
            if intron in groups[line["group"]]:
                raise SystemExit(f"{path}: {' '.join(intron)} is twice in {line['group']}")
            groups[line["group"]].append(intron)
    return groups


def count_groups(pair: Losses, groups: dict[str, list[tuple]], tables: dict) -> None:
    head = [pair.start, pair.end]
    unions = {}
    for name, listed in groups.items():
        members = sorted((intron for intron in listed if intron in pair.gone), key=order)
        values = [*head, name, len(listed), len(listed) - len(members)]
        tables["shared_groups"].append(values + of_sets(members, pair.gone, pair.keeps, True))
        unions[name] = frozenset().union(*(pair.gone[intron] for intron in members))
    for one, two in combinations(groups, 2):
        values = [*head, one, two, len(set(groups[one]) & set(groups[two]))]
        values += [len(unions[one]), len(unions[two]), len(unions[one] & unions[two])]
        tables["shared_group_pairs"].append(values)


def apply_draw(path: str, losses: dict[tuple[str, str], Losses], out: str) -> None:
    """Take the lines of a ranked draw in its order, passing over a line whose loss set
    shares a molecule with that of a line taken before: ``.draw.tsv``, ``.draw_pairs.tsv``."""
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns, lines = list(reader.fieldnames or ()), list(reader)
    needed = (*DRAW_OWN[:3], "from", "to", *INTRON, "supporting_from", "supporting_to", "lost")
    missing = [name for name in needed if name not in columns]
    if missing:
        raise SystemExit(f"{path}: no column {', '.join(missing)}")
    sets = []
    for number, line in enumerate(lines, 2):
        pair = losses.get((line["from"], line["to"]))
        intron = tuple(line[name] for name in INTRON)
        if pair is None:
            raise SystemExit(f"{path}, line {number}: {line['from']}:{line['to']} is not counted")
        if intron not in pair.gone:
            raise SystemExit(f"{path}, line {number}: {line['from']} does not call the intron")
        now = (pair.from_[intron], pair.to[intron], len(pair.gone[intron]))
        said = tuple(int(line[name]) for name in ("supporting_from", "supporting_to", "lost"))
        if now != said:
            raise SystemExit(
                f"{path}, line {number}: {said} molecules under the two rules and lost, "
                f"and {now} in these tables. The draw is not of these rows."
            )
        if line["status"] not in ("initial", "reserve"):
            raise SystemExit(f"{path}, line {number}: a status {line['status']!r}")
        sets.append(pair.gone[intron])
    keys = [(line["from"], line["to"], *(line[name] for name in INTRON)) for line in lines]
    if len(set(keys)) != len(keys):
        raise SystemExit(f"{path}: an intron is twice in the draw under one pair of rules")
    summary = [
        tuple(line[name] for name in columns if name not in (*DRAW_OWN, *INTRON)) for line in lines
    ]
    place = [tuple(line[name] for name in INTRON[1:]) for line in lines]

    def unlike(index: int, others: list[int]) -> list[str]:
        """What a line has of a line of ``others``, outside the molecules."""
        why = {
            "gene": any(lines[other]["gene_id"] == lines[index]["gene_id"] for other in others),
            "interval": any(place[other] == place[index] for other in others),
            "summary": any(summary[other] == summary[index] for other in others),
        }
        return [name for name in PASSED[:3] if why[name]]

    def shared_with(index: int, others: list[int]) -> tuple[int, int]:
        """How many of ``others`` have a molecule of the line, and how many of its
        molecules they have between them, each once."""
        sharing = [other for other in others if sets[other] & sets[index]]
        union = frozenset().union(*(sets[other] for other in sharing))
        return (len(sharing), len(sets[index] & union))

    after = ["not_reached"] * len(lines)
    passed = ["."] * len(lines)
    shares: list[tuple] = [(".", ".")] * len(lines)
    taken: list[int] = []
    pairs: set[tuple[int, int]] = set()
    strata = list(dict.fromkeys(line["stratum"] for line in lines))
    for stratum in strata:
        ranked = sorted(
            (index for index, line in enumerate(lines) if line["stratum"] == stratum),
            key=lambda index: int(lines[index]["rank"]),
        )
        if len({lines[index]["rank"] for index in ranked}) != len(ranked):
            raise SystemExit(f"{path}: a rank is twice in the stratum {stratum}")
        wanted = sum(lines[index]["status"] == "initial" for index in ranked)
        here = 0
        seen, waiting = [], []
        for index in ranked:
            if here == wanted:
                break
            seen.append(index)
            reasons, sharing = unlike(index, taken), shared_with(index, taken)
            if not reasons and not sharing[0]:
                after[index], shares[index] = "taken", sharing
                taken.append(index)
                here += 1
            elif not reasons:
                waiting.append(index)
        # The stratum ended before it was full. Shared molecules alone no longer keep a
        # line out, and everything else is asked again of every line taken by now, the
        # lines of this pass among them (review agent, 12 December 2026).
        for index in waiting:
            if here == wanted:
                break
            if not unlike(index, taken):
                after[index], shares[index] = (
                    "taken_with_shared_molecules",
                    shared_with(index, taken),
                )
                taken.append(index)
                here += 1
        # what a line that was not taken has of those taken by the end of its stratum
        for index in seen:
            if index not in taken:
                shares[index] = shared_with(index, taken)
                reasons = unlike(index, taken) + ["shares"] * bool(shares[index][0])
                after[index], passed[index] = "passed_over", "+".join(reasons)
            pairs |= {
                (min(index, other), max(index, other))
                for other in taken
                if other != index and sets[other] & sets[index]
            }
        if here < wanted:
            print(f"the draw: {stratum}: {here} taken, of {wanted} asked for", file=sys.stderr)
    # the sets are gone after this, so what only they can show is asked here
    for number, index in enumerate(taken):
        before = taken[:number]
        alike, sharing = unlike(index, before), shared_with(index, before)
        if alike or shares[index] != sharing or (sharing[0] > 0) != (after[index] != "taken"):
            raise SystemExit(f"{path}: the lines taken break the rule of the draw at {keys[index]}")
    order = {index: number for number, index in enumerate(taken, 1)}
    with open(f"{out}.draw.tsv", "w") as handle:
        handle.write("\t".join((*columns, *DRAW_ADDED)) + "\n")
        for index, line in enumerate(lines):
            values = [line[name] for name in columns]
            values += [after[index], order.get(index, "."), passed[index], *shares[index]]
            handle.write("\t".join(map(str, values)) + "\n")
    with open(f"{out}.draw_pairs.tsv", "w") as handle:
        handle.write("\t".join(DRAW_PAIR_COLUMNS) + "\n")
        for one, two in sorted(pairs):
            values = [lines[one]["stratum"], lines[one]["rank"], lines[two]["stratum"]]
            values += [lines[two]["rank"], len(sets[one]), len(sets[two])]
            values += [len(sets[one] & sets[two]), yes(one in order and two in order)]
            handle.write("\t".join(map(str, values)) + "\n")


TABLES = {
    "shared": ("from", "to", "count", "value"),
    "shared_introns": INTRON_COLUMNS,
    "shared_pairs": PAIR_COLUMNS,
    "shared_components": COMPONENT_COLUMNS,
    "shared_molecules": MOLECULE_COLUMNS,
    "shared_genes": GENE_COLUMNS,
    "shared_groups": GROUP_COLUMNS,
    "shared_group_pairs": GROUP_PAIR_COLUMNS,
}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--records", required=True)
    parser.add_argument("--rows", required=True)
    parser.add_argument("--introns", required=True)
    parser.add_argument("--aligned", type=int, nargs="+")
    parser.add_argument("--gapless", type=int, nargs="+", required=True)
    parser.add_argument("--pairs", nargs="+", required=True, metavar="RULE:GAPLESS_K")
    parser.add_argument("--groups")
    parser.add_argument("--draw")
    parser.add_argument("--min-support", type=int, default=10)
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    aligned = script("aligned_at_junction")
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    measured = aligned.load_records(options.records)
    overhangs = {at.overhang for at in measured.values()}
    if len(overhangs) > 1:
        raise SystemExit(f"{options.records}: more than one overhang")
    overhang = overhangs.pop() if overhangs else aligned.DEFAULT_OVERHANG
    conditions = aligned.conditions_for(
        tuple(options.aligned or aligned.DEFAULT_ALIGNED), overhang, tuple(options.gapless)
    )
    # a pair that cannot be counted stops the script here, before the rows
    pairs = aligned.lost_pairs(options.pairs, conditions, "--pairs")
    needed = ("record_number", "read_group", "read_name", "mate", "gene_id", "transcript_id")
    needed += ("junction_index", "contig", "intron_start", "intron_end", "category")
    rows = aligned.columns_of(options.rows, needed)[1]
    found = aligned.regroup(rows, measured, conditions, options.rows)
    informative = {}
    needed = (*INTRON, "junction_informative", "molecules", "supporting_molecules")
    needed += ("meets_min_support",)
    for row in aligned.columns_of(options.introns, needed)[1]:
        intron = tuple(row[name] for name in INTRON)
        if intron in informative:
            raise SystemExit(f"{options.introns}: {' '.join(intron)} is there twice")
        informative[intron] = row["junction_informative"] != "no"
        now = len(found.counting[aligned.AS_NOW].get(intron, ()))
        everyone = len(found.molecules.get(intron, ()))
        called = now >= options.min_support and informative[intron]
        if (everyone, now) != (int(row["molecules"]), int(row["supporting_molecules"])) or (
            called != (row["meets_min_support"] == "yes")
        ):
            raise SystemExit(
                f"{' '.join(intron)}: {everyone} molecules, {now} that count, and a call "
                f"{yes(called)} in {options.rows}, and {row['molecules']}, "
                f"{row['supporting_molecules']}, and {row['meets_min_support']} in "
                f"{options.introns}. The tables are not of one run, or --min-support is "
                "not that of the run."
            )
    if set(found.molecules) - set(informative):
        raise SystemExit(f"introns of {options.rows} have no row in {options.introns}")
    groups = read_groups(options.groups, informative) if options.groups else {}
    tables: dict[str, list] = {name: [] for name in TABLES}
    losses = {}
    for start, end, _flank in pairs:
        pair = losses[(start, end)] = Losses(start, end, found, informative, options.min_support)
        count(pair, informative, tables)
        if groups:
            count_groups(pair, groups, tables)
        print(
            f"{start} to {end}: {len(pair.lost_at)} molecules lost at {len(pair.called)} "
            "introns that are called",
            file=sys.stderr,
        )
    for name, columns in TABLES.items():
        if name.startswith("shared_group") and not groups:
            continue
        with open(f"{options.out}.{name}.tsv", "w") as handle:
            handle.write("\t".join(columns) + "\n")
            for values in tables[name]:
                handle.write("\t".join(map(str, values)) + "\n")
    if options.draw:
        apply_draw(options.draw, losses, options.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
