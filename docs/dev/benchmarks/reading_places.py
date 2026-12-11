#!/usr/bin/env python3
"""Where the read bases at a junction lie in the genome, by the annotation.

``retrodetector genome-evidence`` looks up, for every read that supports a junction,
the two read bases a probe's distance out on either side of it, and says where the
genome alignment of the read puts them. A read counts unless those bases hold the
intron between them at the gene. ``elsewhere`` therefore says "not at this intron",
and it does not say where. This script says where, for every row of a table:

    python docs/dev/benchmarks/reading_places.py \\
        --rows docs/dev/run-reports/006/reads/probe50.opposed.tsv \\
        --junctions fly.junctions.tsv --transcripts fly.transcripts.tsv \\
        --calls docs/dev/run-reports/006/compare/probe50.junctions.tsv \\
        --out docs/dev/benchmarks/opposed_readings/probe50

``--rows`` is a table with ``gene_id``, ``transcript_id``, ``junction_index``,
``read_name``, ``category``, ``genome_before``, and ``genome_after``: a table of
readings of run 006, or a whole ``genome_evidence.tsv``. ``--junctions`` and
``--transcripts`` are the two tables of ``retrodetector prepare-annotation``. ``--calls``
is the junction table of run 006's comparison, which says for each junction what most
of its reads were in run 003 and whether it is still called.

**The transcripts of run 001 have the names of the legacy workflow**
(``lcl|NC_004354.4_mrna_NM_001272615.2_3765``), and their genes lack the ``Dmel_`` of
the annotation. A row is joined to the annotation by the accession in its transcript's
name and by the number of the junction. A row whose transcript the annotation lacks,
or whose gene is another there, is counted and kept with ``.`` in the new columns. In
the counts of rows by pattern it is under ``not_in_the_annotation``, in its group, so
that every group has its rows with and without the join.
When the rows have ``contig``, ``intron_start``, and ``intron_end`` of their own, a row
whose intron differs from the annotation's is counted too, and keeps the annotation's.

**The place of one read base** is the first of these that holds:

``parent_exon``
    in an exon of the gene of the row, in any of its transcripts.
``other_exon``
    in an exon of another gene.
``parent_nonexon``
    inside the gene of the row, from its first base to its last, in no exon of it.
``other_nonexon``
    inside another gene, in no exon.
``between_genes``
    in no gene.

A row has two places, of the base before the junction and of the base after it, and
its ``pattern`` is the two, sorted. A row without a place for one of its bases has the
pattern ``no_place``, and one whose bases lie on another contig than the intron has
``other_contig``. ``distance`` is the smaller distance of the two bases from the
intron, in bases, and 0 inside it.

**A pattern is two places and nothing about what lies between them.** Inside a gene
and in no exon is less than an annotated intron, and two bases in exons can be of two
genes or of one gene with an intron between them. So four columns say more, each
whatever the places are:

``other_genes``
    every other gene with an exon at either base.
``exons_of_one_gene``
    every other gene with an exon at both bases, each with the number of its annotated
    introns that lie wholly between the two bases.
``in_an_intron_of``, ``in_an_intron_of_the_parent``
    every other gene with an annotated intron that holds either base, with the length
    of the shortest, and the same for the gene of the row. An exon of one transcript
    can be an intron of another, so a base can be in an exon and in an intron.
``exon_and_intron_of``, ``its_intron_length``
    another gene with an exon at one base and an annotated intron at the other base,
    and the length of that intron. When several genes do, the one with the shortest
    intron is named. A neighboring gene with an intron of its own a few bases from the
    homologous junction shows so.

Three files. ``.rows.tsv`` has every row, with the columns that say which reading it
is and the new columns. ``.introns.tsv`` has, for each intron of a gene, its rows, its
distinct read names, the read names by pattern, ``most_read_names`` (the one pattern
that more than half of its read names have, or ``no_majority``, or ``several``, since
a read name can have rows of two patterns), the other genes named, and from ``--calls``
its junctions, how many of them are in the comparison, how many are still called, and
what they are. ``.summary.json`` has the counts.

**Groups.** The counts of rows are given by group. A group is the values of the
columns of ``--group-by`` (for a table of readings: ``reading,examined``) and, with
``--calls``, what most reads of the junction were in run 003 and whether the junction
is still called. A junction that the comparison does not have is
``not_in_the_comparison``, and an intron is put into a group by its junctions only
when every one of them is in the comparison.

**It describes where bases lie. It does not say where a read came from,** and a gene at
a place is not thereby shown to be a paralog.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

PLACES = ("parent_exon", "other_exon", "parent_nonexon", "other_nonexon", "between_genes")
BIN = 10_000
ACCESSION = re.compile(r"_([A-Z]{2}_\d+\.\d+)_\d+$")
ROW_COLUMNS = ("gene_id", "transcript_id", "junction_index", "read_name", "category")
ROW_COLUMNS += ("genome_before", "genome_after")
OPTIONAL_COLUMNS = ("record_number", "class_in_run_003", "reading", "examined", "extra", "records")
NEW_COLUMNS = ("annotation_gene", "intron_contig", "intron_start", "intron_end", "place_before")
NEW_COLUMNS += ("place_after", "pattern", "distance", "other_genes", "exons_of_one_gene")
NEW_COLUMNS += ("in_an_intron_of", "in_an_intron_of_the_parent", "exon_and_intron_of")
NEW_COLUMNS += ("its_intron_length",)
DISTANCES = ((0, "in_the_intron"), (100, "up_to_100"), (1_000, "up_to_1000"))
DISTANCES += ((10_000, "up_to_10000"), (100_000, "up_to_100000"))
LENGTHS = ((150, "up_to_150"), (1_000, "up_to_1000"))
OTHER_GENES_SHOWN = 5
NOT_LABELED = "not_in_the_comparison"
NOT_JOINED = "not_in_the_annotation"


def table(path: str, needed: tuple[str, ...]):
    """The header and the rows of a table that must have these columns."""
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        header = list(reader.fieldnames or ())
        missing = [name for name in needed if name not in header]
        if missing:
            raise SystemExit(f"{path}: no column {', '.join(missing)}")
        return header, list(reader)


def sha256(path: str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


class Annotation:
    """Genes with their exons and introns, and the junctions of every transcript."""

    def __init__(self, transcripts: str, junctions: str):
        needed = ("transcript_id", "gene_id", "contig", "start", "end")
        needed += ("exon_starts", "exon_ends")
        self.span: dict[str, list] = {}
        exons: dict[str, set] = defaultdict(set)
        for row in table(transcripts, needed)[1]:
            gene = row["gene_id"]
            start, end = int(row["start"]), int(row["end"])
            span = self.span.setdefault(gene, [row["contig"], start, end])
            if span[0] != row["contig"]:
                raise SystemExit(f"{transcripts}: {gene} is on two contigs")
            span[1], span[2] = min(span[1], start), max(span[2], end)
            starts, ends = row["exon_starts"].split(","), row["exon_ends"].split(",")
            exons[gene].update(zip(map(int, starts), map(int, ends), strict=True))
        # the exons of a gene, merged and sorted, as two lists for a search
        self.exons: dict[str, tuple[list[int], list[int]]] = {}
        for gene, found in exons.items():
            starts, ends = [], []
            for start, end in sorted(found):
                if ends and start <= ends[-1] + 1:
                    ends[-1] = max(ends[-1], end)
                else:
                    starts.append(start)
                    ends.append(end)
            self.exons[gene] = (starts, ends)
        self.bins: dict[tuple[str, int], list[str]] = defaultdict(list)
        for gene, (contig, start, end) in sorted(self.span.items()):
            for index in range(start // BIN, end // BIN + 1):
                self.bins[(contig, index)].append(gene)
        needed = ("gene_id", "transcript_id", "junction_index", "contig")
        needed += ("intron_start", "intron_end")
        self.junction: dict[tuple[str, str], tuple[str, str, int, int]] = {}
        self.introns: dict[str, set[tuple[int, int]]] = defaultdict(set)
        for row in table(junctions, needed)[1]:
            start, end = int(row["intron_start"]), int(row["intron_end"])
            key = (row["transcript_id"], row["junction_index"])
            self.junction[key] = (row["gene_id"], row["contig"], start, end)
            self.introns[row["gene_id"]].add((start, end))

    def in_exon(self, gene: str, position: int) -> bool:
        starts, ends = self.exons[gene]
        index = bisect.bisect_right(starts, position) - 1
        return index >= 0 and position <= ends[index]

    def genes_at(self, contig: str, position: int) -> list[str]:
        return [
            gene
            for gene in self.bins.get((contig, position // BIN), ())
            if self.span[gene][1] <= position <= self.span[gene][2]
        ]

    def shortest_intron(self, gene: str, position: int) -> int | None:
        """The length of the shortest annotated intron of a gene that holds a base."""
        lengths = [end - start + 1 for start, end in self.introns[gene] if start <= position <= end]
        return min(lengths) if lengths else None

    def introns_between(self, gene: str, first: int, second: int) -> int:
        """The annotated introns of a gene that lie wholly between two bases."""
        low, high = min(first, second), max(first, second)
        return sum(low < start and end < high for start, end in self.introns[gene])

    def at(self, parent: str, contig: str, position: int):
        """The place of a base, and beside it, whatever the place: the other genes with
        an exon there, the other genes with an annotated intron there and the length of
        the shortest, and the shortest annotated intron of the parent there."""
        genes = self.genes_at(contig, position)
        with_exon = {gene for gene in genes if self.in_exon(gene, position)}
        with_intron = {}
        for gene in genes:
            length = self.shortest_intron(gene, position)
            if length is not None:
                with_intron[gene] = length
        of_parent = with_intron.pop(parent, None)
        if parent in with_exon:
            place = PLACES[0]
        elif with_exon:
            place = PLACES[1]
        elif parent in genes:
            place = PLACES[2]
        elif genes:
            place = PLACES[3]
        else:
            place = PLACES[4]
        return place, with_exon - {parent}, with_intron, of_parent


def grouped(found: dict, name: str) -> list[dict]:
    """Counts by a category and one more name, each with its rows by group."""
    return [
        {
            "category": category,
            name: value,
            "rows": sum(groups.values()),
            "by_group": {"/".join(group): number for group, number in sorted(groups.items())},
        }
        for (category, value), groups in sorted(found.items())
    ]


def most_of(names: dict[str, set], everyone: set) -> str:
    """The one pattern that more than half of the read names of an intron have. A read
    name can have rows of two patterns, so two patterns can each have more than half."""
    over = [pattern for pattern, found in names.items() if 2 * len(found) > len(everyone)]
    return over[0] if len(over) == 1 else "several" if over else "no_majority"


def parsed(value: str):
    contig, _, position = value.rpartition(":")
    if not contig or not position.isdigit():
        return None
    return contig, int(position)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--rows", required=True)
    parser.add_argument("--junctions", required=True)
    parser.add_argument("--transcripts", required=True)
    parser.add_argument("--calls")
    parser.add_argument("--group-by", default="")
    parser.add_argument("--gene-prefix", default="Dmel_")
    parser.add_argument("--out", required=True)
    options = parser.parse_args()

    annotation = Annotation(options.transcripts, options.junctions)
    # a whole evidence table has some hundred thousand rows: it is read row by row
    source = open(options.rows, newline="")  # noqa: SIM115
    rows = csv.DictReader(source, delimiter="\t")
    header = list(rows.fieldnames or ())
    group_by = [name for name in options.group_by.split(",") if name]
    missing = [name for name in (*ROW_COLUMNS, *group_by) if name not in header]
    if missing:
        raise SystemExit(f"{options.rows}: no column {', '.join(missing)}")
    own_intron = all(name in header for name in ("contig", "intron_start", "intron_end"))
    kept = [name for name in (*ROW_COLUMNS, *OPTIONAL_COLUMNS) if name in header]
    kept += [name for name in group_by if name not in kept]
    read_names: set[str] = set()
    calls: dict[tuple[str, str], dict[str, str]] = {}
    if options.calls:
        needed = ("transcript_id", "junction_index", "majority_in_run_003", "still_called")
        for row in table(options.calls, needed)[1]:
            calls[(row["transcript_id"], row["junction_index"])] = row
    groups_are = [*group_by, *(("majority_in_run_003", "still_called") if options.calls else ())]

    counts: Counter = Counter()
    by_pattern: dict[tuple[str, str], Counter] = defaultdict(Counter)
    by_size = {name: defaultdict(Counter) for name in ("distance", "length", "between")}
    introns: dict[tuple, dict] = {}
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    with open(options.out + ".rows.tsv", "w") as out:
        out.write("\t".join([*kept, *NEW_COLUMNS]) + "\n")
        for row in rows:
            counts["rows"] += 1
            read_names.add(row["read_name"])
            values = dict.fromkeys(NEW_COLUMNS, ".")
            sizes: dict[str, str] = {}
            match = ACCESSION.search(row["transcript_id"])
            name = match.group(1) if match else row["transcript_id"]
            found = annotation.junction.get((name, row["junction_index"]))
            gene = options.gene_prefix + row["gene_id"]
            # the group of the row, whether or not the annotation has its junction
            where = (row["transcript_id"], row["junction_index"])
            group = [row[name] for name in group_by]
            if options.calls:
                call = calls.get(where)
                group += (
                    [call["majority_in_run_003"], call["still_called"]]
                    if call
                    else [NOT_LABELED, NOT_LABELED]
                )
            group = tuple(group)
            if found is not None and found[0] not in (gene, row["gene_id"]):
                counts["rows_with_another_gene_in_the_annotation"] += 1
                found = None
            elif found is None:
                counts["rows_not_in_the_annotation"] += 1
            if found is None:
                # a row that is not joined has no place. It stays in the counts of its
                # group, so that a group's rows add up with and without the join
                by_pattern[(row["category"], NOT_JOINED)][group] += 1
            if found is not None:
                parent, contig, start, end = found
                if own_intron and (row["contig"], row["intron_start"], row["intron_end"]) != (
                    contig,
                    str(start),
                    str(end),
                ):
                    counts["rows_whose_intron_differs_from_the_annotation"] += 1
                values.update(
                    annotation_gene=parent, intron_contig=contig, intron_start=start, intron_end=end
                )
                bases = [parsed(row["genome_before"]), parsed(row["genome_after"])]
                if None in bases:
                    values["pattern"] = "no_place"
                elif any(base[0] != contig for base in bases):
                    values["pattern"] = "other_contig"
                else:
                    positions = [position for _contig, position in bases]
                    seen = [annotation.at(parent, contig, position) for position in positions]
                    places = [place for place, _exons, _introns, _parent in seen]
                    exons = [with_exon for _place, with_exon, _introns, _parent in seen]
                    held = [with_intron for _place, _exons, with_intron, _parent in seen]
                    values["place_before"], values["place_after"] = places
                    values["pattern"] = "+".join(sorted(places, key=PLACES.index))
                    far = min(
                        0
                        if start <= position <= end
                        else min(abs(position - start), abs(position - end))
                        for position in positions
                    )
                    values["distance"] = far
                    sizes["distance"] = next(
                        (name for limit, name in DISTANCES if far <= limit), "farther"
                    )
                    values["other_genes"] = ",".join(sorted(exons[0] | exons[1])) or "."
                    # one other gene with an exon at both bases, and its annotated
                    # introns that lie wholly between them
                    shared = {
                        other: annotation.introns_between(other, *positions)
                        for other in exons[0] & exons[1]
                    }
                    if shared:
                        values["exons_of_one_gene"] = ",".join(
                            f"{other}:{number}" for other, number in sorted(shared.items())
                        )
                        fewest = min(shared.values())
                        sizes["between"] = "none" if fewest == 0 else "one_or_more"
                    both_introns = {
                        other: min(
                            length for side in held if other in side for length in [side[other]]
                        )
                        for other in held[0].keys() | held[1].keys()
                    }
                    values["in_an_intron_of"] = (
                        ",".join(
                            f"{other}:{length}" for other, length in sorted(both_introns.items())
                        )
                        or "."
                    )
                    of_parent = [length for *_rest, length in seen if length is not None]
                    if of_parent:
                        values["in_an_intron_of_the_parent"] = min(of_parent)
                    # one other gene with an exon at one base and an annotated intron at
                    # the other base
                    across = [
                        (held[1 - side][other], other)
                        for side in (0, 1)
                        for other in exons[side]
                        if other in held[1 - side]
                    ]
                    if across:
                        length, other = min(across)
                        values["exon_and_intron_of"], values["its_intron_length"] = other, length
                        sizes["length"] = next(
                            (name for limit, name in LENGTHS if length <= limit), "longer"
                        )
                pattern = values["pattern"]
                by_pattern[(row["category"], pattern)][group] += 1
                for name, size in sizes.items():
                    by_size[name][(row["category"], size)][group] += 1
                here = introns.setdefault(
                    (parent, contig, start, end),
                    {
                        "rows": 0,
                        "names": defaultdict(set),
                        "others": defaultdict(set),
                        "junctions": set(),
                    },
                )
                here["rows"] += 1
                here["names"][pattern].add(row["read_name"])
                for other in values["other_genes"].split(","):
                    if other != ".":
                        here["others"][other].add(row["read_name"])
                here["junctions"].add(where)
            line = [*(row[name] for name in kept), *map(str, values.values())]
            out.write("\t".join(line) + "\n")
    source.close()

    patterns = sorted({pattern for _category, pattern in by_pattern} - {NOT_JOINED})
    most: Counter = Counter()
    labels: Counter = Counter()
    labeled: Counter = Counter()
    with open(options.out + ".introns.tsv", "w") as out:
        columns = ["gene_id", "contig", "intron_start", "intron_end", "rows", "read_names"]
        columns += [*patterns, "most_read_names", "other_genes", "junctions"]
        columns += ["junctions_in_the_comparison", "junctions_still_called"]
        columns += ["majorities_in_run_003"]
        out.write("\t".join(columns) + "\n")
        for key in sorted(introns):
            here = introns[key]
            names = set().union(*here["names"].values())
            shown = sorted(here["others"].items(), key=lambda item: (-len(item[1]), item[0]))
            known = [calls[junction] for junction in sorted(here["junctions"]) if junction in calls]
            majority = most_of(here["names"], names)
            most[majority] += 1
            values = [*key, here["rows"], len(names)]
            values += [len(here["names"].get(pattern, ())) for pattern in patterns]
            values.append(majority)
            values.append(
                ",".join(f"{gene}:{len(found)}" for gene, found in shown[:OTHER_GENES_SHOWN]) or "."
            )
            values.append(len(here["junctions"]))
            if options.calls:
                still = sum(call["still_called"] == "yes" for call in known)
                majorities = ",".join(sorted({call["majority_in_run_003"] for call in known}))
                values += [len(known), still, majorities or "."]
                if len(known) == len(here["junctions"]):
                    labels["every_junction"] += 1
                    # only an intron of which every junction is in the comparison is
                    # put into a group by what its junctions are
                    labeled[(majorities, "yes" if still else "no", majority)] += 1
                else:
                    labels["some_junctions" if known else "no_junction"] += 1
            else:
                values += [".", ".", "."]
            out.write("\t".join(map(str, values)) + "\n")

    summary = {
        "inputs_sha256": {
            "rows": sha256(options.rows),
            "junctions": sha256(options.junctions),
            "transcripts": sha256(options.transcripts),
            "calls": sha256(options.calls) if options.calls else None,
        },
        "rows": counts["rows"],
        "rows_not_in_the_annotation": counts["rows_not_in_the_annotation"],
        "rows_with_another_gene_in_the_annotation": counts[
            "rows_with_another_gene_in_the_annotation"
        ],
        "rows_whose_intron_differs_from_the_annotation": (
            counts["rows_whose_intron_differs_from_the_annotation"] if own_intron else None
        ),
        "read_names": len(read_names),
        "introns": len(introns),
        "genes": len({key[0] for key in introns}),
        "introns_by_the_pattern_of_most_read_names": dict(sorted(most.items())),
        "introns_by_junctions_in_the_comparison": (
            {name: labels[name] for name in ("every_junction", "some_junctions", "no_junction")}
            if options.calls
            else None
        ),
        "introns_with_every_junction_in_the_comparison": [
            {
                "majorities_in_run_003": majorities,
                "a_junction_still_called": still,
                "most_read_names": majority,
                "introns": number,
            }
            for (majorities, still, majority), number in sorted(labeled.items())
        ],
        "groups_are": groups_are,
        "rows_by_category_and_distance_from_the_intron": grouped(by_size["distance"], "distance"),
        "rows_with_an_exon_and_an_intron_of_one_other_gene_by_category_and_intron_length": grouped(
            by_size["length"], "intron_length"
        ),
        "rows_with_exons_of_one_other_gene_by_category_and_its_introns_between": grouped(
            by_size["between"], "introns_between"
        ),
        "rows_by_category_and_pattern": grouped(by_pattern, "pattern"),
    }
    with open(options.out + ".summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
