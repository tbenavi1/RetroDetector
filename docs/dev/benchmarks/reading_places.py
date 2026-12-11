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
``read_name``, ``category``, ``genome_before``, and ``genome_after``: the table of
opposed readings of run 006, or a whole ``genome_evidence.tsv``. ``--junctions`` and
``--transcripts`` are the two tables of ``retrodetector prepare-annotation``. ``--calls``
is the junction table of run 006's comparison, which says for each junction what most
of its reads were in run 003 and whether it is still called.

**The transcripts of run 001 have the names of the legacy workflow**
(``lcl|NC_004354.4_mrna_NM_001272615.2_3765``), and their genes lack the ``Dmel_`` of
the annotation. A row is joined to the annotation by the accession in its transcript's
name and by the number of the junction. A row whose transcript the annotation lacks,
or whose gene is another there, is counted and kept with ``.`` in the new columns.
When the rows have ``contig``, ``intron_start``, and ``intron_end`` of their own, a row
whose intron differs from the annotation's is counted too, and keeps the annotation's.

**The place of one read base** is the first of these that holds:

``parent_exon``
    in an exon of the gene of the row, in any of its transcripts.
``other_exon``
    in an exon of another gene.
``parent_intron``
    inside the gene of the row, in no exon of it.
``other_intron``
    inside another gene, in no exon.
``between_genes``
    in no gene.

A row has two places, of the base before the junction and of the base after it, and
its ``pattern`` is the two, sorted. A row without a place for one of its bases has the
pattern ``no_place``, and one whose bases lie on another contig than the intron has
``other_contig``. ``distance`` is the smaller distance of the two bases from the
intron, in bases, and 0 inside it.

For a base that is in no exon, ``in_an_intron_of`` names every other gene with an
annotated intron there, and the length of the shortest such intron of each. A
neighboring gene with an intron of its own a few bases from the homologous junction
shows as one base in its exon and the other in that intron: ``exon_and_intron_of``
names a gene that has an exon at one base and an annotated intron at the other, and
``its_intron_length`` the length of that intron. When several genes do, the one with
the shortest intron is named.

Three files: ``.rows.tsv`` (every row, with the columns that say which reading it is
and the new columns), ``.introns.tsv`` (for each
intron of a gene: rows, distinct read names, the read names by pattern, the other
genes named, and from ``--calls`` what its junctions are), and ``.summary.json``.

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

PLACES = ("parent_exon", "other_exon", "parent_intron", "other_intron", "between_genes")
BIN = 10_000
ACCESSION = re.compile(r"_([A-Z]{2}_\d+\.\d+)_\d+$")
ROW_COLUMNS = ("gene_id", "transcript_id", "junction_index", "read_name", "category")
ROW_COLUMNS += ("genome_before", "genome_after")
OPTIONAL_COLUMNS = ("record_number", "class_in_run_003", "extra", "records")
NEW_COLUMNS = ("annotation_gene", "intron_contig", "intron_start", "intron_end", "place_before")
NEW_COLUMNS += ("place_after", "pattern", "distance", "other_genes", "in_an_intron_of")
NEW_COLUMNS += ("exon_and_intron_of", "its_intron_length")
DISTANCES = ((0, "in_the_intron"), (100, "up_to_100"), (1_000, "up_to_1000"))
DISTANCES += ((10_000, "up_to_10000"), (100_000, "up_to_100000"))
LENGTHS = ((150, "up_to_150"), (1_000, "up_to_1000"))
OTHER_GENES_SHOWN = 5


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

    def place(self, parent: str, contig: str, position: int):
        """The place of a base, the other genes with an exon there, and the other genes
        with an annotated intron there, each with the length of its shortest one."""
        genes = self.genes_at(contig, position)
        with_exon = [gene for gene in genes if self.in_exon(gene, position)]
        others = sorted(gene for gene in with_exon if gene != parent)
        if parent in with_exon:
            return PLACES[0], others, []
        if others:
            return PLACES[1], others, []
        holding = []
        for gene in sorted(genes):
            if gene == parent:
                continue
            lengths = [
                end - start + 1 for start, end in self.introns[gene] if start <= position <= end
            ]
            if lengths:
                holding.append(f"{gene}:{min(lengths)}")
        if parent in genes:
            return PLACES[2], [], holding
        if genes:
            return PLACES[3], [], holding
        return PLACES[4], [], []


def grouped(found: dict, name: str) -> list[dict]:
    """Counts by a category and one more name, each with the rows by what most reads of
    the junction were in run 003 and whether the junction is still called."""
    return [
        {
            "category": category,
            name: value,
            "rows": sum(groups.values()),
            "by_majority_in_run_003_and_still_called": {
                f"{majority}/{still}": number
                for (majority, still), number in sorted(groups.items())
            },
        }
        for (category, value), groups in sorted(found.items())
    ]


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
    parser.add_argument("--gene-prefix", default="Dmel_")
    parser.add_argument("--out", required=True)
    options = parser.parse_args()

    annotation = Annotation(options.transcripts, options.junctions)
    # a whole evidence table has some hundred thousand rows: it is read row by row
    source = open(options.rows, newline="")  # noqa: SIM115
    rows = csv.DictReader(source, delimiter="\t")
    header = list(rows.fieldnames or ())
    missing = [name for name in ROW_COLUMNS if name not in header]
    if missing:
        raise SystemExit(f"{options.rows}: no column {', '.join(missing)}")
    own_intron = all(name in header for name in ("contig", "intron_start", "intron_end"))
    kept = [name for name in (*ROW_COLUMNS, *OPTIONAL_COLUMNS) if name in header]
    read_names: set[str] = set()
    calls: dict[tuple[str, str], dict[str, str]] = {}
    if options.calls:
        needed = ("transcript_id", "junction_index", "majority_in_run_003", "still_called")
        for row in table(options.calls, needed)[1]:
            calls[(row["transcript_id"], row["junction_index"])] = row

    counts: Counter = Counter()
    by_pattern: dict[tuple[str, str], Counter] = defaultdict(Counter)
    by_size = {name: defaultdict(Counter) for name in ("distance", "length")}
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
            if found is not None and found[0] not in (gene, row["gene_id"]):
                counts["rows_with_another_gene_in_the_annotation"] += 1
                found = None
            elif found is None:
                counts["rows_not_in_the_annotation"] += 1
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
                    places, others, holding = [], set(), []
                    for _contig, position in bases:
                        place, with_exon, with_intron = annotation.place(parent, contig, position)
                        places.append(place)
                        others.update(with_exon)
                        holding += [item for item in with_intron if item not in holding]
                    values["place_before"], values["place_after"] = places
                    values["pattern"] = "+".join(sorted(places, key=PLACES.index))
                    values["distance"] = min(
                        0
                        if start <= position <= end
                        else min(abs(position - start), abs(position - end))
                        for _contig, position in bases
                    )
                    values["other_genes"] = ",".join(sorted(others)) or "."
                    values["in_an_intron_of"] = ",".join(holding) or "."
                    both = [
                        (int(length), other)
                        for other, _, length in (item.rpartition(":") for item in holding)
                        if other in others
                    ]
                    if both:
                        length, other = min(both)
                        values["exon_and_intron_of"], values["its_intron_length"] = other, length
                        size = next((name for limit, name in LENGTHS if length <= limit), "longer")
                        sizes["length"] = size
                    far = values["distance"]
                    size = next((name for limit, name in DISTANCES if far <= limit), "farther")
                    sizes["distance"] = size
                pattern = values["pattern"]
                call = calls.get((row["transcript_id"], row["junction_index"]), {})
                group = (call.get("majority_in_run_003", "."), call.get("still_called", "."))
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
                here["junctions"].add((row["transcript_id"], row["junction_index"]))
            line = [*(row[name] for name in kept), *map(str, values.values())]
            out.write("\t".join(line) + "\n")
    source.close()

    patterns = sorted({pattern for _category, pattern in by_pattern})
    with open(options.out + ".introns.tsv", "w") as out:
        columns = ["gene_id", "contig", "intron_start", "intron_end", "rows", "read_names"]
        columns += [*patterns, "other_genes", "junctions", "junctions_still_called"]
        columns += ["majorities_in_run_003"]
        out.write("\t".join(columns) + "\n")
        for key in sorted(introns):
            here = introns[key]
            names = set().union(*here["names"].values())
            shown = sorted(here["others"].items(), key=lambda item: (-len(item[1]), item[0]))
            known = [calls[junction] for junction in sorted(here["junctions"]) if junction in calls]
            values = [*key, here["rows"], len(names)]
            values += [len(here["names"].get(pattern, ())) for pattern in patterns]
            values.append(
                ",".join(f"{gene}:{len(found)}" for gene, found in shown[:OTHER_GENES_SHOWN]) or "."
            )
            values.append(len(here["junctions"]))
            values.append(sum(call["still_called"] == "yes" for call in known) if calls else ".")
            values.append(",".join(sorted({call["majority_in_run_003"] for call in known})) or ".")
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
        "introns": len(introns),
        "genes": len({key[0] for key in introns}),
        "read_names": len(read_names),
        "rows_by_category_and_distance_from_the_intron": grouped(by_size["distance"], "distance"),
        "rows_with_an_exon_and_an_intron_of_one_other_gene_by_category_and_intron_length": grouped(
            by_size["length"], "intron_length"
        ),
        "rows_by_category_and_pattern": grouped(by_pattern, "pattern"),
    }
    with open(options.out + ".summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
