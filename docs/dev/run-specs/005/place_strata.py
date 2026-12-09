#!/usr/bin/env python3
"""Describe each place of one assembly by what makes places easy or hard to judge.

    python place_strata.py PLACES.tsv TRANSCRIPTS.tsv ASSEMBLY.fa OUT_PREFIX \\
        [--alleles NAME=A.at_NAME.alleles.tsv ...] [--near 10000]

``PLACES.tsv`` is a places table of ``docs/dev/truth-sets/locus_alleles.py``,
``TRANSCRIPTS.tsv`` the transcript table of ``retrodetector prepare-annotation``, and
``ASSEMBLY.fa`` the assembly of the places, uncompressed, with soft-masked sequence in
lowercase if the file has any. Each ``--alleles`` names another assembly and the table
of ``locus_alleles.py compare`` for these places in it. It needs Python 3.10 and nothing
else.

Run 004 found that most places come from a few genes that are repeats or gene families,
and that most places cannot be judged in a second assembly because a flank does not lie
once. This script puts numbers on that, place by place, without deciding anything. No
place is left out, and no threshold of the two scripts is touched.

**Which members and places a description is made from.** A junction next to a short
exon is set aside, and so is a place that only such junctions make. Neither is part of
what a truth set would count. A place that counts can still name a junction that is set
aside, when a row of it overlaps the place, and that junction can belong to another
gene. So the columns that describe a place for counting are made from the members that
are not set aside and the places that are not set aside, and from nothing else: the
same members and places that make up the places that count. For a place that is set
aside they hold a dot. The same descriptions made from every member and every place
are kept under names that end in ``_all_members``.

``OUT_PREFIX.strata.tsv`` has one line per place:

``genes`` and ``gene_types``
    The genes of the place's transcripts with a junction that is not set aside, from
    the transcript table, and what the annotation calls them (``gene_type``), joined by
    a comma. ``gene_ids`` is the column of the places table, which names every gene.
``places_of_gene``
    How many places that are not set aside name the same gene through a junction that
    is not set aside, for the gene of this place that has the most. A gene with many
    places is a repeat, a family, or a gene with many copies.
``shared_junction_places`` and ``nearest_shared_junction``
    How many other places that are not set aside hold a junction of this place that is
    not set aside, and how many bases lie between this place and the nearest of them on
    the same contig (a dot if none is on the contig). Two places with the same junction
    close together are candidates for copies in tandem.
``gene_types_all_members``, ``places_of_gene_all_members``,
``shared_junction_places_all_members``, and ``nearest_shared_junction_all_members``
    The same four from every member of every place, set aside or not.
``lowercase_place``, ``lowercase_left_flank``, ``lowercase_right_flank``
    The share of lowercase bases, which is soft-masked sequence where the assembly file
    has it. A dot for a flank that was not written, and a dot in all three when the
    assembly has no lowercase base at all: such a file is not soft-masked, and a share
    of 0 would read as "no repeat".
``state_in_NAME`` and ``reason_in_NAME``
    From each alleles table.

``OUT_PREFIX.strata.json`` counts the places in each class, and for each class the
states in each other assembly. ``strata`` holds the tables for counting: by
``set_aside`` and by ``lowercase_in_the_flanks`` for every place, and by
``gene_types``, ``places_of_gene``, and ``nearest_shared_junction`` for the places that
are not set aside. ``strata_all_members`` holds the last three for every place, from
every member. ``soft_masked`` says whether the assembly file has any lowercase base,
and ``lowercase_share_of_the_assembly`` how much. Lowercase is whatever the submitter
or NCBI masked. Where an assembly is not soft-masked, its lowercase classes say
``assembly_not_soft_masked`` and nothing can be read from them about repeats.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter

STATES = ("occupied", "empty", "with_introns", "unresolved", "unknown")


def read_table(path: str, needed: set[str]) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        lines = (line for line in handle if not line.startswith("#"))
        reader = csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = needed - set(reader.fieldnames or ())
        if missing:
            raise SystemExit(f"{path}: missing columns {', '.join(sorted(missing))}")
        return list(reader)


def fasta_records(path: str):
    name, parts = None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


def members_of(text: str) -> list[tuple[str, str]]:
    members = []
    for member in text.split(";") if text != "." else ():
        name, _, indexes = member.rpartition(":")
        members += [(name, index) for index in indexes.split(",")]
    return members


def lowercase(sequence: str, first: int, last: int) -> str:
    """The share of lowercase bases among bases first..last, 1-based."""
    stretch = sequence[first - 1 : last]
    if not stretch:
        return "."
    return f"{sum(base.islower() for base in stretch) / len(stretch):.3f}"


def size_class(count) -> str:
    for limit, name in ((1, "1"), (5, "2-5"), (20, "6-20")):
        if count <= limit:
            return name
    return "21+"


def masked_class(place: dict) -> str:
    if place["lowercase_place"] == ".":
        return "assembly_not_soft_masked"
    shares = [place[f"lowercase_{side}_flank"] for side in ("left", "right")]
    if "." in shares:
        return "a_flank_not_written"
    most = max(map(float, shares))
    return "under_0.1" if most < 0.1 else "0.1_to_0.5" if most < 0.5 else "0.5_or_more"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("places")
    parser.add_argument("transcripts")
    parser.add_argument("assembly")
    parser.add_argument("prefix")
    parser.add_argument("--alleles", action="append", default=[], metavar="NAME=PATH")
    parser.add_argument("--near", type=int, default=10000)
    options = parser.parse_args()
    needed = {"place_id", "contig", "start", "end", "length", "gene_ids", "members"}
    needed |= {"members_set_aside", "set_aside", "junctions", "junctions_not_set_aside"}
    needed |= {
        f"{side}_flank{part}" for side in ("left", "right") for part in ("", "_start", "_end")
    }
    places = read_table(options.places, needed)
    transcripts = {
        row["transcript_id"]: (row["gene_id"], row["gene_type"] or "not_given")
        for row in read_table(options.transcripts, {"transcript_id", "gene_id", "gene_type"})
    }
    for place in places:
        every = members_of(place["members"])
        missing = sorted({name for name, _ in every if name not in transcripts})
        if missing:
            raise SystemExit(f"{options.transcripts} has no transcript {missing[0]}")
        aside = set(members_of(place["members_set_aside"]))
        place["all"] = every
        # the members that make the place, when it is one that counts
        place["counted"] = (
            [member for member in every if member not in aside] if place["set_aside"] == "." else []
        )

    def describe(which: str, among: list[dict], suffix: str) -> None:
        """Genes, kinds of gene, places of the gene, and neighbors with the same
        junction, from the members ``which`` of the places ``among``."""
        by_gene: Counter = Counter()
        holders: dict[tuple, list[dict]] = {}
        for place in among:
            place["genes" + suffix] = sorted({transcripts[name][0] for name, _ in place[which]})
            by_gene.update(place["genes" + suffix])
            for member in place[which]:
                holders.setdefault(member, []).append(place)
        for place in among:
            kinds = sorted({transcripts[name][1] for name, _ in place[which]})
            place["gene_types" + suffix] = ",".join(kinds)
            place["places_of_gene" + suffix] = max(
                by_gene[gene] for gene in place["genes" + suffix]
            )
            others = {
                other["place_id"]: other
                for member in place[which]
                for other in holders[member]
                if other is not place
            }
            place["shared_junction_places" + suffix] = len(others)
            gaps = [
                max(
                    0,
                    int(other["start"]) - int(place["end"]) - 1,
                    int(place["start"]) - int(other["end"]) - 1,
                )
                for other in others.values()
                if other["contig"] == place["contig"]
            ]
            place["nearest_shared_junction" + suffix] = min(gaps) if gaps else "."

    described = (
        "gene_types",
        "places_of_gene",
        "shared_junction_places",
        "nearest_shared_junction",
    )
    describe("all", places, "_all_members")
    describe("counted", [place for place in places if place["set_aside"] == "."], "")
    by_contig: dict[str, list[dict]] = {}
    for place in places:
        if place["set_aside"] == ".":
            place["genes"] = ";".join(place["genes"])
        else:
            place.update(dict.fromkeys(("genes", *described), "."))
        by_contig.setdefault(place["contig"], []).append(place)
    lower = total = 0
    for contig, sequence in fasta_records(options.assembly):
        total += len(sequence)
        lower += sum(base.islower() for base in sequence)
        for place in by_contig.pop(contig, ()):
            place["lowercase_place"] = lowercase(sequence, int(place["start"]), int(place["end"]))
            for side in ("left", "right"):
                written = place[f"{side}_flank"] == "ok"
                place[f"lowercase_{side}_flank"] = (
                    lowercase(
                        sequence, int(place[f"{side}_flank_start"]), int(place[f"{side}_flank_end"])
                    )
                    if written
                    else "."
                )
    if by_contig:
        raise SystemExit(f"{options.assembly} has no contig {sorted(by_contig)[0]}")
    if not lower:
        # not soft-masked: a share of 0 would say "no repeat here", which is not known
        for place in places:
            for column in ("lowercase_place", "lowercase_left_flank", "lowercase_right_flank"):
                place[column] = "."
    names = []
    for item in options.alleles:
        name, _, path = item.partition("=")
        if not path:
            raise SystemExit(f"--alleles needs NAME=PATH, and got {item}")
        rows = {row["place_id"]: row for row in read_table(path, {"place_id", "state", "reason"})}
        if set(rows) != {place["place_id"] for place in places}:
            raise SystemExit(f"{path} is not a table of the places of {options.places}")
        for place in places:
            place[f"state_in_{name}"] = rows[place["place_id"]]["state"]
            place[f"reason_in_{name}"] = rows[place["place_id"]]["reason"]
        names.append(name)
    columns = [
        "place_id",
        "contig",
        "start",
        "end",
        "length",
        "set_aside",
        "junctions",
        "junctions_not_set_aside",
        "gene_ids",
        "genes",
        *described,
        *(f"{column}_all_members" for column in described),
        "left_flank",
        "right_flank",
        "lowercase_place",
        "lowercase_left_flank",
        "lowercase_right_flank",
    ]
    columns += [f"{part}_in_{name}" for name in names for part in ("state", "reason")]
    with open(f"{options.prefix}.strata.tsv", "w") as out:
        out.write("\t".join(columns) + "\n")
        for place in places:
            out.write("\t".join(str(place[column]) for column in columns) + "\n")

    def near(gap) -> str:
        if gap == ".":
            return "none_on_the_contig"
        return f"within_{options.near}" if gap <= options.near else f"beyond_{options.near}"

    def tables(classes: dict, among: list[dict]) -> dict:
        found = {}
        for title, of in classes.items():
            table: dict[str, dict] = {}
            for place in among:
                entry = table.setdefault(
                    of(place), {"places": 0, **{name: Counter() for name in names}}
                )
                entry["places"] += 1
                for name in names:
                    entry[name][place[f"state_in_{name}"]] += 1
            found[title] = {
                key: {
                    "places": entry["places"],
                    **{name: {state: entry[name][state] for state in STATES} for name in names},
                }
                for key, entry in sorted(table.items())
            }
        return found

    def by_members(suffix: str) -> dict:
        return {
            "gene_types": lambda place: place["gene_types" + suffix],
            "places_of_gene": lambda place: size_class(place["places_of_gene" + suffix]),
            "nearest_shared_junction": lambda place: near(
                place["nearest_shared_junction" + suffix]
            ),
        }

    for_every_place = {
        "set_aside": lambda place: (
            "not_set_aside" if place["set_aside"] == "." else place["set_aside"]
        ),
        "lowercase_in_the_flanks": masked_class,
    }
    counted = [place for place in places if place["set_aside"] == "."]
    strata = {**tables(for_every_place, places), **tables(by_members(""), counted)}
    summary = {
        "places": len(places),
        "places_not_set_aside": len(counted),
        "assembly_bases": total,
        "soft_masked": "yes" if lower else "no",
        "lowercase_share_of_the_assembly": round(lower / total, 4) if total else 0,
        "near": options.near,
        "other_assemblies": names,
        "strata": strata,
        "strata_all_members": tables(by_members("_all_members"), places),
    }
    with open(f"{options.prefix}.strata.json", "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
