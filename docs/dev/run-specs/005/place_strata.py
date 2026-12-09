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

``OUT_PREFIX.strata.tsv`` has one line per place:

``gene_types``
    What the annotation calls the genes of the place's transcripts (``gene_type`` of the
    transcript table), joined by a comma.
``places_of_gene``
    How many places of this table name the same gene, for the gene of this place that
    has the most. A gene with many places is a repeat, a family, or a gene with many
    copies.
``shared_junction_places`` and ``nearest_shared_junction``
    How many other places hold a junction of this place, and how many bases lie between
    this place and the nearest of them on the same contig (a dot if none is on the
    contig). Two places with the same junction close together are candidates for copies
    in tandem.
``lowercase_place``, ``lowercase_left_flank``, ``lowercase_right_flank``
    The share of lowercase bases, which is soft-masked sequence where the assembly file
    has it. A dot for a flank that was not written.
``state_in_NAME`` and ``reason_in_NAME``
    From each alleles table.

``OUT_PREFIX.strata.json`` counts the places in each class of each of these, and for
each class the states in each other assembly. ``lowercase_share_of_the_assembly`` says
whether the file is soft-masked at all. If it is 0, the three lowercase columns say
nothing.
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


def size_class(count: int) -> str:
    for limit, name in ((1, "1"), (5, "2-5"), (20, "6-20")):
        if count <= limit:
            return name
    return "21+"


def masked_class(place: dict) -> str:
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
    gene_type = {
        row["transcript_id"]: row["gene_type"] or "not_given"
        for row in read_table(options.transcripts, {"transcript_id", "gene_type"})
    }
    by_gene = Counter(gene for place in places for gene in set(place["gene_ids"].split(";")))
    holders: dict[tuple, list[dict]] = {}
    for place in places:
        for member in members_of(place["members"]):
            holders.setdefault(member, []).append(place)
    by_contig: dict[str, list[dict]] = {}
    for place in places:
        members = members_of(place["members"])
        missing = sorted({name for name, _ in members if name not in gene_type})
        if missing:
            raise SystemExit(f"{options.transcripts} has no transcript {missing[0]}")
        place["gene_types"] = ",".join(sorted({gene_type[name] for name, _ in members}))
        place["places_of_gene"] = max(by_gene[gene] for gene in place["gene_ids"].split(";"))
        others = {
            other["place_id"]: other
            for member in members
            for other in holders[member]
            if other is not place
        }
        place["shared_junction_places"] = len(others)
        gaps = [
            max(
                0,
                int(other["start"]) - int(place["end"]) - 1,
                int(place["start"]) - int(other["end"]) - 1,
            )
            for other in others.values()
            if other["contig"] == place["contig"]
        ]
        place["nearest_shared_junction"] = min(gaps) if gaps else "."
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
        "gene_types",
        "places_of_gene",
        "shared_junction_places",
        "nearest_shared_junction",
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

    def near(place: dict) -> str:
        gap = place["nearest_shared_junction"]
        if gap == ".":
            return "none_on_the_contig"
        return f"within_{options.near}" if gap <= options.near else f"beyond_{options.near}"

    classes = {
        "set_aside": lambda place: (
            "not_set_aside" if place["set_aside"] == "." else place["set_aside"]
        ),
        "gene_types": lambda place: place["gene_types"],
        "places_of_gene": lambda place: size_class(place["places_of_gene"]),
        "nearest_shared_junction": near,
        "lowercase_in_the_flanks": masked_class,
    }
    strata = {}
    for title, of in classes.items():
        table: dict[str, dict] = {}
        for place in places:
            entry = table.setdefault(
                of(place), {"places": 0, **{name: Counter() for name in names}}
            )
            entry["places"] += 1
            for name in names:
                entry[name][place[f"state_in_{name}"]] += 1
        strata[title] = {
            key: {
                "places": entry["places"],
                **{name: {state: entry[name][state] for state in STATES} for name in names},
            }
            for key, entry in sorted(table.items())
        }
    summary = {
        "places": len(places),
        "assembly_bases": total,
        "lowercase_share_of_the_assembly": round(lower / total, 4) if total else 0,
        "near": options.near,
        "other_assemblies": names,
        "strata": strata,
    }
    with open(f"{options.prefix}.strata.json", "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
