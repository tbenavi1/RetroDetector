#!/usr/bin/env python3
"""Write out the annotated introns that one assembly holds and another one lacks.

    python intron_sequences.py A.at_B.alleles.tsv JUNCTIONS.tsv B.fa OUT_PREFIX

``A.at_B.alleles.tsv`` is a table of ``docs/dev/truth-sets/locus_alleles.py compare``
in which B is the assembly the annotation belongs to, ``JUNCTIONS.tsv`` the junction
table of ``retrodetector prepare-annotation``, and ``B.fa`` that assembly, uncompressed.
It needs Python 3.10 and nothing else.

In run 004, 31 places of the A4 assembly held junctions without their introns where the
reference has the introns, 29 of them at the annotated gene, and 21 of the introns had
one of three lengths. That suggests sequence inserted in the reference strain and
annotated as an intron, which this script does not decide. It writes the introns out so
that they can be aligned to each other and to a library of transposable elements.

Taken are the places in the state ``with_introns`` that are not set aside, and of each
the junctions that are not set aside and whose annotated intron lies between the
flanks in B. Each distinct intron is written once.

``OUT_PREFIX.introns.fa``
    The introns as they lie on the forward strand of B, named ``contig:first-last``.
``OUT_PREFIX.introns.tsv``
    One line per intron: its place in B, strand, and length, the genes, the junctions
    (``transcript:junction``), and the places of A that lack it. ``ends`` is its first
    two and last two bases as the gene reads them, which is ``GT..AG`` for most real
    introns. ``repeat_before`` is the number of bases, up to 30, for which the bases
    just before the intron equal the last bases of the intron, and ``repeat_after`` the
    same for the first bases of the intron and the bases just after it. Sequence that
    was inserted with a duplication of its target site shows as such a repeat at one
    of the two ends, and so does any short repeat by chance, more often the shorter it
    is. ``lowercase`` is the share of soft-masked bases, and ``n_bases`` the number of N.
``OUT_PREFIX.places.tsv``
    One line per place taken, with the number of its introns written, and why none if
    none: no junction of the place has an annotated intron between the flanks.
"""

from __future__ import annotations

import argparse
import csv
import sys

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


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


def repeat(first: str, second: str) -> int:
    """How many bases two stretches of the same length share at their ends."""
    count = 0
    while count < len(first) and count < len(second) and first[-1 - count] == second[-1 - count]:
        count += 1
    return count


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("alleles")
    parser.add_argument("junctions")
    parser.add_argument("assembly")
    parser.add_argument("prefix")
    options = parser.parse_args()
    needed = {"place_id", "members", "members_set_aside", "set_aside", "state"}
    needed |= {"other_contig", "other_start", "other_end", "at_annotated_gene"}
    places = [
        row
        for row in read_table(options.alleles, needed)
        if row["state"] == "with_introns" and row["set_aside"] == "."
    ]
    columns = {"gene_id", "transcript_id", "junction_index", "contig", "strand"}
    annotated = {
        (row["transcript_id"], row["junction_index"]): row
        for row in read_table(options.junctions, columns | {"intron_start", "intron_end"})
    }
    introns: dict[tuple, dict] = {}
    with open(f"{options.prefix}.places.tsv", "w") as out:
        out.write("place_id\tat_annotated_gene\tmembers\tintrons_written\tnote\n")
        for place in places:
            aside = set(members_of(place["members_set_aside"]))
            low, high = int(place["other_start"]), int(place["other_end"])
            written = 0
            for member in members_of(place["members"]):
                row = annotated.get(member)
                if member in aside or row is None or row["contig"] != place["other_contig"]:
                    continue
                first, last = int(row["intron_start"]), int(row["intron_end"])
                if not (low <= first and last <= high):
                    continue
                entry = introns.setdefault(
                    (row["contig"], first, last, row["strand"]),
                    {"genes": set(), "junctions": set(), "places": set()},
                )
                entry["genes"].add(row["gene_id"])
                entry["junctions"].add(f"{member[0]}:{member[1]}")
                entry["places"].add(place["place_id"])
                written += 1
            note = "." if written else "no_annotated_intron_of_the_place_between_the_flanks"
            values = (
                place["place_id"],
                place["at_annotated_gene"],
                place["members"],
                written,
                note,
            )
            out.write("\t".join(map(str, values)) + "\n")
    by_contig: dict[str, list[tuple]] = {}
    for key in introns:
        by_contig.setdefault(key[0], []).append(key)
    header = (
        "intron",
        "contig",
        "first",
        "last",
        "strand",
        "length",
        "genes",
        "junctions",
        "places",
        "ends",
        "repeat_before",
        "repeat_after",
        "lowercase",
        "n_bases",
    )
    lines = []
    with open(f"{options.prefix}.introns.fa", "w") as fasta:
        for contig, sequence in fasta_records(options.assembly):
            for key in sorted(by_contig.pop(contig, ())):
                _, first, last, strand = key
                if last > len(sequence):
                    raise SystemExit(
                        f"{contig} has {len(sequence)} bases, and an intron ends at {last}"
                    )
                bases = sequence[first - 1 : last]
                name = f"{contig}:{first}-{last}"
                fasta.write(f">{name}\n{bases}\n")
                upper = bases.upper()
                read = upper if strand == "+" else upper.translate(COMPLEMENT)[::-1]
                before = sequence[max(0, first - 31) : first - 1].upper()
                after = sequence[last : last + 30].upper()
                entry = introns[key]
                lines.append(
                    (
                        name,
                        contig,
                        first,
                        last,
                        strand,
                        len(bases),
                        ",".join(sorted(entry["genes"])),
                        ",".join(sorted(entry["junctions"])),
                        ",".join(sorted(entry["places"])),
                        f"{read[:2]}..{read[-2:]}",
                        repeat(before, upper[-len(before) :] if before else ""),
                        repeat(upper[:30][::-1], after[: len(upper[:30])][::-1]),
                        f"{sum(base.islower() for base in bases) / len(bases):.3f}",
                        upper.count("N"),
                    )
                )
    if by_contig:
        raise SystemExit(f"{options.assembly} has no contig {sorted(by_contig)[0]}")
    with open(f"{options.prefix}.introns.tsv", "w") as out:
        out.write("\t".join(header) + "\n")
        for line in lines:
            out.write("\t".join(map(str, line)) + "\n")
    print(f"{len(places)} places, {len(lines)} introns written", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
