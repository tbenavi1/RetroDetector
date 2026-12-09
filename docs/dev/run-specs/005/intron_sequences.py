#!/usr/bin/env python3
"""Write out the introns that one assembly holds where another one has the exons
joined, as the alignments show them.

    python intron_sequences.py A.at_B.alleles.tsv JUNCTIONS.tsv B.fa OUT_PREFIX

    python intron_sequences.py OLD.alleles.tsv JUNCTIONS.tsv B.fa OUT_PREFIX \\
        --legacy-places OLD.places.tsv --legacy-rows OLD_B.junctions.tsv

``A.at_B.alleles.tsv`` is a table of ``docs/dev/truth-sets/locus_alleles.py compare``
in which B is the assembly the annotation belongs to, ``JUNCTIONS.tsv`` the junction
table of ``retrodetector prepare-annotation``, and ``B.fa`` that assembly, uncompressed.
It needs Python 3.10, and for the second form it loads ``locus_alleles.py`` from this
checkout.

In run 004, 31 places of the A4 assembly held junctions without their introns where the
reference has the introns, 29 of them at the annotated gene, and 21 of the introns had
one of three lengths. That suggests sequence inserted in the reference strain and
annotated as an intron, which this script does not decide. It writes the introns out so
that they can be aligned to each other and to a library of transposable elements.

**What is written is what was seen, and never the annotation.** A place is in the
state ``with_introns`` because B has rows of the place's junctions with their introns
where the place would lie. Those rows are the evidence, and the alleles table lists
them (``other_rows``). Taken are the places in that state that are not set aside, and
of each the rows in the state ``intron_like``. The intron of a row is the stretch of B
between its two positions, as the alignment shows it. The annotation is only compared
with it:

``annotated``
    The stretch is the annotated intron of that junction, on its contig and strand.
``shifted``
    The stretch overlaps the annotated intron of that junction on its contig and
    strand, and one or both of its ends differ. ``start_difference`` and
    ``end_difference`` say by how many bases.
``elsewhere``
    The stretch does not overlap the annotated intron of that junction, or lies on
    another contig or strand: a duplicate that kept its introns, for example.

``OUT_PREFIX.links.tsv``
    The evidence, one line per place, junction, and row: where the row has the intron,
    on which strand, where the annotation has it, and which of the three it is.
``OUT_PREFIX.introns.fa``
    Each distinct stretch once, as it lies on the forward strand of B, named
    ``contig:first-last``. A stretch is one stretch whatever strand its rows are on.
``OUT_PREFIX.introns.tsv``
    One line per stretch, under the same name: the strands of its rows, its length,
    ``match`` (every kind among its rows), the genes, the junctions
    (``transcript:junction``), the number of lines it has in the links table
    (``links``), and the places of A. ``ends`` is its first two and last two bases as a
    gene on that strand reads them, which is ``GT..AG`` for most real introns, given
    for each strand. ``repeat_before`` is the number of bases, up to 30, for which the
    bases just before the stretch equal its last bases, and ``repeat_after`` the same
    for its first bases and the bases just after it. Sequence that was inserted with a
    duplication of its target site shows as such a repeat at one of the two ends, and
    so does any short repeat by chance, more often the shorter it is. ``lowercase`` is
    the share of soft-masked bases, and ``n_bases`` the number of N.
``OUT_PREFIX.places.tsv``
    One line per place taken: ``at_annotated_gene`` as the alleles table has it, the
    number of distinct stretches (``introns``), the number of lines in the links table
    (``links``), the stretches by kind, and their names.
``OUT_PREFIX.introns.json``
    The counts.

``at_annotated_gene`` of the alleles table is ``yes`` when one row or more of the place
is ``annotated``. It says nothing about the other rows of the place, which is why each
row has its own line here. The script ends with an error, after it has written its
tables, if a place's flag and its rows disagree.

**A table from before these columns** (``--legacy-places`` and ``--legacy-rows``). The
tables of run 004 do not list the rows, and they have no junctions set aside. For such
a table the rows are found again as that run found them, by the same function:
``OLD_B.junctions.tsv`` is the junction table of B from that run, and
``OLD.places.tsv`` the places table of A, which gives each place's strands and its
flanks. A row counts when it lies where the place would lie, with ``--same-tolerance``
bases of slack (30, as the summary of run 004 says), on a strand of the place, turned
if the flanks lie reversed. Where the place would lie follows from the two margins
between the place and its flanks. The old table gives them only when no flank was
clipped at its end toward the place, which it shows by ``source_span``. A place with a
clipped flank gets no intron and the note ``margins_not_known``. For every other place
the rows found are checked against the two counts of the old table
(``other_junctions_with_intron`` and ``other_junctions_without_intron``), and the
script ends with an error if they differ. Every place in the state is taken, with all
of its junctions, as the old table has it.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import sys
from collections import Counter
from pathlib import Path

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
LOCUS = Path(__file__).resolve().parents[2] / "truth-sets" / "locus_alleles.py"
KINDS = ("annotated", "shifted", "elsewhere")


def load_locus():
    spec = importlib.util.spec_from_file_location("locus_alleles", LOCUS)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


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


def rows_listed(place: dict) -> list[tuple]:
    """The rows that the comparison counted for a place, from ``other_rows``."""
    rows = []
    for entry in place["other_rows"].split(";") if place["other_rows"] != "." else ():
        try:
            member, state, left, right, strand = entry.rsplit("|", 4)
            name, _, index = member.rpartition(":")
            rows.append(((name, index), (int(left), int(right)), state, strand))
        except ValueError:
            raise SystemExit(
                f"{place['place_id']}: cannot read the row {entry!r} of other_rows"
            ) from None
    return rows


def legacy_rows(place: dict, old: dict, rows: dict, locus, slack: int) -> tuple[list, str]:
    """(the rows that the old comparison counted for a place, a note)."""
    inner = int(old["right_flank_start"]) - int(old["left_flank_end"]) - 1
    if int(place["source_span"]) != inner:
        # a flank was clipped at its end toward the place, and the table does not say
        # which one, so where the place would lie is not known to the base
        return [], "margins_not_known"
    margins = (
        int(old["start"]) - int(old["left_flank_end"]) - 1,
        int(old["right_flank_start"]) - int(old["end"]) - 1,
    )
    strands = set(old["strands"])
    if place["other_strand"] == "-":
        margins = margins[::-1]
        strands = {"-" if strand == "+" else "+" for strand in strands}
    low, high = int(place["other_start"]), int(place["other_end"])
    members = members_of(place["members"])
    _between, counted = locus.rows_of_place(
        members,
        dict.fromkeys(members, strands),
        rows,
        place["other_contig"],
        (low, high),
        (low + margins[0] - slack, high - margins[1] + slack),
    )
    found = tuple(
        str(len({member for member, _p, state, _s in counted if state == wanted}))
        for wanted in ("intron_like", "no_intron")
    )
    listed = (place["other_junctions_with_intron"], place["other_junctions_without_intron"])
    return counted, "." if found == listed else "rows_differ_from_the_table"


def repeat(first: str, second: str) -> int:
    """How many bases two stretches of the same length share at their ends."""
    count = 0
    while count < len(first) and count < len(second) and first[-1 - count] == second[-1 - count]:
        count += 1
    return count


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("alleles")
    parser.add_argument("junctions")
    parser.add_argument("assembly")
    parser.add_argument("prefix")
    parser.add_argument("--legacy-places")
    parser.add_argument("--legacy-rows")
    parser.add_argument("--same-tolerance", type=int, default=30)
    options = parser.parse_args()
    legacy = bool(options.legacy_places or options.legacy_rows)
    if legacy and not (options.legacy_places and options.legacy_rows):
        parser.error("--legacy-places and --legacy-rows are given together")
    needed = {"place_id", "members", "state", "other_contig", "other_start", "other_end"}
    needed |= {"other_strand", "at_annotated_gene"}
    if legacy:
        needed |= {"source_span", "other_junctions_with_intron", "other_junctions_without_intron"}
        places = [
            row for row in read_table(options.alleles, needed) if row["state"] == "with_introns"
        ]
        columns = {"place_id", "start", "end", "strands", "left_flank_end", "right_flank_start"}
        old_places = {row["place_id"]: row for row in read_table(options.legacy_places, columns)}
        missing = [place["place_id"] for place in places if place["place_id"] not in old_places]
        if missing:
            raise SystemExit(f"{options.legacy_places} has no place {missing[0]}")
        wanted = {member for place in places for member in members_of(place["members"])}
        columns = {"transcript_id", "junction_index", "contig", "strand", "left_position"}
        old_rows: dict[tuple, list[tuple]] = {}
        for row in read_table(options.legacy_rows, columns | {"right_position", "state"}):
            member = (row["transcript_id"], row["junction_index"])
            if member in wanted:
                positions = (int(row["left_position"]), int(row["right_position"]))
                old_rows.setdefault(member, []).append(
                    (row["contig"], positions, row["state"], row["strand"])
                )
        locus = load_locus()
    else:
        needed |= {"members_set_aside", "set_aside", "other_rows"}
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
    links = []
    place_lines = []
    notes: Counter = Counter()
    for place in places:
        if legacy:
            counted, note = legacy_rows(
                place, old_places[place["place_id"]], old_rows, locus, options.same_tolerance
            )
        else:
            counted, note = rows_listed(place), "."
        kinds_of: dict[tuple, set[str]] = {}
        lines = 0
        for member, positions, state, strand in counted:
            if state != "intron_like":
                continue
            own = annotated.get(member)
            if own is None:
                raise SystemExit(
                    f"{options.junctions} has no junction {member[1]} of {member[0]}. "
                    "It must be the table the rows were made with."
                )
            # the bases of B between the base before the junction and the base after it
            first, last = min(positions) + 1, max(positions) - 1
            if last < first:
                raise SystemExit(f"{place['place_id']}: a row with an intron of no bases")
            start, end = int(own["intron_start"]), int(own["intron_end"])
            same_strand = own["contig"] == place["other_contig"] and own["strand"] == strand
            if same_strand and (first, last) == (start, end):
                kind = "annotated"
            elif same_strand and first <= end and last >= start:
                kind = "shifted"
            else:
                kind = "elsewhere"
            key = (place["other_contig"], first, last)
            entry = introns.setdefault(
                key,
                {"genes": set(), "junctions": set(), "places": set(), "strands": set(), "links": 0},
            )
            entry["genes"].add(own["gene_id"])
            entry["junctions"].add(f"{member[0]}:{member[1]}")
            entry["places"].add(place["place_id"])
            entry["strands"].add(strand)
            entry.setdefault("kinds", set()).add(kind)
            entry["links"] += 1
            kinds_of.setdefault(key, set()).add(kind)
            lines += 1
            links.append(
                (
                    place["place_id"],
                    *member,
                    own["gene_id"],
                    f"{key[0]}:{first}-{last}",
                    key[0],
                    first,
                    last,
                    strand,
                    kind,
                    own["contig"],
                    start,
                    end,
                    own["strand"],
                    first - start if kind == "shifted" else ".",
                    last - end if kind == "shifted" else ".",
                )
            )
        exact = any("annotated" in kinds for kinds in kinds_of.values())
        if note == "." and place["at_annotated_gene"] in ("yes", "no"):
            if (place["at_annotated_gene"] == "yes") != exact:
                note = "at_annotated_gene_differs_from_the_rows"
        if note == "." and not kinds_of:
            note = "no_row_with_an_intron"
        notes[note] += 1
        place_lines.append(
            (
                place["place_id"],
                place["at_annotated_gene"],
                place["members"],
                len(kinds_of),
                lines,
                *(sum(kind in kinds for kinds in kinds_of.values()) for kind in KINDS),
                ",".join(f"{contig}:{first}-{last}" for contig, first, last in sorted(kinds_of))
                or ".",
                note,
            )
        )
    with open(f"{options.prefix}.places.tsv", "w") as out:
        header = ("place_id", "at_annotated_gene", "members", "introns", "links")
        out.write("\t".join((*header, *KINDS, "names", "note")) + "\n")
        for line in place_lines:
            out.write("\t".join(map(str, line)) + "\n")
    with open(f"{options.prefix}.links.tsv", "w") as out:
        header = ("place_id", "transcript_id", "junction_index", "gene_id", "intron", "contig")
        header += ("first", "last", "strand", "match", "annotated_contig", "annotated_start")
        header += ("annotated_end", "annotated_strand", "start_difference", "end_difference")
        out.write("\t".join(header) + "\n")
        for line in links:
            out.write("\t".join(map(str, line)) + "\n")
    by_contig: dict[str, list[tuple]] = {}
    for key in introns:
        by_contig.setdefault(key[0], []).append(key)
    header = (
        "intron",
        "contig",
        "first",
        "last",
        "strands",
        "length",
        "match",
        "genes",
        "junctions",
        "links",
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
                _, first, last = key
                if last > len(sequence):
                    raise SystemExit(
                        f"{contig} has {len(sequence)} bases, and an intron ends at {last}"
                    )
                bases = sequence[first - 1 : last]
                name = f"{contig}:{first}-{last}"
                fasta.write(f">{name}\n{bases}\n")
                upper = bases.upper()
                entry = introns[key]
                strands = sorted(entry["strands"])
                reads = [upper if s == "+" else upper.translate(COMPLEMENT)[::-1] for s in strands]
                before = sequence[max(0, first - 31) : first - 1].upper()
                after = sequence[last : last + 30].upper()
                lines.append(
                    (
                        name,
                        contig,
                        first,
                        last,
                        ",".join(strands),
                        len(bases),
                        ",".join(kind for kind in KINDS if kind in entry["kinds"]),
                        ",".join(sorted(entry["genes"])),
                        ",".join(sorted(entry["junctions"])),
                        entry["links"],
                        ",".join(sorted(entry["places"])),
                        ",".join(f"{read[:2]}..{read[-2:]}" for read in reads),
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
    by_kind = Counter(line[9] for line in links)
    summary = {
        "alleles": options.alleles,
        "legacy": legacy,
        "places": len(places),
        "introns": len(lines),
        "links": len(links),
        "links_by_match": {kind: by_kind[kind] for kind in KINDS},
        "introns_by_match": dict(sorted(Counter(line[6] for line in lines).items())),
        "places_by_note": dict(sorted(notes.items())),
    }
    with open(f"{options.prefix}.introns.json", "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    print(
        f"{len(places)} places, {len(lines)} introns written, {len(links)} links", file=sys.stderr
    )
    wrong = notes["at_annotated_gene_differs_from_the_rows"] + notes["rows_differ_from_the_table"]
    if wrong:
        raise SystemExit(
            f"{wrong} places do not fit their line of {options.alleles}. "
            f"See the notes of {options.prefix}.places.tsv."
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
