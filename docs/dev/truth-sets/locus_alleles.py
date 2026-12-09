#!/usr/bin/env python3
"""Say what another assembly holds at the places where one assembly has a junction
without its intron.

``assembly_junctions.py`` reports, for one assembly, where each annotated junction lies
without its intron. It cannot say whether a second assembly lacks a copy or only was not
searched well, and on an assembly without annotation it cannot tell a copy elsewhere
from an intron that was lost at the gene itself. This script answers both with the
flanks of each place: the sequence on either side of it, looked up in the other
assembly, together with what lies between them there. It needs Python 3.10 and nothing
else. The aligner is run by hand between its
two steps.

Step 1, the places of assembly A and their flanks::

    python docs/dev/truth-sets/locus_alleles.py places A.junctions.tsv A.fa A

writes ``A.places.tsv`` and ``A.flanks.fa``. ``A.junctions.tsv`` is the table of
``assembly_junctions.py`` for that assembly.

Step 2, the flanks aligned to their own assembly and to the other one, B::

    minimap2 -a --eqx -x asm20 -s 100 -P A.fa A.flanks.fa > A.flanks.on_A.sam
    minimap2 -a --eqx -x asm20 -s 100 -P B.fa A.flanks.fa > A.flanks.on_B.sam

    python docs/dev/truth-sets/locus_alleles.py compare A.places.tsv A_at_B \\
        --own-sam A.flanks.on_A.sam --other-sam A.flanks.on_B.sam \\
        --source-assembly A.fa --other-assembly B.fa \\
        --other-junctions B.junctions.tsv \\
        --other-places B.places.tsv --annotation JUNCTIONS.tsv

writes ``A_at_B.alleles.tsv`` and ``A_at_B.summary.json``. ``--eqx`` is needed for the
identity of a flank. ``-P`` keeps every chain, so that a flank with several placements
shows them: without it minimap2 drops an alignment that scores under 0.8 of the best
one, and a second copy of half a flank is then not written. ``-s 100`` lowers the score
an alignment needs. The assembly presets ask for 200, which a flank of a few hundred
bases with some differences does not reach.
``B.junctions.tsv`` is the table of ``assembly_junctions.py`` for assembly B, made with
the same annotation and settings as the one for A. ``--other-places`` is the table of
step 1 for assembly B. ``--annotation`` is the junction table of ``retrodetector
prepare-annotation``, given when B is the assembly the annotation belongs to.

*place*
    A stretch of assembly A that holds one or more junctions without their introns:
    the stretch around such a junction that an alignment of the transcript covers
    without a large skip (``block_start`` to ``block_end`` of the junction table). For a
    copy this is the copy, as far as it is aligned. For an intron that was lost at the
    gene, it is the two exons that now lie side by side. Stretches that overlap on the
    assembly are one place, with every transcript and junction in ``members``, written
    ``transcript:junction,junction`` and joined by ``;``. ``member_strands`` is written
    the same way and gives, in place of each junction's number, the strand of its rows
    in the place (``+``, ``-``, or ``+-``). ``member_introns`` gives the annotated
    length of its intron. ``junctions`` and ``introns`` describe the place by the
    transcript with the most junctions in it: their number, and the annotated length
    of their introns together. Nothing is decided from those two.
    ``junctions_with_introns_in_alignment`` is 0 when the alignments show no junction
    with its intron, as for a copy, and more for an intron lost at a gene that has
    other introns.

*set aside*
    ``assembly_junctions.py`` sets a junction aside when one of its two exons has fewer
    than 20 bases, because an aligner often shows such a junction without its intron
    where the intron is there (see that script). Nothing the junction table holds is
    lost from view here, and no such row decides anything about a place that counts.

    A place is made by the rows that are not set aside, and by those alone: they give
    it its two ends, its flanks, and its strand. A row that is set aside and overlaps
    such a place is named with it (in ``members``, and again in ``members_set_aside``)
    and changes nothing about it. It does not lengthen the place, it cannot join two
    places into one, and its strand is not the place's. ``junctions_not_set_aside``
    counts the junctions that make the place, for the transcript that has the most of
    them, and ``set_aside`` is a dot.

    The rows that are set aside and overlap no such place make places among themselves,
    with ``short_adjacent_exon`` in ``set_aside``. Such a place is compared like any
    other, and its line says what was found, but it is not a place to count: at the
    gene itself, most such places are errors of the aligner.

    Step 2 asks the other assembly about the junctions that are not set aside only,
    when the place has any.

*flanks*
    ``--flank`` bases (500) on each side of the place, starting ``--margin`` bases (150)
    away from it, so that a poly-A tail and a target-site duplication lie between the
    place and its flanks and not in them. A flank that would be shorter than
    ``--min-flank`` (300) at the end of a contig, or that holds an N, is not written,
    and its status says why (``contig_end`` or ``gap``).

*placing a flank*
    A flank is placed where an alignment covers at least ``--min-placed`` of its bases
    (200) at an identity of at least ``--min-identity`` (0.9), with insertions and
    deletions counted, and reaches the end of the flank that lies toward the place, to
    within ``--max-inner-clip`` bases (20). The far end may be left out, since another
    insertion in one of the two assemblies can lie there. The flank must be placed
    exactly once: no other alignment at an identity of ``--rival-identity`` (0.8) or
    more may cover ``--rival-share`` (half) of the same flank bases. The same is asked
    in assembly A itself, where the one placement must be the flank's own. A flank that
    lies inside a copy, or in a repeat, fails there.

    "Once" means: once among the alignments that minimap2 writes with the options
    above. A second copy is written when the seeds of the preset find it (exact
    stretches of 19 bases) and its alignment scores 100, with 1 for a match and -4 for
    a mismatch. That is about 250 bases at 88% identity, or 500 at 84%. A second copy
    that is shorter or more diverged than that is not seen, whatever
    ``--rival-identity`` says, and the place is judged as if the flank lay once.

*state*, what assembly B holds between the two flanks. Three things are asked, and a
state is given only when they agree:

*size*
    The number of bases between the flanks in B, against the number in A.
    ``size_fits`` lists every state that the number fits, and can list two.
    ``occupied``: as many bases as A, within ``--same-tolerance`` (30, or 5% of the
    place if that is more). ``with_introns``: as many as A and the annotated introns of
    one transcript's junctions in the place together, within 20% of the introns or 20
    bases, plus the tolerance. Each transcript is tried by itself, and only if it has
    a junction here that is not set aside. A junction of the same transcript that is
    set aside may lack its intron in A or only seem to, so its intron is tried both
    added and left out. The introns of one transcript are never added to another's.
    ``empty``: fewer than A by about the length of the place. The difference
    may be up to ``--max-extra`` bases more than the place (200, for a poly-A tail and a
    target-site duplication that B lacks as well), and up to ``--max-overhang`` bases
    less (100, since the alignment that defines the place can run on past the end of a
    copy), beyond the tolerance. It must be at least ``--min-length`` bases (60), since
    a smaller one cannot be told from "occupied".
*sequence*
    Whether the bases of the place lie between the flanks in B. ``shared_sequence`` is
    the share of the place's words of ``--word`` bases (15) that are found there, on
    the strand the flanks give. ``shared_without_overhang`` is the lowest such share
    over the stretches of the place that leave out ``--max-overhang`` bases at its two
    ends together, for the bases past the end of a copy, which an empty site holds too.
    A share of ``--min-shared`` (0.5) or more says that the place's sequence is there,
    and ``--max-shared-empty`` (0.1) or less, without the overhang, that it is not.
*junctions*
    What ``assembly_junctions.py`` found in B for the junctions of the place, where the
    place would lie in B. That is known from the flanks: the place lies as far from each
    flank in B as in A. ``other_junctions_without_intron`` and
    ``other_junctions_with_intron`` count the junctions of ``members`` that have such a
    row there, with both bases at the junction inside that stretch (``--same-tolerance``
    bases of slack) and on the strand that the flanks give. A row between the flanks
    and outside it does not count for the place. That is how the parent gene is kept
    apart when it lies next to a copy, in the margin. The strand is asked of each
    junction for itself: a row counts when it lies on the strand that this junction
    has in A, turned if the flanks lie reversed in B. Junctions that are set aside are
    not counted in either column when the place has others. Their rows cannot say that
    B holds the place or the gene. They can still keep a place from being called
    ``empty``, for which no row of any junction of the place may lie between the flanks.

    The last four columns hold what was asked and what was found, so that a later step
    can use the same evidence and need not work it out again. ``other_counted_start``
    and ``other_counted_end`` give the stretch of B in which a row counts for the
    place: where the place would lie, with the slack. ``other_member_strands`` gives
    the strand on which each junction was asked for, written like ``member_strands``.
    ``other_rows`` lists the rows that were counted, in every state, each as
    ``transcript:junction|state|left_position|right_position|strand`` and joined by
    ``;``. The two positions are those of the junction table of B: the base before
    the junction and the base after it, so that the bases between them are the intron
    as the alignment shows it in B. All four are a dot when the flanks give no stretch.

    ``occupied``
        The size fits, the sequence is there, and B has junctions of the place without
        their introns where the place would lie, and none with. B holds the place too.
        ``other_places`` names the places of B that lie between the flanks, when
        ``--other-places`` is given, and is ``.`` when there are none.
    ``with_introns``
        The size fits, the sequence is there, and B has junctions of the place with
        their introns between the flanks, and none without. The size must fit the
        introns of a transcript that has such a junction there. B holds the same exons with
        their introns: in A the introns were lost at this locus, or B has them at a
        duplicate that kept them.
    ``empty``
        B has nothing where A has the place. Fewer bases alone do not show that, since
        bases can be missing beside a copy that is still there. All of this is asked:
        the size fits. No word of the place is found between the flanks, the overhang
        aside. B has no row of the junction script for a junction of the place anywhere
        between the flanks, in any state, and no place of its own there
        (``--other-places``), and no gap. And B between the flanks is A between the
        flanks with one stretch left out, and that stretch is the place:
        ``one_stretch_left_out`` is the score of aligning B to the start of A from the
        left flank and to the end of A from the right flank, as a share of the bases
        of B (1 when every base matches, with -1 for a mismatch or a base without a
        partner), and must be ``--min-explained`` (0.8) or more.
        ``left_out_in_source`` is the stretch of A that is left out. Of the place, at
        most ``--max-overhang`` bases may lie outside it, and never so many that fewer
        than ``--min-length`` bases of the place are left out. Beside the place, at
        most ``--max-extra`` bases may be left out with it.

        The stretch must be the place however it is laid. Where A holds the same
        sequence twice side by side and B holds it once, either copy can be the one
        that B lacks, and the flanks cannot say which. So every way of laying the
        stretch that scores within ``--same-score`` points (10) of the best one must
        take away at least half of the place. ``left_out_could_start`` gives the
        lowest and the highest first base of the stretch among them. A few bases
        between them are a breakpoint that can be written in several ways, as at a
        duplicated target site. The length of the place between them is a second copy
        beside it, and the state is ``unresolved``.
    ``unresolved``
        Both flanks are placed, and the three do not agree. ``reason`` says how:
        ``size_differs`` (the size fits no state, and nothing of the place is there),
        ``other_sequence_of_the_same_size``,
        ``sequence_in_other_without_junction_rows``,
        ``junction_rows_in_other_beside_where_the_place_would_lie``,
        ``only_junctions_that_are_set_aside_in_other`` (the sequence is there, and the
        only rows where the place would lie are of junctions at a short exon),
        ``part_of_the_sequence_at_an_empty_site``,
        ``junction_rows_at_an_empty_site``,
        ``only_set_aside_junction_rows_at_an_empty_site`` (the same, when every such
        row is of a junction at a short exon, so that it can be counted how often
        these rows alone keep a site from being called empty),
        ``not_the_source_with_one_stretch_left_out``,
        ``bases_left_out_beside_the_place``,
        ``the_place_or_the_same_sequence_beside_it``,
        ``junctions_in_other_and_size_differs``,
        ``junctions_in_other_and_sequence_differs``,
        ``introns_in_other_and_size_differs``,
        ``introns_in_other_and_size_fits_another_transcript`` (the size fits the
        introns of one transcript, and the rows with introns are of another),
        ``introns_in_other_and_sequence_differs``,
        ``junctions_with_and_without_introns_in_other``,
        ``place_in_other_at_empty_site``, or ``place_too_short_to_compare`` (shorter
        than a word). Or the two placements do not fit each other:
        ``flanks_on_different_contigs``, ``flanks_on_different_strands``, or
        ``flanks_out_of_order``.
    ``unknown``
        B cannot be judged at this place. A flank is missing or cannot be placed once:
        ``reason`` names the first problem found, with ``left`` or ``right``:
        ``flank_at_contig_end``, ``flank_with_gap``, ``flank_not_placed_in_source``,
        ``flank_not_unique_in_source``, ``flank_not_placed``, or ``flank_not_unique``.
        Or an N lies between the flanks, in B (``gap_between_flanks``) or in A
        (``gap_between_flanks_in_source``): missing sequence is not an empty site.

    A place that is not found in B is thereby **not** known to be absent from B.
    Only ``empty`` says that, and only for this one site.

``other_contig``, ``other_start``, and ``other_end`` give the stretch of B between the
flanks. ``other_span`` counts the bases of B between the last aligned base of the left
flank and the first aligned base of the right one, and ``source_span`` the bases of A
between the same two bases.

``at_annotated_gene`` says, with ``--annotation``, whether B holds a junction of the
place with its intron, where the place would lie, exactly where the annotation has that
intron and on its strand: ``yes`` for an intron lost at the gene, and ``no`` for a copy
elsewhere, also when it lies next to its parent gene. It is ``.`` without
``--annotation``, when the state is ``unknown`` for want of a flank, and when no
junction of the place is in the annotation table.

All thresholds are trial settings, chosen on simulated genomes. They are compared in
``docs/dev/benchmarks/locus_matching.py``.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path

PLACE_COLUMNS = (
    "place_id",
    "assembly",
    "contig",
    "start",
    "end",
    "length",
    "strands",
    "gene_ids",
    "members",
    "member_strands",
    "members_set_aside",
    "set_aside",
    "junctions",
    "junctions_not_set_aside",
    "introns",
    "member_introns",
    "junctions_with_introns_in_alignment",
    "at_annotated_locus",
    "left_flank",
    "left_flank_start",
    "left_flank_end",
    "right_flank",
    "right_flank_start",
    "right_flank_end",
)
ALLELE_COLUMNS = (
    "place_id",
    "assembly",
    "contig",
    "start",
    "end",
    "length",
    "gene_ids",
    "members",
    "member_strands",
    "members_set_aside",
    "set_aside",
    "junctions",
    "junctions_not_set_aside",
    "introns",
    "member_introns",
    "junctions_with_introns_in_alignment",
    "at_annotated_locus",
    "state",
    "reason",
    "other_contig",
    "other_start",
    "other_end",
    "other_strand",
    "source_span",
    "other_span",
    "size_fits",
    "shared_sequence",
    "shared_without_overhang",
    "one_stretch_left_out",
    "left_out_in_source",
    "left_out_could_start",
    "other_junctions_without_intron",
    "other_junctions_with_intron",
    "other_places",
    "at_annotated_gene",
    "other_counted_start",
    "other_counted_end",
    "other_member_strands",
    "other_rows",
)
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def read_table(path: str, needed: set[str]) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        lines = (line for line in handle if not line.startswith("#"))
        reader = csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = needed - set(reader.fieldnames or ())
        if missing:
            raise SystemExit(f"{path}: missing columns {', '.join(sorted(missing))}")
        return list(reader)


# ---- step 1: places and flanks


def merged(pieces: list[dict]) -> list[dict]:
    """Stretches that overlap on a contig, joined into one, each with its pieces."""
    places: list[dict] = []
    for piece in sorted(pieces, key=lambda piece: (piece["contig"], piece["start"], piece["end"])):
        last = places[-1] if places else None
        if last and last["contig"] == piece["contig"] and piece["start"] <= last["end"]:
            last["end"] = max(last["end"], piece["end"])
            last["pieces"].append(piece)
        else:
            places.append(
                {
                    "contig": piece["contig"],
                    "start": piece["start"],
                    "end": piece["end"],
                    "pieces": [piece],
                    "named": [],
                }
            )
    return places


def written(junctions: dict[str, dict[int, object]], value=None) -> str:
    """``transcript:1,2;other:3`` for junctions by transcript. With ``value``, what it
    gives for each junction is written in place of the junction's number."""
    if not junctions:
        return "."
    return ";".join(
        f"{name}:{','.join(str(value(found[i]) if value else i) for i in sorted(found))}"
        for name, found in sorted(junctions.items())
    )


def places_of(rows: list[dict[str, str]]) -> list[dict]:
    """Group the rows without their intron into places, merged where they overlap.

    Only rows that are not set aside make a place, and give it its ends and its strand.
    A row that is set aside and overlaps such a place is named with it and changes
    nothing about it: it cannot join two places into one, and it cannot lend the place
    a strand. The rows that are set aside and overlap no such place make places among
    themselves, which are marked.
    """
    pieces = []
    for row in rows:
        if row["state"] != "no_intron":
            continue
        pieces.append(
            {
                "contig": row["contig"],
                "start": int(row["block_start"]),
                "end": int(row["block_end"]),
                "strand": row["strand"],
                "gene_id": row["gene_id"],
                "transcript_id": row["transcript_id"],
                "index": int(row["junction_index"]),
                "intron": int(row["intron_length"]),
                "with_introns": int(row["alignment_intron_like"]),
                "at_annotated_locus": row["at_annotated_locus"],
                "set_aside": row["set_aside"] != ".",
            }
        )
    places = merged([piece for piece in pieces if not piece["set_aside"]])
    by_contig: dict[str, list[dict]] = {}
    for place in places:
        by_contig.setdefault(place["contig"], []).append(place)
    alone = []
    for piece in pieces:
        if not piece["set_aside"]:
            continue
        over = [
            place
            for place in by_contig.get(piece["contig"], ())
            if piece["start"] <= place["end"] and piece["end"] >= place["start"]
        ]
        for place in over:
            place["named"].append(piece)
        if not over:
            alone.append(piece)
    aside_places = merged(alone)
    for place in aside_places:
        place["set_aside"] = "short_adjacent_exon"
    places = sorted(
        places + aside_places, key=lambda place: (place["contig"], place["start"], place["end"])
    )
    for place in places:
        # introns and strands of every junction, and of those that make the place
        members: dict[str, dict[int, int]] = {}
        strands: dict[str, dict[int, set[str]]] = {}
        making: dict[str, dict[int, int]] = {}
        for piece in place["pieces"] + place["named"]:
            name, index = piece["transcript_id"], piece["index"]
            members.setdefault(name, {})[index] = piece["intron"]
            strands.setdefault(name, {}).setdefault(index, set()).add(piece["strand"])
        for piece in place["pieces"]:
            making.setdefault(piece["transcript_id"], {})[piece["index"]] = piece["intron"]
        aside: dict[str, dict[int, int]] = {}
        for piece in place["named"] if "set_aside" not in place else place["pieces"]:
            aside.setdefault(piece["transcript_id"], {})[piece["index"]] = piece["intron"]
        # the transcript with the most junctions here stands for the place where one
        # number is needed
        main = max(members, key=lambda name: (len(members[name]), name))
        counted = {} if "set_aside" in place else making
        most = max(counted, key=lambda name: (len(counted[name]), name), default=None)
        answers = {piece["at_annotated_locus"] for piece in place["pieces"]}
        place.update(
            length=place["end"] - place["start"] + 1,
            strands="".join(sorted({piece["strand"] for piece in place["pieces"]})),
            gene_ids=";".join(sorted({piece["gene_id"] for piece in place["pieces"]})),
            members=written(members),
            member_strands=written(strands, lambda found: "".join(sorted(found))),
            members_set_aside=written(aside),
            set_aside=place.get("set_aside", "."),
            junctions=len(members[main]),
            junctions_not_set_aside=len(counted[most]) if most else 0,
            introns=sum(members[main].values()),
            member_introns=written(members, lambda intron: intron),
            junctions_with_introns_in_alignment=max(
                piece["with_introns"] for piece in place["pieces"]
            ),
            at_annotated_locus="yes" if "yes" in answers else "no" if "no" in answers else ".",
        )
    return places


def fasta_records(path: str):
    """(name, sequence) for each record of a FASTA file, one at a time."""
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


def flank_of(sequence: str, first: int, last: int, options) -> tuple[str, int, int, str]:
    """(status, start, end, bases) of the flank at bases first..last, 1-based."""
    first, last = max(1, first), min(len(sequence), last)
    if last - first + 1 < options.min_flank:
        return "contig_end", first, last, ""
    bases = sequence[first - 1 : last].upper()
    if "N" in bases:
        return "gap", first, last, ""
    return "ok", first, last, bases


def write_places(options) -> int:
    needed = {
        "gene_id",
        "transcript_id",
        "junction_index",
        "intron_length",
        "contig",
        "strand",
        "left_position",
        "right_position",
        "state",
        "block_start",
        "block_end",
        "alignment_intron_like",
        "at_annotated_locus",
        "set_aside",
    }
    if not 0 < options.min_flank <= options.flank or options.margin < 0:
        raise SystemExit("need 0 < --min-flank <= --flank, and --margin of 0 or more")
    places = places_of(read_table(options.junctions, needed))
    name = options.name or Path(options.prefix).name
    by_contig: dict[str, list[dict]] = {}
    for place in places:
        place["place_id"] = f"{name}:{place['contig']}:{place['start']}-{place['end']}"
        place["assembly"] = name
        by_contig.setdefault(place["contig"], []).append(place)
    counts: Counter = Counter()
    with open(f"{options.prefix}.flanks.fa", "w") as fasta:
        for contig, sequence in fasta_records(options.assembly):
            for place in by_contig.pop(contig, ()):
                if place["end"] > len(sequence):
                    raise SystemExit(
                        f"{place['place_id']} ends after base {len(sequence)}, the last one of "
                        f"{contig}. Do the junction rows and the assembly belong together?"
                    )
                sides = (
                    (
                        "left",
                        place["start"] - options.margin - options.flank,
                        place["start"] - options.margin - 1,
                    ),
                    (
                        "right",
                        place["end"] + options.margin + 1,
                        place["end"] + options.margin + options.flank,
                    ),
                )
                for side, first, last in sides:
                    status, first, last, bases = flank_of(sequence, first, last, options)
                    place[f"{side}_flank"] = status
                    place[f"{side}_flank_start"], place[f"{side}_flank_end"] = first, last
                    counts[f"flanks_{status}"] += 1
                    if status == "ok":
                        fasta.write(f">{place['place_id']}|{side}\n{bases}\n")
    if by_contig:
        raise SystemExit(f"the assembly has no contig {', '.join(sorted(by_contig))}")
    with open(f"{options.prefix}.places.tsv", "w") as out:
        out.write(
            f"# flank={options.flank} margin={options.margin} min_flank={options.min_flank}\n"
        )
        out.write("\t".join(PLACE_COLUMNS) + "\n")
        for place in places:
            out.write("\t".join(str(place[column]) for column in PLACE_COLUMNS) + "\n")
    aside = sum(place["set_aside"] != "." for place in places)
    print(
        f"{len(places)} places, {aside} of them set aside, {counts['flanks_ok']} flanks written",
        file=sys.stderr,
    )
    return 0


# ---- step 2: the flanks in the other assembly


def read_hits(path: str) -> dict[str, list[dict]]:
    """The alignments of each flank: where it lies, how much of it, and how well."""
    hits: dict[str, list[dict]] = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith("@"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6:
                raise SystemExit(f"{path}: a SAM record with fewer than 6 fields")
            flag, cigar = int(fields[1]), fields[5]
            if flag & 4 or cigar == "*":
                continue
            operations = [(int(count), kind) for count, kind in CIGAR.findall(cigar)]
            if any(kind == "M" for _, kind in operations):
                raise SystemExit(
                    f"{path}: the alignments need = and X in place of M (minimap2 --eqx)"
                )
            clips = [
                sum(count for count, kind in side if kind in "SH")
                for side in (operations[:1], operations[-1:] if len(operations) > 1 else [])
            ]
            total = Counter()
            for count, kind in operations:
                total[kind] += count
            start = int(fields[3])
            end = start + total["="] + total["X"] + total["D"] + total["N"] - 1
            reverse = bool(flag & 16)
            aligned = total["="] + total["X"] + total["I"]
            columns = aligned + total["D"] + total["N"]
            # the first and the last aligned base of the flank, and how many of its bases
            # the alignment leaves out before and after them
            before, after = (clips[1], clips[0]) if reverse else (clips[0], clips[1])
            hits.setdefault(fields[0], []).append(
                {
                    "contig": fields[2],
                    "start": start,
                    "end": end,
                    "strand": "-" if reverse else "+",
                    "aligned": aligned,
                    "flank_start": before + 1,
                    "flank_end": before + aligned,
                    "identity": total["="] / columns if columns else 0.0,
                    "first": end if reverse else start,
                    "last": start if reverse else end,
                    "left_out_before": before,
                    "left_out_after": after,
                }
            )
    return hits


def placement(hits: list[dict], side: str, options) -> tuple[str, dict | None]:
    """("placed", hit), or ("not_placed" or "not_unique", None).

    ``side`` is the side of the place that the flank lies on. Its end toward the place
    is the one that has to be aligned.
    """
    toward_place = "left_out_after" if side == "left" else "left_out_before"
    good = [
        hit
        for hit in hits
        if hit["aligned"] >= options.min_placed
        and hit["identity"] >= options.min_identity
        and hit[toward_place] <= options.max_inner_clip
    ]
    if not good:
        return "not_placed", None
    if len(good) > 1:
        return "not_unique", None
    (hit,) = good
    # another alignment of at least half of the same flank bases is a second placement
    for rival in hits:
        shared = min(hit["flank_end"], rival["flank_end"]) - max(
            hit["flank_start"], rival["flank_start"]
        )
        if (
            rival is not hit
            and rival["identity"] >= options.rival_identity
            and shared + 1 >= options.rival_share * (hit["flank_end"] - hit["flank_start"] + 1)
        ):
            return "not_unique", None
    return "placed", hit


def locate(place: dict, own: dict, other: dict, options) -> dict:
    """Where the two flanks of a place lie in the other assembly.

    Returns the stretch between them and the two spans, or a state and a reason when
    the flanks do not give one stretch.
    """
    nothing = {
        "other_contig": ".",
        "other_start": ".",
        "other_end": ".",
        "other_strand": ".",
        "source_span": int(place["right_flank_start"]) - int(place["left_flank_end"]) - 1
        if place["left_flank"] == place["right_flank"] == "ok"
        else ".",
        "other_span": ".",
    }
    placed = {}
    for side in ("left", "right"):
        status = place[f"{side}_flank"]
        if status != "ok":
            reason = "flank_at_contig_end" if status == "contig_end" else "flank_with_gap"
            return {"state": "unknown", "reason": f"{side}_{reason}", **nothing}
        name = f"{place['place_id']}|{side}"
        # in its own assembly the flank must lie once, and where it was taken from
        outcome, hit = placement(own.get(name, []), side, options)
        at_home = (
            hit is not None
            and hit["contig"] == place["contig"]
            and hit["strand"] == "+"
            and hit["start"] <= int(place[f"{side}_flank_end"])
            and hit["end"] >= int(place[f"{side}_flank_start"])
        )
        if outcome != "placed" or not at_home:
            problem = "not_placed" if outcome == "not_placed" else "not_unique"
            return {"state": "unknown", "reason": f"{side}_flank_{problem}_in_source", **nothing}
        outcome, hit = placement(other.get(name, []), side, options)
        if outcome != "placed":
            return {"state": "unknown", "reason": f"{side}_flank_{outcome}", **nothing}
        placed[side] = hit
    left, right = placed["left"], placed["right"]
    if left["contig"] != right["contig"]:
        return {"state": "unresolved", "reason": "flanks_on_different_contigs", **nothing}
    if left["strand"] != right["strand"]:
        return {"state": "unresolved", "reason": "flanks_on_different_strands", **nothing}
    # the bases of B between the last aligned base of the left flank and the first
    # aligned base of the right one, and the bases of A between the same two bases
    inner = (left["last"], right["first"])
    span = (inner[1] - inner[0] if left["strand"] == "+" else inner[0] - inner[1]) - 1
    source_span = (
        int(place["right_flank_start"])
        - int(place["left_flank_end"])
        - 1
        + left["left_out_after"]
        + right["left_out_before"]
    )
    where = {
        "other_contig": left["contig"],
        "other_start": min(inner) + 1,
        "other_end": max(inner) - 1,
        "other_strand": left["strand"],
        "source_span": source_span,
        "other_span": span,
        # the bases of A between the last aligned base of each flank and the place
        "left_margin": int(place["start"])
        - int(place["left_flank_end"])
        - 1
        + left["left_out_after"],
        "right_margin": int(place["right_flank_start"])
        - int(place["end"])
        - 1
        + right["left_out_before"],
    }
    if span < -options.same_tolerance:
        return {"state": "unresolved", "reason": "flanks_out_of_order", **where}
    return {"state": None, "reason": ".", **where}


def intron_sums(place: dict) -> dict[str, set[int]]:
    """For each transcript that can stand for the place, the lengths that its introns
    here can add up to.

    A transcript stands for the place through its junctions that are not set aside,
    and a transcript without one stands for nothing. A junction of the same transcript
    that is set aside may lack its intron in the source or only seem to, so the sum
    is given with those introns and without them. The introns of another transcript
    are never added. In a place of which every junction is set aside, each transcript
    stands with all of its junctions.
    """
    members = members_of(place)
    lengths = members_of(place, "member_introns")
    if [name for name, _ in lengths] != [name for name, _ in members]:
        raise SystemExit(f"{place['place_id']}: members and member_introns do not fit each other")
    aside = set(members_of(place, "members_set_aside")) if place["set_aside"] == "." else set()
    counted: dict[str, int] = {}
    every: dict[str, int] = {}
    for member, (name, length) in zip(members, lengths, strict=True):
        every[name] = every.get(name, 0) + int(length)
        if member not in aside:
            counted[name] = counted.get(name, 0) + int(length)
    return {name: {counted[name], every[name]} for name in counted}


def size_fits(place: dict, found: dict, options) -> tuple[list[str], set[str]]:
    """The states that the number of bases between the flanks fits. It can fit two.

    Also the transcripts whose introns make the number fit ``with_introns``.
    """
    length = int(place["length"])
    tolerance = max(options.same_tolerance, 0.05 * length)
    # the bases that A holds between the flanks and B does not
    more = found["source_span"] - found["other_span"]
    fits = []
    if abs(more) <= tolerance:
        fits.append("occupied")
    fitting = {
        name
        for name, sums in intron_sums(place).items()
        if any(
            introns and abs(more + introns) <= max(20, 0.2 * introns) + tolerance
            for introns in sums
        )
    }
    if fitting:
        fits.append("with_introns")
    least = max(options.min_length, length - options.max_overhang - tolerance)
    if least <= more <= length + options.max_extra:
        fits.append("empty")
    return fits, fitting


def members_of(place: dict, column: str = "members") -> list[tuple[str, str]]:
    """(transcript, junction index) of every junction of a place. A transcript name
    can hold a colon, so the junction numbers are what follows the last one. For the
    column ``member_strands`` the second value is the strands of that junction's rows."""
    members = []
    for member in place[column].split(";") if place[column] != "." else ():
        name, _, indexes = member.rpartition(":")
        members += [(name, index) for index in indexes.split(",")]
    return members


def rows_of_place(
    members: list[tuple[str, str]],
    expected: dict[tuple[str, str], set[str]],
    other_rows: dict[tuple, list[tuple]],
    contig: str,
    flanks: tuple[int, int],
    counted: tuple[int, int],
) -> tuple[list[tuple], list[tuple]]:
    """The rows of the other assembly for the junctions of one place.

    Returns (the rows between the flanks, the rows that count for the place). A row is
    (member, positions, state, strand). It lies between the flanks when both of its
    positions do, to within 10 bases. It counts for the place when both positions lie
    in ``counted``, the stretch where the place would lie with its slack, and the row
    is on a strand that ``expected`` holds for its junction.
    """
    low, high = flanks
    between = [
        (member, positions, state, strand)
        for member in members
        for row_contig, positions, state, strand in other_rows.get(member, ())
        if row_contig == contig and low - 10 <= min(positions) and max(positions) <= high + 10
    ]
    rows = [
        (member, positions, state, strand)
        for member, positions, state, strand in between
        if strand in expected[member]
        and counted[0] <= min(positions)
        and max(positions) <= counted[1]
    ]
    return between, rows


def written_rows(rows: list[tuple]) -> str:
    """The rows that were counted, as the column ``other_rows`` holds them."""
    return (
        ";".join(
            f"{name}:{index}|{state}|{positions[0]}|{positions[1]}|{strand}"
            for (name, index), positions, state, strand in rows
        )
        or "."
    )


COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def words(sequence: str, size: int) -> list[str]:
    """The stretches of ``size`` bases in a sequence, in order."""
    return [sequence[start : start + size] for start in range(len(sequence) - size + 1)]


def shared_words(place: str, between: str, options) -> tuple[float, float] | None:
    """How much of a place's sequence lies between the flanks in the other assembly.

    Returns the share of the place's words that are found there, and the lowest such
    share over the stretches of the place that leave out ``--max-overhang`` bases at its
    two ends together, since the alignment that defines a place can run on past the end
    of a copy. A place of fewer than ``--min-length`` bases more than that keeps
    ``--min-length`` bases. None when the place is shorter than a word.
    """
    mine = words(place, options.word)
    if not mine:
        return None
    there = set(words(between, options.word))
    hits = [word in there for word in mine]
    spare = min(options.max_overhang, max(0, len(place) - options.min_length))
    window = max(1, len(mine) - spare)
    inside = sum(hits[:window])
    least = inside
    for start in range(1, len(mine) - window + 1):
        inside += hits[start + window - 1] - hits[start - 1]
        least = min(least, inside)
    return sum(hits) / len(mine), least / window


def anchored(first: str, second: str, band: int) -> list[tuple[int, int]]:
    """For each prefix of ``first``, the best score of an alignment of it with a prefix
    of ``second``, and the length of that prefix. A match counts 1, and a mismatch or a
    base without a partner -1. The two prefixes may differ in length by ``band`` at most.
    """
    low = -(10**9)
    row = {j: -j for j in range(min(band, len(second)) + 1)}
    best = [(0, 0)]
    for i in range(1, len(first) + 1):
        base = first[i - 1]
        new = {}
        for j in range(max(0, i - band), min(len(second), i + band) + 1):
            score = row.get(j, low) - 1
            if j:
                step = 1 if second[j - 1] == base else -1
                score = max(score, row.get(j - 1, low) + step, new.get(j - 1, low) - 1)
            new[j] = score
        row = new
        if not row:
            best.append((low, 0))
            continue
        top = max(row.values())
        best.append((top, min(j for j, score in row.items() if score == top)))
    return best


def one_deletion(
    source: str, other: str, place: tuple[int, int], slack: int = 10, band: int = 20
) -> dict:
    """Explain ``other`` as ``source`` with one stretch left out.

    Both are the sequence between the same two flank bases, so they begin together and
    end together. ``other`` is aligned to the start of ``source`` from the left and to
    its end from the right, and cut where the two together score best. ``place`` is the
    number of bases of ``source`` before the place, and before its end. Returns

    ``share``
        the best score as a share of the bases of ``other`` (1 when every base matches)
    ``start``, ``end``
        the part of ``source`` that is left out, as the number of bases before it and
        before its end. Where the cut can lie in several places for the best score, the
        one nearest to the place is taken.
    ``as_good``
        The stretch can often be laid elsewhere for nearly the same score, most of all
        where ``source`` holds the same sequence twice side by side: then either copy
        can be the one that is left out. This is every way of laying it that scores
        within ``slack`` of the best one, as (start, end).
    """
    forward = anchored(other, source, band)
    backward = anchored(other[::-1], source[::-1], band)
    cuts = []
    for cut in range(len(other) + 1):
        (left_score, left_used), (right_score, right_used) = (
            forward[cut],
            backward[len(other) - cut],
        )
        if left_used + right_used <= len(source):
            cuts.append((left_score + right_score, left_used, len(source) - right_used))
    if not cuts:
        return {"share": 0.0, "start": 0, "end": len(source), "as_good": [(0, len(source))]}
    top = max(total for total, _, _ in cuts)
    _, start, end = min(
        (cut for cut in cuts if cut[0] == top),
        key=lambda cut: (abs(cut[1] - place[0]) + abs(cut[2] - place[1]), cut[1]),
    )
    return {
        "share": max(0.0, top / len(other)) if other else 1.0,
        "start": start,
        "end": end,
        "as_good": sorted({(cut[1], cut[2]) for cut in cuts if cut[0] >= top - slack}),
    }


def fetch(path: str, wanted: dict[str, set[tuple[int, int]]]) -> dict[tuple, str]:
    """The bases of the stretches (contig, first, last) of a FASTA file, in capitals."""
    found = {}
    missing = set(wanted)
    for contig, sequence in fasta_records(path):
        for first, last in wanted.get(contig, ()):
            if last > len(sequence):
                raise SystemExit(f"{path}: {contig} has {len(sequence)} bases, and {last} is asked")
            found[(contig, first, last)] = sequence[max(0, first - 1) : last].upper()
        missing.discard(contig)
    if missing:
        raise SystemExit(f"{path} has no contig {', '.join(sorted(missing))}")
    return found


def decide(place: dict, found: dict, evidence: dict, options) -> tuple[str, str]:
    """State and reason of a place whose flanks give one stretch of the other assembly.

    The number of bases between the flanks only proposes a state. The sequence between
    them and the junction rows of the other assembly have to bear it out.
    """
    fits = found["size_fits"].split(",") if found["size_fits"] != "." else []
    without, with_introns = evidence["without"], evidence["with_introns"]
    if evidence["source_gap"]:
        return "unknown", "gap_between_flanks_in_source"
    if evidence["gap"]:
        return "unknown", "gap_between_flanks"
    if evidence["shared"] is None:
        return "unresolved", "place_too_short_to_compare"
    shared, core = evidence["shared"]
    there = shared >= options.min_shared
    if without and with_introns:
        return "unresolved", "junctions_with_and_without_introns_in_other"
    if without:
        if "occupied" in fits and there:
            return "occupied", "."
        return "unresolved", (
            "junctions_in_other_and_size_differs"
            if "occupied" not in fits
            else "junctions_in_other_and_sequence_differs"
        )
    if with_introns:
        if "with_introns" not in fits:
            return "unresolved", "introns_in_other_and_size_differs"
        # the size must fit the introns of a transcript that has such a row here. The
        # introns of one transcript and the rows of another do not make a state.
        if not evidence["introns_fit_a_transcript_with_rows"]:
            return "unresolved", "introns_in_other_and_size_fits_another_transcript"
        if there:
            return "with_introns", "."
        return "unresolved", "introns_in_other_and_sequence_differs"
    if there:
        if evidence["set_aside_rows"]:
            return "unresolved", "only_junctions_that_are_set_aside_in_other"
        if evidence["rows_between_flanks"]:
            return "unresolved", "junction_rows_in_other_beside_where_the_place_would_lie"
        return "unresolved", "sequence_in_other_without_junction_rows"
    if "empty" in fits:
        # fewer bases is not enough. The other assembly must be the source with one
        # stretch left out, that stretch must be the place, and nothing of the place
        # may be found there.
        if evidence["rows_between_flanks"]:
            if evidence["only_set_aside_between_flanks"]:
                return "unresolved", "only_set_aside_junction_rows_at_an_empty_site"
            return "unresolved", "junction_rows_at_an_empty_site"
        if core > options.max_shared_empty:
            return "unresolved", "part_of_the_sequence_at_an_empty_site"
        deletion = evidence["deletion"]
        if deletion["share"] < options.min_explained:
            return "unresolved", "not_the_source_with_one_stretch_left_out"
        length = int(place["length"])
        first = found["left_margin"]
        spare = min(options.max_overhang, max(0, length - options.min_length))

        def is_the_place(start: int, end: int) -> bool:
            # the bases of the place that are still there, and those beside it that are not
            kept = max(0, start - first) + max(0, first + length - end)
            beside = max(0, first - start) + max(0, end - first - length)
            return kept <= spare and beside <= options.max_extra

        # one of the ways of laying the stretch that score as well must be the place
        if not any(is_the_place(start, end) for start, end in deletion["as_good"]):
            return "unresolved", "bases_left_out_beside_the_place"
        # and every one of them must take most of the place away. Beside a second copy
        # of the same sequence, either of the two can be the one that is left out.
        least = min(
            max(0, min(end, first + length) - max(start, first))
            for start, end in deletion["as_good"]
        )
        if 2 * least < length:
            return "unresolved", "the_place_or_the_same_sequence_beside_it"
        return "empty", "."
    if "occupied" in fits:
        return "unresolved", "other_sequence_of_the_same_size"
    return "unresolved", "size_differs"


def compare(options) -> int:
    for name in ("min_identity", "rival_share", "rival_identity", "min_shared", "min_explained"):
        if not 0 < getattr(options, name) <= 1:
            raise SystemExit(f"--{name.replace('_', '-')} must be more than 0 and at most 1")
    if not 0 <= options.max_shared_empty < options.min_shared:
        raise SystemExit("--max-shared-empty must be at least 0 and less than --min-shared")
    if options.word < 1:
        raise SystemExit("--word must be at least 1")
    places = read_table(options.places, set(PLACE_COLUMNS))
    own, other = read_hits(options.own_sam), read_hits(options.other_sam)
    known = {f"{place['place_id']}|{side}" for place in places for side in ("left", "right")}
    strangers = (set(own) | set(other)) - known
    if strangers:
        raise SystemExit(
            f"{len(strangers)} aligned sequences are not flanks of {options.places}, "
            f"for example {sorted(strangers)[0]}"
        )
    located = [locate(place, own, other, options) for place in places]

    # the sequences that are needed: the stretch between the flanks, in both assemblies
    here: dict[str, set] = {}
    there: dict[str, set] = {}
    for place, found in zip(places, located, strict=True):
        if found["state"] is None:
            # with the flanks, since a flank can end a few bases before the place
            whole = (int(place["left_flank_start"]), int(place["right_flank_end"]))
            here.setdefault(place["contig"], set()).add(whole)
            if found["other_span"] > 0:
                stretch = (found["other_start"], found["other_end"])
                there.setdefault(found["other_contig"], set()).add(stretch)
    place_bases = fetch(options.source_assembly, here)
    other_bases = fetch(options.other_assembly, there)

    # the junction rows of the other assembly, by transcript and junction
    needed = {"transcript_id", "junction_index", "contig", "strand", "left_position"}
    other_rows: dict[tuple, list[tuple]] = {}
    for row in read_table(options.other_junctions, needed | {"right_position", "state"}):
        positions = (int(row["left_position"]), int(row["right_position"]))
        key = (row["transcript_id"], row["junction_index"])
        entry = (row["contig"], positions, row["state"], row["strand"])
        other_rows.setdefault(key, []).append(entry)
    other_places: dict[str, list[dict]] = {}
    if options.other_places:
        for row in read_table(options.other_places, set(PLACE_COLUMNS)):
            other_places.setdefault(row["contig"], []).append(row)
    annotated: dict[tuple, tuple] = {}
    if options.annotation:
        columns = {"transcript_id", "junction_index", "contig", "strand", "intron_start"}
        for row in read_table(options.annotation, columns | {"intron_end"}):
            sides = {int(row["intron_start"]) - 1, int(row["intron_end"]) + 1}
            key = (row["transcript_id"], row["junction_index"])
            annotated[key] = (row["contig"], sides, row["strand"])

    counts: Counter = Counter()
    with open(f"{options.prefix}.alleles.tsv", "w") as out:
        out.write("\t".join(ALLELE_COLUMNS) + "\n")
        for place, found in zip(places, located, strict=True):
            found.update(
                size_fits=".",
                shared_sequence=".",
                shared_without_overhang=".",
                one_stretch_left_out=".",
                left_out_in_source=".",
                left_out_could_start=".",
                other_junctions_without_intron=".",
                other_junctions_with_intron=".",
                other_places=".",
                at_annotated_gene=".",
                other_counted_start=".",
                other_counted_end=".",
                other_member_strands=".",
                other_rows=".",
            )
            if found["state"] is None:
                low, high = found["other_start"], found["other_end"]
                contig = found["other_contig"]
                between = other_bases[(contig, low, high)] if found["other_span"] > 0 else ""
                if found["other_strand"] == "-":
                    between = between.translate(COMPLEMENT)[::-1]
                # the source between the same two flank bases as ``between``
                whole = (int(place["left_flank_start"]), int(place["right_flank_end"]))
                bases = place_bases[(place["contig"], *whole)]
                start = int(place["start"]) - found["left_margin"] - whole[0]
                end = int(place["end"]) + found["right_margin"] - whole[0] + 1
                source = bases[start:end]
                mine = source[found["left_margin"] : found["left_margin"] + int(place["length"])]
                shared = shared_words(mine, between, options)
                # Rows of the other assembly for the junctions of this place. Where the
                # place would lie there is known from the flanks: the two margins lie
                # inside the stretch, as in the source. A row counts for the place when
                # it lies there, on the strand the flanks give. A row in a margin does
                # not, as when the parent gene lies next to a copy.
                members = members_of(place)
                margins = (found["left_margin"], found["right_margin"])
                if found["other_strand"] == "-":
                    margins = margins[::-1]
                slack = options.same_tolerance
                # the strand on which each junction of the place would lie in the
                # other assembly: its own strand in the source, turned when the
                # flanks lie reversed. Each junction for itself, so that no junction
                # is counted on a strand that only another one has here.
                turn = (
                    {"+": "-", "-": "+"} if found["other_strand"] == "-" else {"+": "+", "-": "-"}
                )
                names = members_of(place, "member_strands")
                if [name for name, _ in names] != [name for name, _ in members]:
                    raise SystemExit(
                        f"{place['place_id']}: members and member_strands do not fit each other"
                    )
                expected = {
                    member: {turn[strand] for strand in strands}
                    for member, (_name, strands) in zip(members, names, strict=True)
                }
                counted_stretch = (low + margins[0] - slack, high - margins[1] + slack)
                between_flanks_rows, rows = rows_of_place(
                    members, expected, other_rows, contig, (low, high), counted_stretch
                )
                # A junction that is set aside says nothing about the other assembly
                # either, where the same short exon lies. The place is asked about its
                # other junctions. A place that has none is asked about all of them, and
                # its line says that it is set aside.
                aside = set(members_of(place, "members_set_aside"))
                in_place = len(rows)
                if place["set_aside"] == ".":
                    rows = [row for row in rows if row[0] not in aside]
                without = {member for member, _, state, _ in rows if state == "no_intron"}
                with_introns = {member for member, _, state, _ in rows if state == "intron_like"}
                fits, fitting = size_fits(place, found, options)
                found["size_fits"] = ",".join(fits) or "."
                if shared is not None:
                    found["shared_sequence"] = f"{shared[0]:.2f}"
                    found["shared_without_overhang"] = f"{shared[1]:.2f}"
                found["other_junctions_without_intron"] = len(without)
                found["other_junctions_with_intron"] = len(with_introns)
                found["other_counted_start"], found["other_counted_end"] = counted_stretch
                # in the order of ``members``, so that the two columns read alike
                asked: dict[str, list[str]] = {}
                for member in members:
                    asked.setdefault(member[0], []).append("".join(sorted(expected[member])))
                found["other_member_strands"] = (
                    ";".join(f"{name}:{','.join(strands)}" for name, strands in asked.items())
                    or "."
                )
                found["other_rows"] = written_rows(rows)
                gap = "N" in between
                deletion = None
                if "empty" in found["size_fits"].split(",") and not gap and "N" not in source:
                    inside = (found["left_margin"], found["left_margin"] + int(place["length"]))
                    deletion = one_deletion(source, between, inside, options.same_score)
                    found["one_stretch_left_out"] = f"{deletion['share']:.2f}"
                    first = int(place["start"]) - found["left_margin"]
                    found["left_out_in_source"] = (
                        f"{first + deletion['start']}-{first + deletion['end'] - 1}"
                    )
                    starts = [start for start, _end in deletion["as_good"]]
                    found["left_out_could_start"] = f"{first + min(starts)}-{first + max(starts)}"
                evidence = {
                    "gap": gap,
                    "source_gap": "N" in source,
                    "shared": shared,
                    "without": without,
                    "with_introns": with_introns,
                    "rows_between_flanks": bool(between_flanks_rows),
                    "set_aside_rows": in_place > len(rows),
                    "introns_fit_a_transcript_with_rows": any(
                        name in fitting for name, _index in with_introns
                    ),
                    "only_set_aside_between_flanks": place["set_aside"] == "."
                    and all(row[0] in aside for row in between_flanks_rows),
                    "deletion": deletion,
                }
                found["state"], found["reason"] = decide(place, found, evidence, options)
                if options.other_places:
                    names = [
                        row["place_id"]
                        for row in other_places.get(contig, ())
                        if int(row["start"]) <= high and int(row["end"]) >= low
                    ]
                    found["other_places"] = ";".join(names) or "."
                    if names and found["state"] == "empty":
                        found["state"] = "unresolved"
                        found["reason"] = "place_in_other_at_empty_site"
                # at the annotated gene: a row of the other assembly holds the intron of
                # one of these junctions exactly where the annotation has it
                if any(member in annotated for member in members):
                    exact = any(
                        state == "intron_like"
                        and member in annotated
                        and annotated[member] == (contig, set(positions), strand)
                        for member, positions, state, strand in rows
                    )
                    found["at_annotated_gene"] = "yes" if exact else "no"
            counts[found["state"]] += 1
            if place["set_aside"] == ".":
                counts[f"counted {found['state']}"] += 1
            if found["reason"] != ".":
                counts[f"{found['state']}:{found['reason']}"] += 1
            out.write(
                "\t".join(str({**place, **found}[column]) for column in ALLELE_COLUMNS) + "\n"
            )
    states = ("occupied", "empty", "with_introns", "unresolved", "unknown")
    summary = {
        "places": len(places),
        "states": {state: counts[state] for state in states},
        "places_set_aside": sum(place["set_aside"] != "." for place in places),
        "states_not_set_aside": {state: counts[f"counted {state}"] for state in states},
        "reasons": {key: value for key, value in sorted(counts.items()) if ":" in key},
        "settings": {
            name: getattr(options, name)
            for name in (
                "min_placed",
                "max_inner_clip",
                "min_identity",
                "rival_share",
                "rival_identity",
                "same_tolerance",
                "max_extra",
                "max_overhang",
                "min_length",
                "word",
                "min_shared",
                "max_shared_empty",
                "min_explained",
                "same_score",
            )
        },
    }
    Path(f"{options.prefix}.summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary["states"]), file=sys.stderr)
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    commands = parser.add_subparsers(dest="command", required=True)
    places = commands.add_parser("places", help="write the places of one assembly and their flanks")
    places.add_argument("junctions", help="table of assembly_junctions.py for the assembly")
    places.add_argument("assembly", help="FASTA file of the assembly")
    places.add_argument("prefix", help="start of the two output file names")
    places.add_argument("--name", help="name of the assembly in place IDs (default: from prefix)")
    places.add_argument("--flank", type=int, default=500, help="bases of each flank")
    places.add_argument("--margin", type=int, default=150, help="bases between place and flank")
    places.add_argument("--min-flank", type=int, default=300, help="shortest flank that is used")
    places.set_defaults(run=write_places)
    compare_ = commands.add_parser("compare", help="say what another assembly holds at each place")
    compare_.add_argument("places", help="places table of step 1")
    compare_.add_argument("prefix", help="start of the two output file names")
    compare_.add_argument(
        "--own-sam", required=True, help="the flanks aligned to their own assembly"
    )
    compare_.add_argument(
        "--other-sam", required=True, help="the flanks aligned to the other assembly"
    )
    compare_.add_argument(
        "--source-assembly", required=True, help="FASTA file of the places' assembly"
    )
    compare_.add_argument(
        "--other-assembly", required=True, help="FASTA file of the other assembly"
    )
    compare_.add_argument(
        "--other-junctions",
        required=True,
        help="table of assembly_junctions.py for the other assembly",
    )
    compare_.add_argument("--other-places", help="places table of the other assembly")
    compare_.add_argument(
        "--annotation", help="junction table, when the other assembly is annotated"
    )
    compare_.add_argument("--min-placed", type=int, default=200)
    compare_.add_argument("--max-inner-clip", type=int, default=20)
    compare_.add_argument("--min-identity", type=float, default=0.9)
    compare_.add_argument("--rival-share", type=float, default=0.5)
    compare_.add_argument("--rival-identity", type=float, default=0.8)
    compare_.add_argument("--same-tolerance", type=int, default=30)
    compare_.add_argument("--max-extra", type=int, default=200)
    compare_.add_argument("--max-overhang", type=int, default=100)
    compare_.add_argument("--min-length", type=int, default=60)
    compare_.add_argument(
        "--word", type=int, default=15, help="bases of a word of the sequence check"
    )
    compare_.add_argument("--min-shared", type=float, default=0.5)
    compare_.add_argument("--max-shared-empty", type=float, default=0.1)
    compare_.add_argument("--min-explained", type=float, default=0.8)
    compare_.add_argument("--same-score", type=int, default=10)
    compare_.set_defaults(run=compare)
    options = parser.parse_args()
    return options.run(options)


if __name__ == "__main__":
    sys.exit(main())
