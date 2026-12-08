#!/usr/bin/env python3
"""Say what another assembly holds at the places where one assembly has a junction
without its intron.

``assembly_junctions.py`` reports, for one assembly, where each annotated junction lies
without its intron. It cannot say whether a second assembly lacks a copy or only was not
searched well, and on an assembly without annotation it cannot tell a copy elsewhere
from an intron that was lost at the gene itself. This script answers both with the
flanks of each place: the sequence on either side of it, looked up in the other
assembly. It needs Python 3.10 and nothing else. The aligner is run by hand between its
two steps.

Step 1, the places of assembly A and their flanks::

    python docs/dev/truth-sets/locus_alleles.py places A.junctions.tsv A.fa A

writes ``A.places.tsv`` and ``A.flanks.fa``. ``A.junctions.tsv`` is the table of
``assembly_junctions.py`` for that assembly.

Step 2, the flanks aligned to their own assembly and to the other one, B::

    minimap2 -a --eqx -x asm20 -s 100 -N 20 A.fa A.flanks.fa > A.flanks.on_A.sam
    minimap2 -a --eqx -x asm20 -s 100 -N 20 B.fa A.flanks.fa > A.flanks.on_B.sam

    python docs/dev/truth-sets/locus_alleles.py compare A.places.tsv \\
        A.flanks.on_A.sam A.flanks.on_B.sam A_at_B \\
        --other-places B.places.tsv --annotation JUNCTIONS.tsv

writes ``A_at_B.alleles.tsv`` and ``A_at_B.summary.json``. ``--eqx`` is needed for the
identity of a flank, and ``-N 20`` so that a flank with several placements shows them.
``-s 100`` lowers the score an alignment needs. The assembly presets ask for 200, which
a flank of a few hundred bases with some differences does not reach.
``--other-places`` is the table of step 1 for assembly B. ``--annotation`` is the
junction table of ``retrodetector prepare-annotation``, given when B is the assembly the
annotation belongs to.

*place*
    A stretch of assembly A that holds one or more junctions without their introns:
    the stretch around such a junction that an alignment of the transcript covers
    without a large skip (``block_start`` to ``block_end`` of the junction table). For a
    copy this is the copy, as far as it is aligned. For an intron that was lost at the
    gene, it is the two exons that now lie side by side. Stretches that overlap on the
    assembly are one place, with every transcript and junction in ``members``, written
    ``transcript:junction,junction`` and joined by ``;``. ``junctions`` and ``introns``
    count the junctions of the transcript with the most junctions in the place, and
    the annotated length of their introns together.
    ``junctions_with_introns_in_alignment`` is 0 when the alignments show no junction
    with its intron, as for a copy, and more for an intron lost at a gene that has
    other introns.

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

*state*, what assembly B holds between the two flanks:

    ``occupied``
        As many bases as A, within ``--same-tolerance`` (30, or 5% of the place if that
        is more). B holds the place too. ``other_places`` names the places of B that
        lie there, when ``--other-places`` is given, and is ``.`` when there are none.
    ``empty``
        Fewer bases than A by about the length of the place, and so nothing where A
        has it. The difference may be up to ``--max-extra`` bases more than the place
        (200, for a poly-A tail and a target-site duplication that B lacks as well),
        and up to ``--max-overhang`` bases less (100, since the alignment that defines
        the place can run on past the end of a copy), beyond the tolerance. It must be
        at least ``--min-length`` bases (60), since a smaller one cannot be told from
        "occupied". When ``--other-places`` shows a place of B between the flanks, the
        state is ``unresolved`` (``place_in_other_at_empty_site``).
    ``with_introns``
        As many bases as A and the annotated introns of the place's junctions together,
        within 20% of the introns or 20 bases, plus the tolerance. B holds the same
        exons with their introns: in A the introns were lost at this locus, or B has
        them at a duplicate that kept them.
    ``unresolved``
        Both flanks are placed, and what lies between them is none of the above
        (``size_differs``), or the two placements do not fit each other
        (``flanks_on_different_contigs``, ``flanks_on_different_strands``, or
        ``flanks_out_of_order``).
    ``unknown``
        A flank is missing or cannot be placed once. ``reason`` names the first
        problem found, with ``left`` or ``right``: ``flank_at_contig_end``,
        ``flank_with_gap``, ``flank_not_placed_in_source``,
        ``flank_not_unique_in_source``, ``flank_not_placed``, or ``flank_not_unique``.

    A place that is not found in B is thereby **not** known to be absent from B.
    Only ``empty`` says that, and only for this one site.

``other_contig``, ``other_start``, and ``other_end`` give the stretch of B between the
flanks. ``other_span`` counts the bases of B between the last aligned base of the left
flank and the first aligned base of the right one, and ``source_span`` the bases of A
between the same two bases. The states compare these two numbers.

``at_annotated_gene`` says, with ``--annotation``, whether that stretch of B overlaps
one of the member transcripts where it is annotated: ``yes`` for an intron lost at the
gene and ``no`` for a copy elsewhere.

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
    "junctions",
    "introns",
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
    "junctions",
    "introns",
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
    "other_places",
    "at_annotated_gene",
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


def places_of(rows: list[dict[str, str]]) -> list[dict]:
    """Group the rows without their intron into places, merged where they overlap."""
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
            }
        )
    pieces.sort(key=lambda piece: (piece["contig"], piece["start"], piece["end"]))
    places: list[dict] = []
    for piece in pieces:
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
                }
            )
    for place in places:
        members: dict[str, dict[int, int]] = {}
        for piece in place["pieces"]:
            members.setdefault(piece["transcript_id"], {})[piece["index"]] = piece["intron"]
        # the transcript with the most junctions here stands for the place where one
        # number is needed
        main = max(members, key=lambda name: (len(members[name]), name))
        answers = {piece["at_annotated_locus"] for piece in place["pieces"]}
        place.update(
            length=place["end"] - place["start"] + 1,
            strands="".join(sorted({piece["strand"] for piece in place["pieces"]})),
            gene_ids=";".join(sorted({piece["gene_id"] for piece in place["pieces"]})),
            members=";".join(
                f"{name}:{','.join(map(str, sorted(indexes)))}"
                for name, indexes in sorted(members.items())
            ),
            junctions=len(members[main]),
            introns=sum(members[main].values()),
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
    print(f"{len(places)} places, {counts['flanks_ok']} flanks written", file=sys.stderr)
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


def allele(place: dict, own: dict, other: dict, options) -> dict:
    """What the other assembly holds at one place: state, reason, and where."""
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
    }
    length, introns = int(place["length"]), int(place["introns"])
    tolerance = max(options.same_tolerance, 0.05 * length)
    if span < -options.same_tolerance:
        return {"state": "unresolved", "reason": "flanks_out_of_order", **where}
    # the bases that A holds between the flanks and B does not
    more = source_span - span
    if abs(more) <= tolerance:
        return {"state": "occupied", "reason": ".", **where}
    if introns and abs(more + introns) <= max(20, 0.2 * introns) + tolerance:
        return {"state": "with_introns", "reason": ".", **where}
    least = max(options.min_length, length - options.max_overhang - tolerance)
    if least <= more <= length + options.max_extra:
        return {"state": "empty", "reason": ".", **where}
    return {"state": "unresolved", "reason": "size_differs", **where}


def annotated_spans(path: str) -> dict[str, tuple[str, int, int]]:
    """(contig, first intron base, last intron base) of each transcript."""
    spans: dict[str, tuple[str, int, int]] = {}
    for row in read_table(path, {"transcript_id", "contig", "intron_start", "intron_end"}):
        contig, first, last = row["contig"], int(row["intron_start"]), int(row["intron_end"])
        known = spans.get(row["transcript_id"])
        if known:
            first, last = min(first, known[1]), max(last, known[2])
        spans[row["transcript_id"]] = (contig, first, last)
    return spans


def compare(options) -> int:
    for name in ("min_identity", "rival_share", "rival_identity"):
        if not 0 < getattr(options, name) <= 1:
            raise SystemExit(f"--{name.replace('_', '-')} must be more than 0 and at most 1")
    places = read_table(options.places, set(PLACE_COLUMNS))
    own, other = read_hits(options.own_sam), read_hits(options.other_sam)
    known = {f"{place['place_id']}|{side}" for place in places for side in ("left", "right")}
    strangers = (set(own) | set(other)) - known
    if strangers:
        raise SystemExit(
            f"{len(strangers)} aligned sequences are not flanks of {options.places}, "
            f"for example {sorted(strangers)[0]}"
        )
    other_places: dict[str, list[dict]] = {}
    if options.other_places:
        for row in read_table(options.other_places, set(PLACE_COLUMNS)):
            other_places.setdefault(row["contig"], []).append(row)
    spans = annotated_spans(options.annotation) if options.annotation else {}
    counts: Counter = Counter()
    with open(f"{options.prefix}.alleles.tsv", "w") as out:
        out.write("\t".join(ALLELE_COLUMNS) + "\n")
        for place in places:
            found = allele(place, own, other, options)
            found["other_places"] = found["at_annotated_gene"] = "."
            if found["other_contig"] != ".":
                low, high = sorted((found["other_start"], found["other_end"]))
                if options.other_places:
                    there = [
                        row["place_id"]
                        for row in other_places.get(found["other_contig"], ())
                        if int(row["start"]) <= high and int(row["end"]) >= low
                    ]
                    found["other_places"] = ";".join(there) or "."
                    if there and found["state"] == "empty":
                        found["state"] = "unresolved"
                        found["reason"] = "place_in_other_at_empty_site"
                if spans:
                    transcripts = [member.split(":")[0] for member in place["members"].split(";")]
                    at_gene = any(
                        spans[name][0] == found["other_contig"]
                        and spans[name][1] <= high
                        and spans[name][2] >= low
                        for name in transcripts
                        if name in spans
                    )
                    found["at_annotated_gene"] = "yes" if at_gene else "no"
            counts[found["state"]] += 1
            if found["reason"] != ".":
                counts[f"{found['state']}:{found['reason']}"] += 1
            out.write(
                "\t".join(str({**place, **found}[column]) for column in ALLELE_COLUMNS) + "\n"
            )
    states = ("occupied", "empty", "with_introns", "unresolved", "unknown")
    summary = {
        "places": len(places),
        "states": {state: counts[state] for state in states},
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
    compare_.add_argument("own_sam", help="the flanks aligned to their own assembly")
    compare_.add_argument("other_sam", help="the flanks aligned to the other assembly")
    compare_.add_argument("prefix", help="start of the two output file names")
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
    compare_.set_defaults(run=compare)
    options = parser.parse_args()
    return options.run(options)


if __name__ == "__main__":
    sys.exit(main())
