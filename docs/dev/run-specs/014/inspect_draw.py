#!/usr/bin/env python3
"""A drawn set of introns of run 012, molecule by molecule, and the annotated introns
of the same gene beside each.

Run 012 counted what the support of an intron would be if a record had to hold the
junction (``docs/dev/benchmarks/aligned_at_junction.py``). The review agent drew fifteen
introns of its long-read table for a closer look (``draw.tsv`` in this folder). This
script describes them from the tables that are already there. **It aligns nothing,
changes no call, assigns no origin to a molecule, and looks no gene up anywhere.**

    python inspect_draw.py molecules --draw draw.tsv --records records.tsv \\
        --rows g.genome_evidence.tsv --introns aligned.introns.tsv --out inspect/long

``--records`` is the table of the ``records`` step of ``aligned_at_junction.py``,
``--rows`` the rows of the genome stage that it was compared with, and ``--introns``
the ``aligned.introns.tsv`` of that comparison. A gene of the draw is found in the
tables with or without ``--gene-prefix`` (``Dmel_``). ``--shared-only`` takes the
introns of the draw that have a line of the short table, and ``--lines`` the introns
of the lines of the long table that it names. The draw file itself is never changed.

**A site** is an annotated intron of a gene of the draw that has rows in these tables.
An annotated intron without a supporting record is in none of them. For a drawn intron
the sites are, by ``relation``:

``drawn``
    the drawn intron itself.
``candidate``
    another intron of the gene that overlaps the drawn one and has its start within
    ``--near`` bases (50) of the drawn start **and** its end within as many of the
    drawn end: another annotated boundary for the same intron.
``context``
    any other intron of the gene that overlaps the drawn one or lies within ``--near``
    bases of it: a neighbor. One read can lie across the drawn intron and a neighbor,
    so a molecule that the two share says nothing about the drawn boundary.

**The class of a row,** from what its record does at the junction of its transcript:

``left_out``
    the genome stage says ``parent_with_intron``. The row does not count.
``direct``
    five aligned bases on each side and a read base at each of the two bases that meet
    at the junction: the condition that the review agent and the implementation both
    nominated (``aligned_5_and_boundary_aligned``).
``possible_shift``
    not crossed by one deletion or skip, five aligned bases on each side, and a read
    base at exactly one of the two bases (review agent, 11 December 2026). It is an
    alignment pattern that is consistent with a junction a few bases away, and names
    no junction.
``crossed``
    one deletion or skip lies over both bases.
``other``
    none of these, for example fewer than five aligned bases on a side.

**The class of a molecule at a site** is the first of ``direct``, ``possible_shift``,
``crossed``, ``other``, and ``left_out`` that one of its rows there has, at any
transcript of the gene with that intron and by either mate. A molecule is a read group
and a read name. Direct evidence comes first.

**The pattern of a row** is which of the two bases lacks a read base (``none``,
``before``, ``after``, ``both``, on the transcript, which is the other way round in the
genome for a gene on the minus strand), what crosses, the longest deletion or skip that
touches either base, the read bases inserted between them, and the smaller number of
aligned bases on a side, up to 5. The gap is that of
``retrodetector.cigar.junction_boundary``: the longest one, and not a distance to
another junction.

**The placement of a molecule** is taken from all rows of its class, and not from the
first of them: ``gene_contig`` when both read bases of every such row lie on the contig
of the gene, ``another_contig`` when both lie elsewhere in every row, ``split`` when
one does and one does not, ``unplaced`` when the genome stage gives no place, and
``conflicting`` when its rows of that class do not agree.

It writes, each with the ``selection``, ``stratum``, and line of the draw:

``.sites.tsv``
    one row for a drawn intron and a site: its relation, where it lies
    (``start_offset``, ``end_offset``), the molecules of each class there,
    ``direct_without_insertion`` (direct by a row with no read base inserted between
    the two bases), and what the molecules of the drawn intron are at this site:
    ``shared_with_drawn``, ``direct_at_both``, ``direct_here_and_not_at_drawn``, of
    those ``without_insertion``, and of those ``by_a_mate_with_a_row_at_drawn``: a
    mate that has a row at the drawn intron is direct here by a row of its own. The
    rest are direct here by the other mate of the pair only.
``.candidates.tsv``
    one row for a drawn intron: of the molecules that are not direct there, the
    distinct ones that also meet the direct criterion at a candidate, without an
    insertion at a candidate, at more than one candidate (a tie, which this script
    does not break), and at a context site and no candidate.
``.patterns.tsv``
    molecules at each drawn intron by class and pattern. A molecule whose rows of its
    class have more than one pattern is ``mixed``. ``.kinds.tsv`` has the rows by the
    same pattern and the category of the genome stage.
``.placement.tsv``
    molecules at each drawn intron by class and placement.
``.row_pairs.tsv``
    for the molecules that have five aligned bases on each side on one row and both
    boundary bases on another, and both on none: the pattern of the first kind of row
    beside the pattern of the second, by molecule.
``.examples.tsv``
    up to ``--examples`` molecules (5) for each drawn intron, chosen by a rule and not
    by eye. The order within a class is that of the SHA-256 of
    ``DRAW|LINE|READ_GROUP|READ_NAME`` (``DRAW`` is the first twelve characters of the
    checksum of the draw file). One molecule each of ``possible_shift``, ``crossed``,
    and ``other`` where there is one, then two that are direct, then whatever is next
    in the order among those four classes until there are five. No molecule that is
    ``left_out`` is taken. One row for each row of such a molecule at any site.
``.molecules.tsv``
    one row for a drawn intron and a molecule, with its read name: its class,
    placement, and pattern, one of its rows of that class as an example (the one with
    the lowest record number, and no more than an example), and the candidates and
    context sites where it is direct. **This table holds every read name and stays on
    scratch.**
``.summary.json``
    the draw's checksum, the settings, and the counts for each drawn intron.

**It stops** when a row of the genome stage has no record, or the record of another
read, when a gene or an intron of the draw has no row, when ``--introns`` lacks a
column that is checked, and when its own counts at a site are not those of
``--introns``: the molecules that count, the direct ones, the direct ones without an
inserted base (``supporting_aligned_5_and_junction_held``), and the direct and shifted
together against ``supporting_aligned_5_and_not_crossed``, which they cannot exceed.
The order of the rows in ``--rows`` changes no table.

    samtools view TX.bam | python inspect_draw.py records \\
        --examples inspect/long.examples.tsv --genome-sam supporting.sam \\
        --out inspect/long

reads the transcript alignments in the order of the evidence table and writes, for the
rows of the examples, ``.transcript_records.tsv``: the record number, flag, strand,
first and last base on the transcript, the first and last read base that the record
aligns (in the read as it was sequenced), the clipped bases, the operations within
``--window`` transcript bases of the junction (30), and the whole CIGAR. It stops when
a record is not the one of the examples by its number, read group, read name, mate,
and transcript. From ``--genome-sam`` it writes ``.genome_records.tsv``: every genome
record of those molecules, found by read group and read name, with the number of the
record in that file, its mate, contig, first and last base, strand, the first and last
read base that it aligns, its mapping quality, whether it is primary, supplementary,
or secondary, and its CIGAR. **No base of a read is written,** and no name of a read
but those of the examples. The tables give spans. Whether a read runs on beside a
place is for whoever reads the CIGARs to say, mate by mate, and this script does not
say it.

    python inspect_draw.py changed --draw draw.tsv --shared-only \
        --changed-rows rule.changed_rows.tsv --out inspect/short

counts, for each drawn intron that is taken, the rows of a table of changed rows of the
genome stage (``rule.changed_rows.tsv`` of ``docs/dev/run-specs/013/before_and_after.py``)
that are at it by gene, contig, and both ends of the intron, and writes
``.changed_rows.tsv``: the rows, their molecules, and the rows by what the category was
and what it is (``parent_with_intron>unclear:13``). An intron without such a row has a
line with 0.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO / "src"))

from retrodetector.cigar import (  # noqa: E402
    ALIGNED,
    REFERENCE_CONSUMING,
    clip_lengths,
    parse_cigar,
    reference_length,
)

CLASSES = ("direct", "possible_shift", "crossed", "other", "left_out")
SAMPLED = CLASSES[:4]  # no molecule that is left out is an example
RESERVED = ("possible_shift", "crossed", "other")
FLANK = 5
NOT_COUNTED = "parent_with_intron"
# the counts of the comparison that this script must come to itself, and one that its
# direct and shifted molecules together cannot exceed
EQUAL = ("supporting", "supporting_aligned_5_and_boundary_aligned")
EQUAL += ("supporting_aligned_5_and_junction_held",)
LIMIT = "supporting_aligned_5_and_not_crossed"
CHECKED = (*EQUAL, LIMIT)
DRAW_COLUMNS = ("selection", "stratum", "long_table_line", "gene_id", "contig")
DRAW_COLUMNS += ("intron_start", "intron_end", "short_line_if_shared_boundary_loss")
DRAWN = ("selection", "stratum", "long_table_line", "gene_id")
PATTERN = ("boundary_base_missing", "crossed_by", "gap_length", "inserted_at_junction")
PATTERN += ("smaller_flank",)
PLACEMENTS = ("gene_contig", "another_contig", "split", "unplaced", "conflicting")
SITE_COLUMNS = (
    *DRAWN,
    "contig",
    "drawn_start",
    "drawn_end",
    "site_start",
    "site_end",
    "relation",
    "start_offset",
    "end_offset",
    "molecules",
    *CLASSES,
    "direct_without_insertion",
    "shared_with_drawn",
    "direct_at_both",
    "direct_here_and_not_at_drawn",
    "direct_here_and_not_at_drawn_without_insertion",
    "direct_here_and_not_at_drawn_by_a_mate_with_a_row_at_drawn",
)
CANDIDATE_COLUMNS = (
    *DRAWN,
    "candidates",
    "context_sites",
    "molecules",
    "not_direct_at_drawn",
    "of_those_direct_at_a_candidate",
    "of_those_direct_without_insertion_at_a_candidate",
    "of_those_direct_at_more_than_one_candidate",
    "of_those_direct_at_a_context_site_and_no_candidate",
)
EXAMPLE_ROW = ("record_number", "transcript_id", "junction_index", "aligned_left")
EXAMPLE_ROW += ("aligned_right", "category", "genome_before", "genome_after", "records")
MOLECULE_COLUMNS = (
    *DRAWN,
    "contig",
    "drawn_start",
    "drawn_end",
    "read_group",
    "read_name",
    "class",
    "rows_here",
    "rows_of_this_class",
    "placement",
    *PATTERN,
    *(f"example_{name}" for name in EXAMPLE_ROW),
    "candidates_where_direct",
    "candidates_where_direct_without_insertion",
    "context_sites_where_direct",
)
CHANGED_COLUMNS = (*DRAWN, "contig", "drawn_start", "drawn_end", "changed_rows")
CHANGED_COLUMNS += ("changed_molecules", "rows_by_category_before_and_after")
KIND_COLUMNS = (*DRAWN, "class", *PATTERN, "category", "rows")
PATTERN_COLUMNS = (*DRAWN, "class", *PATTERN, "molecules")
PLACEMENT_COLUMNS = (*DRAWN, "class", "placement", "molecules")
PAIR_COLUMNS = (
    *DRAWN,
    *(f"flank_row_{name}" for name in PATTERN),
    *(f"boundary_row_{name}" for name in PATTERN),
    "molecules",
)
EXAMPLE_COLUMNS = (
    *DRAWN,
    "read_group",
    "read_name",
    "class_at_the_drawn_intron",
    "site_start",
    "site_end",
    "relation",
    "record_number",
    "mate",
    "transcript_id",
    "junction_index",
    "junction_position",
    "class_of_the_row",
)
MIXED = ("mixed",) * len(PATTERN)


def aligned_at_junction():
    path = REPO / "docs/dev/benchmarks/aligned_at_junction.py"
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def table(path: str, needed: tuple[str, ...]) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = [name for name in needed if name not in (reader.fieldnames or [])]
        if missing:
            raise SystemExit(f"{path}: no column {', '.join(missing)}")
        return list(reader)


def write(path: str, columns: tuple[str, ...], rows) -> None:
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE)
        writer.writerow(columns)
        writer.writerows(rows)


def without(gene: str, prefix: str) -> str:
    return gene[len(prefix) :] if prefix and gene.startswith(prefix) else gene


def class_of(at, category: str) -> str:
    """The class of one row, from its record at the junction and its genome category."""
    if category == NOT_COUNTED:
        return "left_out"
    flanks = min(at.aligned_left, at.aligned_right) >= FLANK
    if flanks and at.before_aligned and at.after_aligned:
        return "direct"
    if flanks and not at.crossed_by and at.before_aligned != at.after_aligned:
        return "possible_shift"
    if at.crossed_by:
        return "crossed"
    return "other"


def first_of(classes) -> str:
    return min(classes, key=CLASSES.index)


def pattern_of(at) -> tuple[str, str, str, str, str]:
    """What a record does at the junction, as the five fields of ``PATTERN``."""
    if at.before_aligned and at.after_aligned:
        missing = "none"
    elif at.before_aligned:
        missing = "after"
    else:
        missing = "before" if at.after_aligned else "both"
    flank = min(at.aligned_left, at.aligned_right)
    smaller = str(flank) if flank < FLANK else f"{FLANK}+"
    return (missing, at.crossed_by or ".", str(at.gap_length), str(at.inserted), smaller)


def one_pattern(found) -> tuple[str, ...]:
    """The pattern that every one of these records has, or ``mixed``."""
    patterns = {pattern_of(at) for at in found}
    return patterns.pop() if len(patterns) == 1 else MIXED


def placement_of(rows: list[dict[str, str]], contig: str) -> str:
    """Where the two read bases of these rows lie, by the genome stage, as one word."""
    found = set()
    for row in rows:
        places = [row["genome_before"], row["genome_after"]]
        if any(place in ("", ".") for place in places):
            found.add("unplaced")
            continue
        here = [place.rsplit(":", 1)[0] == contig for place in places]
        found.add("gene_contig" if all(here) else "split" if any(here) else "another_contig")
    return found.pop() if len(found) == 1 else "conflicting"


def relation_of(site, here, near: int) -> str:
    """``drawn``, ``candidate``, or ``context``. A site is (gene, contig, start, end)."""
    if site == here:
        return "drawn"
    overlaps = site[2] <= here[3] and site[3] >= here[2]
    close = abs(site[2] - here[2]) <= near and abs(site[3] - here[3]) <= near
    return "candidate" if overlaps and close else "context"


def order(draw: str, line: str, molecule: tuple[str, str]) -> str:
    return hashlib.sha256("|".join((draw, line, *molecule)).encode()).hexdigest()


def choose(by_class: dict[str, list], most: int) -> list:
    """The examples of one drawn intron. ``by_class`` has, for each class, its molecules
    as (digest, molecule) in the order of the digests."""
    chosen = [by_class[name][0] for name in RESERVED if by_class[name]]
    chosen += by_class["direct"][:2]
    rest = sorted(item for name in SAMPLED for item in by_class[name] if item not in chosen)
    return (chosen + rest)[:most]


def site_text(site) -> str:
    return f"{site[2]}-{site[3]}"


def taken(options) -> tuple[list[dict[str, str]], str]:
    """The introns of the draw that this run of the script looks at, and the checksum
    of the draw file."""
    draw_sum = hashlib.sha256(Path(options.draw).read_bytes()).hexdigest()
    if options.draw_sha256 and options.draw_sha256 != draw_sum:
        raise SystemExit(f"{options.draw} has the SHA-256 {draw_sum}, not {options.draw_sha256}")
    drawn = table(options.draw, DRAW_COLUMNS)
    if options.shared_only:
        drawn = [row for row in drawn if row["short_line_if_shared_boundary_loss"] != "."]
    if options.lines:
        absent = [
            line for line in options.lines if line not in {r["long_table_line"] for r in drawn}
        ]
        if absent:
            raise SystemExit(f"{options.draw}: no line {', '.join(absent)} of the long table")
        drawn = [row for row in drawn if row["long_table_line"] in options.lines]
    if not drawn:
        raise SystemExit(f"{options.draw}: no intron to look at")
    return drawn, draw_sum


def molecules(options) -> int:
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    drawn, draw_sum = taken(options)
    prefix = options.gene_prefix
    genes = {row["gene_id"] for row in drawn}
    measured = aligned_at_junction().load_records(options.records)
    needed = ("record_number", "read_group", "read_name", "mate", "gene_id", "transcript_id")
    needed += ("junction_index", "junction_position", "contig", "intron_start", "intron_end")
    needed += ("genome_before", "genome_after", "records", "category")
    # the rows of the genes of the draw, by gene and intron, in an order of their own
    by_site: dict[tuple, list[tuple[dict, object, str]]] = defaultdict(list)
    for row in table(options.rows, needed):
        gene = without(row["gene_id"], prefix)
        if gene not in genes:
            continue
        key = (int(row["record_number"]), row["transcript_id"], row["junction_index"])
        at = measured.get(key)
        read = (row["read_group"], row["read_name"], row["mate"])
        if at is None or at.read != read:
            raise SystemExit(
                f"{options.rows}: record {key[0]} at {key[1]} junction {key[2]} is "
                f"{'not in' if at is None else 'of another read in'} {options.records}"
            )
        site = (gene, row["contig"], int(row["intron_start"]), int(row["intron_end"]))
        by_site[site].append((row, at, class_of(at, row["category"])))
    for found in by_site.values():
        found.sort(
            key=lambda item: (
                int(item[0]["record_number"]),
                item[0]["transcript_id"],
                item[0]["junction_index"],
            )
        )
    counted = {}
    columns = ("gene_id", "contig", "intron_start", "intron_end", *CHECKED)
    for line in table(options.introns, columns):
        site = (without(line["gene_id"], prefix), line["contig"])
        counted[(*site, int(line["intron_start"]), int(line["intron_end"]))] = line

    def of_molecules(site) -> dict[tuple[str, str], list]:
        found = defaultdict(list)
        for row, at, kind in by_site[site]:
            found[(row["read_group"], row["read_name"])].append((row, at, kind))
        return found

    out = {name: [] for name in ("sites", "candidates", "molecules", "examples")}
    kinds, patterns, placements, pairs = Counter(), Counter(), Counter(), Counter()
    summary = {
        "draw": options.draw,
        "draw_sha256": draw_sum,
        "records": options.records,
        "rows": options.rows,
        "introns": options.introns,
        "near": options.near,
        "flank": FLANK,
        "shared_only": bool(options.shared_only),
        "lines": options.lines or [],
        "drawn_introns": len(drawn),
        "sites": 0,
        "drawn_introns_with_a_candidate": 0,
        "drawn_introns_with_a_context_site": 0,
        "by_drawn_intron": [],
    }
    for entry in drawn:
        gene, contig = entry["gene_id"], entry["contig"]
        start, end = int(entry["intron_start"]), int(entry["intron_end"])
        here = (gene, contig, start, end)
        about = [entry[name] for name in DRAWN]
        if here not in by_site:
            raise SystemExit(f"{options.rows}: no row of {gene} at {contig}:{start}-{end}")
        sites = sorted(
            site
            for site in by_site
            if site[:2] == (gene, contig)
            and site[2] <= end + options.near
            and site[3] >= start - options.near
        )
        relations = {site: relation_of(site, here, options.near) for site in sites}
        per_site = {}
        for site in sites:
            found = of_molecules(site)
            classes = {
                molecule: first_of(kind for _row, _at, kind in rows)
                for molecule, rows in found.items()
            }
            per_site[site] = (found, classes)
        found_here, at_drawn = per_site[here]
        # where each molecule of the drawn intron is direct, by the relation of the site
        direct_at = {relation: defaultdict(list) for relation in ("candidate", "context")}
        plain_at = defaultdict(list)
        for site in sites:
            found, classes = per_site[site]
            tally = Counter(classes.values())
            plain = {
                molecule
                for molecule, rows in found.items()
                if any(kind == "direct" and not at.inserted for _row, at, kind in rows)
            }
            line = counted.get(site)
            if line is None:
                raise SystemExit(f"{options.introns}: no line for {' '.join(map(str, site))}")
            supporting = sum(tally[name] for name in CLASSES if name != "left_out")
            mine = (supporting, tally["direct"], len(plain))
            for column, value in zip(EQUAL, mine, strict=True):
                if int(line[column]) != value:
                    raise SystemExit(
                        f"{' '.join(map(str, site))}: {value} molecules by this script and "
                        f"{line[column]} in {column} of {options.introns}"
                    )
            if tally["direct"] + tally["possible_shift"] > int(line[LIMIT]):
                raise SystemExit(
                    f"{' '.join(map(str, site))}: more direct and shifted molecules than "
                    f"{LIMIT} of {options.introns}"
                )
            shared = [molecule for molecule in classes if molecule in at_drawn]
            both = [m for m in shared if classes[m] == "direct" and at_drawn[m] == "direct"]
            only_here = [m for m in shared if classes[m] == "direct" and at_drawn[m] != "direct"]
            same_mate = 0
            for molecule in only_here:
                mates_here = {row["mate"] for row, _at, kind in found[molecule] if kind == "direct"}
                mates_drawn = {row["mate"] for row, _at, _kind in found_here[molecule]}
                same_mate += bool(mates_here & mates_drawn)
            out["sites"].append(
                [*about, contig, start, end, site[2], site[3], relations[site]]
                + [site[2] - start, site[3] - end, len(classes)]
                + [tally[name] for name in CLASSES]
                + [len(plain), len(shared), len(both), len(only_here)]
                + [sum(m in plain for m in only_here), same_mate]
            )
            if site != here:
                for molecule in shared:
                    if classes[molecule] == "direct":
                        direct_at[relations[site]][molecule].append(site)
                        if molecule in plain and relations[site] == "candidate":
                            plain_at[molecule].append(site)
        summary["sites"] += len(sites)
        has = Counter(relations.values())
        summary["drawn_introns_with_a_candidate"] += has["candidate"] > 0
        summary["drawn_introns_with_a_context_site"] += has["context"] > 0
        not_direct = [m for m, kind in at_drawn.items() if kind != "direct"]
        at_candidate = [m for m in not_direct if direct_at["candidate"].get(m)]
        context_only = [
            m
            for m in not_direct
            if direct_at["context"].get(m) and not direct_at["candidate"].get(m)
        ]
        out["candidates"].append(
            [*about, has["candidate"], has["context"], len(at_drawn), len(not_direct)]
            + [len(at_candidate), sum(bool(plain_at.get(m)) for m in not_direct)]
            + [sum(len(direct_at["candidate"].get(m, [])) > 1 for m in not_direct)]
            + [len(context_only)]
        )
        flank = boundary = apart_only = 0
        by_class: dict[str, list] = {name: [] for name in CLASSES}
        tally_placement = {name: Counter() for name in CLASSES}
        for molecule in sorted(found_here):
            rows = found_here[molecule]
            kind = at_drawn[molecule]
            of_class = [(row, at) for row, at, row_kind in rows if row_kind == kind]
            pattern = one_pattern(at for _row, at in of_class)
            placement = placement_of([row for row, _at in of_class], contig)
            patterns[(*about, kind, *pattern)] += 1
            placements[(*about, kind, placement)] += 1
            tally_placement[kind][placement] += 1
            row, at = of_class[0]
            example = [row["record_number"], row["transcript_id"], row["junction_index"]]
            example += [at.aligned_left, at.aligned_right, row["category"]]
            example += [row["genome_before"], row["genome_after"], row["records"]]
            where = [
                ";".join(site_text(site) for site in found) or "."
                for found in (
                    direct_at["candidate"].get(molecule, []),
                    plain_at.get(molecule, []),
                    direct_at["context"].get(molecule, []),
                )
            ]
            out["molecules"].append(
                [*about, contig, start, end, *molecule, kind, len(rows), len(of_class)]
                + [placement, *pattern, *example, *where]
            )
            digest = order(draw_sum[:12], entry["long_table_line"], molecule)
            by_class[kind].append((digest, molecule))
            # each half of the condition on another row, and both on none
            counting = [at for row, at, _kind in rows if row["category"] != NOT_COUNTED]
            with_flank = [a for a in counting if min(a.aligned_left, a.aligned_right) >= FLANK]
            with_boundary = [a for a in counting if a.before_aligned and a.after_aligned]
            flank += bool(with_flank)
            boundary += bool(with_boundary)
            if with_flank and with_boundary and kind != "direct":
                apart_only += 1
                pairs[(*about, *one_pattern(with_flank), *one_pattern(with_boundary))] += 1
        for row, at, kind in by_site[here]:
            kinds[(*about, kind, *pattern_of(at), row["category"])] += 1
        for name in CLASSES:
            by_class[name].sort()
        chosen = [molecule for _digest, molecule in choose(by_class, options.examples)]
        for molecule in chosen:
            for site in sites:
                for row, _at, kind in per_site[site][0].get(molecule, []):
                    out["examples"].append(
                        [*about, *molecule, at_drawn[molecule], site[2], site[3]]
                        + [relations[site], row["record_number"], row["mate"]]
                        + [row["transcript_id"], row["junction_index"]]
                        + [row["junction_position"], kind]
                    )
        tally = Counter(at_drawn.values())
        summary["by_drawn_intron"].append(
            {
                "long_table_line": int(entry["long_table_line"]),
                "selection": entry["selection"],
                "stratum": entry["stratum"],
                "gene_id": gene,
                "candidates": has["candidate"],
                "context_sites": has["context"],
                "molecules": len(at_drawn),
                "molecules_that_count": len(at_drawn) - tally["left_out"],
                **{name: tally[name] for name in CLASSES},
                "not_direct_here_and_direct_at_a_candidate": len(at_candidate),
                "not_direct_here_and_direct_at_a_context_site_only": len(context_only),
                "placement_by_class": {
                    name: {place: tally_placement[name][place] for place in PLACEMENTS}
                    for name in CLASSES
                    if tally[name]
                },
                "examples": len(chosen),
                "molecules_with_five_aligned_bases_on_each_side_on_a_row": flank,
                "molecules_with_both_boundary_bases_on_a_row": boundary,
                "molecules_with_each_on_another_row_and_both_on_none": apart_only,
                # molecules that pass five aligned bases and are not crossed, in the table
                # of the comparison. With no row that is not crossed and lacks both
                # bases, they are the direct and the shifted molecules together.
                "aligned_5_and_not_crossed_in_the_table": int(counted[here][LIMIT]),
            }
        )
    write(options.out + ".sites.tsv", SITE_COLUMNS, out["sites"])
    write(options.out + ".candidates.tsv", CANDIDATE_COLUMNS, out["candidates"])
    write(options.out + ".molecules.tsv", MOLECULE_COLUMNS, out["molecules"])
    write(options.out + ".examples.tsv", EXAMPLE_COLUMNS, out["examples"])
    for name, columns, counts in (
        ("kinds", KIND_COLUMNS, kinds),
        ("patterns", PATTERN_COLUMNS, patterns),
        ("placement", PLACEMENT_COLUMNS, placements),
        ("row_pairs", PAIR_COLUMNS, pairs),
    ):
        ordered = sorted(counts.items(), key=lambda item: item[0])
        write(f"{options.out}.{name}.tsv", columns, [[*key, n] for key, n in ordered])
    with open(options.out + ".summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    print(
        f"{len(drawn)} drawn introns, {summary['sites']} sites, "
        f"{summary['drawn_introns_with_a_candidate']} drawn introns with a candidate, "
        f"{summary['drawn_introns_with_a_context_site']} with a context site",
        file=sys.stderr,
    )
    return 0


def stretch(cigar: str, position: int, junction: int, window: int) -> str:
    """The operations of a record from ``window`` reference bases before the junction to
    ``window`` after it, as a CIGAR of that stretch. ``junction`` is the last reference
    base before the junction. Read bases inserted inside the stretch are kept."""
    first, last = junction - window + 1, junction + window
    found = []
    at = position - 1  # last reference base consumed so far
    for length, code in parse_cigar(cigar):
        if code in REFERENCE_CONSUMING:
            start, end = at + 1, at + length
            inside = min(end, last) - max(start, first) + 1
            if inside > 0:
                found.append(f"{inside}{code}")
            at = end
        elif code == "I" and first - 1 <= at < last and found:
            found.append(f"{length}I")
    return "".join(found) or "."


def as_sequenced(cigar: str, reverse: bool) -> tuple[int, int, int]:
    """The first and last read base that a record **aligns** (``M``, ``=``, or ``X``),
    counted in the read as it was sequenced, and the length of the read with its
    clipped bases. A read base that is inserted or clipped is not aligned: for
    ``5I115M`` the first aligned base is 6. With no aligned base, 0 and 0."""
    operations = parse_cigar(cigar)
    whole = sum(length for length, code in operations if code in "MIS=XH")
    at = first = last = 0
    for length, code in operations:
        if code in ALIGNED:
            first = first or at + 1
            last = at + length
        if code in "MIS=XH":
            at += length
    if not first:
        return 0, 0, whole
    return (whole - last + 1, whole - first + 1, whole) if reverse else (first, last, whole)


def group_of(fields: list[str]) -> str:
    return next((tag[5:] for tag in fields[11:] if tag.startswith("RG:Z:")), "")


def evidence_mate(flag: int) -> str:
    """The mate of a record as ``retrodetector junction-evidence`` writes it: 1 or 2 for
    a paired read with exactly one of the two flags, and 0 otherwise."""
    if flag & 0x1 and bool(flag & 0x40) != bool(flag & 0x80):
        return "1" if flag & 0x40 else "2"
    return "0"


def genome_mate(flag: int) -> str:
    """The mate of a genome record as ``retrodetector genome-evidence`` takes it."""
    return "1" if flag & 0x40 else "2" if flag & 0x80 else "0"


def records(options) -> int:
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    examples = table(options.examples, EXAMPLE_COLUMNS)
    wanted: dict[int, list[dict[str, str]]] = defaultdict(list)
    drawn_of: dict[tuple[str, str], set[tuple[str, ...]]] = defaultdict(set)
    for row in examples:
        wanted[int(row["record_number"])].append(row)
        drawn_of[(row["read_group"], row["read_name"])].add(tuple(row[name] for name in DRAWN))
    out_rows = []
    number = 0
    seen = set()
    for line in sys.stdin:
        if line.startswith("@") or not line.strip():
            continue
        number += 1
        if number not in wanted:
            continue
        fields = line.rstrip("\n").split("\t")
        flag = int(fields[1])
        found = (group_of(fields), fields[0], evidence_mate(flag), fields[2])
        for row in wanted[number]:
            named = (row["read_group"], row["read_name"], row["mate"], row["transcript_id"])
            if found != named:
                raise SystemExit(
                    f"record {number} is {found} (read group, read, mate, transcript), "
                    f"and the examples have {named}. The alignments are not those of "
                    "the evidence table, or not in its order."
                )
            operations = parse_cigar(fields[5])
            left, right = clip_lengths(operations)
            position = int(fields[3])
            first, last, whole = as_sequenced(fields[5], bool(flag & 16))
            local = stretch(fields[5], position, int(row["junction_position"]), options.window)
            out_rows.append(
                [row[name] for name in EXAMPLE_COLUMNS]
                + [flag, "-" if flag & 16 else "+", position]
                + [position + reference_length(operations) - 1, first, last, whole]
                + [left, right, local, fields[5]]
            )
            seen.add(number)
    absent = sorted(set(wanted) - seen)
    if absent:
        raise SystemExit(f"{len(absent)} records of the examples are not in the alignments")
    columns = (*EXAMPLE_COLUMNS, "flag", "strand", "first_base", "last_base")
    columns += ("first_read_base", "last_read_base", "read_length", "clipped_left")
    columns += ("clipped_right", "at_the_junction", "cigar")
    write(options.out + ".transcript_records.tsv", columns, out_rows)
    genome_rows = []
    number = 0
    with open(options.genome_sam) as handle:
        for line in handle:
            if line.startswith("@") or not line.strip():
                continue
            number += 1
            fields = line.rstrip("\n").split("\t")
            molecule = (group_of(fields), fields[0])
            if molecule not in drawn_of:
                continue
            flag = int(fields[1])
            head = [number, *molecule, genome_mate(flag), flag]
            if flag & 4 or fields[5] == "*":
                tail = [*["."] * 8, "unmapped", "."]
            else:
                reverse = bool(flag & 16)
                first, last, whole = as_sequenced(fields[5], reverse)
                kind = "secondary" if flag & 256 else "supplementary" if flag & 2048 else "primary"
                position = int(fields[3])
                end = position + reference_length(parse_cigar(fields[5])) - 1
                tail = [fields[2], position, end, "-" if reverse else "+", first, last, whole]
                tail += [fields[4], kind, fields[5]]
            for about in sorted(drawn_of[molecule]):
                genome_rows.append([*about, *head, *tail])
    columns = (*DRAWN, "record_number", "read_group", "read_name", "mate", "flag", "contig")
    columns += ("first_base", "last_base", "strand", "first_read_base", "last_read_base")
    columns += ("read_length", "mapping_quality", "kind", "cigar")
    genome_rows.sort(key=lambda row: (int(row[2]), row[5], row[6], row[7], row[4]))
    write(options.out + ".genome_records.tsv", columns, genome_rows)
    print(
        f"{len(out_rows)} transcript records and {len(genome_rows)} genome records of "
        f"{len(drawn_of)} molecules",
        file=sys.stderr,
    )
    return 0


def changed(options) -> int:
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    drawn, _draw_sum = taken(options)
    needed = ("category_before", "category", "read_group", "read_name", "gene_id", "contig")
    rows = table(options.changed_rows, (*needed, "intron_start", "intron_end"))
    out_rows = []
    for entry in drawn:
        here = (entry["gene_id"], entry["contig"], entry["intron_start"], entry["intron_end"])
        found = [
            row
            for row in rows
            if (without(row["gene_id"], options.gene_prefix), row["contig"]) == here[:2]
            and (row["intron_start"], row["intron_end"]) == here[2:]
        ]
        by = Counter((row["category_before"], row["category"]) for row in found)
        said = ";".join(f"{before}>{after}:{n}" for (before, after), n in sorted(by.items()))
        out_rows.append(
            [entry[name] for name in DRAWN]
            + [*here[1:], len(found), len({(row["read_group"], row["read_name"]) for row in found})]
            + [said or "."]
        )
    write(options.out + ".changed_rows.tsv", CHANGED_COLUMNS, out_rows)
    print(
        f"{sum(row[-3] for row in out_rows)} changed rows at {len(drawn)} drawn introns",
        file=sys.stderr,
    )
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    steps = parser.add_subparsers(dest="step", required=True)
    first = steps.add_parser("molecules")
    third = steps.add_parser("changed")
    for step in (first, third):
        step.add_argument("--draw", required=True)
        step.add_argument("--draw-sha256")
        step.add_argument("--gene-prefix", default="Dmel_")
        which = step.add_mutually_exclusive_group()
        which.add_argument("--shared-only", action="store_true")
        which.add_argument("--lines", nargs="+")
        step.add_argument("--out", required=True)
    first.add_argument("--records", required=True)
    first.add_argument("--rows", required=True)
    first.add_argument("--introns", required=True)
    first.add_argument("--near", type=int, default=50)
    first.add_argument("--examples", type=int, default=5)
    third.add_argument("--changed-rows", required=True)
    second = steps.add_parser("records")
    second.add_argument("--examples", required=True)
    second.add_argument("--genome-sam", required=True)
    second.add_argument("--window", type=int, default=30)
    second.add_argument("--out", required=True)
    options = parser.parse_args()
    return {"molecules": molecules, "records": records, "changed": changed}[options.step](options)


if __name__ == "__main__":
    sys.exit(main())
