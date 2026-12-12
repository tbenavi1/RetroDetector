#!/usr/bin/env python3
"""A drawn set of introns of run 012, molecule by molecule, and the annotated introns
of the same gene beside each.

Run 012 counted what the support of an intron would be if a record had to hold the
junction (``docs/dev/benchmarks/aligned_at_junction.py``). The review agent drew fifteen
introns of its long-read table for a closer look (``draw.tsv`` in this folder). This
script describes them from the tables that are already there. **It aligns nothing,
changes no call, and looks no gene up anywhere.**

    python inspect_draw.py molecules --draw draw.tsv --records records.tsv \\
        --rows g.genome_evidence.tsv --introns aligned.introns.tsv --out inspect/long

``--records`` is the table of the ``records`` step of ``aligned_at_junction.py``,
``--rows`` the rows of the genome stage that it was compared with, and ``--introns``
the ``aligned.introns.tsv`` of that comparison. A gene of the draw is found in the
tables with or without ``--gene-prefix`` (``Dmel_``). ``--shared-only`` takes the
introns of the draw that have a line of the short table.

**A site** is an annotated intron of a gene of the draw that has rows: the drawn intron
itself, and every other intron of the gene that overlaps it or lies within ``--near``
bases of it (50). They are the competing annotations of the drawn intron.

**The class of a row,** from what its record does at the junction of its transcript:

``left_out``
    the genome stage says ``parent_with_intron``. The row does not count.
``direct``
    five aligned bases on each side and a read base at each of the two bases that meet
    at the junction: the condition that the review agent and the implementation both
    nominated (``aligned_5_and_boundary_aligned``).
``possible_shift``
    not crossed by one deletion or skip, five aligned bases on each side, and a read
    base at exactly one of the two bases (review agent, 11 December 2026).
``crossed``
    one deletion or skip lies over both bases.
``other``
    none of these, for example fewer than five aligned bases on a side.

**The class of a molecule at a site** is the first of ``direct``, ``possible_shift``,
``crossed``, ``other``, and ``left_out`` that one of its rows there has, at any
transcript of the gene with that intron and by either mate. A molecule is a read group
and a read name. Direct evidence comes first, so a molecule with a direct row and a
shifted row is direct.

It writes:

``.sites.tsv``
    one row for a drawn intron and a site: where the site lies against the drawn intron
    (``start_offset``, ``end_offset``), the molecules of each class there,
    ``direct_without_insertion`` (direct by a row with no read base inserted between
    the two bases), and what the molecules of the drawn intron are at this site:
    ``shared_with_drawn`` (molecules with rows at both), ``direct_at_both``, and
    ``direct_here_and_not_at_drawn``, which is the count that says whether the
    molecules that fail at the drawn intron belong to this one.
``.molecules.tsv``
    one row for a drawn intron and a molecule: its class there, the row that gives it
    (transcript, the aligned bases on each side, the two bases, what crosses, the
    longest gap, inserted bases, and what the genome stage says of it, with the place
    of the two read bases in the genome), and the best class it has at another site,
    with that site.
``.kinds.tsv``
    the rows at each drawn intron, counted by which of the two bases lacks a read base,
    what crosses, the gap, the inserted bases, and the category of the genome stage.
``.examples.tsv``
    up to five molecules for each drawn intron, chosen by a rule and not by eye: the
    molecules that are direct there and those that are not, each in the order of the
    SHA-256 of ``DRAW|LINE|READ_GROUP|READ_NAME`` (``DRAW`` is the first twelve
    characters of the checksum of the draw file), three that are not direct and two
    that are, or more of one kind when the other has too few. One row for each row of
    such a molecule at any site of the drawn intron, with its record number.
``.summary.json``
    the draw's checksum, the settings, and the counts for each drawn intron. Among
    them: the molecules that have five aligned bases on each side on a row, those that
    have both boundary bases on a row, and those that have each on another row and
    both on none, which are not direct.

**It stops** when a row of the genome stage has no record, or the record of another
read, when a gene or an intron of the draw has no row, and when its own counts at a
site are not those of ``--introns``: the molecules that count, the direct ones
(``supporting_aligned_5_and_boundary_aligned``), and the direct and shifted together
against ``supporting_aligned_5_and_not_crossed``, which they cannot exceed.

    samtools view TX.bam | python inspect_draw.py records \\
        --examples inspect/long.examples.tsv --genome-sam supporting.sam \\
        --out inspect/long

reads the transcript alignments in the order of the evidence table and writes, for the
rows of the examples, ``.transcript_records.tsv``: the flag, the first base on the
transcript, the clipped bases, and the operations of the record within ``--window``
transcript bases of the junction (30), as a CIGAR of that stretch. From ``--genome-sam``
it writes ``.genome_records.tsv``: every genome record of those reads, with its contig,
its first and last base, its strand, the read bases that it aligns (as sequenced), its
mapping quality, and whether it is primary, supplementary, or secondary. Together they
show which side is missing, what the record does there, where the read lies, and
whether it runs on beside the place. **No base of a read is written,** and no name of
a read but those of the examples.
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
    REFERENCE_CONSUMING,
    clip_lengths,
    parse_cigar,
    reference_length,
)

CLASSES = ("direct", "possible_shift", "crossed", "other", "left_out")
FLANK = 5
NOT_COUNTED = "parent_with_intron"
DRAW_COLUMNS = ("selection", "stratum", "long_table_line", "gene_id", "contig")
DRAW_COLUMNS += ("intron_start", "intron_end", "short_line_if_shared_boundary_loss")
SITE_COLUMNS = (
    "selection",
    "stratum",
    "long_table_line",
    "gene_id",
    "contig",
    "drawn_start",
    "drawn_end",
    "site_start",
    "site_end",
    "start_offset",
    "end_offset",
    "is_the_drawn_intron",
    "molecules",
    *CLASSES,
    "direct_without_insertion",
    "shared_with_drawn",
    "direct_at_both",
    "direct_here_and_not_at_drawn",
)
ROW_DETAIL = (
    "transcript_id",
    "junction_index",
    "aligned_left",
    "aligned_right",
    "before_aligned",
    "after_aligned",
    "crossed_by",
    "gap_length",
    "inserted_at_junction",
    "category",
    "genome_before",
    "genome_after",
    "records",
)
MOLECULE_COLUMNS = (
    "long_table_line",
    "gene_id",
    "contig",
    "drawn_start",
    "drawn_end",
    "read_group",
    "read_name",
    "class",
    "rows_here",
    *ROW_DETAIL,
    "best_class_at_another_site",
    "that_site_start",
    "that_site_end",
)
KIND_COLUMNS = (
    "long_table_line",
    "gene_id",
    "class",
    "boundary_base_missing",
    "crossed_by",
    "gap_length",
    "inserted_at_junction",
    "category",
    "rows",
)
EXAMPLE_COLUMNS = (
    "long_table_line",
    "gene_id",
    "read_group",
    "read_name",
    "class_at_the_drawn_intron",
    "site_start",
    "site_end",
    "record_number",
    "mate",
    "transcript_id",
    "junction_index",
    "junction_position",
    "class_of_the_row",
)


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


def missing_base(at) -> str:
    if at.before_aligned and at.after_aligned:
        return "none"
    if at.before_aligned:
        return "after"
    return "before" if at.after_aligned else "both"


def order(draw: str, line: str, molecule: tuple[str, str]) -> str:
    return hashlib.sha256("|".join((draw, line, *molecule)).encode()).hexdigest()


def molecules(options) -> int:
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    draw_sum = hashlib.sha256(Path(options.draw).read_bytes()).hexdigest()
    if options.draw_sha256 and options.draw_sha256 != draw_sum:
        raise SystemExit(f"{options.draw} has the SHA-256 {draw_sum}, not {options.draw_sha256}")
    drawn = table(options.draw, DRAW_COLUMNS)
    if options.shared_only:
        drawn = [row for row in drawn if row["short_line_if_shared_boundary_loss"] != "."]
    if not drawn:
        raise SystemExit(f"{options.draw}: no intron to look at")
    prefix = options.gene_prefix
    genes = {row["gene_id"] for row in drawn}
    measured = aligned_at_junction().load_records(options.records)
    needed = ("record_number", "read_group", "read_name", "mate", "gene_id", "transcript_id")
    needed += ("junction_index", "junction_position", "contig", "intron_start", "intron_end")
    needed += ("genome_before", "genome_after", "records", "category")
    # the rows of the genes of the draw, by gene and intron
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
    counted = {}
    for line in table(options.introns, ("gene_id", "contig", "intron_start", "intron_end")):
        site = (without(line["gene_id"], prefix), line["contig"])
        counted[(*site, int(line["intron_start"]), int(line["intron_end"]))] = line

    def of_molecules(site) -> dict[tuple[str, str], list]:
        found = defaultdict(list)
        for row, at, kind in by_site[site]:
            found[(row["read_group"], row["read_name"])].append((row, at, kind))
        return found

    site_rows, molecule_rows, example_rows = [], [], []
    kinds: Counter = Counter()
    summary = {
        "draw": options.draw,
        "draw_sha256": draw_sum,
        "records": options.records,
        "rows": options.rows,
        "introns": options.introns,
        "near": options.near,
        "flank": FLANK,
        "shared_only": bool(options.shared_only),
        "drawn_introns": len(drawn),
        "sites": 0,
        "drawn_introns_with_another_site": 0,
        "by_drawn_intron": [],
    }
    for entry in drawn:
        gene, contig = entry["gene_id"], entry["contig"]
        start, end = int(entry["intron_start"]), int(entry["intron_end"])
        here = (gene, contig, start, end)
        if here not in by_site:
            raise SystemExit(f"{options.rows}: no row of {gene} at {contig}:{start}-{end}")
        sites = sorted(
            site
            for site in by_site
            if site[:2] == (gene, contig)
            and site[2] <= end + options.near
            and site[3] >= start - options.near
        )
        at_drawn = {
            molecule: first_of(kind for _row, _at, kind in found)
            for molecule, found in of_molecules(here).items()
        }
        best_elsewhere: dict[tuple[str, str], tuple[str, int, int]] = {}
        per_site = {}
        for site in sites:
            found = of_molecules(site)
            classes = {
                molecule: first_of(kind for _row, _at, kind in rows)
                for molecule, rows in found.items()
            }
            per_site[site] = (found, classes)
            tally = Counter(classes.values())
            plain = sum(
                any(kind == "direct" and not at.inserted for _row, at, kind in rows)
                for rows in found.values()
            )
            line = counted.get(site)
            if line is None:
                raise SystemExit(f"{options.introns}: no line for {' '.join(map(str, site))}")
            supporting = sum(tally[name] for name in CLASSES if name != "left_out")
            expected = {
                "supporting": supporting,
                "supporting_aligned_5_and_boundary_aligned": tally["direct"],
            }
            for column, value in expected.items():
                if column in line and int(line[column]) != value:
                    raise SystemExit(
                        f"{' '.join(map(str, site))}: {value} molecules by this script and "
                        f"{line[column]} in {column} of {options.introns}"
                    )
            limit = line.get("supporting_aligned_5_and_not_crossed")
            if limit is not None and tally["direct"] + tally["possible_shift"] > int(limit):
                raise SystemExit(
                    f"{' '.join(map(str, site))}: more direct and shifted molecules than "
                    f"supporting_aligned_5_and_not_crossed of {options.introns}"
                )
            shared = [molecule for molecule in classes if molecule in at_drawn]
            both = sum(classes[m] == "direct" and at_drawn[m] == "direct" for m in shared)
            only_here = sum(classes[m] == "direct" and at_drawn[m] != "direct" for m in shared)
            site_rows.append(
                [
                    entry["selection"],
                    entry["stratum"],
                    entry["long_table_line"],
                    gene,
                    contig,
                    start,
                    end,
                    site[2],
                    site[3],
                    site[2] - start,
                    site[3] - end,
                    "yes" if site == here else "no",
                    len(classes),
                    *(tally[name] for name in CLASSES),
                    plain,
                    len(shared),
                    both,
                    only_here,
                ]
            )
            if site != here:
                for molecule in shared:
                    known = best_elsewhere.get(molecule)
                    if known is None or CLASSES.index(classes[molecule]) < CLASSES.index(known[0]):
                        best_elsewhere[molecule] = (classes[molecule], site[2], site[3])
        summary["sites"] += len(sites)
        summary["drawn_introns_with_another_site"] += len(sites) > 1
        found, classes = per_site[here]
        for molecule in sorted(found):
            kind = classes[molecule]
            row, at, _kind = next(item for item in found[molecule] if item[2] == kind)
            detail = [
                row["transcript_id"],
                row["junction_index"],
                at.aligned_left,
                at.aligned_right,
                "yes" if at.before_aligned else "no",
                "yes" if at.after_aligned else "no",
                at.crossed_by or ".",
                at.gap_length,
                at.inserted,
                row["category"],
                row["genome_before"],
                row["genome_after"],
                row["records"],
            ]
            other = best_elsewhere.get(molecule, (".", ".", "."))
            molecule_rows.append(
                [entry["long_table_line"], gene, contig, start, end, *molecule, kind]
                + [len(found[molecule]), *detail, *other]
            )
        for row, at, kind in by_site[here]:
            where = (missing_base(at), at.crossed_by or ".", at.gap_length, at.inserted)
            kinds[(entry["long_table_line"], gene, kind, *where, row["category"])] += 1
        # the examples: not direct first, then direct, each by the order of a digest
        apart = {False: [], True: []}
        for molecule in sorted(
            found, key=lambda m: order(draw_sum[:12], entry["long_table_line"], m)
        ):
            apart[classes[molecule] == "direct"].append(molecule)
        chosen = apart[False][:3] + apart[True][:2]
        for is_direct, most in ((False, 3), (True, 2)):
            rest = apart[is_direct][most:]
            chosen += rest[: max(0, options.examples - len(chosen))]
        for molecule in chosen[: options.examples]:
            for site in sites:
                for row, _at, kind in per_site[site][0].get(molecule, []):
                    example_rows.append(
                        [entry["long_table_line"], gene, *molecule, classes[molecule]]
                        + [site[2], site[3], row["record_number"], row["mate"]]
                        + [row["transcript_id"], row["junction_index"]]
                        + [row["junction_position"], kind]
                    )
        tally = Counter(classes.values())
        # a molecule can pass each half of the condition on another row of it
        flank = boundary = apart_only = 0
        for molecule, rows in found.items():
            counting = [at for row, at, _kind in rows if row["category"] != NOT_COUNTED]
            has_flank = any(min(at.aligned_left, at.aligned_right) >= FLANK for at in counting)
            has_boundary = any(at.before_aligned and at.after_aligned for at in counting)
            flank += has_flank
            boundary += has_boundary
            apart_only += has_flank and has_boundary and classes[molecule] != "direct"
        summary["by_drawn_intron"].append(
            {
                "long_table_line": int(entry["long_table_line"]),
                "selection": entry["selection"],
                "stratum": entry["stratum"],
                "gene_id": gene,
                "sites": len(sites),
                "molecules": len(classes),
                **{name: tally[name] for name in CLASSES},
                "not_direct_here_and_direct_at_another_site": sum(
                    classes[m] != "direct" and best_elsewhere.get(m, ("",))[0] == "direct"
                    for m in classes
                ),
                "examples": len(chosen[: options.examples]),
                "molecules_with_five_aligned_bases_on_each_side_on_a_row": flank,
                "molecules_with_both_boundary_bases_on_a_row": boundary,
                "molecules_with_each_on_another_row_and_both_on_none": apart_only,
                # molecules that pass five aligned bases and are not crossed, in the table
                # of the comparison. With no row that is not crossed and lacks both
                # bases, they are the direct and the shifted molecules together.
                "aligned_5_and_not_crossed_in_the_table": int(
                    counted[here].get("supporting_aligned_5_and_not_crossed", -1)
                ),
            }
        )
    write(options.out + ".sites.tsv", SITE_COLUMNS, site_rows)
    write(options.out + ".molecules.tsv", MOLECULE_COLUMNS, molecule_rows)
    write(options.out + ".kinds.tsv", KIND_COLUMNS, [[*key, n] for key, n in sorted(kinds.items())])
    write(options.out + ".examples.tsv", EXAMPLE_COLUMNS, example_rows)
    with open(options.out + ".summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    print(
        f"{len(drawn)} drawn introns, {summary['sites']} sites, "
        f"{summary['drawn_introns_with_another_site']} drawn introns with another site",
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
    """The first and last read base that a record aligns, counted in the read as it was
    sequenced, and the length of the read with its clipped bases."""
    operations = parse_cigar(cigar)
    left, right = clip_lengths(operations)
    whole = sum(length for length, code in operations if code in "MIS=XH")
    if reverse:
        left, right = right, left
    return left + 1, whole - right, whole


def records(options) -> int:
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    examples = table(options.examples, EXAMPLE_COLUMNS)
    wanted: dict[int, list[dict[str, str]]] = defaultdict(list)
    for row in examples:
        wanted[int(row["record_number"])].append(row)
    names = {row["read_name"] for row in examples}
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
        for row in wanted[number]:
            if fields[0] != row["read_name"] or fields[2] != row["transcript_id"]:
                raise SystemExit(
                    f"record {number} is {fields[0]} on {fields[2]}, and the examples have "
                    f"{row['read_name']} on {row['transcript_id']}. The alignments are not "
                    "those of the evidence table, or not in its order."
                )
            operations = parse_cigar(fields[5])
            left, right = clip_lengths(operations)
            position = int(fields[3])
            out_rows.append(
                [row[name] for name in EXAMPLE_COLUMNS]
                + [fields[1], position, position + reference_length(operations) - 1]
                + [
                    left,
                    right,
                    stretch(fields[5], position, int(row["junction_position"]), options.window),
                ]
            )
            seen.add(number)
    absent = sorted(set(wanted) - seen)
    if absent:
        raise SystemExit(f"{len(absent)} records of the examples are not in the alignments")
    columns = (*EXAMPLE_COLUMNS, "flag", "first_base", "last_base", "clipped_left")
    write(
        options.out + ".transcript_records.tsv",
        (*columns, "clipped_right", "at_the_junction"),
        out_rows,
    )
    genome_rows = []
    with open(options.genome_sam) as handle:
        for line in handle:
            if line.startswith("@") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[0] not in names:
                continue
            flag = int(fields[1])
            mate = "1" if flag & 64 else "2" if flag & 128 else "."
            if flag & 4 or fields[5] == "*":
                genome_rows.append([fields[0], flag, mate, *["."] * 8, "unmapped"])
                continue
            reverse = bool(flag & 16)
            first, last, whole = as_sequenced(fields[5], reverse)
            kind = "secondary" if flag & 256 else "supplementary" if flag & 2048 else "primary"
            position = int(fields[3])
            end = position + reference_length(parse_cigar(fields[5])) - 1
            genome_rows.append(
                [fields[0], flag, mate, fields[2], position, end, "-" if reverse else "+"]
                + [first, last, whole, fields[4], kind]
            )
    columns = ("read_name", "flag", "mate", "contig", "first_base", "last_base", "strand")
    columns += ("first_read_base", "last_read_base", "read_length", "mapping_quality", "kind")
    genome_rows.sort(key=lambda row: (row[0], row[2], row[7] if row[7] != "." else 0))
    write(options.out + ".genome_records.tsv", columns, genome_rows)
    print(
        f"{len(out_rows)} transcript records and {len(genome_rows)} genome records of "
        f"{len(names)} reads",
        file=sys.stderr,
    )
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    steps = parser.add_subparsers(dest="step", required=True)
    first = steps.add_parser("molecules")
    first.add_argument("--draw", required=True)
    first.add_argument("--draw-sha256")
    first.add_argument("--records", required=True)
    first.add_argument("--rows", required=True)
    first.add_argument("--introns", required=True)
    first.add_argument("--gene-prefix", default="Dmel_")
    first.add_argument("--near", type=int, default=50)
    first.add_argument("--examples", type=int, default=5)
    first.add_argument("--shared-only", action="store_true")
    first.add_argument("--out", required=True)
    second = steps.add_parser("records")
    second.add_argument("--examples", required=True)
    second.add_argument("--genome-sam", required=True)
    second.add_argument("--window", type=int, default=30)
    second.add_argument("--out", required=True)
    options = parser.parse_args()
    return molecules(options) if options.step == "molecules" else records(options)


if __name__ == "__main__":
    sys.exit(main())
