#!/usr/bin/env python3
"""The junctions that each PCR assay of Tan et al. 2016 spans, in an annotation.

Table S4 of Tan et al. gives two primers for each of ten retrocopies, the length of the
product from the retrocopy, and the length of the product from the parent gene. A
product from the retrocopy that is shorter than the one from the gene shows that the
introns between the two primers are absent from the copy. This script finds the two
primers in the spliced transcripts of the parent gene and lists the annotated junctions
that lie between them. Those are **candidates**: the junctions that the assay can speak
about. Whether a candidate may be scored is a second decision, written in its own
columns (``eligibility``).

It reads the events (``events.tsv`` in this folder), the junction table of
``retrodetector prepare-annotation``, and its FASTA of spliced transcripts. It looks at
no read and at no result of the detector.

    python docs/dev/truth-sets/tan-2016/assay_junctions.py \\
        --events docs/dev/truth-sets/tan-2016/events.tsv \\
        --junctions fly.junctions.tsv --transcripts fly.multiexon.fa \\
        --out docs/dev/truth-sets/tan-2016/assay

It writes ``<out>_junctions.tsv``, one row per event, transcript, and junction, and
``<out>_events.tsv``, one row per event. ``transcripts_not_used`` gives the transcripts
of the genes that are not used, by the reason.

Candidates and eligible introns
    Table S4 gives expected sizes of bands. It does not give the sequence of a copy. A
    candidate intron is **eligible** for scoring only when the annotation and the table
    agree on the product of the copy: a transcript ``fits`` when its
    ``transcript_product`` is within ``--tolerance`` bases (2 by default) of the
    retrocopy's length in Table S4. An event is ``eligible`` when at least one used
    transcript fits and all that fit give the same introns between the primers. Those
    are its ``eligible_introns``. Otherwise it is ``not_eligible``, with the reason:
    ``no_transcript_has_the_product_of_table_s4``,
    ``transcripts_with_that_product_disagree``, or the event's ``status`` when it has no
    candidate. Candidates of transcripts that do not fit stay in ``candidate_introns``
    and are never eligible.

How a transcript is read
    A primer is looked for as written and as its reverse complement, with at most
    ``--mismatches`` bases that differ (1 by default). A transcript is ``used`` when it
    holds each primer once, one as written and the other as its reverse complement
    further on, so that the two point at each other. Its product runs from the first
    base of the first primer to the last base of the second.

Which junctions count
    ``between_the_primers``: the junction lies after the last base of the first primer
    and before the first base of the second. ``inside_a_primer``: a primer lies across
    the junction, so the assay does not show it. Only the first kind is an assay
    junction.

The two lengths
    ``transcript_product`` is the length of the product on the spliced transcript, to
    set beside the retrocopy's product of Table S4. ``genomic_product`` adds the introns
    of the junctions between the primers, to set beside the parental product. A
    difference in the parental product is written down and changes nothing, since a
    table can hold a misprint. When a primer lies across a junction, the genomic product
    assumes that the primer lies in the genome beside that junction, which this script
    does not check: ``genomic_products_are_conditional`` then says ``yes``.

The status of an event
    ``candidate_junctions``; ``no_candidate_junction``; ``primers_in_two_genes``, when
    the event names two genes, one primer is found only in transcripts of the one and
    the other primer only in transcripts of the other; and
    ``gene_not_in_the_annotation``, when a gene of the event has no transcript in the
    FASTA.

An intron is named by its contig, first base, and last base. Transcripts of one gene
that share an intron give one assay intron.
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

JUNCTION_COLUMNS = (
    "event",
    "line",
    "gene_id",
    "transcript_id",
    "junction_index",
    "junction_position",
    "contig",
    "strand",
    "intron_start",
    "intron_end",
    "intron_length",
    "left_exon_length",
    "right_exon_length",
    "where",
    "transcript_product",
    "transcript_fits_table_s4",
    "eligible",
)
EVENT_COLUMNS = (
    "event",
    "line",
    "gene_ids",
    "transcripts_of_the_genes",
    "transcripts_used",
    "transcripts_not_used",
    "primer_mismatches",
    "candidate_introns",
    "junctions_inside_a_primer",
    "transcript_products",
    "retro_length_s4",
    "genomic_products",
    "genomic_products_are_conditional",
    "parental_length_s4",
    "status",
    "eligibility",
    "eligibility_reason",
    "eligible_introns",
)
_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def places(sequence: str, primer: str, most: int) -> list[tuple[int, int]]:
    """(first base, mismatches) of every place where the primer lies, 1-based."""
    found = []
    for start in range(len(sequence) - len(primer) + 1):
        differing = 0
        for here, wanted in zip(sequence[start : start + len(primer)], primer, strict=True):
            if here != wanted:
                differing += 1
                if differing > most:
                    break
        else:
            found.append((start + 1, differing))
    return found


def read_fasta(path: Path) -> dict[str, tuple[str, str]]:
    """transcript -> (gene_id, sequence), from the FASTA of ``prepare-annotation``."""
    transcripts: dict[str, tuple[str, list[str]]] = {}
    name = None
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                gene = [field[8:] for field in line.split() if field.startswith("gene_id=")]
                if len(gene) != 1:
                    raise SystemExit(f"{path}: no gene_id in the header of {name}")
                transcripts[name] = (gene[0], [])
            elif name is not None:
                transcripts[name][1].append(line.strip().upper())
    return {name: (gene, "".join(parts)) for name, (gene, parts) in transcripts.items()}


def read_table(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def amplicon(sequence: str, primer_1: str, primer_2: str, most: int):
    """How the two primers lie in one transcript.

    Returns (status, first, second, mismatches, primers found). For the status
    ``used``, first and second are the (first base, last base) of the primer that lies
    as written and of the one that lies as its reverse complement. Otherwise they are
    None, and the status is ``no_primer``, ``one_primer``, ``a_primer_more_than_once``,
    or ``primers_do_not_face_each_other``. The last value is the set of the primers
    ("1", "2") that lie in the transcript at all.
    """
    found = {}
    for name, primer in (("1", primer_1), ("2", primer_2)):
        as_written = places(sequence, primer, most)
        turned = places(sequence, reverse_complement(primer), most)
        found[name] = (as_written, turned, len(primer))
    counts = {name: len(hits[0]) + len(hits[1]) for name, hits in found.items()}
    present = frozenset(name for name, count in counts.items() if count)
    if not present:
        return "no_primer", None, None, None, present
    if 0 in counts.values():
        return "one_primer", None, None, None, present
    if max(counts.values()) > 1:
        return "a_primer_more_than_once", None, None, None, present
    for forward, backward in (("1", "2"), ("2", "1")):
        if found[forward][0] and found[backward][1]:
            (start, first_wrong), length = found[forward][0][0], found[forward][2]
            (other, second_wrong), other_length = found[backward][1][0], found[backward][2]
            first = (start, start + length - 1)
            second = (other, other + other_length - 1)
            if first[1] < second[0]:
                return "used", first, second, first_wrong + second_wrong, present
    return "primers_do_not_face_each_other", None, None, None, present


def where(position: int, first: tuple[int, int], second: tuple[int, int]) -> str | None:
    """Where the junction after transcript base ``position`` lies, or None outside."""
    if first[1] <= position < second[0]:
        return "between_the_primers"
    if first[0] <= position < first[1] or second[0] <= position < second[1]:
        return "inside_a_primer"
    return None


def decide(fitting: list[frozenset[str]], status: str) -> tuple[str, str, frozenset[str]]:
    """(eligibility, reason, eligible introns) from the introns of the transcripts that fit."""
    if status != "candidate_junctions":
        return "not_eligible", status, frozenset()
    if not fitting:
        return "not_eligible", "no_transcript_has_the_product_of_table_s4", frozenset()
    if len(set(fitting)) > 1:
        return "not_eligible", "transcripts_with_that_product_disagree", frozenset()
    if not fitting[0]:
        return "not_eligible", "no_candidate_junction", frozenset()
    return "eligible", ".", fitting[0]


def run(
    events: Path, junction_table: Path, fasta: Path, out: str, most: int, tolerance: int
) -> None:
    transcripts = read_fasta(fasta)
    of_gene: dict[str, list[str]] = defaultdict(list)
    for name, (gene, _sequence) in transcripts.items():
        of_gene[gene].append(name)
    junctions: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in read_table(junction_table):
        junctions[row["transcript_id"]].append(row)
    junction_rows, event_rows = [], []
    for event in read_table(events):
        genes = event["gene_ids"].split(";")
        wanted = int(event["retro_length_s4"])
        counts: dict[str, int] = defaultdict(int)
        candidates, inside, products, genomic, wrong = set(), set(), set(), set(), set()
        primers_of: dict[str, set[str]] = {gene: set() for gene in genes}
        fitting: list[frozenset[str]] = []
        rows_of_event: list[tuple[list, bool, str]] = []
        conditional = False
        for gene in genes:
            for name in sorted(of_gene.get(gene, [])):
                status, first, second, mismatches, present = amplicon(
                    transcripts[name][1], event["primer_1"], event["primer_2"], most
                )
                counts[status] += 1
                primers_of[gene] |= present
                if status != "used":
                    continue
                wrong.add(mismatches)
                product = second[1] - first[0] + 1
                fits = abs(product - wanted) <= tolerance
                skipped = 0
                between = set()
                for row in junctions[name]:
                    here = where(int(row["junction_position"]), first, second)
                    if here is None:
                        continue
                    intron = f"{row['contig']}:{row['intron_start']}-{row['intron_end']}"
                    if here == "between_the_primers":
                        between.add(intron)
                        skipped += int(row["intron_length"])
                    else:
                        inside.add(intron)
                        conditional = True
                    values = [event["event"], event["line"], gene, name]
                    values += [row[column] for column in JUNCTION_COLUMNS[4:13]]
                    values += [here, product, "yes" if fits else "no"]
                    rows_of_event.append((values, fits and here == "between_the_primers", intron))
                candidates |= between
                if fits:
                    fitting.append(frozenset(between))
                products.add(product)
                genomic.add(product + skipped)
        missing = [gene for gene in genes if not of_gene.get(gene)]
        apart = len(genes) == 2 and sorted(map(sorted, primers_of.values())) == [["1"], ["2"]]
        if missing:
            status = "gene_not_in_the_annotation"
        elif candidates:
            status = "candidate_junctions"
        elif apart and not counts["used"]:
            status = "primers_in_two_genes"
        else:
            status = "no_candidate_junction"
        eligibility, reason, eligible = decide(fitting, status)
        for values, could, intron in rows_of_event:
            junction_rows.append(values + ["yes" if could and intron in eligible else "no"])

        def joined(values) -> str:
            return ";".join(map(str, sorted(values))) or "."

        event_rows.append(
            [
                event["event"],
                event["line"],
                event["gene_ids"],
                sum(counts.values()),
                counts["used"],
                joined(f"{name}:{count}" for name, count in counts.items() if name != "used"),
                joined(wrong),
                joined(candidates),
                joined(inside),
                joined(products),
                event["retro_length_s4"],
                joined(genomic),
                ("yes" if conditional else "no") if genomic else ".",
                event["parental_length_s4"],
                status,
                eligibility,
                reason,
                joined(eligible),
            ]
        )
    for name, columns, rows in (
        ("junctions", JUNCTION_COLUMNS, junction_rows),
        ("events", EVENT_COLUMNS, event_rows),
    ):
        with open(f"{out}_{name}.tsv", "w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(columns)
            writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--events", type=Path, required=True)
    parser.add_argument("--junctions", type=Path, required=True)
    parser.add_argument("--transcripts", type=Path, required=True)
    parser.add_argument("--out", required=True, help="prefix of the two tables")
    parser.add_argument("--mismatches", type=int, default=1)
    parser.add_argument("--tolerance", type=int, default=2)
    options = parser.parse_args()
    if options.mismatches < 0 or options.tolerance < 0:
        raise SystemExit("--mismatches and --tolerance must not be negative")
    run(
        options.events,
        options.junctions,
        options.transcripts,
        options.out,
        options.mismatches,
        options.tolerance,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
