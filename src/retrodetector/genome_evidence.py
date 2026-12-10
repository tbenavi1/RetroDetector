"""What the genome alignment of a read shows where the read supports a junction.

A read supports a junction when its alignment to the spliced transcript runs across it
(``retrodetector junction-evidence``). That alone does not say that the read lacks the
intron. An aligner can lay the first bases of an intron against the next exon, a few
bases past the junction, and a read of the gene itself then supports a junction it does
not have. Runs 001 and 003 found this for 867 of 1,501 called junctions of a fly sample,
and no rule on the transcript alignment alone told them apart from copies (see
``docs/dev/benchmarks/parent_reads``).

The genome alignment of the same read does. This stage asks one thing of it, for every
evidence row: **does the read run straight on in the genome where the transcript
alignment has the junction, or does it jump?**

It is asked of the same bases of the same read. The evidence table says where in the
read the junction lies (``read_base_before`` and ``read_base_after``). Two read bases
are taken ``probe`` bases further out on either side (50 by default), and looked up in
the genome records of the read. Further out, because an aligner extends an alignment a
few bases past the point where it should stop, in the genome as on the transcript, and
right at the junction a read of a copy and a read of the gene can look the same. If
one of the two is not aligned, the next three distances are tried. A read that holds a
copy and also the gene the copy came from is judged by the part of it that gives the
evidence.

``extra`` is the distance between the two bases in the genome minus their distance in
the read. Categories of an evidence row, and of a molecule for a junction:

``elsewhere``
    The read runs straight on (``extra`` is within the slack), away from the intron of
    the junction. That is a read of a copy that the reference has at another place.
``parent_without_intron``
    The two bases lie on either side of the intron of the junction, and ``extra`` is
    the length of the intron, to within the slack: in one record that skips the intron
    or in two. The read lacks the intron, and its exons were placed at the gene. That
    is a read of a copy that the reference does not have, or of an allele of the gene
    that lost the intron.
``unclear``
    Both bases are aligned and none of the other categories holds: they lie on two
    contigs, or the jump is not that of the intron, as when a neighboring exon is
    shorter than the probe distance and the jump holds two introns.
``not_aligned``
    At none of the distances are both bases aligned in a genome record that is not
    secondary: the read ends too soon, the base is clipped or inserted, or the read
    has no such record.
``parent_with_intron``
    The read runs straight on, and the stretch between the two bases overlaps the
    intron of the junction. The read holds the intron, or part of it. That is a read
    of the gene itself, and its support for the junction comes from the alignment.

**What counts.** Every category but ``parent_with_intron`` counts as support. Only a
read that is shown to hold the intron is left out, and what is unknown stays in. A
molecule has the category of its records in the order above: one record that counts is
enough, and a molecule is ``parent_with_intron`` only when every record of it for that
junction is.

**Slack.** ``slack`` genome bases (10 by default, the insertion allowance of the
evidence stage) are allowed between "straight on" and what is found, and between the
length of the intron and the jump. A junction whose intron is no longer than the slack
cannot be judged this way, and its rows are ``unclear``. Such a junction is
uninformative for the evidence stage as well.

**Limits.** The genome records must be of the same reads: same read group, name, mate,
and length. A base that several records align (two supplementary records that
overlap) is looked at in each, and the row takes the first category of the order above
that any pair of them gives. Secondary genome records are not used. A read of fewer
bases than the probes need on both sides of a junction is ``not_aligned`` and counts,
so for short reads the stage changes little unless ``probe`` is made smaller. A copy
that lies inside the intron of its own parent would be ``parent_with_intron``.
"""

from __future__ import annotations

import csv
import json
from collections import Counter, defaultdict
from collections.abc import Iterable
from dataclasses import asdict, dataclass, field
from pathlib import Path

from . import __version__
from .cigar import parse_cigar, read_length, reference_positions
from .errors import RetroDetectorError
from .junction_evidence import MISSING_READ_NAME, SCHEMA_VERSION
from .outputs import OutputSet

# in the order in which a row takes one of several, and a molecule that of its records
CATEGORIES = (
    "elsewhere",
    "parent_without_intron",
    "unclear",
    "not_aligned",
    "parent_with_intron",
)
NOT_COUNTED = "parent_with_intron"
MOST_PLACES = 8  # places kept for one read base that several records align
PROBE_STEPS = (0, 1, 2, 3)  # tried in turn when a probe base is not aligned

_OUTPUTS = {
    "rows": "genome_evidence.tsv",
    "support": "genome_support.tsv",
    "summary": "genome_evidence.summary.json",
}
_EVIDENCE_COLUMNS = (
    "record_number",
    "read_group",
    "read_name",
    "mate",
    "gene_id",
    "transcript_id",
    "junction_index",
    "junction_position",
    "read_length",
    "intron_length",
    "junction_informative",
    "read_base_before",
    "read_base_after",
)
_JUNCTION_COLUMNS = ("transcript_id", "junction_index", "contig", "intron_start", "intron_end")
ROW_COLUMNS = (
    "record_number",
    "read_group",
    "read_name",
    "mate",
    "gene_id",
    "transcript_id",
    "junction_index",
    "junction_position",
    "read_base_before",
    "read_base_after",
    "contig",
    "intron_start",
    "intron_end",
    "probe_before",
    "probe_after",
    "genome_before",
    "genome_after",
    "extra",
    "category",
)
SUPPORT_COLUMNS = (
    "gene_id",
    "transcript_id",
    "junction_index",
    "junction_position",
    "intron_length",
    "junction_informative",
    "molecules",
    *CATEGORIES,
    "supporting_molecules",
    "meets_min_support",
    "met_min_support_before",
)


class GenomeEvidenceError(RetroDetectorError):
    """The genome evidence cannot be worked out from these inputs."""


@dataclass
class GenomeEvidenceSummary:
    """Parameters and counts of one run."""

    retrodetector_version: str = __version__
    schema_version: int = SCHEMA_VERSION
    junction_table: str = ""
    evidence_table: str = ""
    probe: int = 0
    slack: int = 0
    min_support: int = 0
    count_uninformative_junctions: bool = False
    evidence_rows: int = 0
    evidence_rows_without_read_name: int = 0
    molecules: int = 0
    genome_records: int = 0
    genome_records_unmapped: int = 0
    genome_records_secondary: int = 0
    genome_records_of_other_reads: int = 0
    genome_records_of_another_length: int = 0
    genome_records_used: int = 0
    molecules_with_a_genome_record: int = 0
    rows_by_category: dict[str, int] = field(default_factory=dict)
    molecule_junctions_by_category: dict[str, int] = field(default_factory=dict)
    junctions_with_support_before: int = 0
    junctions_meeting_min_support_before: int = 0
    junctions_meeting_min_support: int = 0
    junctions_no_longer_meeting_min_support: int = 0
    genes_meeting_min_support_before: int = 0
    genes_meeting_min_support: int = 0


def probes(before: int, after: int, distance: int, whole: int) -> tuple[int, int] | None:
    """The two read bases ``distance`` bases out from a junction, or None past an end.

    ``before`` and ``after`` are where the junction lies in the read as sequenced, and
    the read has ``whole`` bases. The transcript runs from ``before`` to ``after``,
    which is toward smaller positions when the read is of the other strand.
    """
    step = -1 if after < before else 1
    first, second = before - step * distance, after + step * distance
    if not (1 <= first <= whole and 1 <= second <= whole):
        return None
    return first, second


def category_of(
    apart: int,
    before: tuple[str, int],
    after: tuple[str, int],
    contig: str,
    intron_start: int,
    intron_end: int,
    slack: int,
) -> tuple[str, int | None]:
    """Category of one pair of genome places for two read bases, and ``extra``.

    The two read bases are ``apart`` bases apart in the read. A place is a contig and a
    position counted from 1. ``intron_start`` and ``intron_end`` are the first and last
    base of the annotated intron. ``extra`` is None for two contigs.
    """
    if before[0] != after[0]:
        return "unclear", None
    low, high = sorted((before[1], after[1]))
    extra = high - low - apart
    intron = intron_end - intron_start + 1
    if intron <= slack:
        return "unclear", extra
    at_parent = before[0] == contig
    if at_parent and low < intron_start and high > intron_end and abs(extra - intron) <= slack:
        return "parent_without_intron", extra
    if abs(extra) > slack:
        return "unclear", extra
    if at_parent and low <= intron_end and high >= intron_start:
        return "parent_with_intron", extra
    return "elsewhere", extra


def _mate(flag: int) -> int:
    if flag & 0x40:
        return 1
    if flag & 0x80:
        return 2
    return 0


def _probes_of(row: dict[str, str], probe: int) -> list[tuple[int, int]]:
    """The pairs of read bases to try for one evidence row, nearest distance first."""
    if row["read_base_before"] == "" or row["read_base_after"] == "":
        return []
    before, after = int(row["read_base_before"]), int(row["read_base_after"])
    pairs = (probes(before, after, probe + step, int(row["read_length"])) for step in PROBE_STEPS)
    return [pair for pair in pairs if pair is not None]


def _load_junctions(path: Path) -> dict[tuple[str, str], tuple[str, int, int]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = [name for name in _JUNCTION_COLUMNS if name not in (reader.fieldnames or ())]
        if missing:
            raise GenomeEvidenceError(
                f"{path}: missing column(s) {', '.join(missing)}. The junction table must say "
                "where each intron lies in the genome, as the table written by "
                "'retrodetector prepare-annotation' does."
            )
        introns = {}
        for row in reader:
            try:
                start, end = int(row["intron_start"]), int(row["intron_end"])
            except ValueError:
                raise GenomeEvidenceError(
                    f"{path}: intron_start and intron_end of {row['transcript_id']} junction "
                    f"{row['junction_index']} must be integers"
                ) from None
            introns[(row["transcript_id"], row["junction_index"])] = (row["contig"], start, end)
    return introns


def _load_evidence(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = [name for name in _EVIDENCE_COLUMNS if name not in (reader.fieldnames or ())]
        if missing:
            raise GenomeEvidenceError(
                f"{path}: missing column(s) {', '.join(missing)}. The evidence table must be "
                "written by 'retrodetector junction-evidence' of this version, which says "
                "where the junction lies in each read."
            )
        return list(reader)


def write_genome_evidence(
    genome_sam_lines: Iterable[str],
    junction_table: Path,
    evidence_table: Path,
    outdir: Path,
    prefix: str,
    probe: int = 50,
    slack: int = 10,
    min_support: int = 10,
    count_uninformative: bool = False,
) -> GenomeEvidenceSummary:
    """Write the category of every evidence row, the support per junction, and a summary.

    ``genome_sam_lines`` are SAM text lines of the alignments of the reads to the genome
    that the junction table describes. Records of reads that are not in the evidence
    table are passed over, so the whole genome alignment can be given, or only the
    records of the reads that the evidence table names.

    Support is counted in molecules, as in the evidence stage. ``supporting_molecules``
    leaves out the molecules that are ``parent_with_intron``, and
    ``met_min_support_before`` says whether the junction met the minimum with them.
    """
    if probe < 0:
        raise GenomeEvidenceError("probe must not be negative")
    if slack < 0:
        raise GenomeEvidenceError("slack must not be negative")
    if min_support < 1:
        raise GenomeEvidenceError("min_support must be at least 1")
    summary = GenomeEvidenceSummary(
        junction_table=str(junction_table),
        evidence_table=str(evidence_table),
        probe=probe,
        slack=slack,
        min_support=min_support,
        count_uninformative_junctions=count_uninformative,
    )
    with OutputSet(outdir, prefix, _OUTPUTS) as handles:
        introns = _load_junctions(Path(junction_table))
        evidence = _load_evidence(Path(evidence_table))
        summary.evidence_rows = len(evidence)
        # the read bases to look up, by read: read group, read name, and mate
        wanted: dict[tuple[str, str, int], set[int]] = defaultdict(set)
        lengths: dict[tuple[str, str, int], int] = {}
        for row in evidence:
            where = (row["transcript_id"], row["junction_index"])
            if where not in introns:
                raise GenomeEvidenceError(
                    f"{evidence_table}: {where[0]} junction {where[1]} is not in "
                    f"{junction_table}. The two tables must be of the same annotation."
                )
            if row["read_name"] == MISSING_READ_NAME:
                summary.evidence_rows_without_read_name += 1
                continue
            molecule = (row["read_group"], row["read_name"], int(row["mate"]))
            lengths[molecule] = int(row["read_length"])
            for pair in _probes_of(row, probe):
                wanted[molecule].update(pair)
        summary.molecules = len({molecule[:2] for molecule in lengths})
        # where each of those read bases lies in the genome
        places: dict[tuple[tuple[str, str, int], int], list[tuple[str, int]]] = defaultdict(list)
        seen: set[tuple[str, str, int]] = set()
        for line in genome_sam_lines:
            if line.startswith("@") or not line.strip():
                continue
            columns = line.rstrip("\r\n").split("\t")
            summary.genome_records += 1
            number = summary.genome_records
            if len(columns) < 11:
                raise GenomeEvidenceError(
                    f"genome alignment record {number}: expected at least 11 tab-separated "
                    f"SAM fields, found {len(columns)}"
                )
            try:
                flag, position = int(columns[1]), int(columns[3])
            except ValueError:
                raise GenomeEvidenceError(
                    f"genome alignment record {number}: FLAG and POS must be integers"
                ) from None
            if flag & 0x4 or columns[5] == "*":
                summary.genome_records_unmapped += 1
                continue
            if flag & 0x100:
                summary.genome_records_secondary += 1
                continue
            read_group = next((tag[5:] for tag in columns[11:] if tag.startswith("RG:Z:")), "")
            molecule = (read_group, columns[0], _mate(flag))
            if molecule not in lengths:
                summary.genome_records_of_other_reads += 1
                continue
            try:
                operations = parse_cigar(columns[5])
            except ValueError as error:
                raise GenomeEvidenceError(f"genome alignment record {number}: {error}") from None
            whole = read_length(operations)
            if whole != lengths[molecule]:
                # another read under the same name, or a record without its clipped bases
                summary.genome_records_of_another_length += 1
                continue
            summary.genome_records_used += 1
            seen.add(molecule)
            reverse = bool(flag & 0x10)
            # a position in the read as sequenced, as an index into the record
            index_of = {(whole - base if reverse else base - 1): base for base in wanted[molecule]}
            found = reference_positions(operations, position, sorted(index_of))
            for index, reference in found.items():
                here = places[(molecule, index_of[index])]
                if len(here) < MOST_PLACES:
                    here.append((columns[2], reference))
        summary.molecules_with_a_genome_record = len({molecule[:2] for molecule in seen})
        if summary.molecules and not seen:
            raise GenomeEvidenceError(
                f"none of the {summary.genome_records} genome alignment records is of a read "
                f"in {evidence_table}. The genome alignments must be of the same reads, with "
                "the same read names, read groups, and read lengths."
            )
        # the category of every row, and of every molecule for every junction
        rows_by = Counter()
        # a molecule is a read group and a read name, as in the evidence stage: the two
        # mates of a pair are one molecule
        best: dict[tuple[str, str], dict[tuple[str, str], int]] = defaultdict(dict)
        about: dict[tuple[str, str], dict[str, str]] = {}
        handles["rows"].write("\t".join(ROW_COLUMNS) + "\n")
        for row in evidence:
            where = (row["transcript_id"], row["junction_index"])
            about.setdefault(where, row)
            contig, start, end = introns[where]
            if row["read_name"] == MISSING_READ_NAME:
                continue
            molecule = (row["read_group"], row["read_name"], int(row["mate"]))
            found: tuple[int, tuple[int, int] | None, tuple, tuple, int | None] | None = None
            for pair in _probes_of(row, probe):
                sides = [places.get((molecule, base), []) for base in pair]
                if not (sides[0] and sides[1]):
                    continue
                apart = abs(pair[1] - pair[0])
                for first in sides[0]:
                    for second in sides[1]:
                        name, extra = category_of(apart, first, second, contig, start, end, slack)
                        rank = CATEGORIES.index(name)
                        if found is None or rank < found[0]:
                            found = (rank, pair, first, second, extra)
                break
            if found is None:
                found = (CATEGORIES.index("not_aligned"), None, None, None, None)
            rank, pair, first, second, extra = found
            category = CATEGORIES[rank]
            rows_by[category] += 1
            best[where][molecule[:2]] = min(best[where].get(molecule[:2], len(CATEGORIES)), rank)
            values = [row[column] for column in ROW_COLUMNS[:10]]
            values += [contig, str(start), str(end)]
            values += [".", "."] if pair is None else [str(pair[0]), str(pair[1])]
            values += [
                "." if place is None else f"{place[0]}:{place[1]}" for place in (first, second)
            ]
            values += ["." if extra is None else str(extra), category]
            handles["rows"].write("\t".join(values) + "\n")
        summary.rows_by_category = {name: rows_by[name] for name in CATEGORIES}
        molecules_by = Counter()
        genes_before: set[str] = set()
        genes_after: set[str] = set()
        handles["support"].write("\t".join(SUPPORT_COLUMNS) + "\n")
        for where in sorted(best, key=lambda found: (found[0], int(found[1]))):
            row = about[where]
            counts = Counter(CATEGORIES[index] for index in best[where].values())
            molecules_by.update(counts)
            total = sum(counts.values())
            counted = total - counts[NOT_COUNTED]
            informative = row["junction_informative"] != "no" or count_uninformative
            before = total >= min_support and informative
            meets = counted >= min_support and informative
            summary.junctions_with_support_before += 1
            summary.junctions_meeting_min_support_before += before
            summary.junctions_meeting_min_support += meets
            summary.junctions_no_longer_meeting_min_support += before and not meets
            if before:
                genes_before.add(row["gene_id"])
            if meets:
                genes_after.add(row["gene_id"])
            values = [row[column] for column in SUPPORT_COLUMNS[:4]]
            values += [row["intron_length"], row["junction_informative"], str(total)]
            values += [str(counts[name]) for name in CATEGORIES]
            values += [str(counted), "yes" if meets else "no", "yes" if before else "no"]
            handles["support"].write("\t".join(values) + "\n")
        summary.molecule_junctions_by_category = {name: molecules_by[name] for name in CATEGORIES}
        summary.genes_meeting_min_support_before = len(genes_before)
        summary.genes_meeting_min_support = len(genes_after)
        json.dump(asdict(summary), handles["summary"], indent=2)
        handles["summary"].write("\n")
    return summary
