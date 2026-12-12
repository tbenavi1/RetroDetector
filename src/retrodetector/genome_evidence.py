"""What the genome alignment of a read shows where the read supports a junction.

A read supports a junction when its alignment to the spliced transcript runs across it
(``retrodetector junction-evidence``). That alone does not say that the read lacks the
intron. An aligner can lay the first bases of an intron against the next exon, a few
bases past the junction, and a read of the gene itself then supports a junction it does
not have. Runs 001 and 003 found this for 867 of 1,501 called junctions of a fly sample,
and no rule on the transcript alignment alone told them apart from copies (see
``docs/dev/benchmarks/parent_reads``).

The genome alignment of the same read can. This stage asks one thing of it, for every
evidence row: **between the read bases on the two sides of the junction, does a genome
record of the read hold the intron, skip it, or lie somewhere else?**

It is asked of the same bases of the same read. The evidence table says where in the
read the junction lies (``read_base_before`` and ``read_base_after``). Two read bases
are taken ``probe`` bases further out on either side (50 by default). Further out,
because an aligner extends an alignment a few bases past the point where it should
stop, in the genome as on the transcript, and right at the junction a read of a copy
and a read of the gene can look the same.

**Which records explain a row.** The two bases are looked up in the genome records of
the read that are not secondary.

1. *One record.* A record that aligns both bases explains the row by itself. If the
   read has such a record at any of four distances (``probe`` and the next three), the
   nearest distance that has one is used, and records that align only one of the two
   bases are not looked at. A supplementary record elsewhere that happens to cover one
   of the bases therefore changes nothing.
2. *Two records.* Otherwise every pair of a record with the first base and a record
   with the second is looked at. Two records can be taken together only when they lie
   in the genome as the read does: on one contig, on the same strand, in the order of
   the read, and with no more of the read bases from one of the two to the other
   aligned in neither than the slack. A base that a record inserts is not aligned.
   Where the two records meet in the read, the second must not lie back in the genome
   behind the end of the first by more than the slack. Two records that each hold a
   base far from the junction, with the junction aligned in neither, say nothing
   about it. The nearest distance that has such a pair is
   used. A pair that cannot be taken together is no explanation, and does not stand
   against one that can. With no pair that can, the row is ``unclear``.

If several records, or several pairs that can be taken together, explain a row and do
not give the same category, the row is ``unclear``. So is a row for which more than
eight records align one of the two bases (``MOST_RECORDS``). Neither depends on the
order of the records in the input.

**What is asked of the records.** Between the two read bases, the records are read
operation by operation: ``intron_aligned`` is the number of bases of the annotated
intron that have one of those read bases aligned to them, and ``intron_skipped`` the
number that lie in a deletion or a skip between them. ``extra`` is the distance between
the two bases in the genome minus their distance in the read. For two records the
bases of the intron are counted once, also when the records overlap in the read and
both align them. Categories of an evidence row, and of a molecule for a junction:

``elsewhere``
    The read runs straight on (``extra`` is within the slack) at a place that does not
    touch the intron of the junction, and the read bases from one of the two to the
    other are aligned there, all but the slack. That is what a read of a copy at another place of
    the reference looks like. It says where the read aligned, away from this intron,
    and by itself it does not establish a copy. The place is that of the stretch between
    the two read bases and of nothing else: it can be on another contig, and it can be
    the exon of the gene itself beside the intron, when both read bases lie in that exon
    while the record runs on into the intron further along.
``parent_without_intron``
    The two bases lie on either side of the intron, at the gene, and the intron is not
    there: one record skips it (all of it but the allowance), or two records that can
    be taken together leave it out between them and align no more of it than the
    allowance. In both cases ``extra`` is the length of the intron, to within the
    allowance, and the read bases from one of the two to the other are aligned, all but
    the slack. That is what a read of a copy that the reference lacks looks like, or of
    an allele of the gene without the intron.
``unclear``
    Both bases are aligned and none of the other categories holds: two records that
    cannot be taken together, a jump that is not the intron, a junction of the read
    that lies in an insertion of more read bases than the slack, an intron that is
    skipped while as many bases are inserted beside it, an intron of which the read
    holds a part and lacks a part, a single base of the intron at the far end of the
    stretch, read bases nearer to the junction than five bases, or explanations that
    disagree. A row that is ``unclear`` counts as support, since nothing is shown of it.
``not_aligned``
    At none of the distances are both bases aligned in a genome record that is not
    secondary: the read ends too soon, the base is clipped or inserted, the read is
    unmapped, or it has no record.
``parent_with_intron``
    The read holds the intron where the junction is. If it does, one of the two read
    bases lies ``probe`` bases into the intron, or beyond its other end. So the read
    can show that many bases of the intron between the two, or all of a shorter intron.
    All of them but a fifth must be aligned there (8 of 10 at a probe of 10, and 40 of
    50 at 50, with no more than the slack missing), and no more of the intron than the
    allowance may be skipped there. The distance is the one at which the two read
    bases were found, which is up to three bases more than ``probe`` when a read base
    is not aligned. A distance below five bases cannot establish a held intron: no row
    is in this category with ``probe`` at 0 or 1, and with 2 to 4 only a row whose read
    bases were found at five bases or more. Such a row is ``unclear``, unless it is
    ``elsewhere`` or ``parent_without_intron`` in its own right, which the floor leaves
    alone: another contig says where the stretch lies at any distance, and a record
    that skips the whole intron lacks it at any distance. That is a read of the gene itself, and
    its support for the junction comes from the alignment. One record must align the
    read from one of the two bases to the other, all but the slack. For two records,
    the read must also run straight on from one to the other.

The parent categories go by what the operations of the record cover, and not by the
distance between the two ends alone. A record that deletes 60 bases of an exon and
aligns a whole intron of 60 bases holds the intron. A record that skips the intron and
inserts as many bases beside it has the distance of a read that runs straight on, and
does not hold the intron: it is ``unclear``.

**What counts.** Every category but ``parent_with_intron`` counts as support
(``supporting_molecules``). Only a read that is shown to hold the intron is left out,
and what is unknown stays in. Beside that count the support table gives
``resolved_molecules``, those that are ``elsewhere`` or ``parent_without_intron``, and
``unresolved_molecules``, those that are ``unclear`` or ``not_aligned``, and says
whether the resolved ones alone meet the minimum (``resolved_meets_min_support``). A
junction that meets the minimum only with its unresolved molecules has not been shown
to have that much support.

A molecule has the category of its rows in the order above: one row that counts is
enough, and a molecule is ``parent_with_intron`` only when every row of it for that
junction is. The rows of a molecule are different parts of a read, or the two mates of
a pair. A read that holds a copy and also the gene the copy came from has a row for
each, and is judged by the part that gives the evidence.

**Slack and allowance.** ``slack`` bases (10 by default, the insertion allowance of
the evidence stage) are allowed between "straight on" and what is found, and between
two records in the read. What is asked of the intron goes by its length as well: the
*allowance* is the slack, and no more than a fifth of the intron. It is how many bases
of the intron may be aligned in a read that lacks it, how many may be skipped in a read
that holds it, and how far the jump may be from the length of the intron. With the
slack alone, a read that keeps ten bases of an intron of eleven would lack "all of it
but the slack". Between holding and lacking, a row is ``unclear``. A junction whose
intron is no longer than the slack cannot be judged this way, and its rows are
``unclear``. Such a junction is uninformative for the evidence stage as well.

**Limits.** The genome records must be of the same reads: same read group, name, mate,
and length. The junction table must be the one the evidence was made with: the
position of each junction in its transcript, its gene, and the length of its intron
are compared, and a difference is an error. Secondary genome records are not used. A
read of fewer bases than the probes need on both sides of a junction is ``not_aligned``
and counts, so for short reads the stage changes little unless ``probe`` is made
smaller. A copy that lies inside the intron of its own parent would be
``parent_with_intron``. An aligned base is not thereby a matching base: the stage reads
the operations of a record and not its sequence.
"""

from __future__ import annotations

import csv
import json
from collections import Counter, defaultdict
from collections.abc import Iterable
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import NamedTuple

from . import __version__
from .cigar import (
    alignment_pieces,
    parse_cigar,
    read_cover,
    read_length,
    reference_length,
    reference_positions,
    reference_stretches,
)
from .errors import RetroDetectorError
from .junction_evidence import (
    MISSING_READ_NAME,
    SCHEMA_VERSION,
    code_revision,
    file_sha256,
    junction_informative,
)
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
RESOLVED = ("elsewhere", "parent_without_intron")  # the read is shown to lack the intron here
MOST_RECORDS = 8  # records looked at for the two read bases of one row
PROBE_STEPS = (0, 1, 2, 3)  # tried in turn when a probe base is not aligned
LEAST_REACH = 5  # a read base nearer to the junction than this shows no held intron

_OUTPUTS = {
    "rows": "genome_evidence.tsv",
    "support": "genome_support.tsv",
    "introns": "genome_intron_support.tsv",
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
    "records",
    "record_before",
    "record_after",
    "taken_together",
    "intron_aligned",
    "intron_skipped",
    "explanations",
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
    "resolved_molecules",
    "unresolved_molecules",
    "meets_min_support",
    "resolved_meets_min_support",
    "met_min_support_before",
)


# one row for an intron of a gene, over every transcript of the gene that has it
INTRON_SUPPORT_COLUMNS = (
    "gene_id",
    "contig",
    "intron_start",
    "intron_end",
    "intron_length",
    "junction_informative",
    "junctions",
    "junctions_in_the_junction_table",
    "molecules",
    *CATEGORIES,
    "supporting_molecules",
    "resolved_molecules",
    "unresolved_molecules",
    "meets_min_support",
    "resolved_meets_min_support",
    "met_min_support_before",
    "a_junction_meets_min_support",
)
DEFAULT_MAX_INSERTIONS = 10  # the default of junction-evidence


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
    # the insertion allowance of the evidence stage, by which an intron of a gene is
    # informative or not, and where it was read: "given", "evidence summary", or "default"
    max_insertions: int = 0
    max_insertions_from: str = ""
    # What ties this run to its inputs. The two digests are of the files as given. The
    # window of the evidence stage is carried from its summary, and is None when that
    # summary is not beside the evidence table.
    junction_table_sha256: str = ""
    evidence_table_sha256: str = ""
    junction_overhang: int | None = None
    # "same_as_the_evidence": the summary of the evidence stage names this junction
    # table by its digest. "not_verified": there is no such summary, or it has no digest.
    # "not_verified_another_table": it names another, and that was allowed.
    junction_table_check: str = ""
    # "same_as_its_summary": the evidence table has the digest and the number of rows
    # that the summary of the evidence stage gives for the table it wrote.
    # "not_verified": there is no such summary, or it has no digest.
    evidence_table_check: str = ""
    # "contigs_and_lengths_in_the_header": every sequence of the header has one name
    # and a length, every intron with evidence lies on one of them within its length,
    # and so does every genome record that was used.
    # "not_verified_incomplete_header": a sequence of the header has no usable length.
    # "not_verified_no_header": the alignments were given without @SQ lines.
    reference_check: str = ""
    genome_header_sequences: int = 0
    # the sample that the caller named, here or for the evidence stage, and the revision
    # of the code (``junction_evidence.code_revision``). Empty when not known.
    sample: str = ""
    code_revision: str = ""
    # What the summary of the evidence stage says of the run that made the evidence:
    # its sample and its revision, as written there. None when there is no such summary
    # or it does not say. They are kept beside those of this stage, and not merged with
    # them, so that evidence that was made for no named sample, or by another revision,
    # stays visible as such.
    evidence_sample: str | None = None
    evidence_code_revision: str | None = None
    # SHA-256 of the three tables of this run as they were written
    rows_table_sha256: str = ""
    support_table_sha256: str = ""
    intron_support_table_sha256: str = ""
    # for each read group of the evidence, its reads (a mate is a read): all of them,
    # those with an aligned genome record that was used, those with unmapped records
    # only, and those without any record in the genome alignments
    reads_by_read_group: dict[str, dict[str, int]] = field(default_factory=dict)
    evidence_rows: int = 0
    evidence_rows_without_read_name: int = 0
    molecules: int = 0
    genome_records: int = 0
    genome_records_unmapped: int = 0
    genome_records_unmapped_of_these_reads: int = 0
    genome_records_secondary: int = 0
    genome_records_of_other_reads: int = 0
    genome_records_of_another_length: int = 0
    genome_records_used: int = 0
    molecules_with_a_genome_record: int = 0
    rows_by_category: dict[str, int] = field(default_factory=dict)
    rows_explained_by_one_record: int = 0
    rows_explained_by_two_records: int = 0
    rows_with_two_records_that_do_not_fit: int = 0
    rows_with_explanations_that_disagree: int = 0
    rows_with_too_many_records: int = 0
    molecule_junctions_by_category: dict[str, int] = field(default_factory=dict)
    junctions_with_support_before: int = 0
    junctions_meeting_min_support_before: int = 0
    junctions_meeting_min_support: int = 0
    junctions_no_longer_meeting_min_support: int = 0
    junctions_meeting_min_support_on_resolved_molecules: int = 0
    genes_meeting_min_support_before: int = 0
    genes_meeting_min_support: int = 0
    introns_with_support_before: int = 0
    introns_of_several_transcripts: int = 0
    introns_meeting_min_support_before: int = 0
    introns_meeting_min_support: int = 0
    introns_meeting_min_support_on_resolved_molecules: int = 0
    introns_meeting_min_support_with_no_junction_that_does: int = 0
    introns_not_meeting_min_support_with_a_junction_that_does: int = 0
    genes_meeting_min_support_by_an_intron: int = 0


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


Stretch = tuple[int, int]


class Found(NamedTuple):
    """What one genome record shows for the two read bases of a row."""

    record: int  # the number of the record in the input, counted from 1
    contig: str
    reverse: bool
    before: int | None  # the genome position of each of the two read bases, if aligned
    after: int | None
    # the bases of the intron that have a read base between the two aligned to them,
    # and those in a deletion or a skip between the two, as stretches of the genome
    aligned_at: tuple[Stretch, ...] = ()
    skipped_at: tuple[Stretch, ...] = ()
    # the read bases from one of the two to the other that the record aligns, as
    # stretches of positions in the read as sequenced. Inserted bases are in none.
    covered: tuple[Stretch, ...] = ()
    # the first and the last of those read bases, each with its genome position
    ends: tuple[Stretch, Stretch] | None = None


def _bases(stretches) -> int:
    """How many distinct bases some stretches hold together."""
    total = 0
    reached = None
    for first, last in sorted(stretches):
        if reached is not None:
            first = max(first, reached + 1)
        if last >= first:
            total += last - first + 1
            reached = last
    return total


def intron_held(*records: Found) -> tuple[int, int]:
    """The bases of the intron that the records align, and those that they skip.

    A base that two records both align is one base: two records that overlap in the
    read align the same bases of the genome twice.
    """
    return (
        _bases(stretch for record in records for stretch in record.aligned_at),
        _bases(stretch for record in records for stretch in record.skipped_at),
    )


def not_covered(pair: tuple[int, int], *records: Found) -> int:
    """How many of the read bases from one of the two to the other no record aligns."""
    low, high = sorted(pair)
    clipped = (
        (max(first, low), min(last, high)) for record in records for first, last in record.covered
    )
    return high - low + 1 - _bases(clipped)


def jump_where_they_meet(pair: tuple[int, int], first: Found, second: Found) -> int:
    """How far the genome runs on between two records where they meet in the read, over
    what the read runs on there.

    ``first`` aligns the read base before the junction and ``second`` the one after it,
    on the same strand. Taken from the last read base that ``first`` aligns toward the
    junction to the first one that ``second`` aligns. It is the length of what the read
    lacks there, about 0 where the read runs straight on, and below 0 where the second
    record lies back in the genome behind the end of the first.
    """
    onward = 1 if pair[1] > pair[0] else -1
    rising = onward if not first.reverse else -onward
    far = first.ends[1] if onward == 1 else first.ends[0]
    near = second.ends[0] if onward == 1 else second.ends[1]
    return (near[1] - far[1]) * rising - (near[0] - far[0]) * onward


def allowance(intron: int, slack: int) -> int:
    """How many bases of an intron may be aligned in a read that lacks it, or skipped
    in a read that holds it: the slack, and no more than a fifth of the intron.

    With the slack alone, a read that keeps ten of eleven intron bases would lack
    "all of the intron but the slack". A fifth keeps the two apart for a short intron.
    """
    return min(slack, intron // 5)


def intron_bases_needed(intron: int, reach: int, slack: int) -> int | None:
    """How many bases of an intron a read must have aligned between its two read bases
    to be shown to hold the intron. None when nothing can show it.

    One of the two read bases lies ``reach`` bases into the intron, if the read holds
    it, or beyond its other end. So the read can show ``r`` bases of the intron: the
    reach, or all of a shorter intron. It must show all of them but the slack, and the
    slack is no more than a fifth of ``r``: 8 of 10 at a reach of 10, and 40 of 50 at a
    reach of 50.

    The slack is measured against what the read can show, and not against the whole
    intron. Measured against the intron, a slack of 10 took all of a reach of 10, and
    one aligned base of the intron was enough to leave a read out.

    A reach below ``LEAST_REACH`` shows nothing, and the answer is None. At a reach of
    zero the two read bases are the two at the junction, and a read that holds the
    intron and one that does not can both have them next to each other. At a reach of 1
    to 4 a fifth is no base, and one to four aligned bases would be all that is asked:
    an aligner puts that many bases of a read of a copy into the intron of the gene by
    chance. The reach is the distance at which the two read bases were found, and not
    the ``probe`` that was asked for: when a read base is not aligned the stage goes up
    to three bases further out, so a probe of 2 to 4 can reach 5, and a probe of 0 or 1
    cannot. The floor is a cautious choice and no measured optimum (review agent,
    11 December 2026).

    An intron shorter than the reach is asked for by its own length, once the reach is
    at the floor.
    """
    if reach < LEAST_REACH:
        return None
    shown = min(intron, reach)
    if shown <= 0:
        return None
    return shown - min(slack, shown // 5)


def _holds(aligned: int, skipped: int, intron: int, reach: int, slack: int) -> bool:
    """Whether the read holds the intron between the two read bases: it has the bases
    of ``intron_bases_needed`` aligned and skips no more of the intron than the
    allowance. A single base of the intron at the far end of the stretch, with the
    junction itself in an insertion, does not show that, and below ``LEAST_REACH``
    nothing does.

    An insertion that holds the junction of the read does not by itself make a row
    unclear. A record with eight of ten intron bases aligned beyond an insertion of ten
    read bases still holds the intron, by this rule and by the slack of ``one_record``.
    An insertion of more read bases than the slack does make it unclear.
    """
    needed = intron_bases_needed(intron, reach, slack)
    return needed is not None and aligned >= needed and skipped <= allowance(intron, slack)


def _beside_the_intron(extra: int, slack: int) -> str:
    return "elsewhere" if abs(extra) <= slack else "unclear"


def one_record(
    pair: tuple[int, int],
    reach: int,
    found: Found,
    contig: str,
    intron_start: int,
    intron_end: int,
    slack: int,
) -> tuple[str, int]:
    """Category of a row that one genome record explains, and ``extra``.

    The record aligns both read bases of ``pair``, each ``reach`` bases out from the
    junction. ``intron_start`` and ``intron_end`` are the first and last base of the
    annotated intron on ``contig``.

    A read is shown to lack the intron, here or elsewhere, only when the record aligns
    the read from one of the two bases to the other, all but the slack. A record that
    has the junction of the read in an insertion of more read bases than the slack says
    nothing about it, whatever the distance between its two ends. The same is asked
    before a read is said to hold the
    intron: a record with most of the read between the two bases inserted shows the
    intron under neither of them.
    """
    low, high = sorted((found.before, found.after))
    extra = high - low - abs(pair[1] - pair[0])
    intron = intron_end - intron_start + 1
    if intron <= slack:
        return "unclear", extra
    whole = not_covered(pair, found) <= slack
    if found.contig != contig or high < intron_start or low > intron_end:
        return (_beside_the_intron(extra, slack) if whole else "unclear"), extra
    allowed = allowance(intron, slack)
    aligned, skipped = intron_held(found)
    around = low < intron_start and high > intron_end
    lacks = skipped >= intron - allowed and abs(extra - intron) <= allowed
    if around and lacks and whole:
        return "parent_without_intron", extra
    if whole and _holds(aligned, skipped, intron, reach, slack):
        return "parent_with_intron", extra
    return "unclear", extra


def two_records(
    pair: tuple[int, int],
    reach: int,
    first: Found,
    second: Found,
    contig: str,
    intron_start: int,
    intron_end: int,
    slack: int,
) -> tuple[str, int | None, bool]:
    """Category of a row for two genome records taken together, ``extra``, and whether
    the two can be taken together at all.

    ``pair`` are the two read bases as sequenced, each ``reach`` bases out from the
    junction. ``first`` aligns the one before the junction and ``second`` the one after
    it. ``extra`` is None for two contigs.

    Two records explain a row together only when they lie in the genome as the read
    does: on one contig, on the same strand, in the order of the read, and with no more
    of the read from one of the two bases to the other aligned in neither than the
    slack. Read bases that a record inserts are not aligned. The order is asked of the
    two read bases and again where the two records meet: the second record must not
    lie back in the genome behind the end of the first by more than the slack, whatever
    the distance between the two read bases comes to. Otherwise the last value is False
    and the category is ``unclear``. Two records that each hold a read base far from the
    junction, with the junction itself aligned in neither, say nothing about the
    junction.

    The bases of the intron are counted once. Two records that overlap in the read
    align the same bases of the genome twice.
    """
    if first.contig != second.contig:
        return "unclear", None, False
    apart = abs(pair[1] - pair[0])
    low, high = sorted((first.before, second.after))
    extra = high - low - apart
    # in a record of the forward strand a later read base lies further on in the genome
    rising = (pair[1] > pair[0]) != first.reverse
    in_order = first.before != second.after and (second.after > first.before) == rising
    unaligned = not_covered(pair, first, second)
    if first.reverse != second.reverse or not in_order or unaligned > slack:
        return "unclear", extra, False
    if jump_where_they_meet(pair, first, second) < -slack:
        return "unclear", extra, False
    intron = intron_end - intron_start + 1
    if intron <= slack:
        return "unclear", extra, True
    aligned, skipped = intron_held(first, second)
    if first.contig != contig or high < intron_start or low > intron_end:
        return _beside_the_intron(extra, slack), extra, True
    allowed = allowance(intron, slack)
    around = low < intron_start and high > intron_end
    if around and aligned <= allowed and abs(extra - intron) <= allowed:
        return "parent_without_intron", extra, True
    if abs(extra) <= slack and _holds(aligned, skipped, intron, reach, slack):
        return "parent_with_intron", extra, True
    return "unclear", extra, True


class Explained(NamedTuple):
    """The category of one evidence row and what it rests on."""

    category: str
    pair: tuple[int, int] | None = None
    first: Found | None = None
    second: Found | None = None
    extra: int | None = None
    explanations: int = 0
    disagree: bool = False
    too_many: bool = False
    # False for two records that are shown and cannot be taken together
    fits: bool = True


def explain(
    pairs: dict[tuple[int, int], int],
    records_of: dict[tuple[int, int], list[Found]],
    too_many: set[tuple[int, int]],
    contig: str,
    intron_start: int,
    intron_end: int,
    slack: int,
) -> Explained:
    """The category of one evidence row from the genome records of its read.

    ``pairs`` are the pairs of read bases to try, nearest first, each with its distance
    from the junction. ``records_of`` gives, for a pair, what each genome record shows
    that aligns at least one of the two. ``too_many`` names the pairs with more such
    records than are looked at.
    """
    intron = (contig, intron_start, intron_end, slack)

    def by_record(one: tuple) -> tuple[int, int]:
        return one[-2].record, one[-1].record

    def settled(pair: tuple[int, int], found: list[tuple[str, int | None, Found, Found]]):
        if pair in too_many:
            return Explained("unclear", pair, too_many=True)
        found.sort(key=by_record)
        names = {one[0] for one in found}
        name, extra, first, second = found[0]
        if len(names) > 1:
            return Explained("unclear", pair, first, second, extra, len(found), disagree=True)
        return Explained(name, pair, first, second, extra, len(found))

    # one record that aligns both bases, at the nearest distance that has one
    for pair, reach in pairs.items():
        whole = [one for one in records_of.get(pair, ()) if None not in (one.before, one.after)]
        if whole or pair in too_many:
            return settled(
                pair, [(*one_record(pair, reach, one, *intron), one, one) for one in whole]
            )
    # two records, each with one of the two bases, that can be taken together. A pair
    # of records that cannot is no explanation, and does not stand against one that can.
    nearest = None
    for pair, reach in pairs.items():
        firsts = [one for one in records_of.get(pair, ()) if one.before is not None]
        seconds = [one for one in records_of.get(pair, ()) if one.after is not None]
        if not (firsts and seconds):
            continue
        found = [
            (*two_records(pair, reach, first, second, *intron), first, second)
            for first in firsts
            for second in seconds
        ]
        fit = [(name, extra, first, second) for name, extra, fits, first, second in found if fits]
        if fit or pair in too_many:
            return settled(pair, fit)
        if nearest is None:
            nearest = (pair, sorted(found, key=by_record))
    if nearest is not None:
        pair, found = nearest
        _name, extra, _fits, first, second = found[0]
        return Explained("unclear", pair, first, second, extra, len(found), fits=False)
    return Explained("not_aligned")


def _mate(flag: int) -> int:
    if flag & 0x40:
        return 1
    if flag & 0x80:
        return 2
    return 0


def _probes_of(row: dict[str, str], probe: int) -> dict[tuple[int, int], int]:
    """The pairs of read bases to try for one evidence row, nearest distance first, each
    with its distance from the junction."""
    if row["read_base_before"] == "" or row["read_base_after"] == "":
        return {}
    before, after = int(row["read_base_before"]), int(row["read_base_after"])
    whole = int(row["read_length"])
    pairs = {}
    for step in PROBE_STEPS:
        pair = probes(before, after, probe + step, whole)
        if pair is not None:
            pairs[pair] = probe + step
    return pairs


class Intron(NamedTuple):
    """Where the intron of a junction lies, and what else the junction table says of it."""

    contig: str
    start: int
    end: int
    gene_id: str | None
    junction_position: str | None
    strand: str | None = None
    # whether the junction table gives the length of the intron for this junction
    length_given: bool = False


def _load_junctions(path: Path) -> dict[tuple[str, str], Intron]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = [name for name in _JUNCTION_COLUMNS if name not in (reader.fieldnames or ())]
        if missing:
            raise GenomeEvidenceError(
                f"{path}: missing column(s) {', '.join(missing)}. The junction table must say "
                "where each intron lies in the genome, as the table written by "
                "'retrodetector prepare-annotation' does."
            )
        introns: dict[tuple[str, str], Intron] = {}
        for row in reader:
            name = f"{row['transcript_id']} junction {row['junction_index']}"
            try:
                start, end = int(row["intron_start"]), int(row["intron_end"])
            except ValueError:
                raise GenomeEvidenceError(
                    f"{path}: intron_start and intron_end of {name} must be integers"
                ) from None
            if start > end:
                raise GenomeEvidenceError(f"{path}: the intron of {name} ends before it starts")
            if row.get("intron_length") not in (None, "", str(end - start + 1)):
                raise GenomeEvidenceError(
                    f"{path}: intron_length of {name} is {row['intron_length']}, and "
                    f"intron_start to intron_end are {end - start + 1} bases"
                )
            intron = Intron(
                row["contig"],
                start,
                end,
                row.get("gene_id"),
                row.get("junction_position"),
                row.get("strand") or None,
                row.get("intron_length") not in (None, ""),
            )
            where = (row["transcript_id"], row["junction_index"])
            if introns.setdefault(where, intron) != intron:
                raise GenomeEvidenceError(f"{path}: {name} is listed twice, with different values")
    return introns


def _same_annotation(row: dict[str, str], intron: Intron, evidence: Path, table: Path) -> None:
    """Stop when an evidence row and the junction table do not describe one junction."""
    differing = []
    if intron.junction_position not in (None, row["junction_position"]):
        differing.append(
            f"junction_position is {row['junction_position']} and {intron.junction_position}"
        )
    if intron.gene_id not in (None, row["gene_id"]):
        differing.append(f"gene_id is {row['gene_id']} and {intron.gene_id}")
    length = str(intron.end - intron.start + 1)
    if row["intron_length"] not in ("", length):
        differing.append(f"the intron has {row['intron_length']} and {length} bases")
    if differing:
        raise GenomeEvidenceError(
            f"{row['transcript_id']} junction {row['junction_index']} differs between "
            f"{evidence} and {table}: {'; '.join(differing)}. The junction table must be "
            "the one the evidence was made with."
        )


def _evidence_summary(evidence_table: Path) -> tuple[Path | None, dict]:
    """The summary that ``junction-evidence`` wrote beside an evidence table, if it is
    there and can be read as one."""
    ending = ".junction_evidence.tsv"
    if not evidence_table.name.endswith(ending):
        return None, {}
    beside = evidence_table.with_name(evidence_table.name[: -len(".tsv")] + ".summary.json")
    if not beside.exists():
        return None, {}
    try:
        found = json.loads(beside.read_text())
    except ValueError:
        found = None
    return beside, found if isinstance(found, dict) else {}


def _same_evidence_table(evidence_table: Path, digest: str, rows: int) -> str:
    """Whether the evidence table is the one that its summary describes, by the digest
    and the number of rows that ``junction-evidence`` wrote into the summary.

    A table that lost its last rows, or was exchanged for the table of another run
    under the same name, has every column that this stage asks for. Only the digest
    tells. A table that was derived on purpose belongs under another name, where no
    summary is beside it, and is then taken as not verified.
    """
    beside, found = _evidence_summary(evidence_table)
    made = found.get("evidence_table_sha256")
    if not made:
        return "not_verified"
    if made != digest or found.get("evidence_rows") != rows:
        raise GenomeEvidenceError(
            f"{evidence_table} is not the table that {beside} describes: it has {rows} "
            f"rows and the SHA-256 {digest}, and the summary gives "
            f"{found.get('evidence_rows')} rows and {made}. The table was changed after "
            "it was written, or the summary is of another run. A table that was derived "
            "from that one on purpose is taken under a name of its own, without the "
            "summary beside it."
        )
    return "same_as_its_summary"


def _same_junction_table(
    evidence_table: Path, junction_table: Path, digest: str, another_allowed: bool
) -> tuple[str, int | None]:
    """Whether the junction table is the one that the evidence was made with, by the
    digest in the summary of the evidence stage, and the window of that stage.

    Two junction tables can have the same genes, transcripts, junction positions, and
    intron lengths, with the introns at other places of the genome. Nothing in an
    evidence row tells them apart, and every read of the gene would then lie
    "elsewhere". The digest does.

    A table that was derived from the one of the evidence, with other columns or
    fewer lines, has another digest. With ``another_allowed`` it is taken, and the
    result says that it was not verified.
    """
    beside, found = _evidence_summary(evidence_table)
    overhang = found.get("junction_overhang")
    if not isinstance(overhang, int) or isinstance(overhang, bool):
        overhang = None
    made_with = found.get("junction_table_sha256")
    if not made_with:
        return "not_verified", overhang
    if made_with != digest and another_allowed:
        return "not_verified_another_table", overhang
    if made_with != digest:
        raise GenomeEvidenceError(
            f"{junction_table} is not the junction table that the evidence was made with: "
            f"its SHA-256 is {digest}, and {beside} gives {made_with}. With another table "
            "the introns can lie at other places, and reads of a gene would count as "
            "lying elsewhere. A table that was derived from that one is taken with "
            "--unverified-junction-table, and the summary then says so."
        )
    return "same_as_the_evidence", overhang


def _insertion_allowance(evidence_table: Path, given: int | None) -> tuple[int, str]:
    """The insertion allowance of the evidence stage, and where it was read."""
    if given is not None:
        if given < 0:
            raise GenomeEvidenceError("max_insertions must not be negative")
        return given, "given"
    ending = ".junction_evidence.tsv"
    if evidence_table.name.endswith(ending):
        beside = evidence_table.with_name(evidence_table.name[: -len(".tsv")] + ".summary.json")
        if beside.exists():
            try:
                found = json.loads(beside.read_text())["max_insertions"]
            except (ValueError, KeyError, TypeError):
                found = None
            if not isinstance(found, int) or isinstance(found, bool) or found < 0:
                raise GenomeEvidenceError(
                    f"{beside}: no usable max_insertions. Give the insertion allowance "
                    "that the evidence was made with."
                )
            return found, "evidence summary"
    return DEFAULT_MAX_INSERTIONS, "default"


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
    max_insertions: int | None = None,
    unverified_junction_table: bool = False,
    sample: str | None = None,
) -> GenomeEvidenceSummary:
    """Write the category of every evidence row, the support per junction, and a summary.

    ``genome_sam_lines`` are SAM text lines of the alignments of the reads to the genome
    that the junction table describes. Records of reads that are not in the evidence
    table are passed over, so the whole genome alignment can be given, or only the
    records of the reads that the evidence table names.

    Support is counted in molecules, as in the evidence stage. ``supporting_molecules``
    leaves out the molecules that are ``parent_with_intron``, and
    ``met_min_support_before`` says whether the junction met the minimum with them.

    ``max_insertions`` is the insertion allowance that the evidence was made with. It
    decides whether an intron of a gene is informative when the length of the intron is
    known from a transcript that has no evidence row. Left out, it is read from the
    summary that ``junction-evidence`` wrote beside the evidence table, and it is 10,
    the default of that stage, when that summary is not there.

    The junction table must be the file that the evidence was made with, by the digest
    in that summary. ``unverified_junction_table`` takes another one, for a table that
    was derived from it, and the summary of this run then says that it was not verified.
    The header of the genome alignments must have the sequence of every intron with
    evidence, at least as long as the intron reaches. Alignments without a header are
    taken, and the summary says that the reference was not verified.

    ``sample`` names the sample of the run. Left out, it is the one that the evidence
    stage was given. Two different names are an error.
    """
    if probe < 0:
        raise GenomeEvidenceError("probe must not be negative")
    if slack < 0:
        raise GenomeEvidenceError("slack must not be negative")
    if min_support < 1:
        raise GenomeEvidenceError("min_support must be at least 1")
    max_insertions, allowance_from = _insertion_allowance(Path(evidence_table), max_insertions)
    summary = GenomeEvidenceSummary(
        max_insertions=max_insertions,
        max_insertions_from=allowance_from,
        junction_table=str(junction_table),
        evidence_table=str(evidence_table),
        probe=probe,
        slack=slack,
        min_support=min_support,
        count_uninformative_junctions=count_uninformative,
    )
    with OutputSet(outdir, prefix, _OUTPUTS) as handles:
        introns = _load_junctions(Path(junction_table))
        summary.junction_table_sha256 = file_sha256(Path(junction_table))
        summary.evidence_table_sha256 = file_sha256(Path(evidence_table))
        # every junction of the junction table, by the intron of its gene: also those
        # of transcripts that have no evidence row
        in_the_table: dict[tuple, list[tuple[str, str]]] = defaultdict(list)
        for where, intron in introns.items():
            if intron.gene_id is not None:
                in_the_table[(intron.gene_id, intron.contig, intron.start, intron.end)].append(
                    where
                )
        evidence = _load_evidence(Path(evidence_table))
        summary.evidence_rows = len(evidence)
        summary.evidence_table_check = _same_evidence_table(
            Path(evidence_table), summary.evidence_table_sha256, len(evidence)
        )
        of_evidence = _evidence_summary(Path(evidence_table))[1]
        for name in ("sample", "code_revision"):
            said = of_evidence.get(name)
            setattr(summary, f"evidence_{name}", said if isinstance(said, str) else None)
        made_for = of_evidence.get("sample") or ""
        if sample and made_for and sample != made_for:
            raise GenomeEvidenceError(
                f"the sample is given as {sample!r}, and the evidence of {evidence_table} "
                f"was made for {made_for!r}"
            )
        summary.sample = sample or (made_for if isinstance(made_for, str) else "")
        summary.code_revision = code_revision()
        # what to look up, by read (read group, read name, and mate): the pairs of read
        # bases of each of its rows, with the junction they are asked for
        wanted: dict[tuple[str, str, int], set[tuple[tuple[int, int], tuple[str, str]]]]
        wanted = defaultdict(set)
        lengths: dict[tuple[str, str, int], int] = {}
        checked: set[tuple[str, str]] = set()
        for row in evidence:
            where = (row["transcript_id"], row["junction_index"])
            if where not in introns:
                raise GenomeEvidenceError(
                    f"{evidence_table}: {where[0]} junction {where[1]} is not in "
                    f"{junction_table}. The two tables must be of the same annotation."
                )
            if where not in checked:
                _same_annotation(row, introns[where], Path(evidence_table), Path(junction_table))
                checked.add(where)
            if row["read_name"] == MISSING_READ_NAME:
                summary.evidence_rows_without_read_name += 1
                continue
            molecule = (row["read_group"], row["read_name"], int(row["mate"]))
            whole = int(row["read_length"])
            if lengths.setdefault(molecule, whole) != whole:
                # Two reads under one name. Which genome record belongs to which row
                # cannot be told, and going by the last row would make the result
                # depend on the order of the records.
                raise GenomeEvidenceError(
                    f"{evidence_table}: read group {molecule[0]!r}, read {molecule[1]!r}, "
                    f"mate {molecule[2]} has rows with a read length of {lengths[molecule]} "
                    f"and of {whole} (record {row['record_number']}). A read has one "
                    "length, counted with its clipped bases, so these are two reads "
                    "under one name, or records that do not say how many bases they "
                    "clip. Give the reads names of their own, or read groups."
                )
            for pair in _probes_of(row, probe):
                wanted[molecule].add((pair, where))
        summary.molecules = len({molecule[:2] for molecule in lengths})
        # after the rows, which say what differs when they can
        summary.junction_table_check, summary.junction_overhang = _same_junction_table(
            Path(evidence_table),
            Path(junction_table),
            summary.junction_table_sha256,
            unverified_junction_table,
        )
        # the sequences of the header of the genome alignments, with their lengths
        header: dict[str, int | None] = {}
        # what each genome record of those reads shows for each of those pairs
        shown: dict[tuple, list[Found]] = defaultdict(list)
        too_many: set[tuple] = set()
        named: set[tuple[str, str, int]] = set()
        seen: set[tuple[str, str, int]] = set()
        for line in genome_sam_lines:
            if line.startswith("@") or not line.strip():
                if line.startswith("@SQ"):
                    tags = dict(
                        tag.split(":", 1)
                        for tag in line.rstrip("\r\n").split("\t")[1:]
                        if ":" in tag
                    )
                    name, length = tags.get("SN", ""), tags.get("LN", "")
                    if name in header:
                        raise GenomeEvidenceError(
                            f"the header of the genome alignments names the sequence {name!r} twice"
                        )
                    # a length that is missing, not a number, or zero is not a length
                    header[name] = int(length) if length.isdecimal() and int(length) else None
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
            read_group = next((tag[5:] for tag in columns[11:] if tag.startswith("RG:Z:")), "")
            molecule = (read_group, columns[0], _mate(flag))
            if flag & 0x4 or columns[5] == "*":
                # a read of the evidence that is not aligned is still one of these reads
                summary.genome_records_unmapped += 1
                if molecule in lengths:
                    summary.genome_records_unmapped_of_these_reads += 1
                    named.add(molecule)
                continue
            if flag & 0x100:
                summary.genome_records_secondary += 1
                continue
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
            last = position + reference_length(operations) - 1
            if header:
                # a record that is used must lie on a sequence of the header, within it.
                # A record on another name than the header has is of another reference,
                # and its read would lie "elsewhere" whatever it is.
                if columns[2] not in header:
                    raise GenomeEvidenceError(
                        f"genome alignment record {number}, of read {columns[0]!r}, lies on "
                        f"{columns[2]!r}, and the header of the genome alignments has no such "
                        f"sequence (it has {len(header)}, for example {next(iter(header))!r}). "
                        "The records and the header must be of one reference."
                    )
                length = header[columns[2]]
                if length is not None and (position < 1 or last > length):
                    raise GenomeEvidenceError(
                        f"genome alignment record {number}, of read {columns[0]!r}, covers "
                        f"bases {position} to {last} of {columns[2]}, which has {length} "
                        "bases in the header. The records and the header must be of one "
                        "reference."
                    )

            def index(base: int, whole: int = whole, reverse: bool = reverse) -> int:
                # a position in the read as sequenced, as an index into the record
                return whole - base if reverse else base - 1

            bases = {base for pair, _ in wanted[molecule] for base in pair}
            found = reference_positions(operations, position, sorted(map(index, bases)))
            pieces = None
            for pair, where in wanted[molecule]:
                before, after = (found.get(index(base)) for base in pair)
                if before is None and after is None:
                    continue
                key = (molecule, pair, where)
                if len(shown[key]) == MOST_RECORDS:
                    too_many.add(key)
                    continue
                intron = introns[where]
                aligned, skipped = [], []
                low, high = sorted(map(index, pair))
                if pieces is None:
                    pieces = alignment_pieces(operations, position)
                if columns[2] == intron.contig and position <= intron.end and last >= intron.start:
                    aligned, skipped = reference_stretches(
                        pieces, low, high, intron.start, intron.end
                    )
                stretches = read_cover(pieces, low, high)
                # as positions in the read as sequenced, which two records share
                covered = tuple(
                    sorted(
                        (whole - end, whole - start) if reverse else (start + 1, end + 1)
                        for start, end, _ in stretches
                    )
                )
                # the two outermost of those read bases, each with its genome position
                start, _, at_start = stretches[0]
                begin, end, at_begin = stretches[-1]
                outer = ((start, at_start), (end, at_begin + end - begin))
                ends = tuple(
                    sorted((whole - read if reverse else read + 1, place) for read, place in outer)
                )
                shown[key].append(
                    Found(
                        number,
                        columns[2],
                        reverse,
                        before,
                        after,
                        tuple(aligned),
                        tuple(skipped),
                        covered,
                        ends,
                    )
                )
        summary.molecules_with_a_genome_record = len({molecule[:2] for molecule in seen})
        if summary.molecules and not (seen or named):
            raise GenomeEvidenceError(
                f"none of the {summary.genome_records} genome alignment records is of a read "
                f"in {evidence_table}. The genome alignments must be of the same reads, with "
                "the same read names, read groups, and read lengths."
            )
        # The same for each read group. A read without a genome record is not_aligned
        # and counts, which is right for a read that did not align and wrong for a
        # whole file of reads that was not given.
        by_group: dict[str, Counter] = defaultdict(Counter)
        for molecule in lengths:
            here = by_group[molecule[0]]
            here["reads"] += 1
            if molecule in seen:
                here["with_a_genome_record_used"] += 1
            elif molecule in named:
                here["with_unmapped_records_only"] += 1
            else:
                here["without_a_genome_record"] += 1
        names = ("reads", "with_a_genome_record_used", "with_unmapped_records_only")
        names += ("without_a_genome_record",)
        summary.reads_by_read_group = {
            group: {name: by_group[group][name] for name in names} for group in sorted(by_group)
        }
        absent = [
            group
            for group, here in summary.reads_by_read_group.items()
            if here["reads"] == here["without_a_genome_record"]
        ]
        if absent:
            raise GenomeEvidenceError(
                f"the genome alignments have no record of any read of read group(s) "
                f"{', '.join(repr(group) for group in absent)}, which {evidence_table} has "
                f"{sum(summary.reads_by_read_group[group]['reads'] for group in absent)} "
                "reads of. Every such read would count as not aligned. Give the genome "
                "alignments of every read group of the evidence."
            )
        # The reference of the genome alignments must be the one that the junction table
        # describes. With @SQ lines that can be checked: every intron with evidence lies
        # on a sequence of the header, within its length. A contig under another name
        # (chr1 and 1) would put every read of its genes "elsewhere".
        summary.genome_header_sequences = len(header)
        if header:
            for where in sorted(checked, key=lambda found: (found[0], int(found[1]))):
                intron = introns[where]
                if intron.contig not in header:
                    raise GenomeEvidenceError(
                        f"the intron of {where[0]} junction {where[1]} lies on "
                        f"{intron.contig!r} in {junction_table}, and the header of the genome "
                        f"alignments has no such sequence (it has {len(header)}, for example "
                        f"{next(iter(header))!r}). The genome alignments must be to the "
                        "reference that the junction table describes."
                    )
                length = header[intron.contig]
                if length is not None and intron.end > length:
                    raise GenomeEvidenceError(
                        f"the intron of {where[0]} junction {where[1]} ends at base "
                        f"{intron.end} of {intron.contig}, which has {length} bases in the "
                        "header of the genome alignments. The genome alignments must be to "
                        "the reference that the junction table describes."
                    )
            if None in header.values():
                summary.reference_check = "not_verified_incomplete_header"
            else:
                summary.reference_check = "contigs_and_lengths_in_the_header"
        else:
            summary.reference_check = "not_verified_no_header"
        # the category of every row, and of every molecule for every junction
        rows_by = Counter()
        # a molecule is a read group and a read name, as in the evidence stage: the two
        # mates of a pair are one molecule
        best: dict[tuple[str, str], dict[tuple[str, str], int]] = defaultdict(dict)
        about: dict[tuple[str, str], dict[str, str]] = {}
        # the same for an intron of a gene: (gene, contig, first base, last base)
        best_of_intron: dict[tuple, dict[tuple[str, str], int]] = defaultdict(dict)
        junctions_of_intron: dict[tuple, set[tuple[str, str]]] = defaultdict(set)
        meets_of_junction: dict[tuple[str, str], bool] = {}
        handles["rows"].write("\t".join(ROW_COLUMNS) + "\n")
        for row in evidence:
            where = (row["transcript_id"], row["junction_index"])
            about.setdefault(where, row)
            intron = introns[where]
            if row["read_name"] == MISSING_READ_NAME:
                continue
            molecule = (row["read_group"], row["read_name"], int(row["mate"]))
            pairs = _probes_of(row, probe)
            result = explain(
                pairs,
                {pair: shown[(molecule, pair, where)] for pair in pairs},
                {pair for pair in pairs if (molecule, pair, where) in too_many},
                intron.contig,
                intron.start,
                intron.end,
                slack,
            )
            rank = CATEGORIES.index(result.category)
            rows_by[result.category] += 1
            summary.rows_with_explanations_that_disagree += result.disagree
            summary.rows_with_too_many_records += result.too_many
            best[where][molecule[:2]] = min(best[where].get(molecule[:2], len(CATEGORIES)), rank)
            shared = (row["gene_id"], intron.contig, intron.start, intron.end)
            best_of_intron[shared][molecule[:2]] = min(
                best_of_intron[shared].get(molecule[:2], len(CATEGORIES)), rank
            )
            junctions_of_intron[shared].add(where)
            values = [row[column] for column in ROW_COLUMNS[:10]]
            values += [intron.contig, str(intron.start), str(intron.end)]
            values += [".", "."] if result.pair is None else [str(base) for base in result.pair]
            first, second = result.first, result.second
            if first is None or second is None:
                values += ["."] * 9
            else:
                together = first.record == second.record
                summary.rows_explained_by_one_record += together
                summary.rows_explained_by_two_records += result.fits and not together
                summary.rows_with_two_records_that_do_not_fit += not result.fits
                # counted as the category was: a base that both records align is one
                aligned, skipped = intron_held(first, second)
                values += [
                    f"{first.contig}:{first.before}",
                    f"{second.contig}:{second.after}",
                    "." if result.extra is None else str(result.extra),
                    "1" if together else "2",
                    str(first.record),
                    str(second.record),
                    "." if together else "yes" if result.fits else "no",
                    str(aligned),
                    str(skipped),
                ]
            values += [str(result.explanations), result.category]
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
            resolved = sum(counts[name] for name in RESOLVED)
            informative = row["junction_informative"] != "no" or count_uninformative
            before = total >= min_support and informative
            meets = counted >= min_support and informative
            on_resolved = resolved >= min_support and informative
            summary.junctions_with_support_before += 1
            meets_of_junction[where] = meets
            summary.junctions_meeting_min_support_before += before
            summary.junctions_meeting_min_support += meets
            summary.junctions_no_longer_meeting_min_support += before and not meets
            summary.junctions_meeting_min_support_on_resolved_molecules += on_resolved
            if before:
                genes_before.add(row["gene_id"])
            if meets:
                genes_after.add(row["gene_id"])
            values = [row[column] for column in SUPPORT_COLUMNS[:4]]
            values += [row["intron_length"], row["junction_informative"], str(total)]
            values += [str(counts[name]) for name in CATEGORIES]
            values += [str(counted), str(resolved), str(counted - resolved)]
            values += ["yes" if flag else "no" for flag in (meets, on_resolved, before)]
            handles["support"].write("\t".join(values) + "\n")
        summary.molecule_junctions_by_category = {name: molecules_by[name] for name in CATEGORIES}
        summary.genes_meeting_min_support_before = len(genes_before)
        summary.genes_meeting_min_support = len(genes_after)
        # an intron of a gene, with every molecule once: the first of the categories that
        # its rows have, in any transcript of the gene that has the intron
        handles["introns"].write("\t".join(INTRON_SUPPORT_COLUMNS) + "\n")
        genes_by_an_intron: set[str] = set()
        for shared in sorted(best_of_intron):
            junctions = sorted(
                junctions_of_intron[shared], key=lambda found: (found[0], int(found[1]))
            )
            gene, contig, start, end = shared
            place = f"the intron {contig}:{start}-{end} of {gene}"
            # What the annotation says of the intron is asked of every transcript of the
            # gene that has it, also of one with no evidence row: the result must depend
            # neither on the names of the transcripts nor on which of them has a read.
            # The intron is of known length when any of them gives it, and it is then
            # informative or not by the insertion allowance of the evidence stage.
            annotated = sorted(
                set(in_the_table.get(shared, ())) | set(junctions),
                key=lambda found: (found[0], int(found[1])),
            )
            # the strand too, so that a transcript without a read cannot give the length
            # of an intron that it has on the other strand
            strands = {introns[where].strand for where in annotated} - {None}
            if len(strands) > 1:
                raise GenomeEvidenceError(
                    f"{junction_table}: {place} is on both strands in the junction table"
                )
            length_known = any(introns[where].length_given for where in annotated) or any(
                about[where]["intron_length"] != "" for where in junctions
            )
            informative_class = (
                junction_informative(end - start + 1, max_insertions) if length_known else "unknown"
            )
            known = {about[where]["junction_informative"] for where in junctions} - {"unknown"}
            if len(known) > 1:
                raise GenomeEvidenceError(
                    f"{evidence_table}: {place} is informative for one transcript and not "
                    "for another"
                )
            if known and known != {informative_class}:
                raise GenomeEvidenceError(
                    f"{evidence_table}: {place} has {end - start + 1} bases and "
                    f"junction_informative is {known.pop()!r}, which an insertion allowance "
                    f"of {max_insertions} ({allowance_from}) does not give. Give the "
                    "max_insertions that the evidence was made with."
                )
            counts = Counter(CATEGORIES[index] for index in best_of_intron[shared].values())
            total = sum(counts.values())
            counted = total - counts[NOT_COUNTED]
            resolved = sum(counts[name] for name in RESOLVED)
            informative = informative_class != "no" or count_uninformative
            before = total >= min_support and informative
            meets = counted >= min_support and informative
            on_resolved = resolved >= min_support and informative
            # as the rows of the junctions say it themselves
            by_a_junction = any(meets_of_junction[where] for where in junctions)
            summary.introns_with_support_before += 1
            summary.introns_of_several_transcripts += len(junctions) > 1
            summary.introns_meeting_min_support_before += before
            summary.introns_meeting_min_support += meets
            summary.introns_meeting_min_support_on_resolved_molecules += on_resolved
            summary.introns_meeting_min_support_with_no_junction_that_does += (
                meets and not by_a_junction
            )
            summary.introns_not_meeting_min_support_with_a_junction_that_does += (
                by_a_junction and not meets
            )
            if meets:
                genes_by_an_intron.add(shared[0])
            values = [gene, contig, str(start), str(end), str(end - start + 1)]
            values += [informative_class]
            values += [";".join(f"{transcript}:{index}" for transcript, index in junctions)]
            values += [str(len(annotated))]
            values += [str(total)] + [str(counts[name]) for name in CATEGORIES]
            values += [str(counted), str(resolved), str(counted - resolved)]
            values += [
                "yes" if flag else "no" for flag in (meets, on_resolved, before, by_a_junction)
            ]
            handles["introns"].write("\t".join(values) + "\n")
        summary.genes_meeting_min_support_by_an_intron = len(genes_by_an_intron)
        for key in ("rows", "support", "introns"):
            handles[key].flush()
        summary.rows_table_sha256 = file_sha256(Path(handles["rows"].name))
        summary.support_table_sha256 = file_sha256(Path(handles["support"].name))
        summary.intron_support_table_sha256 = file_sha256(Path(handles["introns"].name))
        json.dump(asdict(summary), handles["summary"], indent=2)
        handles["summary"].write("\n")
    return summary
