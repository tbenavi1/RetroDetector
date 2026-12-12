"""Simulated genomes, retrocopy events, and reads with known truth.

A simulation has three layers:

* a reference genome with annotated multi-exon genes, which can already contain
  retrocopies (reference-present events)
* a diploid sample: two haplotypes that are the reference plus events absent from it
* reads sampled from the haplotypes, each labeled with where it came from

Every event is recorded in a truth manifest with its parent, the part of the transcript
that was copied, the junctions that part retains, and its location on the reference and
on each haplotype. Callers are scored against that manifest.

Coordinates are 1-based and inclusive. A non-reference insertion at ``position`` lies
between reference bases ``position`` and ``position + 1``. The two haplotypes of the
sample are numbered 1 and 2 everywhere: in these objects, in every file, and in the
names of the haplotype FASTA files.

Copies that have diverged from their parent are an option (``Scenario.diverged_copies``).
They differ from the transcript by substitutions and, with
``Scenario.diverged_indels``, by short insertions and deletions. Every such difference
is kept with its place (``Event.copy_edits``, ``truth.copy_edits.tsv``, and ``CopyEdit`` for
what the positions mean next to a junction).

Not simulated yet: repeat-flanked insertions, chimeric copies, and genes with several
isoforms. A paralog is simulated (``Scenario.paralogs``): one second gene on a contig of
its own. A family of several related genes, or a paralog next to its gene, is not.
"""

from __future__ import annotations

import gzip
import json
import math
import random
from collections.abc import Iterator
from dataclasses import asdict, dataclass, field, replace
from functools import cached_property
from pathlib import Path

from . import __version__
from .annotation import Transcript
from .errors import RetroDetectorError
from .outputs import staged_directory

_COMPLEMENT = bytes.maketrans(b"ACGT", b"TGCA")
_MARGIN = 300  # bases kept free around every event inside an intergenic gap


class SimulationError(RetroDetectorError):
    """The requested simulation cannot be built."""


def reverse_complement(sequence: bytes) -> bytes:
    return sequence.translate(_COMPLEMENT)[::-1]


@dataclass(frozen=True)
class Scenario:
    """Everything that determines a simulation. Equal scenarios give identical output."""

    seed: int = 1
    contigs: int = 4
    contig_length: int = 150_000
    genes: int = 24
    exons: tuple[int, int] = (2, 7)
    exon_length: tuple[int, int] = (80, 400)
    intron_length: tuple[int, int] = (60, 1500)
    gene_spacing: tuple[int, int] = (5000, 9000)
    poly_a: int = 30
    target_site_duplication: int = 12
    near_parent_distance: int = 1500
    long_depth: float = 20.0
    long_read_length: tuple[int, int] = (3000, 800)  # mean and standard deviation
    long_error_rate: float = 0.002
    short_depth: float = 30.0
    short_read_length: int = 150
    short_fragment_length: tuple[int, int] = (350, 35)  # mean and standard deviation
    short_error_rate: float = 0.001
    cdna_fraction: float = 0.0  # extra reads from spliced transcripts, as contamination
    # One more full-length copy for each value, in the reference and on both haplotypes,
    # each on a parent gene of its own. The value is the share of copied transcript bases
    # left unchanged, so 0.85 gives a copy with about 15% of its bases substituted.
    diverged_copies: tuple[float, ...] = ()
    # The share of the changes in a diverged copy that are insertions or deletions of
    # one to three bases, half of each. A change is counted once whatever its length,
    # so the share of differing bases that are inserted or deleted is larger (about 29%
    # for 0.2). 0 gives substitutions only. The identity asked for then counts every
    # inserted or deleted base as a difference.
    diverged_indels: float = 0.0
    # One paralog for each entry, (label, identity): a second gene in the reference and
    # on both haplotypes, on a contig of its own (``chrP``), with the exons of another
    # gene at that identity (substitutions only) and introns of the same lengths and
    # other sequence. ``label`` is the label of an event of the panel, whose parent gene
    # gets the paralog, or ``none`` for a gene that has no event. No gene gets two.
    paralogs: tuple[tuple[str, float], ...] = ()
    # Every intron of a paralog lies this many transcript bases after the place of the
    # intron in the gene it was made from (before it, when negative).
    paralog_intron_shift: int = 0


@dataclass(frozen=True)
class Paralog:
    """A gene of the reference that was made from another gene. See ``Scenario.paralogs``."""

    gene_id: str
    transcript_id: str
    of_gene_id: str
    of_transcript_id: str
    of_event: str  # the label that was asked for: an event of the panel, or "none"
    identity_requested: float
    identity: float  # exon bases that are equal, over all exon bases
    intron_shift: int


@dataclass(frozen=True)
class RetainedJunction:
    """A parent junction that lies inside the copied part of the transcript."""

    index: int
    position: int  # transcript coordinate of the last base before the junction
    # Bases of the copy before and after the junction, without the poly-A tail. These
    # are the copied transcript bases up to and including ``position`` and after it,
    # unless the copy has insertions or deletions.
    left_flank: int
    right_flank: int


@dataclass(frozen=True)
class CopyEdit:
    """One difference of a diverged copy from the part of the transcript that it copies.

    ``transcript_position`` is on the spliced transcript, 1-based: the base that a
    substitution replaces, the first base that a deletion removes, and the base that
    inserted bases follow. ``copy_position`` is on the copy as the transcript reads,
    before the poly-A tail and before a copy in the other orientation is turned over:
    the new base of a substitution, the first inserted base, and for a deletion the
    last base of the copy before the bases that are gone (0 at the start of the copy).

    **Next to a junction.** A junction is named by ``RetainedJunction.position``, the
    last transcript base before it, here p. Inserted bases with a ``transcript_position``
    of p lie between the two bases that meet at the junction. A deletion removes the
    base before the junction when ``transcript_position <= p < transcript_position +
    length``, and the base after it when ``transcript_position <= p + 1 <
    transcript_position + length``. One that begins at p + 1 begins right after the
    junction. No edit is moved to another place that would give the same sequence: the
    place is the one that was drawn.
    """

    operation: str  # substitution, insertion, or deletion
    transcript_position: int
    copy_position: int
    length: int  # bases replaced, inserted, or deleted
    transcript_bases: str  # the base replaced or the bases deleted. "." for an insertion
    copy_bases: str  # the new base or the inserted bases. "." for a deletion


@dataclass(frozen=True)
class Event:
    """One simulated event and where to find it."""

    event_id: str
    kind: str  # retrocopy, dna_duplication, or intron_deletion
    label: str  # the role of this event in the panel, for example "nonref_het_5prime"
    gene_id: str
    transcript_id: str
    in_reference: bool  # True: the reference genome contains it too
    haplotypes: tuple[int, ...]  # sample haplotypes that carry it (1 and 2)
    contig: str
    position: int  # see the module description
    reference_end: int  # last reference base of the event when in_reference, else position
    orientation: str  # "+" when the copy reads like the transcript on the forward strand
    transcript_start: int  # copied part of the spliced transcript, for retrocopies
    transcript_end: int
    length: int  # inserted or deleted bases, without the target-site duplication
    poly_a: int
    target_site_duplication: int
    distance_to_parent: int | None  # None when the parent is on another contig
    retained_junctions: tuple[RetainedJunction, ...]
    haplotype_intervals: dict[int, tuple[int, int]] = field(default_factory=dict)
    # How the copy compares with the copied part of the transcript: bases that are
    # equal, over those plus the substituted, inserted, and deleted bases. 1 unless diverged.
    identity: float = 1.0
    substitutions: int = 0
    inserted_bases: int = 0
    deleted_bases: int = 0
    # Each of those differences, in the order of the transcript. Empty unless diverged.
    copy_edits: tuple[CopyEdit, ...] = ()


@dataclass(frozen=True)
class SpannedJunction:
    """A junction without its intron, covered by a read on both sides.

    ``left`` and ``right`` count the transcript bases next to the junction that the read
    covers, before and after it in transcript order. A caller that asks for 10 bases on
    each side can be supported by this read only when both are at least 10.
    """

    origin: str  # an event ID, or "cdna" for a read from a spliced transcript
    transcript_id: str
    index: int
    left: int
    right: int


@dataclass(frozen=True)
class JunctionSite:
    """Where one intron-less junction of an event lies on one haplotype."""

    event_id: str
    transcript_id: str
    index: int
    haplotype: int
    contig: str
    left: tuple[int, int]  # haplotype interval of the transcript bases before the junction
    right: tuple[int, int]  # and of those after it. The two intervals touch.


@dataclass(frozen=True)
class Read:
    """A simulated read, or one mate of a pair, and its origin.

    ``start``, ``end``, ``strand``, ``events``, and ``junctions`` describe the bases of
    this read itself. For a mate, ``fragment`` is the interval of the whole fragment,
    including the part between the mates that neither of them sequences.
    """

    name: str
    sequence: bytes
    source: str  # "genome" or "cdna"
    haplotype: int | None  # 1 or 2. None for cDNA reads, which come from no haplotype.
    contig: str  # a transcript ID for cDNA reads
    start: int  # on the haplotype, or on the transcript for cDNA reads
    end: int
    strand: str
    events: tuple[str, ...]  # events this read touches, see _events_touched
    junctions: tuple[SpannedJunction, ...] = ()
    mate: int = 0  # 1 or 2 for the mates of a pair, 0 for a single read
    fragment: tuple[int, int] | None = None


@dataclass
class Simulation:
    scenario: Scenario
    reference: dict[str, bytes]
    transcripts: list[Transcript]
    events: list[Event]
    haplotypes: dict[int, dict[str, bytes]]  # keyed by haplotype number, 1 and 2
    # per haplotype and contig, in reference order: ("insert", position, bases added) and
    # ("delete", first base, last base)
    edits: dict[int, dict[str, tuple[tuple[str, int, int], ...]]] = field(default_factory=dict)
    paralogs: tuple[Paralog, ...] = ()

    def spliced(self, transcript: Transcript) -> bytes:
        return transcript.spliced_sequence(self.reference[transcript.contig])

    def haplotype_position(self, haplotype: int, contig: str, position: int) -> int | None:
        """Where a reference base lies on a haplotype. None when that haplotype lacks it."""
        shift = 0
        for kind, first, second in self.edits.get(haplotype, {}).get(contig, ()):
            if kind == "insert":
                if position > first:
                    shift += second
            elif first <= position <= second:
                return None
            elif position > second:
                shift -= second - first + 1
        return position + shift

    @cached_property
    def junction_sites(self) -> tuple[JunctionSite, ...]:
        """Every place in the sample where two exons are joined without their intron."""
        by_id = {transcript.transcript_id: transcript for transcript in self.transcripts}
        sites = []
        for event in self.events:
            transcript = by_id[event.transcript_id]
            for haplotype, (first, last) in sorted(event.haplotype_intervals.items()):
                for junction in event.retained_junctions:
                    if event.kind == "intron_deletion":
                        # first and last are the two bases on either side of the lost intron
                        model = transcript.junctions[junction.index - 1]
                        before = next(e for e in transcript.exons if e[1] == model.intron_start - 1)
                        after = next(e for e in transcript.exons if e[0] == model.intron_end + 1)
                        low = (first - (before[1] - before[0]), first)
                        high = (last, last + (after[1] - after[0]))
                        left, right = (low, high) if transcript.strand == "+" else (high, low)
                    elif event.orientation == "+":
                        left = (first, first + junction.left_flank - 1)
                        right = (left[1] + 1, left[1] + junction.right_flank)
                    else:
                        # the copy is reversed: its poly-A tail comes first, as poly-T
                        right = (
                            first + event.poly_a,
                            first + event.poly_a + junction.right_flank - 1,
                        )
                        left = (right[1] + 1, right[1] + junction.left_flank)
                    sites.append(
                        JunctionSite(
                            event.event_id,
                            event.transcript_id,
                            junction.index,
                            haplotype,
                            event.contig,
                            left,
                            right,
                        )
                    )
        return tuple(sites)


class _Gaps:
    """Intergenic space in which events are placed without touching genes or each other."""

    def __init__(self) -> None:
        self.gaps: list[dict] = []

    def add(self, contig: str, start: int, end: int, after_gene: int | None) -> None:
        if end - start + 1 > 2 * _MARGIN:
            self.gaps.append(
                {
                    "contig": contig,
                    "next": start + _MARGIN,
                    "end": end - _MARGIN,
                    "gene": after_gene,
                }
            )

    def take(
        self, length: int, rng: random.Random, after_gene: int | None = None
    ) -> tuple[str, int]:
        """Return (contig, first base) of ``length`` free bases, next to a gene if asked."""
        if after_gene is None:
            choices = [gap for gap in self.gaps if gap["end"] - gap["next"] + 1 >= length]
        else:
            choices = [
                gap
                for gap in self.gaps
                if gap["gene"] == after_gene and gap["end"] - gap["next"] + 1 >= length
            ]
        if not choices:
            raise SimulationError(
                "no intergenic space left for an event. Use longer contigs, wider gene "
                "spacing, or fewer genes."
            )
        gap = choices[0] if after_gene is not None else rng.choice(choices)
        start = gap["next"]
        gap["next"] = start + length + _MARGIN
        return gap["contig"], start


def _build_reference(
    scenario: Scenario, rng: random.Random
) -> tuple[dict[str, bytearray], list[Transcript], _Gaps]:
    contigs: dict[str, bytearray] = {}
    transcripts: list[Transcript] = []
    gaps = _Gaps()
    for contig_number in range(scenario.contigs):
        name = f"chr{contig_number + 1}"
        sequence = bytearray(rng.choices(b"ACGT", k=scenario.contig_length))
        contigs[name] = sequence
        remaining_contigs = scenario.contigs - contig_number
        quota = -(-(scenario.genes - len(transcripts)) // remaining_contigs)
        cursor = rng.randint(*scenario.gene_spacing)
        gaps.add(name, 1, cursor - 1, None)
        for _ in range(quota):
            exon_count = rng.randint(*scenario.exons)
            exon_lengths = [rng.randint(*scenario.exon_length) for _ in range(exon_count)]
            intron_lengths = [rng.randint(*scenario.intron_length) for _ in range(exon_count - 1)]
            span = sum(exon_lengths) + sum(intron_lengths)
            if cursor + span + scenario.gene_spacing[0] > scenario.contig_length:
                raise SimulationError(
                    f"{name} is too short for {quota} genes. Use longer contigs, more "
                    "contigs, or fewer genes."
                )
            strand = rng.choice("+-")
            exons = []
            position = cursor
            for index, exon_length in enumerate(exon_lengths):
                exons.append((position, position + exon_length - 1))
                position += exon_length
                if index < exon_count - 1:
                    intron_start, intron_end = position, position + intron_lengths[index] - 1
                    # standard splice sites, as read on the strand of the gene
                    first, last = (b"GT", b"AG") if strand == "+" else (b"CT", b"AC")
                    sequence[intron_start - 1 : intron_start + 1] = first
                    sequence[intron_end - 2 : intron_end] = last
                    position = intron_end + 1
            number = len(transcripts) + 1
            transcripts.append(
                Transcript(
                    transcript_id=f"tx{number:03d}",
                    gene_id=f"gene{number:03d}",
                    gene_name="",
                    contig=name,
                    strand=strand,
                    exons=tuple(exons),
                )
            )
            gene_end = exons[-1][1]
            gap = rng.randint(*scenario.gene_spacing)
            gap_end = min(gene_end + gap, scenario.contig_length)
            gaps.add(name, gene_end + 1, gap_end, number - 1)
            cursor = gap_end + 1
    return contigs, transcripts, gaps


def _retained(transcript: Transcript, start: int, end: int) -> tuple[RetainedJunction, ...]:
    return tuple(
        RetainedJunction(j.index, j.position, j.position - start + 1, end - j.position)
        for j in transcript.junctions
        if start <= j.position < end
    )


def _distance(transcript: Transcript, contig: str, start: int, end: int) -> int | None:
    if contig != transcript.contig:
        return None
    if end < transcript.start:
        return transcript.start - end
    if start > transcript.end:
        return start - transcript.end
    return 0


# The panel: one event of each kind, on its own parent gene unless stated otherwise.
# (label, kind, in_reference, haplotypes, orientation, part of the transcript, near parent)
_PANEL = (
    ("ref_full_forward", "retrocopy", True, (1, 2), "+", "full", False),
    ("ref_full_reverse", "retrocopy", True, (1, 2), "-", "full", False),
    ("nonref_hom_full", "retrocopy", False, (1, 2), "+", "full", False),
    ("nonref_het_full", "retrocopy", False, (1,), "-", "full", False),
    ("nonref_het_5prime_truncated", "retrocopy", False, (2,), "+", "5prime", False),
    ("nonref_het_3prime_truncated", "retrocopy", False, (1,), "-", "3prime", False),
    ("nonref_het_near_parent", "retrocopy", False, (2,), "+", "full", True),
    ("two_copies_ref", "retrocopy", True, (1, 2), "+", "full", False),
    ("two_copies_nonref", "retrocopy", False, (1,), "-", "full", False),  # same parent as above
    ("control_dna_duplication", "dna_duplication", False, (2,), "+", "gene", False),
    ("control_intron_deletion", "intron_deletion", False, (1,), "+", "intron", False),
)


def diverged_label(identity: float) -> str:
    """The label of the diverged copy asked for with this identity: ref_diverged_85."""
    return f"ref_diverged_{identity * 100:g}"


def _substitute(
    sequence: bytes, identity: float, rng: random.Random, edits: list[CopyEdit] | None = None
) -> tuple[bytes, int]:
    """Replace each base by another with probability 1 - identity. Returns the changes too.

    With ``edits``, each change is added to that list, with positions that count from
    the first base of ``sequence`` as 1.
    """
    changed = bytearray(sequence)
    count = 0
    for index, base in enumerate(sequence):
        if rng.random() >= identity:
            changed[index] = rng.choice([other for other in b"ACGT" if other != base])
            count += 1
            if edits is not None:
                new = chr(changed[index])
                edits.append(CopyEdit("substitution", index + 1, index + 1, 1, chr(base), new))
    return bytes(changed), count


def apply_copy_edits(spliced: bytes, event: Event) -> bytes:
    """The copy of an event as the transcript reads, without its poly-A tail: the copied
    part of the spliced transcript with the edits of the event."""
    copy = bytearray()
    at = event.transcript_start - 1  # bases of the transcript that are used up
    for edit in event.copy_edits:
        first = edit.transcript_position
        if edit.operation == "insertion":
            copy += spliced[at:first]
            at = first
            copy += edit.copy_bases.encode()
        else:
            copy += spliced[at : first - 1]
            at = first - 1 + edit.length
            if edit.operation == "substitution":
                copy += edit.copy_bases.encode()
    return bytes(copy + spliced[at : event.transcript_end])


_INDEL_LENGTHS = (1, 1, 1, 2, 2, 3)


def _diverge(
    sequence: bytes,
    identity: float,
    indel_share: float,
    rng: random.Random,
    edits: list[CopyEdit] | None = None,
) -> tuple[bytes, list[int], tuple[int, int, int]]:
    """Change a copy by substitutions, insertions, and deletions.

    With ``edits``, each change is added to that list as it is drawn, with positions
    that count from the first base of ``sequence`` as 1. Keeping them draws nothing.

    Returns the new sequence, a list that gives for each number of original bases the
    number of new bases they turned into, and (substitutions, inserted bases, deleted
    bases). An insertion follows the base it is drawn at. ``indel_share`` is the share
    of the changes that are insertions or deletions, each counted once whatever its
    length. The chance of a change at a draw is set so that the expected identity, with
    every inserted or deleted base counted as a difference, is the one asked for.

    With p the chance of a change, s the share of insertions and deletions, and L their
    mean length, one draw gives p * ((1 - s) + s * L) differing bases on average. It
    gives 1 + p * s * (L - 1/2) columns of the alignment of the copy with its source:
    one for the base, L more for an insertion, and L - 1 more for a deletion, which
    also takes up the next L - 1 bases of the source. The share of differing columns
    is 1 - identity, which gives p.
    """
    mean_length = sum(_INDEL_LENGTHS) / len(_INDEL_LENGTHS)
    differing = 1 - identity
    per_change = (1 - indel_share) + indel_share * mean_length
    rate = min(1.0, differing / (per_change - differing * indel_share * (mean_length - 0.5)))
    changed = bytearray()
    produced = [0] * (len(sequence) + 1)
    substitutions = inserted = deleted = 0
    index = 0
    while index < len(sequence):
        base = sequence[index]
        if rng.random() < rate:
            if rng.random() < indel_share:
                length = rng.choice(_INDEL_LENGTHS)
                if rng.random() < 0.5:
                    length = min(length, len(sequence) - index)
                    deleted += length
                    if edits is not None:
                        gone = sequence[index : index + length].decode()
                        edits.append(
                            CopyEdit("deletion", index + 1, len(changed), length, gone, ".")
                        )
                    for _ in range(length):
                        index += 1
                        produced[index] = len(changed)
                    continue
                changed.append(base)
                changed.extend(rng.choice(b"ACGT") for _ in range(length))
                inserted += length
                if edits is not None:
                    new = changed[-length:].decode()
                    first = len(changed) - length + 1
                    edits.append(CopyEdit("insertion", index + 1, first, length, ".", new))
            else:
                changed.append(rng.choice([other for other in b"ACGT" if other != base]))
                substitutions += 1
                if edits is not None:
                    new = chr(changed[-1])
                    edits.append(
                        CopyEdit("substitution", index + 1, len(changed), 1, chr(base), new)
                    )
        else:
            changed.append(base)
        index += 1
        produced[index] = len(changed)
    return bytes(changed), produced, (substitutions, inserted, deleted)


PARALOG_CONTIG = "chrP"
_PARALOG_SPACER = 3000
_PARALOG_MIN_EXON = 30


def _add_paralogs(
    scenario: Scenario,
    reference: dict[str, bytearray],
    transcripts: list[Transcript],
    parent_of: dict[str, int],
    without_event: list[int],
) -> tuple[Paralog, ...]:
    """Add the paralogs of the scenario to the reference, on a contig of their own.

    They draw from a random stream of their own and leave every other contig, and every
    event, as they are without them.
    """
    if not scenario.paralogs:
        return ()
    rng = random.Random(f"{scenario.seed}/paralogs")
    shift = scenario.paralog_intron_shift
    contig = bytearray(rng.choices(b"ACGT", k=_PARALOG_SPACER))
    used: set[int] = set()
    paralogs = []
    for number, (label, identity) in enumerate(scenario.paralogs, start=1):
        if not isinstance(identity, (int, float)) or not 0.5 <= identity <= 1:
            raise SimulationError("the identity of a paralog must be from 0.5 to 1")
        if label == "none":
            index = next(
                (i for i in without_event if i not in used and len(transcripts[i].exons) >= 2),
                None,
            )
            if index is None:
                raise SimulationError("no gene without an event is left for a paralog")
        elif label in parent_of:
            index = parent_of[label]
        else:
            raise SimulationError(
                f"a paralog was asked for the event {label!r}, which the panel does not "
                f"have. Use one of {', '.join(sorted(parent_of))}, or 'none'."
            )
        if index in used:
            raise SimulationError(f"the gene of {label!r} would get two paralogs")
        used.add(index)
        gene = transcripts[index]
        source = bytes(reference[gene.contig])
        exons = [source[start - 1 : end] for start, end in gene.exons]  # in genome order
        changed, substitutions = _substitute(b"".join(exons), identity, rng)
        # where the exons end in the row of exon bases, moved in the direction of the
        # transcript
        cuts, total = [], 0
        for exon in exons[:-1]:
            total += len(exon)
            cuts.append(total + (shift if gene.strand == "+" else -shift))
        edges = [0, *cuts, len(changed)]
        if any(
            after - before < _PARALOG_MIN_EXON
            for before, after in zip(edges, edges[1:], strict=False)
        ):
            raise SimulationError(
                f"paralog_intron_shift of {shift} leaves an exon of the paralog of "
                f"{gene.gene_id} with fewer than {_PARALOG_MIN_EXON} bases"
            )
        first, last = (b"GT", b"AG") if gene.strand == "+" else (b"CT", b"AC")
        placed = []
        for piece, (before, after) in enumerate(zip(edges, edges[1:], strict=False)):
            start = len(contig) + 1
            contig += changed[before:after]
            placed.append((start, len(contig)))
            if piece < len(exons) - 1:
                length = gene.exons[piece + 1][0] - gene.exons[piece][1] - 1
                intron = bytearray(rng.choices(b"ACGT", k=length))
                intron[:2], intron[-2:] = first, last
                contig += intron
        contig += bytes(rng.choices(b"ACGT", k=_PARALOG_SPACER))
        transcript = Transcript(
            transcript_id=f"txp{number:02d}",
            gene_id=f"genep{number:02d}",
            gene_name="",
            contig=PARALOG_CONTIG,
            strand=gene.strand,
            exons=tuple(placed),
        )
        transcripts.append(transcript)
        paralogs.append(
            Paralog(
                gene_id=transcript.gene_id,
                transcript_id=transcript.transcript_id,
                of_gene_id=gene.gene_id,
                of_transcript_id=gene.transcript_id,
                of_event=label,
                identity_requested=float(identity),
                identity=1 - substitutions / len(changed),
                intron_shift=shift,
            )
        )
    reference[PARALOG_CONTIG] = contig
    return tuple(paralogs)


def build_simulation(scenario: Scenario) -> Simulation:
    """Build the reference, the events of the panel, and the two sample haplotypes."""
    if not 0 <= scenario.diverged_indels <= 1:
        raise SimulationError("diverged_indels must be from 0 to 1")
    for identity in scenario.diverged_copies:
        if not 0.5 <= identity <= 1:  # also false for a value that is not a number
            raise SimulationError("each value of diverged_copies must be from 0.5 to 1")
    labels = [diverged_label(identity) for identity in scenario.diverged_copies]
    if len(set(labels)) != len(labels):
        # two values can differ and still be written alike, 0.8500001 and 0.8500002
        twice = sorted({label for label in labels if labels.count(label) > 1})
        raise SimulationError(
            "the values of diverged_copies must differ in their first six digits. "
            f"More than one copy would be named {', '.join(twice)}."
        )
    for name in ("long_error_rate", "short_error_rate"):
        if not 0 <= getattr(scenario, name) < 1:  # also false for a value that is not a number
            raise SimulationError(f"{name} must be at least 0 and less than 1")
    for name in ("long_depth", "short_depth", "cdna_fraction"):
        value = getattr(scenario, name)
        if not math.isfinite(value) or value < 0:
            raise SimulationError(f"{name} must be a finite number that is not negative")
    reference, transcripts, gaps = _build_reference(scenario, random.Random(f"{scenario.seed}/ref"))
    rng = random.Random(f"{scenario.seed}/events")
    available = list(range(len(transcripts)))
    rng.shuffle(available)
    tsd = scenario.target_site_duplication
    events: list[Event] = []
    edits: dict[int, dict[str, list]] = {1: {}, 2: {}}
    parent_of: dict[str, int] = {}

    def choose_parent(label: str, part: str) -> int:
        if label == "two_copies_nonref":
            return parent_of["two_copies_ref"]
        # a truncated copy must keep one junction and lose another, so it needs three exons
        needed = 3 if part in ("5prime", "3prime") else 2
        for index in available:
            if len(transcripts[index].exons) >= needed:
                available.remove(index)
                return index
        raise SimulationError(
            f"no unused gene with at least {needed} exons is left for the event "
            f"{label!r}. Use more genes."
        )

    # Events next to their parent are placed first, while that gap is still free. The
    # diverged copies come last and draw from their own random stream, so that asking
    # for them leaves the events of the panel as they are.
    panel = [(*entry, None) for entry in sorted(_PANEL, key=lambda item: not item[6])]
    panel += [
        (diverged_label(value), "retrocopy", True, (1, 2), "+-"[number % 2], "full", False, value)
        for number, value in enumerate(scenario.diverged_copies)
    ]
    panel_rng = rng
    diverged_rng = random.Random(f"{scenario.seed}/diverged")
    for label, kind, in_reference, haplotypes, orientation, part, near, diverged in panel:
        rng = panel_rng if diverged is None else diverged_rng
        identity = 1.0
        changes = (0, 0, 0)  # substitutions, inserted bases, deleted bases
        produced = None  # copy bases per number of copied transcript bases, with indels
        copy_edits: list[CopyEdit] = []  # of a diverged copy, from its first base
        gene_index = choose_parent(label, part)
        parent_of[label] = gene_index
        transcript = transcripts[gene_index]
        contig_sequence = reference[transcript.contig]
        spliced = transcript.spliced_sequence(bytes(contig_sequence))
        start, end, poly_a = 1, transcript.length, 0
        if kind == "retrocopy":
            junctions = transcript.junctions
            if part == "5prime":
                lost = rng.randint(1, len(junctions) - 1)
                start = junctions[lost - 1].position + rng.randint(20, 40)
            elif part == "3prime":
                lost = rng.randint(2, len(junctions))
                end = junctions[lost - 1].position - rng.randint(20, 40)
            if end == transcript.length:
                poly_a = scenario.poly_a
            copied = spliced[start - 1 : end]
            if diverged is not None and scenario.diverged_indels:
                original = len(copied)
                copied, produced, changes = _diverge(
                    copied, diverged, scenario.diverged_indels, rng, copy_edits
                )
                equal = original - changes[0] - changes[2]
                identity = equal / (equal + sum(changes))
            elif diverged is not None:
                copied, substitutions = _substitute(copied, diverged, rng, copy_edits)
                changes = (substitutions, 0, 0)
                identity = 1 - substitutions / len(copied)
            insert = copied + b"A" * poly_a
            if orientation == "-":
                insert = reverse_complement(insert)
        elif kind == "dna_duplication":
            insert = bytes(contig_sequence[transcript.start - 1 : transcript.end])
        else:
            insert = b""
        event_id = f"event{len(events) + 1:02d}"
        common = {
            "event_id": event_id,
            "kind": kind,
            "label": label,
            "gene_id": transcript.gene_id,
            "transcript_id": transcript.transcript_id,
            "in_reference": in_reference,
            "haplotypes": haplotypes,
            "orientation": orientation,
            "poly_a": poly_a,
        }
        if kind == "intron_deletion":
            junction = rng.choice(transcript.junctions)
            events.append(
                Event(
                    **common,
                    contig=transcript.contig,
                    position=junction.intron_start - 1,
                    reference_end=junction.intron_end,
                    transcript_start=1,
                    transcript_end=transcript.length,
                    length=junction.intron_length,
                    target_site_duplication=0,
                    distance_to_parent=0,
                    retained_junctions=tuple(
                        retained
                        for retained in _retained(transcript, 1, transcript.length)
                        if retained.index == junction.index
                    ),
                )
            )
            for haplotype in haplotypes:
                edits[haplotype].setdefault(transcript.contig, []).append(
                    ("delete", junction.intron_start, junction.intron_end, event_id)
                )
            continue
        retained = _retained(transcript, start, end) if kind == "retrocopy" else ()
        if produced is not None:
            # with insertions and deletions, the copy holds another number of bases on
            # each side of a junction than the transcript does
            retained = tuple(
                replace(
                    junction,
                    left_flank=produced[junction.left_flank],
                    right_flank=produced[-1] - produced[junction.left_flank],
                )
                for junction in retained
            )
        after_gene = gene_index if near else None
        if in_reference:
            # Overwrite intergenic sequence, so that no annotated coordinate moves.
            contig, first = gaps.take(tsd + len(insert) + tsd, rng, after_gene)
            sequence = reference[contig]
            copy_start = first + tsd
            sequence[copy_start - 1 : copy_start - 1 + len(insert)] = insert
            copy_end = copy_start + len(insert) - 1
            sequence[copy_end : copy_end + tsd] = sequence[first - 1 : first - 1 + tsd]
            position, reference_end = copy_start, copy_end
        else:
            length = tsd + 1
            if near:
                # leave room so that the insertion lands at the requested distance
                contig, first = gaps.take(scenario.near_parent_distance, rng, after_gene)
                position = first + scenario.near_parent_distance - _MARGIN - 1
            else:
                contig, first = gaps.take(length, rng, None)
                position = first + tsd - 1
            reference_end = position
            for haplotype in haplotypes:
                edits[haplotype].setdefault(contig, []).append(
                    ("insert", position, insert, event_id)
                )
        events.append(
            Event(
                **common,
                contig=contig,
                position=position,
                reference_end=reference_end,
                transcript_start=start,
                transcript_end=end,
                length=len(insert),
                target_site_duplication=tsd,
                distance_to_parent=_distance(transcript, contig, position, reference_end),
                retained_junctions=retained,
                identity=identity,
                substitutions=changes[0],
                inserted_bases=changes[1],
                deleted_bases=changes[2],
                # on the transcript, of which the copy begins at ``start``
                copy_edits=tuple(
                    replace(edit, transcript_position=edit.transcript_position + start - 1)
                    for edit in copy_edits
                ),
            )
        )

    # after the events, so that asking for paralogs leaves the events as they are
    paralogs = _add_paralogs(scenario, reference, transcripts, parent_of, list(available))
    frozen = {name: bytes(sequence) for name, sequence in reference.items()}
    haplotypes: dict[int, dict[str, bytes]] = {1: {}, 2: {}}
    simple_edits: dict[int, dict[str, tuple]] = {1: {}, 2: {}}
    intervals: dict[str, dict[int, tuple[int, int]]] = {event.event_id: {} for event in events}
    by_id = {event.event_id: event for event in events}
    for haplotype in (1, 2):
        for name, sequence in frozen.items():
            pieces: list[bytes] = []
            cursor = 0  # reference bases already copied
            length = 0  # haplotype bases written so far
            shifts: list[tuple[int, int]] = []  # (reference position, shift after it)
            shift = 0
            ordered = sorted(edits[haplotype].get(name, []), key=lambda item: item[1])
            simple_edits[haplotype][name] = tuple(
                ("insert", edit[1], len(edit[2]) + tsd) if edit[0] == "insert" else edit[:3]
                for edit in ordered
            )
            for edit in ordered:
                if edit[0] == "insert":
                    _, position, insert, event_id = edit
                    pieces.append(sequence[cursor:position])
                    length += position - cursor
                    intervals[event_id][haplotype] = (length + 1, length + len(insert))
                    pieces.append(insert)
                    pieces.append(sequence[position - tsd : position])
                    length += len(insert) + tsd
                    shift += len(insert) + tsd
                    cursor = position
                else:
                    _, start, end, event_id = edit
                    pieces.append(sequence[cursor : start - 1])
                    length += start - 1 - cursor
                    # the two haplotype bases on either side of the deleted interval
                    intervals[event_id][haplotype] = (length, length + 1)
                    shift -= end - start + 1
                    cursor = end
                shifts.append((cursor, shift))
            pieces.append(sequence[cursor:])
            haplotypes[haplotype][name] = b"".join(pieces)
            for event in events:
                if event.in_reference and event.contig == name:
                    offset = 0
                    for reference_position, value in shifts:
                        if reference_position < event.position:
                            offset = value
                    intervals[event.event_id][haplotype] = (
                        event.position + offset,
                        event.reference_end + offset,
                    )
    events = [
        Event(**{**asdict_shallow(by_id[event_id]), "haplotype_intervals": spans})
        for event_id, spans in intervals.items()
    ]
    return Simulation(scenario, frozen, transcripts, events, haplotypes, simple_edits, paralogs)


def asdict_shallow(event: Event) -> dict:
    return {name: getattr(event, name) for name in event.__dataclass_fields__}


def _with_errors(sequence: bytes, rate: float, rng: random.Random) -> bytes:
    """Change each base with probability ``rate``.

    A changed base is substituted, followed by an inserted base, or deleted, with equal
    chance.
    """
    if rate <= 0:
        return sequence
    positions = []
    position = -1
    log_keep = math.log1p(-rate)
    while True:
        # distance to the next changed base, drawn from the geometric distribution
        position += 1 + int(math.log(1.0 - rng.random()) / log_keep)
        if position >= len(sequence):
            break
        positions.append(position)
    if not positions:
        return sequence
    edited = bytearray(sequence)
    for position in reversed(positions):
        kind = rng.randrange(3)
        if kind == 0:
            edited[position] = rng.choice(b"ACGT".replace(bytes([edited[position]]), b""))
        elif kind == 1:
            edited[position + 1 : position + 1] = bytes([rng.choice(b"ACGT")])
        else:
            del edited[position]
    return bytes(edited)


def _events_touched(
    simulation: Simulation, haplotype: int, contig: str, start: int, end: int
) -> tuple[str, ...]:
    """Events of which the interval contains at least one base.

    For an intron deletion there is no inserted base to contain, so the interval must
    hold the base on each side of the lost intron. Touching an event says nothing about
    which of its junctions the read covers. ``_junctions_spanned`` answers that.
    """
    touched = []
    for event in simulation.events:
        if event.contig != contig or haplotype not in event.haplotype_intervals:
            continue
        first, last = event.haplotype_intervals[haplotype]
        if event.kind == "intron_deletion":
            if start <= first and end >= last:
                touched.append(event.event_id)
        elif first <= end and last >= start:
            touched.append(event.event_id)
    return tuple(touched)


def _junctions_spanned(
    simulation: Simulation, haplotype: int, contig: str, start: int, end: int
) -> tuple[SpannedJunction, ...]:
    spanned = []
    for site in simulation.junction_sites:
        if site.haplotype != haplotype or site.contig != contig:
            continue
        left = min(end, site.left[1]) - max(start, site.left[0]) + 1
        right = min(end, site.right[1]) - max(start, site.right[0]) + 1
        if left > 0 and right > 0:
            spanned.append(
                SpannedJunction(site.event_id, site.transcript_id, site.index, left, right)
            )
    return tuple(spanned)


def _cdna_junctions_spanned(transcript: Transcript, start: int, end: int) -> tuple:
    return tuple(
        SpannedJunction(
            "cdna",
            transcript.transcript_id,
            junction.index,
            junction.position - start + 1,
            end - junction.position,
        )
        for junction in transcript.junctions
        if start <= junction.position < end
    )


_SHORTEST_LONG_READ = 500


def _intervals(
    rng: random.Random, contig: int, depth: float, mean: int, deviation: int, shortest: int
) -> Iterator[tuple[int, int]]:
    """Sample molecules that cover a contig evenly, almost up to its ends.

    A molecule may start before the contig or run past its end, and is then cut at the
    contig end, like a molecule from a broken chromosome end. Without this, the last
    few kilobases of every contig would be covered less than the rest. What is left of
    a cut molecule is dropped when it is shorter than ``shortest``, so the first and
    last ``shortest`` bases are still covered a little less.
    """
    for _ in range(round(depth * (contig + mean - 1) / mean)):
        length = max(shortest, round(rng.gauss(mean, deviation)))
        start = rng.randint(2 - length, contig)
        first, last = max(1, start), min(contig, start + length - 1)
        if last - first + 1 >= shortest:
            yield first, last


def simulate_long_reads(simulation: Simulation) -> Iterator[Read]:
    """Sample single reads from both haplotypes, then any cDNA contamination."""
    scenario = simulation.scenario
    rng = random.Random(f"{scenario.seed}/long")
    mean, deviation = scenario.long_read_length
    number = 0
    for haplotype in (1, 2):
        for contig, sequence in simulation.haplotypes[haplotype].items():
            for start, end in _intervals(
                rng, len(sequence), scenario.long_depth / 2, mean, deviation, _SHORTEST_LONG_READ
            ):
                strand = rng.choice("+-")
                fragment = sequence[start - 1 : end]
                if strand == "-":
                    fragment = reverse_complement(fragment)
                number += 1
                yield Read(
                    name=f"long{number:07d}",
                    sequence=_with_errors(fragment, scenario.long_error_rate, rng),
                    source="genome",
                    haplotype=haplotype,
                    contig=contig,
                    start=start,
                    end=end,
                    strand=strand,
                    events=_events_touched(simulation, haplotype, contig, start, end),
                    junctions=_junctions_spanned(simulation, haplotype, contig, start, end),
                )
    for transcript in _cdna_templates(simulation, rng, number):
        number += 1
        spliced = simulation.spliced(transcript)
        strand = rng.choice("+-")
        fragment = spliced if strand == "+" else reverse_complement(spliced)
        yield Read(
            name=f"long{number:07d}",
            sequence=_with_errors(fragment, scenario.long_error_rate, rng),
            source="cdna",
            haplotype=None,
            contig=transcript.transcript_id,
            start=1,
            end=len(spliced),
            strand=strand,
            events=(),
            junctions=_cdna_junctions_spanned(transcript, 1, len(spliced)),
        )


def _cdna_templates(
    simulation: Simulation, rng: random.Random, genomic_reads: int
) -> list[Transcript]:
    count = round(simulation.scenario.cdna_fraction * genomic_reads)
    return [rng.choice(simulation.transcripts) for _ in range(count)]


def simulate_short_reads(simulation: Simulation) -> Iterator[tuple[Read, Read]]:
    """Sample read pairs from both haplotypes, then any cDNA contamination.

    Each mate carries its own interval, strand, events, and junctions. The middle of a
    fragment that is longer than the two reads together is sequenced by neither mate.
    """
    scenario = simulation.scenario
    rng = random.Random(f"{scenario.seed}/short")
    read_length = scenario.short_read_length
    mean, deviation = scenario.short_fragment_length
    number = 0

    def pair(template: bytes, start: int, end: int, rng: random.Random):
        """The two mates of a fragment: sequence, interval, and strand of each."""
        strand = rng.choice("+-")
        low = (start, min(end, start + read_length - 1), "+")
        high = (max(start, end - read_length + 1), end, "-")
        if strand == "-":
            template = reverse_complement(template)
        first = _with_errors(template[:read_length], scenario.short_error_rate, rng)
        second = _with_errors(
            reverse_complement(template[-read_length:]), scenario.short_error_rate, rng
        )
        # the first mate reads the fragment from its low end when the fragment is forward
        return (
            ((first, *low), (second, *high)) if strand == "+" else ((first, *high), (second, *low))
        )

    for haplotype in (1, 2):
        for contig, sequence in simulation.haplotypes[haplotype].items():
            # two reads of read_length per fragment give the requested depth
            pairs_per_base = scenario.short_depth / 2 / (2 * read_length)
            for start, end in _intervals(
                rng, len(sequence), pairs_per_base * mean, mean, deviation, read_length
            ):
                mates = pair(sequence[start - 1 : end], start, end, rng)
                number += 1
                yield tuple(
                    Read(
                        name=f"short{number:08d}",
                        sequence=bases,
                        source="genome",
                        haplotype=haplotype,
                        contig=contig,
                        start=first,
                        end=last,
                        strand=strand,
                        events=_events_touched(simulation, haplotype, contig, first, last),
                        junctions=_junctions_spanned(simulation, haplotype, contig, first, last),
                        mate=mate,
                        fragment=(start, end),
                    )
                    for mate, (bases, first, last, strand) in enumerate(mates, 1)
                )
    for transcript in _cdna_templates(simulation, rng, number):
        spliced = simulation.spliced(transcript)
        length = min(len(spliced), max(read_length, round(rng.gauss(mean, deviation))))
        start = rng.randint(1, len(spliced) - length + 1)
        end = start + length - 1
        mates = pair(spliced[start - 1 : end], start, end, rng)
        number += 1
        yield tuple(
            Read(
                name=f"short{number:08d}",
                sequence=bases,
                source="cdna",
                haplotype=None,
                contig=transcript.transcript_id,
                start=first,
                end=last,
                strand=strand,
                events=(),
                junctions=_cdna_junctions_spanned(transcript, first, last),
                mate=mate,
                fragment=(start, end),
            )
            for mate, (bases, first, last, strand) in enumerate(mates, 1)
        )


def _gtf_lines(transcripts: list[Transcript]) -> Iterator[str]:
    for transcript in transcripts:
        attributes = f'gene_id "{transcript.gene_id}"; transcript_id "{transcript.transcript_id}";'
        for start, end in transcript.exons:
            yield (
                f"{transcript.contig}\tretrodetector-simulate\texon\t{start}\t{end}\t.\t"
                f"{transcript.strand}\t.\t{attributes}\n"
            )


def _write_fasta(path: Path, sequences: dict[str, bytes]) -> None:
    with open(path, "w") as handle:
        for name, sequence in sequences.items():
            handle.write(f">{name}\n")
            text = sequence.decode()
            for offset in range(0, len(text), 80):
                handle.write(text[offset : offset + 80] + "\n")


def _gzip_text(path: Path):
    # mtime=0 keeps the compressed bytes identical from run to run
    return gzip.GzipFile(path, "wb", mtime=0)


READ_TRUTH_COLUMNS = (
    "read_name",
    "mate",
    "source",
    "haplotype",
    "contig",
    "start",
    "end",
    "strand",
    "fragment_start",
    "fragment_end",
    "events",
    "junctions",
)
_READ_TRUTH_HEADER = "\t".join(READ_TRUTH_COLUMNS) + "\n"


def _read_truth(read: Read) -> bytes:
    """One row of a read truth table. A value that does not apply is written as a dot."""
    fragment_start, fragment_end = read.fragment or (read.start, read.end)
    junctions = ",".join(
        f"{j.origin}:{j.transcript_id}:{j.index}:{j.left}:{j.right}" for j in read.junctions
    )
    values = (
        read.name,
        read.mate or ".",
        read.source,
        read.haplotype or ".",
        read.contig,
        read.start,
        read.end,
        read.strand,
        fragment_start,
        fragment_end,
        ",".join(read.events) or ".",
        junctions or ".",
    )
    return ("\t".join(str(value) for value in values) + "\n").encode()


def _fastq(read: Read) -> bytes:
    return b"@%b\n%b\n+\n%b\n" % (read.name.encode(), read.sequence, b"I" * len(read.sequence))


_EDIT_COLUMNS = tuple(CopyEdit.__dataclass_fields__)


def event_rows(simulation: Simulation) -> list[dict]:
    """The truth manifest as plain dictionaries, one per event."""
    rows = []
    for event in simulation.events:
        row = asdict(event)
        row["haplotypes"] = list(event.haplotypes)
        row["haplotype_intervals"] = {
            str(haplotype): list(span)
            for haplotype, span in sorted(event.haplotype_intervals.items())
        }
        rows.append(row)
    return rows


def write_simulation(scenario: Scenario, outdir: Path) -> Simulation:
    """Write a simulation into a new directory, which appears only when it is complete.

    The files are written into a staging directory that is renamed into place in one
    step, as described in ``retrodetector.outputs``. ``outdir`` must not exist yet, or
    must be empty.
    """
    with staged_directory(Path(outdir)) as staging:
        simulation = build_simulation(scenario)
        _write_fasta(staging / "reference.fa", simulation.reference)
        (staging / "annotation.gtf").write_text("".join(_gtf_lines(simulation.transcripts)))
        for haplotype in (1, 2):
            _write_fasta(
                staging / f"sample.haplotype{haplotype}.fa", simulation.haplotypes[haplotype]
            )
        with (
            _gzip_text(staging / "reads.long.fastq.gz") as reads,
            _gzip_text(staging / "truth.reads.long.tsv.gz") as truth,
        ):
            truth.write(_READ_TRUTH_HEADER.encode())
            long_reads = 0
            for read in simulate_long_reads(simulation):
                reads.write(_fastq(read))
                truth.write(_read_truth(read))
                long_reads += 1
        with (
            _gzip_text(staging / "reads.short_R1.fastq.gz") as first_reads,
            _gzip_text(staging / "reads.short_R2.fastq.gz") as second_reads,
            _gzip_text(staging / "truth.reads.short.tsv.gz") as truth,
        ):
            truth.write(_READ_TRUTH_HEADER.encode())
            short_pairs = 0
            for first, second in simulate_short_reads(simulation):
                first_reads.write(_fastq(first))
                second_reads.write(_fastq(second))
                truth.write(_read_truth(first))
                truth.write(_read_truth(second))
                short_pairs += 1
        manifest = {
            "retrodetector_version": __version__,
            "scenario": asdict(scenario),
            "genes": len(simulation.transcripts),
            "long_reads": long_reads,
            "short_read_pairs": short_pairs,
            "events": event_rows(simulation),
        }
        if simulation.paralogs:
            manifest["paralogs"] = [asdict(paralog) for paralog in simulation.paralogs]
        (staging / "truth.json").write_text(json.dumps(manifest, indent=2) + "\n")
        columns = (
            "event_id",
            "label",
            "kind",
            "gene_id",
            "transcript_id",
            "in_reference",
            "haplotypes",
            "haplotype1_interval",
            "haplotype2_interval",
            "contig",
            "position",
            "reference_end",
            "orientation",
            "transcript_start",
            "transcript_end",
            "length",
            "poly_a",
            "target_site_duplication",
            "distance_to_parent",
            "retained_junctions",
            "identity",
            "substitutions",
            "inserted_bases",
            "deleted_bases",
        )
        with open(staging / "truth.copy_edits.tsv", "w") as handle:
            handle.write("\t".join(("event_id", "label", "transcript_id", *_EDIT_COLUMNS)) + "\n")
            for event in simulation.events:
                for edit in event.copy_edits:
                    values = (event.event_id, event.label, event.transcript_id)
                    values += tuple(str(getattr(edit, name)) for name in _EDIT_COLUMNS)
                    handle.write("\t".join(values) + "\n")
        with open(staging / "truth.events.tsv", "w") as handle:
            handle.write("\t".join(columns) + "\n")
            for event in simulation.events:
                values = {
                    **asdict_shallow(event),
                    "in_reference": "yes" if event.in_reference else "no",
                    "haplotypes": ",".join(str(h) for h in event.haplotypes),
                    **{
                        f"haplotype{h}_interval": "-".join(
                            str(v) for v in event.haplotype_intervals.get(h, ())
                        )
                        or "."
                        for h in (1, 2)
                    },
                    "distance_to_parent": (
                        "." if event.distance_to_parent is None else event.distance_to_parent
                    ),
                    "retained_junctions": ",".join(str(j.index) for j in event.retained_junctions)
                    or ".",
                    "identity": f"{event.identity:.4f}",
                    "substitutions": str(event.substitutions),
                    "inserted_bases": str(event.inserted_bases),
                    "deleted_bases": str(event.deleted_bases),
                }
                handle.write("\t".join(str(values[column]) for column in columns) + "\n")
    return simulation
