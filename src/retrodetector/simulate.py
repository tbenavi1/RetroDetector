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
between reference bases ``position`` and ``position + 1``.

Not simulated yet: repeat-flanked insertions, paralogs, chimeric copies, and genes with
several isoforms.
"""

from __future__ import annotations

import gzip
import json
import math
import os
import random
import shutil
import uuid
from collections.abc import Iterator
from dataclasses import asdict, dataclass, field
from pathlib import Path

from . import __version__
from .annotation import Transcript

_COMPLEMENT = bytes.maketrans(b"ACGT", b"TGCA")
_MARGIN = 300  # bases kept free around every event inside an intergenic gap


class SimulationError(Exception):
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


@dataclass(frozen=True)
class RetainedJunction:
    """A parent junction that lies inside the copied part of the transcript."""

    index: int
    position: int  # transcript coordinate of the last base before the junction
    left_flank: int  # copied transcript bases up to and including ``position``
    right_flank: int  # copied transcript bases after ``position``


@dataclass(frozen=True)
class Event:
    """One simulated event and where to find it."""

    event_id: str
    kind: str  # retrocopy, dna_duplication, or intron_deletion
    label: str  # the role of this event in the panel, for example "nonref_het_5prime"
    gene_id: str
    transcript_id: str
    in_reference: bool  # True: the reference genome contains it too
    haplotypes: tuple[int, ...]  # sample haplotypes that carry it (0 and 1)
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


@dataclass(frozen=True)
class Read:
    """A simulated read and its origin."""

    name: str
    sequence: bytes
    source: str  # "genome" or "cdna"
    haplotype: int  # -1 for cDNA reads
    contig: str  # a transcript ID for cDNA reads
    start: int  # on the haplotype, or on the transcript for cDNA reads
    end: int
    strand: str
    events: tuple[str, ...]  # events whose sequence the read overlaps


@dataclass
class Simulation:
    scenario: Scenario
    reference: dict[str, bytes]
    transcripts: list[Transcript]
    events: list[Event]
    haplotypes: tuple[dict[str, bytes], dict[str, bytes]]

    def spliced(self, transcript: Transcript) -> bytes:
        return transcript.spliced_sequence(self.reference[transcript.contig])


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
    ("ref_full_forward", "retrocopy", True, (0, 1), "+", "full", False),
    ("ref_full_reverse", "retrocopy", True, (0, 1), "-", "full", False),
    ("nonref_hom_full", "retrocopy", False, (0, 1), "+", "full", False),
    ("nonref_het_full", "retrocopy", False, (0,), "-", "full", False),
    ("nonref_het_5prime_truncated", "retrocopy", False, (1,), "+", "5prime", False),
    ("nonref_het_3prime_truncated", "retrocopy", False, (0,), "-", "3prime", False),
    ("nonref_het_near_parent", "retrocopy", False, (1,), "+", "full", True),
    ("two_copies_ref", "retrocopy", True, (0, 1), "+", "full", False),
    ("two_copies_nonref", "retrocopy", False, (0,), "-", "full", False),  # same parent as above
    ("control_dna_duplication", "dna_duplication", False, (1,), "+", "gene", False),
    ("control_intron_deletion", "intron_deletion", False, (0,), "+", "intron", False),
)


def build_simulation(scenario: Scenario) -> Simulation:
    """Build the reference, the events of the panel, and the two sample haplotypes."""
    for name in ("long_error_rate", "short_error_rate"):
        if not 0 <= getattr(scenario, name) < 1:
            raise SimulationError(f"{name} must be at least 0 and less than 1")
    for name in ("long_depth", "short_depth", "cdna_fraction"):
        if getattr(scenario, name) < 0:
            raise SimulationError(f"{name} must not be negative")
    reference, transcripts, gaps = _build_reference(scenario, random.Random(f"{scenario.seed}/ref"))
    rng = random.Random(f"{scenario.seed}/events")
    available = list(range(len(transcripts)))
    rng.shuffle(available)
    tsd = scenario.target_site_duplication
    events: list[Event] = []
    edits: tuple[dict[str, list], dict[str, list]] = ({}, {})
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

    # Events next to their parent are placed first, while that gap is still free.
    for label, kind, in_reference, haplotypes, orientation, part, near in sorted(
        _PANEL, key=lambda item: not item[6]
    ):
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
            insert = spliced[start - 1 : end] + b"A" * poly_a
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
            )
        )

    frozen = {name: bytes(sequence) for name, sequence in reference.items()}
    haplotypes = ({}, {})
    intervals: dict[str, dict[int, tuple[int, int]]] = {event.event_id: {} for event in events}
    by_id = {event.event_id: event for event in events}
    for haplotype in (0, 1):
        for name, sequence in frozen.items():
            pieces: list[bytes] = []
            cursor = 0  # reference bases already copied
            length = 0  # haplotype bases written so far
            shifts: list[tuple[int, int]] = []  # (reference position, shift after it)
            shift = 0
            for edit in sorted(edits[haplotype].get(name, []), key=lambda item: item[1]):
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
    return Simulation(scenario, frozen, transcripts, events, haplotypes)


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


def _events_overlapping(
    simulation: Simulation, haplotype: int, contig: str, start: int, end: int
) -> tuple[str, ...]:
    return tuple(
        event.event_id
        for event in simulation.events
        if event.contig == contig
        and haplotype in event.haplotype_intervals
        and event.haplotype_intervals[haplotype][0] <= end
        and event.haplotype_intervals[haplotype][1] >= start
    )


def simulate_long_reads(simulation: Simulation) -> Iterator[Read]:
    """Sample single reads from both haplotypes, then any cDNA contamination."""
    scenario = simulation.scenario
    rng = random.Random(f"{scenario.seed}/long")
    mean, deviation = scenario.long_read_length
    number = 0
    for haplotype in (0, 1):
        for contig, sequence in simulation.haplotypes[haplotype].items():
            count = round(scenario.long_depth / 2 * len(sequence) / mean)
            for _ in range(count):
                length = min(len(sequence), max(500, round(rng.gauss(mean, deviation))))
                start = rng.randint(1, len(sequence) - length + 1)
                end = start + length - 1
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
                    events=_events_overlapping(simulation, haplotype, contig, start, end),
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
            haplotype=-1,
            contig=transcript.transcript_id,
            start=1,
            end=len(spliced),
            strand=strand,
            events=(),
        )


def _cdna_templates(
    simulation: Simulation, rng: random.Random, genomic_reads: int
) -> list[Transcript]:
    count = round(simulation.scenario.cdna_fraction * genomic_reads)
    return [rng.choice(simulation.transcripts) for _ in range(count)]


def simulate_short_reads(simulation: Simulation) -> Iterator[tuple[Read, Read]]:
    """Sample read pairs from both haplotypes, then any cDNA contamination."""
    scenario = simulation.scenario
    rng = random.Random(f"{scenario.seed}/short")
    read_length = scenario.short_read_length
    mean, deviation = scenario.short_fragment_length
    number = 0

    def pair(template: bytes, rng: random.Random) -> tuple[bytes, bytes, str]:
        strand = rng.choice("+-")
        if strand == "-":
            template = reverse_complement(template)
        first = _with_errors(template[:read_length], scenario.short_error_rate, rng)
        second = _with_errors(
            reverse_complement(template[-read_length:]), scenario.short_error_rate, rng
        )
        return first, second, strand

    for haplotype in (0, 1):
        for contig, sequence in simulation.haplotypes[haplotype].items():
            count = round(scenario.short_depth / 2 * len(sequence) / (2 * read_length))
            for _ in range(count):
                length = min(len(sequence), max(read_length, round(rng.gauss(mean, deviation))))
                start = rng.randint(1, len(sequence) - length + 1)
                end = start + length - 1
                first, second, strand = pair(sequence[start - 1 : end], rng)
                number += 1
                events = _events_overlapping(simulation, haplotype, contig, start, end)
                common = (f"short{number:08d}", "genome", haplotype, contig, start, end, strand)
                yield (
                    Read(common[0], first, *common[1:], events),
                    Read(common[0], second, *common[1:], events),
                )
    for transcript in _cdna_templates(simulation, rng, number):
        spliced = simulation.spliced(transcript)
        length = min(len(spliced), max(read_length, round(rng.gauss(mean, deviation))))
        start = rng.randint(1, len(spliced) - length + 1)
        end = start + length - 1
        first, second, strand = pair(spliced[start - 1 : end], rng)
        number += 1
        common = (f"short{number:08d}", "cdna", -1, transcript.transcript_id, start, end, strand)
        yield Read(common[0], first, *common[1:], ()), Read(common[0], second, *common[1:], ())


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


_READ_TRUTH_HEADER = "read_name\tsource\thaplotype\tcontig\tstart\tend\tstrand\tevents\n"


def _read_truth(read: Read) -> bytes:
    events = ",".join(read.events) or "."
    return (
        f"{read.name}\t{read.source}\t{read.haplotype}\t{read.contig}\t{read.start}\t"
        f"{read.end}\t{read.strand}\t{events}\n"
    ).encode()


def _fastq(read: Read) -> bytes:
    return b"@%b\n%b\n+\n%b\n" % (read.name.encode(), read.sequence, b"I" * len(read.sequence))


def event_rows(simulation: Simulation) -> list[dict]:
    """The truth manifest as plain dictionaries, one per event."""
    rows = []
    for event in simulation.events:
        row = asdict(event)
        row["haplotypes"] = list(event.haplotypes)
        row["haplotype_intervals"] = {
            str(haplotype): list(span) for haplotype, span in event.haplotype_intervals.items()
        }
        rows.append(row)
    return rows


def write_simulation(scenario: Scenario, outdir: Path) -> Simulation:
    """Write a simulation into a new directory, which appears only when it is complete.

    The files are written into a temporary sibling directory that is renamed into place
    in one step. ``outdir`` must not exist yet, or must be empty.
    """
    outdir = Path(outdir)
    if outdir.exists() and (not outdir.is_dir() or any(outdir.iterdir())):
        raise SimulationError(f"{outdir} already exists and is not an empty directory")
    simulation = build_simulation(scenario)
    outdir.parent.mkdir(parents=True, exist_ok=True)
    staging = outdir.parent / f".{outdir.name}.tmp-{uuid.uuid4().hex}"
    staging.mkdir()
    try:
        _write_fasta(staging / "reference.fa", simulation.reference)
        (staging / "annotation.gtf").write_text("".join(_gtf_lines(simulation.transcripts)))
        for haplotype in (0, 1):
            _write_fasta(
                staging / f"sample.haplotype{haplotype + 1}.fa", simulation.haplotypes[haplotype]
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
                short_pairs += 1
        manifest = {
            "retrodetector_version": __version__,
            "scenario": asdict(scenario),
            "genes": len(simulation.transcripts),
            "long_reads": long_reads,
            "short_read_pairs": short_pairs,
            "events": event_rows(simulation),
        }
        (staging / "truth.json").write_text(json.dumps(manifest, indent=2) + "\n")
        columns = (
            "event_id",
            "label",
            "kind",
            "gene_id",
            "transcript_id",
            "in_reference",
            "haplotypes",
            "contig",
            "position",
            "reference_end",
            "orientation",
            "transcript_start",
            "transcript_end",
            "length",
            "poly_a",
            "distance_to_parent",
            "retained_junctions",
        )
        with open(staging / "truth.events.tsv", "w") as handle:
            handle.write("\t".join(columns) + "\n")
            for event in simulation.events:
                values = {
                    **asdict_shallow(event),
                    "in_reference": "yes" if event.in_reference else "no",
                    "haplotypes": ",".join(str(h + 1) for h in event.haplotypes),
                    "distance_to_parent": (
                        "." if event.distance_to_parent is None else event.distance_to_parent
                    ),
                    "retained_junctions": ",".join(str(j.index) for j in event.retained_junctions)
                    or ".",
                }
                handle.write("\t".join(str(values[column]) for column in columns) + "\n")
        os.rename(staging, outdir)
    finally:
        shutil.rmtree(staging, ignore_errors=True)
    return simulation
