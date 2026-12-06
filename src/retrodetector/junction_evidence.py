"""Junction evidence from reads aligned to spliced transcripts.

A genomic DNA read that aligns across an exon-exon junction of a spliced transcript,
without the intron, is evidence that a spliced copy of the gene exists in the genome.
This module turns alignment records into explicit evidence rows, one per alignment and
junction, and counts the distinct molecules that support each junction.

This first version reproduces the decisions of the legacy
``find_retrogene_alignments_long.py``. It adds columns that describe each alignment, but
does not change which alignments count.
"""

from __future__ import annotations

import csv
import json
from collections import defaultdict
from collections.abc import Iterable, Iterator
from dataclasses import asdict, dataclass, field, fields
from operator import attrgetter
from pathlib import Path

from . import __version__
from .cigar import clip_lengths, junction_window, parse_cigar, read_length, reference_length
from .errors import RetroDetectorError
from .outputs import OutputSet

SCHEMA_VERSION = 1

_OUTPUTS = {
    "evidence": "junction_evidence.tsv",
    "support": "junction_support.tsv",
    "summary": "junction_evidence.summary.json",
}
_JUNCTION_COLUMNS = ("gene_id", "transcript_id", "junction_index", "junction_position")


class EvidenceError(RetroDetectorError):
    """The junction table or the alignments cannot be used as given."""


@dataclass(frozen=True)
class JunctionEvidence:
    """One alignment record supporting one junction. Field order is the column order."""

    read_group: str  # RG tag, or "" when the record has none
    read_name: str
    mate: int  # 1 or 2 for paired reads, 0 otherwise
    origin: str  # primary, secondary, or supplementary
    gene_id: str
    transcript_id: str
    junction_index: int  # 1-based, in transcript orientation
    junction_position: int  # transcript coordinate of the last base before the junction
    evidence_class: str  # "direct": the read itself aligns across the junction
    strand: str  # "-" when the read aligns to the reverse strand of the transcript
    mapq: int
    alignment_start: int  # first and last transcript base covered by the alignment
    alignment_end: int
    read_length: int  # whole read, including hard-clipped bases
    left_clip: int  # clipped bases at the start and end of the alignment, soft plus hard
    right_clip: int
    window_inserted: int  # see retrodetector.cigar.junction_window
    window_aligned_left: int
    window_aligned_right: int

    @property
    def molecule(self) -> tuple[str, str]:
        """Identity of the sequenced molecule: read group and read name."""
        return self.read_group, self.read_name


EVIDENCE_COLUMNS = tuple(f.name for f in fields(JunctionEvidence))
_row = attrgetter(*EVIDENCE_COLUMNS)
SUPPORT_COLUMNS = (
    "gene_id",
    "transcript_id",
    "junction_index",
    "junction_position",
    "supporting_molecules",
    "meets_min_support",
)


@dataclass(frozen=True)
class TranscriptJunctions:
    gene_id: str
    junctions: tuple[tuple[int, int], ...]  # (junction_index, junction_position), in order


@dataclass
class EvidenceSummary:
    """Parameters and counts of one run."""

    retrodetector_version: str = __version__
    schema_version: int = SCHEMA_VERSION
    junction_table: str = ""
    junction_overhang: int = 0
    max_insertions: int = 0
    min_support: int = 0
    alignment_records: int = 0
    records_unmapped: int = 0
    records_on_transcripts_without_junctions: int = 0
    supporting_records: int = 0
    evidence_rows: int = 0
    supporting_molecules: int = 0
    junctions_with_support: int = 0
    junctions_meeting_min_support: int = 0
    transcripts_meeting_min_support: int = 0
    genes_meeting_min_support: int = 0
    supporting_records_by_origin: dict[str, int] = field(default_factory=dict)


def load_junctions(path: Path) -> dict[str, TranscriptJunctions]:
    """Read ``<prefix>.junctions.tsv`` as written by ``retrodetector prepare-annotation``."""
    grouped: dict[str, list[tuple[int, int]]] = defaultdict(list)
    genes: dict[str, str] = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [name for name in _JUNCTION_COLUMNS if name not in (reader.fieldnames or ())]
        if missing:
            raise EvidenceError(
                f"{path}: missing column(s) {', '.join(missing)}. Expected the junction table "
                "written by 'retrodetector prepare-annotation'."
            )
        for number, row in enumerate(reader, start=2):
            transcript_id = row["transcript_id"]
            try:
                junction = int(row["junction_index"]), int(row["junction_position"])
            except (TypeError, ValueError):
                raise EvidenceError(
                    f"{path}, line {number}: junction_index and junction_position must be integers"
                ) from None
            if genes.setdefault(transcript_id, row["gene_id"]) != row["gene_id"]:
                raise EvidenceError(
                    f"{path}, line {number}: transcript {transcript_id} is listed under two genes"
                )
            grouped[transcript_id].append(junction)
    return {
        transcript_id: TranscriptJunctions(genes[transcript_id], tuple(sorted(junctions)))
        for transcript_id, junctions in grouped.items()
    }


def _origin(flag: int) -> str:
    if flag & 0x800:
        return "supplementary"
    if flag & 0x100:
        return "secondary"
    return "primary"


def _mate(flag: int) -> int:
    if flag & 0x1:
        first, last = bool(flag & 0x40), bool(flag & 0x80)
        if first != last:
            return 1 if first else 2
    return 0


def direct_evidence(
    sam_lines: Iterable[str],
    junctions: dict[str, TranscriptJunctions],
    junction_overhang: int,
    max_insertions: int,
    summary: EvidenceSummary | None = None,
) -> Iterator[JunctionEvidence]:
    """Yield evidence for every alignment record that aligns across a junction.

    ``sam_lines`` are SAM text lines. Header lines are ignored. A record supports a
    junction when its reference span covers ``junction_overhang`` bases on each side, and
    at most ``max_insertions`` read bases are inserted inside that window.
    """
    summary = summary if summary is not None else EvidenceSummary()
    by_origin: dict[str, int] = defaultdict(int)
    for number, line in enumerate(sam_lines, start=1):
        if line.startswith("@") or not line.strip():
            continue
        columns = line.rstrip("\r\n").split("\t")
        if len(columns) < 11:
            raise EvidenceError(
                f"alignment line {number}: expected at least 11 tab-separated SAM fields, "
                f"found {len(columns)}"
            )
        summary.alignment_records += 1
        read_name, transcript_id, cigar = columns[0], columns[2], columns[5]
        try:
            flag, position, mapq = int(columns[1]), int(columns[3]), int(columns[4])
        except ValueError:
            raise EvidenceError(
                f"alignment line {number}: FLAG, POS, and MAPQ must be integers"
            ) from None
        if flag & 0x4 or cigar == "*":
            summary.records_unmapped += 1
            continue
        transcript = junctions.get(transcript_id)
        if transcript is None:
            summary.records_on_transcripts_without_junctions += 1
            continue
        try:
            operations = parse_cigar(cigar)
        except ValueError as error:
            raise EvidenceError(f"alignment line {number}: {error}") from None
        alignment_end = position + reference_length(operations) - 1
        supported = False
        for junction_index, junction_position in transcript.junctions:
            if not (
                position + junction_overhang - 1
                <= junction_position
                <= alignment_end - junction_overhang
            ):
                continue
            window = junction_window(operations, position, junction_position, junction_overhang)
            if window.inserted > max_insertions:
                continue
            if not supported:
                supported = True
                read_group = next((tag[5:] for tag in columns[11:] if tag.startswith("RG:Z:")), "")
                left_clip, right_clip = clip_lengths(operations)
                whole_read = read_length(operations)
                origin = _origin(flag)
                summary.supporting_records += 1
                by_origin[origin] += 1
            summary.evidence_rows += 1
            yield JunctionEvidence(
                read_group=read_group,
                read_name=read_name,
                mate=_mate(flag),
                origin=origin,
                gene_id=transcript.gene_id,
                transcript_id=transcript_id,
                junction_index=junction_index,
                junction_position=junction_position,
                evidence_class="direct",
                strand="-" if flag & 0x10 else "+",
                mapq=mapq,
                alignment_start=position,
                alignment_end=alignment_end,
                read_length=whole_read,
                left_clip=left_clip,
                right_clip=right_clip,
                window_inserted=window.inserted,
                window_aligned_left=window.aligned_left,
                window_aligned_right=window.aligned_right,
            )
    summary.supporting_records_by_origin = dict(sorted(by_origin.items()))


def write_junction_evidence(
    sam_lines: Iterable[str],
    junction_table: Path,
    outdir: Path,
    prefix: str,
    junction_overhang: int = 10,
    max_insertions: int = 10,
    min_support: int = 10,
    overwrite: bool = False,
) -> EvidenceSummary:
    """Write the evidence table, the per-junction support table, and a summary.

    Support is the number of distinct molecules, identified by read group and read name,
    with at least one record supporting the junction.
    """
    if junction_overhang < 1:
        raise EvidenceError("junction_overhang must be at least 1")
    if max_insertions < 0:
        raise EvidenceError("max_insertions must not be negative")
    if min_support < 1:
        raise EvidenceError("min_support must be at least 1")
    output_set = OutputSet(outdir, prefix, _OUTPUTS, overwrite=overwrite)
    junctions = load_junctions(Path(junction_table))
    summary = EvidenceSummary(
        junction_table=str(junction_table),
        junction_overhang=junction_overhang,
        max_insertions=max_insertions,
        min_support=min_support,
    )
    support: dict[tuple[str, int], set[tuple[str, str]]] = defaultdict(set)
    molecules: set[tuple[str, str]] = set()
    with output_set as handles:
        handles["evidence"].write("\t".join(EVIDENCE_COLUMNS) + "\n")
        for evidence in direct_evidence(
            sam_lines, junctions, junction_overhang, max_insertions, summary
        ):
            handles["evidence"].write("\t".join(map(str, _row(evidence))) + "\n")
            support[(evidence.transcript_id, evidence.junction_index)].add(evidence.molecule)
            molecules.add(evidence.molecule)
        handles["support"].write("\t".join(SUPPORT_COLUMNS) + "\n")
        passing_transcripts: set[str] = set()
        passing_genes: set[str] = set()
        for transcript_id, junction_index in sorted(support):
            transcript = junctions[transcript_id]
            position = dict(transcript.junctions)[junction_index]
            count = len(support[(transcript_id, junction_index)])
            meets = count >= min_support
            if meets:
                summary.junctions_meeting_min_support += 1
                passing_transcripts.add(transcript_id)
                passing_genes.add(transcript.gene_id)
            handles["support"].write(
                f"{transcript.gene_id}\t{transcript_id}\t{junction_index}\t{position}\t{count}\t"
                f"{'yes' if meets else 'no'}\n"
            )
        summary.supporting_molecules = len(molecules)
        summary.junctions_with_support = len(support)
        summary.transcripts_meeting_min_support = len(passing_transcripts)
        summary.genes_meeting_min_support = len(passing_genes)
        json.dump(asdict(summary), handles["summary"], indent=2)
        handles["summary"].write("\n")
    return summary
