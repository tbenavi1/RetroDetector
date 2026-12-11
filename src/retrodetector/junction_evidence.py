"""Junction evidence from reads aligned to spliced transcripts.

A genomic DNA read that aligns across an exon-exon junction of a spliced transcript,
without the intron, is evidence that a spliced copy of the gene exists in the genome.
This module turns alignment records into explicit evidence rows, one per alignment and
junction, and counts the distinct molecules that support each junction.

Which alignment records count is decided exactly as in the legacy
``find_retrogene_alignments_long.py``, and every such record is written to the evidence
table. One thing differs when junctions are called: a junction whose annotated intron is
no longer than the insertion allowance is uninformative, because a read that still holds
the intron passes the same test. Such junctions keep their evidence rows and their
counts, and are not called. See ``junction_informative``.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import subprocess
from collections import defaultdict
from collections.abc import Iterable, Iterator
from dataclasses import asdict, dataclass, field, fields
from operator import attrgetter
from pathlib import Path

from . import __version__
from .cigar import (
    as_sequenced,
    clip_lengths,
    junction_window,
    parse_cigar,
    read_bases_at,
    read_length,
    reference_length,
)
from .errors import RetroDetectorError
from .outputs import OutputSet

SCHEMA_VERSION = 4
MISSING_READ_NAME = "*"  # SAM value for a read name that is not available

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

    record_number: int  # position of the alignment record in the input, counted from 1
    read_group: str  # RG tag, or "" when the record has none
    read_name: str
    mate: int  # 1 or 2 for paired reads, 0 otherwise
    flag: int  # SAM FLAG, unchanged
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
    intron_length: int | str  # annotated length of the intron, or "" when not known
    junction_informative: str  # yes, no, or unknown. See junction_informative().
    # annotated lengths of the exon before and after the junction, in transcript order,
    # or "" when the junction table does not give them. Nothing is decided from them.
    left_exon_length: int | str = ""
    right_exon_length: int | str = ""
    # Where the junction lies in the read: the positions, counted from 1 in the read as
    # it was sequenced, of the read bases aligned to the transcript bases nearest the
    # junction on each side (see retrodetector.cigar.read_bases_at), or "" when the
    # alignment has none on that side. ``before`` is the side of junction_position. On
    # the reverse strand it is the larger of the two. Nothing is decided from them here.
    # They let another stage ask what the same read bases do in another alignment.
    read_base_before: int | str = ""
    read_base_after: int | str = ""

    @property
    def molecule(self) -> tuple[str, str] | None:
        """Identity of the sequenced molecule: read group and read name.

        None when the read name is missing, because records without a name cannot be
        told apart or matched to each other.
        """
        if self.read_name == MISSING_READ_NAME:
            return None
        return self.read_group, self.read_name


EVIDENCE_COLUMNS = tuple(f.name for f in fields(JunctionEvidence))
_row = attrgetter(*EVIDENCE_COLUMNS)
SUPPORT_COLUMNS = (
    "gene_id",
    "transcript_id",
    "junction_index",
    "junction_position",
    "intron_length",
    "junction_informative",
    "left_exon_length",
    "right_exon_length",
    "supporting_molecules",
    "meets_min_support",
)


@dataclass(frozen=True)
class TranscriptJunctions:
    gene_id: str
    junctions: tuple[tuple[int, int], ...]  # (junction_index, junction_position), in order
    # annotated intron length of each junction, in the same order. None where the
    # junction table does not give it. Empty when the table has no such column.
    intron_lengths: tuple[int | None, ...] = ()
    # annotated lengths of the exon before and after each junction, in the same order.
    # None where the junction table does not give them. Empty when it has no such columns.
    exon_lengths: tuple[tuple[int | None, int | None], ...] = ()

    def intron_length(self, junction_index: int) -> int | None:
        for (index, _position), length in zip(self.junctions, self.intron_lengths, strict=False):
            if index == junction_index:
                return length
        return None

    def exon_lengths_at(self, junction_index: int) -> tuple[int | None, int | None]:
        for (index, _position), lengths in zip(self.junctions, self.exon_lengths, strict=False):
            if index == junction_index:
                return lengths
        return None, None


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


REVISION_VARIABLE = "RETRODETECTOR_REVISION"


def code_revision() -> str:
    """The revision of the code that is running, for the summaries.

    The value of ``RETRODETECTOR_REVISION`` when that is set, as a manifest of a run
    can set it. Otherwise the commit of the checkout that the package is run from, with
    ``+changes`` when tracked files differ from it. Empty when neither is known, as for
    an installed copy without its repository.
    """
    given = os.environ.get(REVISION_VARIABLE, "").strip()
    if given:
        return given
    here = Path(__file__).resolve().parent

    def git(*arguments: str) -> str | None:
        try:
            done = subprocess.run(
                ["git", "-C", str(here), *arguments], capture_output=True, text=True, timeout=10
            )
        except (OSError, subprocess.SubprocessError):
            return None
        return done.stdout.strip() if done.returncode == 0 else None

    top = git("rev-parse", "--show-toplevel")
    # only when the package itself is tracked there, and not a copy inside another repository
    if not top or git("ls-files", "--error-unmatch", Path(__file__).name) is None:
        return ""
    commit = git("rev-parse", "HEAD")
    if not commit:
        return ""
    changed = git("status", "--porcelain", "--untracked-files=no")
    return commit + ("+changes" if changed else "")


def junction_informative(intron_length: int | None, max_insertions: int) -> str:
    """Whether support for a junction can show that its intron is missing.

    A read that still holds the intron shows it as inserted bases at the junction. The
    evidence rule accepts up to ``max_insertions`` inserted bases, so it accepts that
    read whenever the intron is that short. Annotations contain such introns, for
    example as a way to write a frameshift. Support for their junctions cannot tell a
    spliced copy from the gene itself.

    Returns "no" when the intron is at most ``max_insertions`` long, "yes" when it is
    longer, and "unknown" when the junction table gives no length.
    """
    if intron_length is None:
        return "unknown"
    return "no" if intron_length <= max_insertions else "yes"


@dataclass
class EvidenceSummary:
    """Parameters and counts of one run."""

    retrodetector_version: str = __version__
    schema_version: int = SCHEMA_VERSION
    junction_table: str = ""
    # SHA-256 of the junction table, so that a later stage can tell that it is given
    # the same table and not another with the same junctions at other places
    junction_table_sha256: str = ""
    # What a later stage needs to tell that it is given the tables of this run: the
    # SHA-256 of the two tables as they were written, the sample that the caller named,
    # and the revision of the code (see ``code_revision``). Empty when not known.
    evidence_table_sha256: str = ""
    support_table_sha256: str = ""
    sample: str = ""
    code_revision: str = ""
    junction_overhang: int = 0
    max_insertions: int = 0
    min_support: int = 0
    transcripts_in_junction_table: int = 0
    header_references: int = 0
    header_references_in_junction_table: int = 0
    alignment_records: int = 0
    records_unmapped: int = 0
    records_on_references_in_junction_table: int = 0
    records_on_references_not_in_junction_table: int = 0
    supporting_records: int = 0
    supporting_records_without_read_name: int = 0
    evidence_rows: int = 0
    supporting_molecules: int = 0
    junctions_with_support: int = 0
    junctions_meeting_min_support: int = 0
    transcripts_meeting_min_support: int = 0
    genes_meeting_min_support: int = 0
    count_uninformative_junctions: bool = False
    junctions_in_junction_table: int = 0
    uninformative_junctions_in_junction_table: int = 0
    junctions_with_unknown_intron_length: int = 0
    uninformative_junctions_with_support: int = 0
    uninformative_junctions_reaching_min_support: int = 0
    supporting_records_by_origin: dict[str, int] = field(default_factory=dict)


def load_junctions(path: Path) -> dict[str, TranscriptJunctions]:
    """Read ``<prefix>.junctions.tsv`` as written by ``retrodetector prepare-annotation``.

    Fields are read literally, with no quoting rules, which is how they are written.
    Each transcript must list every junction index once, with positions that increase
    with the index.

    The ``intron_length`` column is used when present. A table without it, or a row
    with an empty value, is accepted, and the intron length of those junctions is
    unknown. The same holds for ``left_exon_length`` and ``right_exon_length``, the two
    exons that meet at the junction. They are passed on to the output tables, so that
    results can be looked at by exon length. No evidence is left out because of them.
    """
    # per transcript: junction index -> (position, intron length or None, exon lengths)
    grouped: dict[str, dict[int, tuple]] = defaultdict(dict)
    genes: dict[str, str] = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = [name for name in _JUNCTION_COLUMNS if name not in (reader.fieldnames or ())]
        if missing:
            raise EvidenceError(
                f"{path}: missing column(s) {', '.join(missing)}. Expected the junction table "
                "written by 'retrodetector prepare-annotation'."
            )
        for number, row in enumerate(reader, start=2):
            transcript_id = row["transcript_id"]
            try:
                index, position = int(row["junction_index"]), int(row["junction_position"])
            except (TypeError, ValueError):
                raise EvidenceError(
                    f"{path}, line {number}: junction_index and junction_position must be integers"
                ) from None
            if genes.setdefault(transcript_id, row["gene_id"]) != row["gene_id"]:
                raise EvidenceError(
                    f"{path}, line {number}: transcript {transcript_id} is listed under two genes"
                )
            if index in grouped[transcript_id]:
                raise EvidenceError(
                    f"{path}, line {number}: junction {index} of transcript {transcript_id} is "
                    "listed more than once"
                )
            length = (row.get("intron_length") or "").strip()
            if length and (not length.isdecimal() or int(length) < 1):
                raise EvidenceError(
                    f"{path}, line {number}: intron_length must be a positive integer or empty"
                )
            exons = []
            for column in ("left_exon_length", "right_exon_length"):
                value = (row.get(column) or "").strip()
                if value and (not value.isdecimal() or int(value) < 1):
                    raise EvidenceError(
                        f"{path}, line {number}: {column} must be a positive integer or empty"
                    )
                exons.append(int(value) if value else None)
            grouped[transcript_id][index] = (
                position,
                int(length) if length else None,
                tuple(exons),
            )
    table = {}
    for transcript_id in list(grouped):
        # taken out one at a time, in file order, so that the two forms of the table do
        # not both exist in full
        by_index = grouped.pop(transcript_id)
        ordered = sorted(by_index.items())
        junctions = tuple((index, position) for index, (position, _length, _exons) in ordered)
        positions = [position for _, position in junctions]
        if any(later <= earlier for earlier, later in zip(positions, positions[1:], strict=False)):
            raise EvidenceError(
                f"{path}: junction positions of transcript {transcript_id} do not increase "
                "with the junction index"
            )
        table[transcript_id] = TranscriptJunctions(
            genes.pop(transcript_id),
            junctions,
            tuple(length for _index, (_position, length, _exons) in ordered),
            # empty when the table gives no exon length for this transcript
            tuple(exons for _index, (_position, _length, exons) in ordered)
            if any(exons != (None, None) for _index, (_position, _length, exons) in ordered)
            else (),
        )
    return table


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


def _mismatch(found: str, example: str, junctions: dict[str, TranscriptJunctions]) -> str:
    return (
        f"{found} (for example {example!r}, while the junction table has "
        f"{next(iter(junctions), '')!r}). The alignments and the junction table must come "
        "from the same transcript reference."
    )


def direct_evidence(
    sam_lines: Iterable[str],
    junctions: dict[str, TranscriptJunctions],
    junction_overhang: int,
    max_insertions: int,
    summary: EvidenceSummary | None = None,
) -> Iterator[JunctionEvidence]:
    """Yield evidence for every alignment record that aligns across a junction.

    ``sam_lines`` are SAM text lines. A record supports a junction when its reference
    span covers ``junction_overhang`` bases on each side, and at most ``max_insertions``
    read bases are inserted inside that window.

    Alignments made against a different transcript reference would silently give no
    evidence, so that case is an error: when the header names reference sequences and
    none of them is in the junction table, or when there are mapped records and none of
    them is on a transcript in the table.
    """
    summary = summary if summary is not None else EvidenceSummary()
    summary.transcripts_in_junction_table = len(junctions)
    by_origin: dict[str, int] = defaultdict(int)
    header_checked = False
    unknown_example = ""

    def check_header() -> None:
        if summary.header_references and not summary.header_references_in_junction_table:
            raise EvidenceError(
                _mismatch(
                    f"none of the {summary.header_references} reference sequences in the SAM "
                    "header is in the junction table",
                    header_example,
                    junctions,
                )
            )

    header_example = ""
    for line in sam_lines:
        if line.startswith("@"):
            if line.startswith("@SQ"):
                name = next((f[3:] for f in line.rstrip("\r\n").split("\t") if f[:3] == "SN:"), "")
                summary.header_references += 1
                summary.header_references_in_junction_table += name in junctions
                header_example = header_example or name
            continue
        if not line.strip():
            continue
        if not header_checked:
            check_header()
            header_checked = True
        columns = line.rstrip("\r\n").split("\t")
        summary.alignment_records += 1
        number = summary.alignment_records
        if len(columns) < 11:
            raise EvidenceError(
                f"alignment record {number}: expected at least 11 tab-separated SAM fields, "
                f"found {len(columns)}"
            )
        read_name, transcript_id, cigar = columns[0], columns[2], columns[5]
        try:
            flag, position, mapq = int(columns[1]), int(columns[3]), int(columns[4])
        except ValueError:
            raise EvidenceError(
                f"alignment record {number}: FLAG, POS, and MAPQ must be integers"
            ) from None
        if flag & 0x4 or cigar == "*":
            summary.records_unmapped += 1
            continue
        transcript = junctions.get(transcript_id)
        if transcript is None:
            summary.records_on_references_not_in_junction_table += 1
            unknown_example = unknown_example or transcript_id
            continue
        summary.records_on_references_in_junction_table += 1
        try:
            operations = parse_cigar(cigar)
        except ValueError as error:
            raise EvidenceError(f"alignment record {number}: {error}") from None
        alignment_end = position + reference_length(operations) - 1
        supported = False
        intron_lengths = transcript.intron_lengths or (None,) * len(transcript.junctions)
        exon_lengths = transcript.exon_lengths or ((None, None),) * len(transcript.junctions)
        for (junction_index, junction_position), intron_length, exons in zip(
            transcript.junctions, intron_lengths, exon_lengths, strict=True
        ):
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
                summary.supporting_records_without_read_name += read_name == MISSING_READ_NAME
                by_origin[origin] += 1
            summary.evidence_rows += 1
            at = read_bases_at(operations, position, junction_position)
            yield JunctionEvidence(
                record_number=number,
                read_group=read_group,
                read_name=read_name,
                mate=_mate(flag),
                flag=flag,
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
                intron_length="" if intron_length is None else intron_length,
                junction_informative=junction_informative(intron_length, max_insertions),
                left_exon_length="" if exons[0] is None else exons[0],
                right_exon_length="" if exons[1] is None else exons[1],
                read_base_before=""
                if at[0] is None
                else as_sequenced(at[0], whole_read, bool(flag & 0x10)),
                read_base_after=""
                if at[1] is None
                else as_sequenced(at[1], whole_read, bool(flag & 0x10)),
            )
    if not header_checked:
        check_header()
    mapped = summary.alignment_records - summary.records_unmapped
    if mapped and not summary.records_on_references_in_junction_table:
        raise EvidenceError(
            _mismatch(
                f"none of the {mapped} mapped alignment records is on a transcript in the "
                "junction table",
                unknown_example,
                junctions,
            )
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
    count_uninformative: bool = False,
    sample: str = "",
) -> EvidenceSummary:
    """Write the evidence table, the per-junction support table, and a summary.

    Support is the number of distinct molecules, identified by read group and read name,
    with at least one record supporting the junction. Records whose read name is missing
    are written to the evidence table and counted in the summary, but cannot be assigned
    to a molecule and do not add to support.

    A junction meets the minimum support when it has that many molecules and is not
    uninformative (see ``junction_informative``). Uninformative junctions keep their
    rows and counts in both tables. ``count_uninformative`` lets them meet the minimum
    too. A junction of unknown intron length is treated as informative, and the summary
    says how many there are.
    """
    if junction_overhang < 1:
        raise EvidenceError("junction_overhang must be at least 1")
    if max_insertions < 0:
        raise EvidenceError("max_insertions must not be negative")
    if min_support < 1:
        raise EvidenceError("min_support must be at least 1")
    summary = EvidenceSummary(
        junction_table=str(junction_table),
        junction_overhang=junction_overhang,
        max_insertions=max_insertions,
        min_support=min_support,
        count_uninformative_junctions=count_uninformative,
        sample=sample,
        code_revision=code_revision(),
    )
    support: dict[tuple[str, int], set[tuple[str, str]]] = defaultdict(set)
    molecules: set[tuple[str, str]] = set()
    with OutputSet(outdir, prefix, _OUTPUTS) as handles:
        junctions = load_junctions(Path(junction_table))
        summary.junction_table_sha256 = file_sha256(Path(junction_table))
        for transcript in junctions.values():
            known = transcript.intron_lengths or (None,) * len(transcript.junctions)
            classes = [junction_informative(length, max_insertions) for length in known]
            summary.junctions_in_junction_table += len(classes)
            summary.uninformative_junctions_in_junction_table += classes.count("no")
            summary.junctions_with_unknown_intron_length += classes.count("unknown")
        handles["evidence"].write("\t".join(EVIDENCE_COLUMNS) + "\n")
        for evidence in direct_evidence(
            sam_lines, junctions, junction_overhang, max_insertions, summary
        ):
            handles["evidence"].write("\t".join(map(str, _row(evidence))) + "\n")
            molecule = evidence.molecule
            if molecule is not None:
                support[(evidence.transcript_id, evidence.junction_index)].add(molecule)
                molecules.add(molecule)
        handles["support"].write("\t".join(SUPPORT_COLUMNS) + "\n")
        passing_transcripts: set[str] = set()
        passing_genes: set[str] = set()
        for transcript_id, junction_index in sorted(support):
            transcript = junctions[transcript_id]
            position = dict(transcript.junctions)[junction_index]
            count = len(support[(transcript_id, junction_index)])
            intron_length = transcript.intron_length(junction_index)
            informative = junction_informative(intron_length, max_insertions)
            meets = count >= min_support
            if informative == "no":
                summary.uninformative_junctions_with_support += 1
                summary.uninformative_junctions_reaching_min_support += meets
                meets = meets and count_uninformative
            if meets:
                summary.junctions_meeting_min_support += 1
                passing_transcripts.add(transcript_id)
                passing_genes.add(transcript.gene_id)
            left_exon, right_exon = transcript.exon_lengths_at(junction_index)
            handles["support"].write(
                f"{transcript.gene_id}\t{transcript_id}\t{junction_index}\t{position}\t"
                f"{'' if intron_length is None else intron_length}\t{informative}\t"
                f"{'' if left_exon is None else left_exon}\t"
                f"{'' if right_exon is None else right_exon}\t{count}\t"
                f"{'yes' if meets else 'no'}\n"
            )
        summary.supporting_molecules = len(molecules)
        summary.junctions_with_support = len(support)
        summary.transcripts_meeting_min_support = len(passing_transcripts)
        summary.genes_meeting_min_support = len(passing_genes)
        # the two tables as they are written, so that a table that is cut short or
        # exchanged afterwards is not the one that this summary describes
        for key in ("evidence", "support"):
            handles[key].flush()
        summary.evidence_table_sha256 = file_sha256(Path(handles["evidence"].name))
        summary.support_table_sha256 = file_sha256(Path(handles["support"].name))
        json.dump(asdict(summary), handles["summary"], indent=2)
        handles["summary"].write("\n")
    return summary
