"""Prepare spliced transcripts and exon-junction tables from a genome and an annotation.

Input is a genome FASTA plus a GTF or GFF3 file for any organism. Output is a FASTA of
spliced multi-exon transcripts and tables describing every transcript and exon junction.

Coordinates are 1-based and inclusive throughout. A junction position is the transcript
coordinate of the last base of the upstream exon, in transcript orientation.
"""

from __future__ import annotations

import gzip
import json
import os
import re
import shutil
import statistics
import tempfile
from collections import Counter, defaultdict
from collections.abc import Iterator
from dataclasses import asdict, dataclass, field
from pathlib import Path
from urllib.parse import unquote

from . import __version__


class AnnotationError(Exception):
    """The annotation or genome cannot be used as given."""


Interval = tuple[int, int]

_COMPLEMENT = bytes.maketrans(b"ACGTRYKMSWBDHVN", b"TGCAYRMKSWVHDBN")
# Reference sequence names allowed by the SAM specification.
_SAM_NAME = re.compile(r"^[0-9A-Za-z!#$%&+./:;?@^_|~-][0-9A-Za-z!#$%&*+./:;=?@^_|~-]*$")
_GTF_ATTRIBUTE = re.compile(r'\s*([^\s;"]+)\s+(?:"([^"]*)"|([^\s;"]+))\s*;?')
_FASTA_WIDTH = 80
_PREFIX = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")
_CORE_OUTPUTS = {
    "fasta": "multiexon.fa",
    "transcripts": "transcripts.tsv",
    "junctions": "junctions.tsv",
    "skipped": "skipped.tsv",
    "summary": "summary.json",
}
_LEGACY_OUTPUTS = {
    f"legacy_{table}": f"legacy.{table}.tsv"
    for table in ("coords", "junctions", "introns", "intronlengths")
}


def tsv_text(value: str) -> str:
    """Encode free text for one TSV field. Reverse it with urllib.parse.unquote."""
    return value.replace("%", "%25").replace("\t", "%09").replace("\n", "%0A").replace("\r", "%0D")


@dataclass(frozen=True)
class Junction:
    """One exon-exon junction of a transcript."""

    index: int  # 1-based, in transcript orientation
    position: int  # transcript coordinate of the last base of the upstream exon
    intron_start: int  # genomic
    intron_end: int  # genomic

    @property
    def intron_length(self) -> int:
        return self.intron_end - self.intron_start + 1


@dataclass(frozen=True)
class Transcript:
    """A transcript model with exons in ascending genomic order."""

    transcript_id: str
    gene_id: str
    gene_name: str
    contig: str
    strand: str
    exons: tuple[Interval, ...]

    @property
    def start(self) -> int:
        return self.exons[0][0]

    @property
    def end(self) -> int:
        return self.exons[-1][1]

    @property
    def length(self) -> int:
        return sum(end - start + 1 for start, end in self.exons)

    @property
    def junctions(self) -> tuple[Junction, ...]:
        """Junctions in transcript orientation."""
        ordered = self.exons if self.strand == "+" else self.exons[::-1]
        junctions = []
        position = 0
        for index in range(len(ordered) - 1):
            upstream, downstream = ordered[index], ordered[index + 1]
            position += upstream[1] - upstream[0] + 1
            left, right = sorted((upstream, downstream))
            junctions.append(Junction(index + 1, position, left[1] + 1, right[0] - 1))
        return tuple(junctions)

    def spliced_sequence(self, contig_sequence: bytes) -> bytes:
        """Return the spliced sequence in transcript orientation, in upper case."""
        sequence = b"".join(contig_sequence[start - 1 : end] for start, end in self.exons)
        sequence = sequence.upper()
        if self.strand == "-":
            sequence = sequence.translate(_COMPLEMENT)[::-1]
        return sequence


@dataclass
class RawAnnotation:
    """Exon records grouped by transcript, before any validation."""

    # transcript ID -> list of (contig, start, end, strand)
    exons: dict[str, list[tuple[str, int, int, str]]] = field(
        default_factory=lambda: defaultdict(list)
    )
    # transcript ID -> every gene ID seen for it
    genes: dict[str, set[str]] = field(default_factory=lambda: defaultdict(set))
    gene_names: dict[str, str] = field(default_factory=dict)
    # transcript ID -> why no gene could be assigned to it
    unresolved: dict[str, str] = field(default_factory=dict)
    # records that could not be attached to any transcript
    skipped: list[tuple[str, str]] = field(default_factory=list)


@dataclass
class Summary:
    """What a preparation run read, wrote, and left out."""

    retrodetector_version: str = __version__
    genome: str = ""
    annotation: str = ""
    annotation_format: str = ""
    genome_contigs: int = 0
    genes: int = 0
    transcripts: int = 0
    multi_exon_transcripts: int = 0
    single_exon_transcripts: int = 0
    junctions: int = 0
    transcripts_with_merged_abutting_exons: int = 0
    legacy_incompatible_identifiers: int = 0
    distinct_introns: int = 0
    introns_10bp_or_shorter: int = 0
    intron_length: dict[str, float] = field(default_factory=dict)
    splice_sites: dict[str, int] = field(default_factory=dict)
    transcripts_left_out: int = 0
    features_without_transcript: int = 0
    skipped: dict[str, int] = field(default_factory=dict)


CANONICAL_SPLICE_SITES = ("GT-AG", "GC-AG", "AT-AC")
SPLICE_SITE_CLASSES = (*CANONICAL_SPLICE_SITES, "other", "ambiguous_bases", "shorter_than_4bp")


def splice_site_class(site: str) -> str:
    """Sort a result of ``splice_site`` into one of SPLICE_SITE_CLASSES.

    "other" is a readable pair that is not a standard one. Introns too short to have two
    separate ends, and ends with a base other than A, C, G, or T, are kept apart from it.
    """
    if site in CANONICAL_SPLICE_SITES:
        return site
    if not site:
        return "shorter_than_4bp"
    if set(site) <= set("ACGT-"):
        return "other"
    return "ambiguous_bases"


def splice_site(contig_sequence: bytes, intron_start: int, intron_end: int, strand: str) -> str:
    """Return the first and last two bases of an intron in transcript orientation.

    The result looks like "GT-AG". Introns shorter than four bases give "".
    """
    if intron_end - intron_start + 1 < 4:
        return ""
    first = contig_sequence[intron_start - 1 : intron_start + 1].upper()
    last = contig_sequence[intron_end - 2 : intron_end].upper()
    if strand == "-":
        first, last = last.translate(_COMPLEMENT)[::-1], first.translate(_COMPLEMENT)[::-1]
    return f"{first.decode()}-{last.decode()}"


def _open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def detect_format(path: Path) -> str:
    """Return "gtf" or "gff3" for an annotation file.

    A ``##gff-version 3`` directive decides the format. Without one, the first feature
    line that has attributes decides it.
    """
    with _open_text(path) as handle:
        for line in handle:
            if line.startswith("##gff-version"):
                version = line.split()[1:2]
                if version and version[0].split(".")[0] == "3":
                    return "gff3"
                continue
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise AnnotationError(
                    f"{path}: expected 9 tab-separated columns, found {len(fields)} in the "
                    "first feature line"
                )
            attributes = fields[8].strip()
            if attributes in ("", "."):
                continue
            if re.match(r'[^\s;="]+\s+(?:"[^"]*"|[^\s;="]+)\s*(?:;|$)', attributes):
                return "gtf"
            if "=" in attributes:
                return "gff3"
            raise AnnotationError(f"{path}: cannot tell whether this file is GTF or GFF3")
    raise AnnotationError(f"{path}: no feature lines with attributes found")


def _feature_lines(path: Path) -> Iterator[tuple[int, list[str]]]:
    with _open_text(path) as handle:
        for number, line in enumerate(handle, start=1):
            if line.startswith("##FASTA"):
                return
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise AnnotationError(
                    f"{path}, line {number}: expected 9 tab-separated columns, found {len(fields)}"
                )
            yield number, fields


def _coordinates(path: Path, number: int, fields: list[str]) -> Interval:
    try:
        return int(fields[3]), int(fields[4])
    except ValueError:
        raise AnnotationError(f"{path}, line {number}: start and end must be integers") from None


def parse_gtf(path: Path) -> RawAnnotation:
    """Read exon records from a GTF file."""
    raw = RawAnnotation()
    for number, fields in _feature_lines(path):
        if fields[2] != "exon":
            continue
        attributes: dict[str, str] = {}
        for match in _GTF_ATTRIBUTE.finditer(fields[8]):
            value = match.group(2) if match.group(2) is not None else match.group(3)
            attributes.setdefault(match.group(1), value)
        transcript_id = attributes.get("transcript_id", "")
        gene_id = attributes.get("gene_id", "")
        if not transcript_id or not gene_id:
            raise AnnotationError(
                f"{path}, line {number}: exon lacks a gene_id or transcript_id attribute"
            )
        start, end = _coordinates(path, number, fields)
        raw.exons[transcript_id].append((fields[0], start, end, fields[6]))
        raw.genes[transcript_id].add(gene_id)
        if attributes.get("gene_name"):
            raw.gene_names.setdefault(gene_id, attributes["gene_name"])
    return raw


def _resolve_gene(
    transcript_id: str, declared: set[str], parents: dict[str, set[str]]
) -> tuple[str, str]:
    """Return (gene ID, "") for a GFF3 transcript, or ("", reason) when it is ambiguous.

    The gene is the top-level ancestor reached by following Parent attributes. Every
    feature on the way must be declared in the file and have exactly one parent.
    """
    if transcript_id not in declared:
        return "", "transcript is not declared in the annotation"
    current = transcript_id
    visited = {current}
    while True:
        above = parents.get(current, set())
        if not above:
            return current, ""
        if len(above) > 1:
            return "", "transcript or one of its ancestors has more than one Parent"
        (current,) = above
        if current not in declared:
            return "", "an ancestor of the transcript is not declared in the annotation"
        if current in visited:
            return "", "Parent relationships form a cycle"
        visited.add(current)


def parse_gff3(path: Path) -> RawAnnotation:
    """Read exon records from a GFF3 file, following ID and Parent relationships.

    Exons are grouped by their Parent, which is the transcript. An exon with several
    parents belongs to each of them. The gene of a transcript is its top-level ancestor,
    so an exon attached directly to a top-level feature gives a transcript that is its
    own gene. Relationships are resolved after the whole file is read, so the order of
    lines and of the IDs within a Parent attribute does not affect the result.
    """
    raw = RawAnnotation()
    declared: set[str] = set()
    parents: dict[str, set[str]] = defaultdict(set)
    names: dict[str, str] = {}
    for number, fields in _feature_lines(path):
        attributes: dict[str, str] = {}
        for item in fields[8].strip().strip(";").split(";"):
            key, separator, value = item.strip().partition("=")
            if separator:
                attributes.setdefault(key, value)
        feature_id = unquote(attributes.get("ID", ""))
        feature_parents = [unquote(p) for p in attributes.get("Parent", "").split(",") if p]
        if feature_id:
            declared.add(feature_id)
            parents[feature_id].update(feature_parents)
            for key in ("Name", "gene_name", "gene"):
                if attributes.get(key):
                    names.setdefault(feature_id, unquote(attributes[key]))
                    break
        if fields[2] != "exon":
            continue
        start, end = _coordinates(path, number, fields)
        if not feature_parents:
            raw.skipped.append((f"exon at {fields[0]}:{start}-{end}", "exon has no Parent"))
            continue
        for transcript_id in feature_parents:
            raw.exons[transcript_id].append((fields[0], start, end, fields[6]))
    for transcript_id in raw.exons:
        gene_id, reason = _resolve_gene(transcript_id, declared, parents)
        if reason:
            raw.unresolved[transcript_id] = reason
            continue
        raw.genes[transcript_id].add(gene_id)
        name = names.get(gene_id) or names.get(transcript_id)
        if name:
            raw.gene_names.setdefault(gene_id, name)
    return raw


def build_transcripts(raw: RawAnnotation) -> tuple[list[Transcript], list[tuple[str, str]], int]:
    """Validate raw exon records and return transcript models.

    Returns the usable transcripts, the records left out with a reason for each, and the
    number of transcripts in which abutting exons were merged.
    """
    transcripts: list[Transcript] = []
    skipped = list(raw.skipped)
    merged_count = 0
    for transcript_id in sorted(raw.exons):
        records = raw.exons[transcript_id]
        gene_ids = raw.genes[transcript_id]
        reason = raw.unresolved.get(transcript_id, "")
        if reason:
            pass
        elif not _SAM_NAME.match(transcript_id):
            reason = "transcript ID is not a valid SAM reference name"
        elif len(gene_ids) != 1:
            reason = "transcript is assigned to more than one gene"
        elif any(re.search(r"\s", gene_id) for gene_id in gene_ids):
            reason = "gene ID contains whitespace"
        elif len({record[0] for record in records}) != 1:
            reason = "exons are on more than one contig"
        elif len({record[3] for record in records}) != 1:
            reason = "exons are on both strands"
        elif records[0][3] not in ("+", "-"):
            reason = "strand is not + or -"
        elif any(start < 1 or end < start for _, start, end, _ in records):
            reason = "invalid exon coordinates"
        if reason:
            skipped.append((transcript_id, reason))
            continue
        intervals = sorted({(start, end) for _, start, end, _ in records})
        exons = [intervals[0]]
        merged = False
        for start, end in intervals[1:]:
            previous_start, previous_end = exons[-1]
            if start <= previous_end:
                reason = "overlapping exons"
                break
            if start == previous_end + 1:
                exons[-1] = (previous_start, end)
                merged = True
            else:
                exons.append((start, end))
        if reason:
            skipped.append((transcript_id, reason))
            continue
        merged_count += merged
        (gene_id,) = gene_ids
        transcripts.append(
            Transcript(
                transcript_id=transcript_id,
                gene_id=gene_id,
                gene_name=raw.gene_names.get(gene_id, ""),
                contig=records[0][0],
                strand=records[0][3],
                exons=tuple(exons),
            )
        )
    return transcripts, skipped, merged_count


def read_fasta(path: Path) -> Iterator[tuple[str, bytes]]:
    """Yield (name, sequence) for each record of a plain or gzip-compressed FASTA file."""
    opener = gzip.open if str(path).endswith(".gz") else open
    name = None
    chunks: list[bytes] = []
    with opener(path, "rb") as handle:
        for line in handle:
            if line.startswith(b">"):
                if name is not None:
                    yield name, b"".join(chunks)
                header = line[1:].split()
                if not header:
                    raise AnnotationError(f"{path}: FASTA record with an empty name")
                name = header[0].decode()
                chunks = []
            elif name is None:
                if line.strip():
                    raise AnnotationError(f"{path}: sequence found before the first FASTA header")
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, b"".join(chunks)


def _legacy_rows(transcript: Transcript) -> tuple[str, str, str, list[str]]:
    """Rows in the headerless formats written by the legacy process_transcriptome.py."""
    prefix = f"{transcript.gene_id}\t{transcript.transcript_id}"
    junctions = transcript.junctions
    coords = f"{prefix}\t{transcript.contig}\t{transcript.start}\t{transcript.end}\n"
    positions = "\t".join(str(junction.position) for junction in junctions)
    introns = "\t".join(
        f"{transcript.contig}:{junction.intron_start}-{junction.intron_end}"
        for junction in junctions
    )
    lengths = [
        f"{prefix}\t{junction.position}\t{junction.intron_length}\n" for junction in junctions
    ]
    return coords, f"{prefix}\t{positions}\n", f"{prefix}\t{introns}\n", lengths


def prepare_annotation(
    genome: Path,
    annotation: Path,
    outdir: Path,
    prefix: str = "annotation",
    annotation_format: str = "auto",
    legacy_tables: bool = False,
    overwrite: bool = False,
) -> Summary:
    """Write spliced multi-exon transcripts and junction tables for a genome and annotation.

    The files sharing one prefix form a single output set. They are written to a
    temporary directory and moved into place only after every transcript has been
    validated, so a failed run leaves no new files behind. If any file of the set already
    exists the run is refused, unless ``overwrite`` is true, in which case the whole
    previous set is removed, including legacy tables this run does not write.
    """
    genome, annotation, outdir = Path(genome), Path(annotation), Path(outdir)
    if not _PREFIX.fullmatch(prefix):
        raise AnnotationError(
            f"invalid prefix {prefix!r}: use letters, digits, '.', '_', and '-', starting "
            "with a letter or digit"
        )
    names = {key: f"{prefix}.{suffix}" for key, suffix in _CORE_OUTPUTS.items()}
    if legacy_tables:
        names.update({key: f"{prefix}.{suffix}" for key, suffix in _LEGACY_OUTPUTS.items()})
    full_set = [
        outdir / f"{prefix}.{suffix}"
        for suffix in (*_CORE_OUTPUTS.values(), *_LEGACY_OUTPUTS.values())
    ]
    existing = [path for path in full_set if path.exists() or path.is_symlink()]
    blocked = [path for path in existing if path.is_symlink() or not path.is_file()]
    if blocked:
        raise AnnotationError(
            "these output paths exist and are not regular files: "
            + ", ".join(str(path) for path in blocked)
        )
    if existing and not overwrite:
        raise AnnotationError(
            f"outputs with prefix {prefix!r} already exist in {outdir} "
            f"({', '.join(path.name for path in existing)}). Choose another prefix or "
            "output directory, or replace the whole set with overwrite=True (--force on the "
            "command line)."
        )
    if annotation_format == "auto":
        annotation_format = detect_format(annotation)
    if annotation_format == "gtf":
        raw = parse_gtf(annotation)
    elif annotation_format == "gff3":
        raw = parse_gff3(annotation)
    else:
        raise AnnotationError(f"unknown annotation format: {annotation_format}")
    if not raw.exons:
        raise AnnotationError(f"{annotation}: no exon features found")

    transcripts, skipped, merged_count = build_transcripts(raw)
    by_contig: dict[str, list[Transcript]] = defaultdict(list)
    for transcript in transcripts:
        by_contig[transcript.contig].append(transcript)

    summary = Summary(
        genome=str(genome),
        annotation=str(annotation),
        annotation_format=annotation_format,
        transcripts_with_merged_abutting_exons=merged_count,
    )
    outdir.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=".retrodetector-", dir=outdir))
    try:
        handles = {key: open(staging / name, "w") for key, name in names.items()}
        try:
            handles["transcripts"].write(
                "transcript_id\tgene_id\tgene_name\tcontig\tstrand\tstart\tend\tn_exons\t"
                "length\texon_starts\texon_ends\n"
            )
            handles["junctions"].write(
                "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
                "intron_start\tintron_end\tintron_length\n"
            )
            handles["skipped"].write("record\treason\n")
            seen_contigs: set[str] = set()
            genes: set[str] = set()
            splice_sites: Counter[str] = Counter()
            intron_lengths: list[int] = []
            for contig, sequence in read_fasta(genome):
                if contig in seen_contigs:
                    raise AnnotationError(f"{genome}: contig {contig} appears more than once")
                seen_contigs.add(contig)
                models = sorted(
                    by_contig.get(contig, ()), key=lambda t: (t.start, t.end, t.transcript_id)
                )
                introns: set[tuple[int, int, str]] = set()
                for transcript in models:
                    if transcript.end > len(sequence):
                        skipped.append((transcript.transcript_id, "exon extends past contig end"))
                        continue
                    spliced = transcript.spliced_sequence(sequence)
                    if len(spliced) != transcript.length:
                        raise AnnotationError(
                            f"{transcript.transcript_id}: spliced sequence length "
                            f"{len(spliced)} does not match exon lengths {transcript.length}"
                        )
                    _write_transcript(handles, transcript, spliced, legacy_tables)
                    mishandled = ":" in transcript.transcript_id or "-" in transcript.gene_id
                    if legacy_tables and len(transcript.exons) > 1 and mishandled:
                        summary.legacy_incompatible_identifiers += 1
                    introns.update(
                        (junction.intron_start, junction.intron_end, transcript.strand)
                        for junction in transcript.junctions
                    )
                    genes.add(transcript.gene_id)
                    summary.transcripts += 1
                    summary.junctions += len(transcript.exons) - 1
                    if len(transcript.exons) > 1:
                        summary.multi_exon_transcripts += 1
                    else:
                        summary.single_exon_transcripts += 1
                for intron_start, intron_end, strand in introns:
                    site = splice_site(sequence, intron_start, intron_end, strand)
                    splice_sites[splice_site_class(site)] += 1
                    intron_lengths.append(intron_end - intron_start + 1)
            for contig in sorted(set(by_contig) - seen_contigs):
                for transcript in by_contig[contig]:
                    skipped.append((transcript.transcript_id, "contig is not in the genome FASTA"))
            if summary.transcripts == 0:
                reasons = Counter(reason for _, reason in skipped)
                message = (
                    "no usable transcripts ("
                    + ", ".join(
                        f"{count} left out: {reason}" for reason, count in reasons.most_common()
                    )
                    + ")."
                )
                if "contig is not in the genome FASTA" in reasons:
                    annotation_contigs = ", ".join(sorted(by_contig)[:5])
                    genome_contigs = ", ".join(sorted(seen_contigs)[:5]) or "none"
                    message += (
                        " Check that contig names match between the annotation (for example "
                        f"{annotation_contigs}) and the genome (for example {genome_contigs})."
                    )
                raise AnnotationError(message)
            for record, reason in sorted(skipped):
                handles["skipped"].write(f"{tsv_text(record)}\t{tsv_text(reason)}\n")
            summary.genome_contigs = len(seen_contigs)
            summary.distinct_introns = len(intron_lengths)
            summary.splice_sites = {site: splice_sites[site] for site in SPLICE_SITE_CLASSES}
            if intron_lengths:
                intron_lengths.sort()
                summary.introns_10bp_or_shorter = sum(length <= 10 for length in intron_lengths)
                summary.intron_length = {
                    "min": intron_lengths[0],
                    "median": statistics.median(intron_lengths),
                    "max": intron_lengths[-1],
                }
            summary.genes = len(genes)
            summary.skipped = dict(sorted(Counter(reason for _, reason in skipped).items()))
            summary.features_without_transcript = len(raw.skipped)
            summary.transcripts_left_out = len(skipped) - len(raw.skipped)
            json.dump(asdict(summary), handles["summary"], indent=2)
            handles["summary"].write("\n")
        finally:
            for handle in handles.values():
                handle.close()
        for path in existing:
            path.unlink()
        published: list[Path] = []
        try:
            for name in names.values():
                os.replace(staging / name, outdir / name)
                published.append(outdir / name)
        except OSError:
            for path in published:
                path.unlink(missing_ok=True)
            raise
    finally:
        shutil.rmtree(staging, ignore_errors=True)
    return summary


def _write_transcript(handles, transcript: Transcript, spliced: bytes, legacy_tables: bool) -> None:
    starts = ",".join(str(start) for start, _ in transcript.exons)
    ends = ",".join(str(end) for _, end in transcript.exons)
    handles["transcripts"].write(
        f"{transcript.transcript_id}\t{transcript.gene_id}\t{tsv_text(transcript.gene_name)}\t"
        f"{transcript.contig}\t{transcript.strand}\t{transcript.start}\t{transcript.end}\t"
        f"{len(transcript.exons)}\t{transcript.length}\t{starts}\t{ends}\n"
    )
    if len(transcript.exons) < 2:
        return
    for junction in transcript.junctions:
        handles["junctions"].write(
            f"{transcript.gene_id}\t{transcript.transcript_id}\t{junction.index}\t"
            f"{junction.position}\t{transcript.contig}\t{transcript.strand}\t"
            f"{junction.intron_start}\t{junction.intron_end}\t{junction.intron_length}\n"
        )
    handles["fasta"].write(
        f">{transcript.transcript_id} gene_id={transcript.gene_id} "
        f"location={transcript.contig}:{transcript.start}-{transcript.end} "
        f"strand={transcript.strand}\n"
    )
    text = spliced.decode()
    for offset in range(0, len(text), _FASTA_WIDTH):
        handles["fasta"].write(text[offset : offset + _FASTA_WIDTH] + "\n")
    if legacy_tables:
        coords, junctions, introns, lengths = _legacy_rows(transcript)
        handles["legacy_coords"].write(coords)
        handles["legacy_junctions"].write(junctions)
        handles["legacy_introns"].write(introns)
        handles["legacy_intronlengths"].writelines(lengths)
