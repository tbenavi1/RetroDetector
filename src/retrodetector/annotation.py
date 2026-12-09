"""Prepare spliced transcripts and exon-junction tables from a genome and an annotation.

Input is a genome FASTA plus a GTF or GFF3 file for any organism. Output is a FASTA of
spliced multi-exon transcripts and tables describing every transcript and exon junction.

Coordinates are 1-based and inclusive throughout. A junction position is the transcript
coordinate of the last base of the upstream exon, in transcript orientation.
"""

from __future__ import annotations

import gzip
import json
import re
import statistics
from collections import Counter, defaultdict
from collections.abc import Iterator
from dataclasses import asdict, dataclass, field
from pathlib import Path
from urllib.parse import unquote

from . import __version__
from .errors import RetroDetectorError
from .outputs import OutputSet, tsv_text


class AnnotationError(RetroDetectorError):
    """The annotation or genome cannot be used as given."""


Interval = tuple[int, int]

_COMPLEMENT = bytes.maketrans(b"ACGTRYKMSWBDHVN", b"TGCAYRMKSWVHDBN")
# Reference sequence names allowed by the SAM specification.
_SAM_NAME = re.compile(r"^[0-9A-Za-z!#$%&+./:;?@^_|~-][0-9A-Za-z!#$%&*+./:;=?@^_|~-]*$")
_GTF_ATTRIBUTE = re.compile(r'\s*([^\s;"]+)\s+(?:"([^"]*)"|([^\s;"]+))\s*;?')
_FASTA_WIDTH = 80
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
    # what the annotation says about the gene and the transcript, "" when it says nothing
    gene_type: str = ""
    transcript_type: str = ""
    # False when the annotation has no transcript feature for this model, and the exons
    # are attached to the gene itself
    explicit_transcript: bool = True
    # the annotation marks the gene as a pseudogene
    pseudogene: bool = False

    @property
    def gene_level_pseudogene(self) -> bool:
        """An exon structure given for a pseudogene, with no transcript in the annotation.

        RefSeq writes non-transcribed pseudogenes this way. The exons describe the
        inferred structure of the gene remnant, and no RNA is claimed to be made from it.
        """
        return self.pseudogene and not self.explicit_transcript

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
    # gene ID -> biotype, and transcript ID -> biotype, where the annotation gives one
    gene_types: dict[str, str] = field(default_factory=dict)
    transcript_types: dict[str, str] = field(default_factory=dict)
    # genes that the annotation marks as pseudogenes
    pseudogenes: set[str] = field(default_factory=set)
    # models whose exons are attached to the gene itself, with no transcript feature
    gene_level: set[str] = field(default_factory=set)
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
    # models with no transcript feature, whose exons are attached to the gene
    gene_level_models: int = 0
    gene_level_pseudogene_models: int = 0
    gene_level_pseudogene_models_multi_exon: int = 0
    gene_level_pseudogenes_in_reference: bool = False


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
    """Read exon records from a GTF file.

    The type of a gene is its ``gene_biotype`` or ``gene_type`` attribute, and the type
    of a transcript its ``transcript_biotype`` or ``transcript_type``. They are looked
    up by ID, so the order of the rows does not matter. The ``gene`` row decides for a
    gene and the ``transcript`` row for a transcript. A file that puts these attributes
    only on other rows, such as the exons, is read from those. A plain ``biotype``
    attribute is used when the qualified one is missing, and only on the ``gene`` or
    ``transcript`` row, where it is clear which feature it describes.
    """
    raw = RawAnnotation()
    # types by ID, from the row that declares the feature and from any other row
    declared_types: dict[str, dict[str, str]] = {"gene": {}, "transcript": {}}
    other_types: dict[str, dict[str, str]] = {"gene": {}, "transcript": {}}
    for number, fields in _feature_lines(path):
        attributes: dict[str, str] = {}
        for match in _GTF_ATTRIBUTE.finditer(fields[8]):
            value = match.group(2) if match.group(2) is not None else match.group(3)
            attributes.setdefault(match.group(1), value)
        transcript_id = attributes.get("transcript_id", "")
        gene_id = attributes.get("gene_id", "")
        gene_type = attributes.get("gene_biotype") or attributes.get("gene_type") or ""
        transcript_type = (
            attributes.get("transcript_biotype") or attributes.get("transcript_type") or ""
        )
        for level, feature_id, feature_type in (
            ("gene", gene_id, gene_type),
            ("transcript", transcript_id, transcript_type),
        ):
            if fields[2] == level:
                # the plain biotype attribute describes the feature of its own row
                feature_type = feature_type or attributes.get("biotype", "")
            if feature_id and feature_type:
                found = declared_types if fields[2] == level else other_types
                found[level].setdefault(feature_id, feature_type)
        if gene_id and attributes.get("pseudo", "").lower() == "true":
            raw.pseudogenes.add(gene_id)
        if fields[2] != "exon":
            continue
        if not transcript_id or not gene_id:
            raise AnnotationError(
                f"{path}, line {number}: exon lacks a gene_id or transcript_id attribute"
            )
        start, end = _coordinates(path, number, fields)
        raw.exons[transcript_id].append((fields[0], start, end, fields[6]))
        raw.genes[transcript_id].add(gene_id)
        if attributes.get("gene_name"):
            raw.gene_names.setdefault(gene_id, attributes["gene_name"])
    raw.gene_types.update({**other_types["gene"], **declared_types["gene"]})
    raw.transcript_types.update({**other_types["transcript"], **declared_types["transcript"]})
    raw.pseudogenes.update(
        gene_id
        for gene_id, gene_type in raw.gene_types.items()
        if _is_pseudogene("", gene_type, "")
    )
    return raw


def _is_gene_feature(feature_type: str) -> bool:
    """Whether a GFF3 feature type names a gene.

    True for ``gene``, for types ending in ``_gene`` such as ``ncRNA_gene``, and for
    ``pseudogene`` and its named kinds, such as ``duplicated_pseudogene``, which all end
    in ``pseudogene``. Transcript types of pseudogenes are named ``pseudogenic_...``.
    """
    kind = feature_type.lower()
    return kind == "gene" or kind.endswith(("_gene", "pseudogene"))


def _is_pseudogene(feature_type: str, gene_type: str, pseudo: str) -> bool:
    """Whether an annotation marks a gene as a pseudogene, in any of the usual ways."""
    return (
        "pseudogene" in feature_type.lower()
        or "pseudogene" in gene_type.lower()
        or pseudo.lower() == "true"
    )


# GFF3 features that are never a gene or a transcript. Their attributes are not kept.
_GFF3_PARTS = frozenset(
    ("exon", "CDS", "five_prime_UTR", "three_prime_UTR", "start_codon", "stop_codon")
)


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

    The feature type of the exons' parent says whether the model has a transcript
    feature. When the parent is a gene (``gene``, ``pseudogene``, or a type ending in
    ``_gene``), the exons hang on the gene and the model has none. Any other parent,
    such as ``mRNA`` or ``transcript``, is a transcript feature, also when it has no gene
    above it.

    The type of a gene is its ``gene_biotype``, ``gene_type``, or ``biotype`` attribute,
    or else its feature type (column 3). The type of a transcript is its
    ``transcript_biotype``, ``transcript_type``, or ``biotype`` attribute, or else its
    feature type. A model without a transcript feature has no transcript type. A
    transcript without a gene above it has no gene type unless it states one.
    """
    raw = RawAnnotation()
    declared: set[str] = set()
    parents: dict[str, set[str]] = defaultdict(set)
    names: dict[str, str] = {}
    # feature ID -> (feature type, gene type, transcript type, plain biotype, pseudo), for
    # genes and transcripts. The plain biotype describes the feature that states it.
    described: dict[str, tuple[str, str, str, str, str]] = {}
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
            if fields[2] not in _GFF3_PARTS:
                described.setdefault(
                    feature_id,
                    (
                        fields[2],
                        unquote(
                            attributes.get("gene_biotype") or attributes.get("gene_type") or ""
                        ),
                        unquote(
                            attributes.get("transcript_biotype")
                            or attributes.get("transcript_type")
                            or ""
                        ),
                        unquote(attributes.get("biotype", "")),
                        attributes.get("pseudo", ""),
                    ),
                )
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
        parent_type, _gene_type, transcript_type, parent_biotype, _pseudo = described.get(
            transcript_id, ("",) * 5
        )
        feature_type, gene_type, _transcript_type, biotype, pseudo = described.get(
            gene_id, ("",) * 5
        )
        if transcript_id == gene_id and not _is_gene_feature(feature_type):
            # a transcript feature with no gene above it. Its feature type and its plain
            # biotype describe the transcript, so the gene type is known only if stated.
            feature_type = biotype = ""
        gene_type = gene_type or biotype or feature_type
        raw.gene_types.setdefault(gene_id, gene_type)
        if _is_pseudogene(feature_type, gene_type, pseudo):
            raw.pseudogenes.add(gene_id)
        if _is_gene_feature(parent_type):
            # the exons hang on a gene: there is no transcript feature
            raw.gene_level.add(transcript_id)
        else:
            raw.transcript_types.setdefault(
                transcript_id, transcript_type or parent_biotype or parent_type
            )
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
                gene_type=raw.gene_types.get(gene_id, ""),
                transcript_type=raw.transcript_types.get(transcript_id, ""),
                explicit_transcript=transcript_id not in raw.gene_level,
                pseudogene=gene_id in raw.pseudogenes,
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
    gene_level_pseudogenes: bool = False,
) -> Summary:
    """Write spliced multi-exon transcripts and junction tables for a genome and annotation.

    The files are written to the new directory ``<outdir>/<prefix>/``, as described in
    ``retrodetector.outputs``. The directory appears only after every transcript has
    been validated, so a failed run leaves nothing behind. The run is refused when that
    directory already holds anything.

    The transcript table lists every usable model. The spliced FASTA and the junction
    table, which are the reference that reads are compared with, hold the multi-exon
    models that can be the source of a retrocopy. A pseudogene whose exons are attached
    to the gene, with no transcript in the annotation, is listed in the transcript table
    and left out of the reference, unless ``gene_level_pseudogenes`` is true.
    """
    genome, annotation, outdir = Path(genome), Path(annotation), Path(outdir)
    suffixes = dict(_CORE_OUTPUTS)
    if legacy_tables:
        suffixes.update(_LEGACY_OUTPUTS)
    with OutputSet(outdir, prefix, suffixes) as handles:
        return _fill_outputs(
            handles, genome, annotation, annotation_format, legacy_tables, gene_level_pseudogenes
        )


def _fill_outputs(
    handles,
    genome: Path,
    annotation: Path,
    annotation_format: str,
    legacy_tables: bool,
    gene_level_pseudogenes: bool = False,
) -> Summary:
    """Parse the annotation, read the genome, and write every staged output."""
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
        gene_level_pseudogenes_in_reference=gene_level_pseudogenes,
    )
    handles["transcripts"].write(
        "transcript_id\tgene_id\tgene_name\tcontig\tstrand\tstart\tend\tn_exons\t"
        "length\texon_starts\texon_ends\tgene_type\ttranscript_type\tmodel\tpseudogene\t"
        "reference\n"
    )
    handles["junctions"].write(
        "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
        "intron_start\tintron_end\tintron_length\tleft_exon_length\tright_exon_length\n"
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
        models = sorted(by_contig.get(contig, ()), key=lambda t: (t.start, t.end, t.transcript_id))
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
            genes.add(transcript.gene_id)
            summary.transcripts += 1
            summary.gene_level_models += not transcript.explicit_transcript
            multi_exon = len(transcript.exons) > 1
            if transcript.gene_level_pseudogene:
                summary.gene_level_pseudogene_models += 1
                summary.gene_level_pseudogene_models_multi_exon += multi_exon
            if not multi_exon:
                reference = "single_exon"
                summary.single_exon_transcripts += 1
            elif transcript.gene_level_pseudogene and not gene_level_pseudogenes:
                reference = "gene_level_pseudogene"
            else:
                reference = "yes"
            _write_transcript(handles, transcript, spliced, legacy_tables, reference)
            if reference != "yes":
                continue
            mishandled = ":" in transcript.transcript_id or "-" in transcript.gene_id
            if legacy_tables and mishandled:
                summary.legacy_incompatible_identifiers += 1
            introns.update(
                (junction.intron_start, junction.intron_end, transcript.strand)
                for junction in transcript.junctions
            )
            summary.junctions += len(transcript.exons) - 1
            summary.multi_exon_transcripts += 1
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
            + ", ".join(f"{count} left out: {reason}" for reason, count in reasons.most_common())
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
    return summary


def _write_transcript(
    handles, transcript: Transcript, spliced: bytes, legacy_tables: bool, reference: str
) -> None:
    """Write one model to the transcript table and, if it is in the reference, to the rest."""
    starts = ",".join(str(start) for start, _ in transcript.exons)
    ends = ",".join(str(end) for _, end in transcript.exons)
    handles["transcripts"].write(
        f"{transcript.transcript_id}\t{transcript.gene_id}\t{tsv_text(transcript.gene_name)}\t"
        f"{transcript.contig}\t{transcript.strand}\t{transcript.start}\t{transcript.end}\t"
        f"{len(transcript.exons)}\t{transcript.length}\t{starts}\t{ends}\t"
        f"{tsv_text(transcript.gene_type)}\t{tsv_text(transcript.transcript_type)}\t"
        f"{'transcript' if transcript.explicit_transcript else 'gene_exons'}\t"
        f"{'yes' if transcript.pseudogene else 'no'}\t{reference}\n"
    )
    if reference != "yes":
        return
    # the two exons that meet at a junction, in transcript order. A very short one cannot
    # be aligned on its own, which is what makes a junction next to it hard to judge.
    ends = [0, *(junction.position for junction in transcript.junctions), transcript.length]
    for number, junction in enumerate(transcript.junctions, start=1):
        handles["junctions"].write(
            f"{transcript.gene_id}\t{transcript.transcript_id}\t{junction.index}\t"
            f"{junction.position}\t{transcript.contig}\t{transcript.strand}\t"
            f"{junction.intron_start}\t{junction.intron_end}\t{junction.intron_length}\t"
            f"{ends[number] - ends[number - 1]}\t{ends[number + 1] - ends[number]}\n"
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
