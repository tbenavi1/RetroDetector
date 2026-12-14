#!/usr/bin/env python3
"""Run specification 020: what the mapped reads of line 335 say at the junction of T09.

An exploratory analysis after the scored run on the lines of Tan et al. 2016. Run 019
found no molecule at the junction that the assay of T09 names, also before the genome
stage. This script asks where the expected reads were lost. It changes nothing of the
result of run 019, which stays zero.

**It reads one gene of one line and says nothing of any other.** The line, the gene,
the two runs, the intron of the assay, the intron that is set beside it, and the three
transcripts with their junction positions are written below and are not arguments.

Four steps, each a command of its own:

``locus``
    Reads the junction table, the spliced transcripts, and the genome, and no read.
    It ends with an error unless the gene is annotated as written here: the three
    transcripts, their junctions at the written positions, and each transcript equal,
    base for base, to its exons in the genome. It writes the place as JSON: the bases
    of the genome from 500 before the gene to 500 after it, the exons of each
    transcript, and the introns of the gene, each as ``target``, ``comparator``, or
    ``other``.

``records --space transcripts`` and ``records --space genome``
    Read SAM records without a header from standard input: the records of the three
    transcripts, or the records of the genome that begin within the place. A record
    of another reference, an unmapped record, and a record without a read group of
    the two runs end the step with an error. Each writes a table with one row for a
    record and an intron. That table has read names and stays on the cluster.

``tables``
    Counts molecules from the two tables and writes what is returned: no read name,
    no base of a read, and no row of another gene. In the reading table and in the
    points table every count of molecules is also made from the primary records
    alone. The screen table goes by all records.

``rows-of-the-gene``
    Reads a table of run 019 whose SHA-256 is given, from its first row to its last,
    and writes the rows of this gene and no other.

**A molecule** is a read group and a read name. It is counted once for an intron,
across both mates, all records, and the three transcripts. Only records count: a place
that the aligner gives in a tag (``XA``, ``SA``) is not read.

**Every record is brought to the coordinates of the genome.** A record on a transcript
is cut at the ends of the exons, so a record that is aligned over a junction becomes
two stretches that lie apart by the intron. The gene is on the forward strand, so the
bases of a record are those of the genome in both mappings.

**The reading of a record at an intron** sets all bases of the record, with the bases
that the aligner clipped softly, against two sequences, without a gap, from the longest
aligned stretch of the record outward:

- *with the intron:* the genome as it is,
- *spliced:* the genome with the intron taken out. The side of the intron that holds
  the longest stretch stays where it is.

``spliced``
    at most ``MISMATCHES`` bases differ from the spliced sequence, and at least
    ``MARGIN`` more from the genome,
``with_intron``
    at most ``MISMATCHES`` differ from the genome, and at least ``MARGIN`` more from
    the spliced sequence,
``cannot_tell``
    one of the two fits, and the other is not worse by ``MARGIN``: the record reaches
    too few bases past the end of the exon,
``neither``
    both differ at more bases,
``no_anchor_in_an_exon``
    the longest stretch lies wholly inside the intron, and bases of the record lie
    past an end of it all the same (``5S40M`` from the first base of the intron).
    No exon holds the record in place, so it is not set against the spliced sequence,
``does_not_reach``
    no base of the record lies past an end of the intron: it lies in one exon, or
    wholly inside the intron,
``no_sequence``
    the record has no bases.

A base ``N`` of a read is not compared and counts as no difference. Hard-clipped
bases are not in the record and are not read. A record with an insertion or a
deletion is read the same way, from its longest stretch. The aligner's choice to
clip or to extend does not enter the reading: a read of a copy that the aligner cut
at the end of the exon still reads as spliced.

**A molecule that reads as spliced is set against the screen of run 019** (``screen``
table). The screen asked for ``OVERHANG`` reference bases of a record on each side of
the junction of a transcript, by where the record begins and ends, and for at most
``MAX_INSERTED`` read bases inserted there. Of the records of the molecule near the
intron, on a transcript that carries the junction, that themselves read as spliced:
one passes, or all fall short on the left, on the right, or on both sides, or have
too many inserted bases, or they differ (``mixed``). A molecule that has such
records of which none reads as spliced, and a molecule with no nearby record on a
transcript that carries the junction, are counted apart. Each molecule is in one of
these, and they add up to the molecules that read as spliced.

The screen is applied to every record on a transcript, at every junction that the
transcript carries, also when no aligned base of the record lies near the intron
(``20M90D25M`` over a junction passes it). A record that passes is counted in the
points table and in the summary wherever it lies. The readings stay with the records
near the intron.

**What is counted beside the reading,** as the records lie (``points`` table): records
near the intron (an aligned base within ``WINDOW`` bases of it) by mapping quality,
records aligned over the junction or over an end of the intron by the shorter side,
records that end exactly at the end of an exon by the bases clipped there, and the
same ends at four places inside the exons, ``COMPARISON`` bases from the intron.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO / "src"))

from retrodetector.cigar import (  # noqa: E402
    clip_lengths,
    junction_window,
    parse_cigar,
    reference_length,
)
from retrodetector.junction_evidence import code_revision  # noqa: E402

# what the analysis is of, fixed before a read is opened
LINE = "335"
RUNS = ("SRR018521", "SRR018522")
GENE = "Dmel_CG3631"
CONTIG = "NT_033777.3"
TARGET = (14880795, 14880957)
COMPARATOR = (14881797, 14881852)
TARGET_JUNCTIONS = {"NM_142141.3": 1152, "NM_169605.3": 1147, "NM_206490.3": 1218}
COMPARATOR_JUNCTIONS = {"NM_142141.3": 1931, "NM_169605.3": 1926, "NM_206490.3": 1997}
REGION = (14878957, 14883131)

WINDOW = 45  # one read length on each side of the intron
FLANK = 500  # bases of the genome that are kept beside the gene
COMPARISON = (90, 135)  # distances of the places inside the exons
MISMATCHES = 2
MARGIN = 3
ENOUGH = 5  # molecules, in the reading of the outcome
# the screen of run 019, with the defaults of the package that the run used
OVERHANG = 10
MAX_INSERTED = 10

READINGS = (
    "spliced_and_with_intron",
    "spliced",
    "with_intron",
    "cannot_tell",
    "neither",
    "no_anchor_in_an_exon",
    "does_not_reach",
    "no_sequence",
)
BOTH = READINGS[0]
SPACES = ("transcripts", "genome", "either")
SCREEN = ("passes", "left_short", "right_short", "both_short", "too_many_inserted")
OF_A_SPLICED_MOLECULE = (
    "a_record_passes",
    *SCREEN[1:],
    "mixed",
    "no_such_record_reads_as_spliced",
    "no_nearby_record_on_a_transcript_with_this_junction",
)
SIDES = ("1-4", "5-9", "10+")
CLIPS = ("no_clip", "1-4", "5-9", "10+")
QUALITIES = ("0", "1-19", "20-59", "60+")
POINTS = (
    "intron",
    "junction",
    "left_end",
    "right_end",
    *(f"{side}_{distance}" for side in ("left", "right") for distance in COMPARISON),
)
RECORD_COLUMNS = (
    "space",
    "run",
    "read_name",
    "mate",
    "flag",
    "primary",
    "mapping_quality",
    "intron",
    "near",
    "reading",
    "differs_from_the_genome",
    "differs_from_the_spliced",
    "bases_on_the_side_that_stays",
    "bases_past_the_intron",
    "screen",
    "counted",
)


class Refused(Exception):
    """An input is not what this analysis was written for."""


def sha256_of(path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for piece in iter(lambda: handle.read(1 << 20), b""):
            digest.update(piece)
    return digest.hexdigest()


def binned(value: int, bins: tuple[str, ...]) -> str:
    """The bin of a count: ``"5-9"`` holds 5 to 9, ``"10+"`` 10 and more, and a name
    without a digit stands for zero."""
    for name in bins:
        if not name[0].isdigit():
            if value == 0:
                return name
        elif name.endswith("+"):
            if value >= int(name[:-1]):
                return name
        elif "-" in name:
            low, high = name.split("-")
            if int(low) <= value <= int(high):
                return name
        elif value == int(name):
            return name
    raise ValueError(f"{value} is in none of {bins}")


def name_of(intron: tuple[int, int]) -> str:
    return f"{CONTIG}:{intron[0]}-{intron[1]}"


# ---------------------------------------------------------------------------- locus


def sequences_of(path, wanted: set[str]) -> dict[str, str]:
    """The named sequences of a FASTA file, in upper case."""
    found: dict[str, list[str]] = {}
    current = None
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in found:
                    raise Refused(f"{path}: {name} is there twice")
                current = found.setdefault(name, []) if name in wanted else None
            elif current is not None:
                current.append(line.strip().upper())
    missing = sorted(wanted - set(found))
    if missing:
        raise Refused(f"{path}: no sequence {', '.join(missing)}")
    return {name: "".join(parts) for name, parts in found.items()}


def tell_apart(one: str, other: str) -> int:
    """From how many bases on two sequences differ at ``MARGIN`` places. 0 when never."""
    differing = 0
    for count, (a, b) in enumerate(zip(one, other, strict=False), start=1):
        differing += a != b
        if differing >= MARGIN:
            return count
    return 0


def locus(options) -> dict:
    rows = []
    with open(options.junctions, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["gene_id"] == GENE:
                rows.append(row)
    if not rows:
        raise Refused(f"{options.junctions}: no junction of {GENE}")
    by_transcript: dict[str, list[dict]] = defaultdict(list)
    for row in rows:
        if row["contig"] != CONTIG or row["strand"] != "+":
            raise Refused(f"{row['transcript_id']} is not on the forward strand of {CONTIG}")
        by_transcript[row["transcript_id"]].append(row)
    if set(by_transcript) != set(TARGET_JUNCTIONS):
        raise Refused(f"the transcripts of {GENE} are {sorted(by_transcript)}")
    sequences = sequences_of(options.transcripts, set(by_transcript))
    contig = sequences_of(options.genome, {CONTIG})[CONTIG]

    transcripts = {}
    introns: dict[tuple[int, int], dict[str, int]] = defaultdict(dict)
    for transcript, its_rows in sorted(by_transcript.items()):
        its_rows.sort(key=lambda row: int(row["junction_index"]))
        exons = []
        position = 1
        start = int(its_rows[0]["intron_start"]) - int(its_rows[0]["left_exon_length"])
        for row in its_rows:
            length = int(row["left_exon_length"])
            if int(row["junction_position"]) != position + length - 1:
                raise Refused(f"{transcript}: junction {row['junction_index']} is out of place")
            if start + length != int(row["intron_start"]):
                raise Refused(f"{transcript}: exon before junction {row['junction_index']}")
            exons.append((position, start, length))
            position += length
            start = int(row["intron_end"]) + 1
            intron = (int(row["intron_start"]), int(row["intron_end"]))
            introns[intron][transcript] = int(row["junction_position"])
        exons.append((position, start, int(its_rows[-1]["right_exon_length"])))
        spliced = "".join(contig[g - 1 : g - 1 + n] for _t, g, n in exons)
        if spliced != sequences[transcript]:
            raise Refused(f"{transcript} is not the sequence of its exons in the genome")
        transcripts[transcript] = {"length": len(spliced), "exons": exons}

    if introns.get(TARGET) != TARGET_JUNCTIONS:
        raise Refused(f"the junctions of the intron of the assay are {introns.get(TARGET)}")
    if introns.get(COMPARATOR) != COMPARATOR_JUNCTIONS:
        raise Refused(f"the junctions of the comparator are {introns.get(COMPARATOR)}")
    first = min(exons[0][1] for exons in (t["exons"] for t in transcripts.values()))
    last = max(e[-1][1] + e[-1][2] - 1 for e in (t["exons"] for t in transcripts.values()))
    if (first - FLANK, last + FLANK) != REGION:
        raise Refused(f"the place is {first - FLANK} to {last + FLANK}, and not {REGION}")

    described = []
    for intron in sorted(introns):
        start, end = intron
        place = {TARGET: "target", COMPARATOR: "comparator"}.get(intron, "other")
        for transcript in introns[intron]:
            exons = transcripts[transcript]["exons"]
            before = next(e for e in exons if e[1] + e[2] == start)
            after = next(e for e in exons if e[1] == end + 1)
            if min(before[2], after[2]) < max(COMPARISON) + WINDOW:
                raise Refused(f"{name_of(intron)}: an exon beside it is too short")
        described.append(
            {
                "intron": name_of(intron),
                "start": start,
                "end": end,
                "length": end - start + 1,
                "place": place,
                "junctions": dict(sorted(introns[intron].items())),
                "first_and_last_two_bases": contig[start - 1 : start + 1] + contig[end - 2 : end],
                # a read must reach this far past the end of an exon to be told apart
                "bases_to_tell_apart_after_the_left_exon": tell_apart(
                    contig[start - 1 : start - 1 + WINDOW], contig[end : end + WINDOW]
                ),
                "bases_to_tell_apart_before_the_right_exon": tell_apart(
                    contig[end - WINDOW : end][::-1], contig[start - 1 - WINDOW : start - 1][::-1]
                ),
            }
        )
    return {
        "line": LINE,
        "runs": list(RUNS),
        "gene_id": GENE,
        "contig": CONTIG,
        "strand": "+",
        "region_start": REGION[0],
        "region_end": REGION[1],
        "region_sequence": contig[REGION[0] - 1 : REGION[1]],
        "transcripts": transcripts,
        "introns": described,
        "window": WINDOW,
        "comparison": list(COMPARISON),
        "junctions_sha256": sha256_of(options.junctions),
        "transcripts_sha256": sha256_of(options.transcripts),
        "genome_sha256": sha256_of(options.genome),
        "code_revision": code_revision(),
    }


def read_locus(path) -> dict:
    with open(path) as handle:
        place = json.load(handle)
    if (place["gene_id"], place["line"], tuple(place["runs"])) != (GENE, LINE, RUNS):
        raise Refused(f"{path} is not the place of this analysis")
    return place


# -------------------------------------------------------------------------- records

Block = tuple[int, int, int]  # index in the bases of the record, reference base, length


def blocks_of(operations, position: int) -> list[Block]:
    """The stretches of a record without a gap, each with the index of its first base
    among the bases that the record gives. Hard-clipped bases are not among them."""
    found = []
    read, reference = 0, position
    for length, code in operations:
        if code in "M=X":
            found.append((read, reference, length))
            read += length
            reference += length
        elif code in "DN":
            reference += length
        elif code in "IS":
            read += length
    return found


def on_the_genome(blocks: list[Block], exons) -> list[Block]:
    """Stretches on a transcript as stretches on the genome, cut at the exon ends."""
    found = []
    for read, reference, length in blocks:
        for transcript_start, genome_start, exon_length in exons:
            low = max(reference, transcript_start)
            high = min(reference + length - 1, transcript_start + exon_length - 1)
            if low <= high:
                found.append(
                    (read + low - reference, genome_start + low - transcript_start, high - low + 1)
                )
    return found


def joined(blocks: list[Block]) -> list[Block]:
    """Stretches that follow each other in the record and in the genome, as one."""
    found: list[Block] = []
    for read, reference, length in blocks:
        if found:
            before = found[-1]
            if before[0] + before[2] == read and before[1] + before[2] == reference:
                found[-1] = (before[0], before[1], before[2] + length)
                continue
        found.append((read, reference, length))
    return found


def reading_of(bases: str, blocks: list[Block], place: dict, start: int, end: int):
    """The reading of a record at an intron, with the bases that differ from the genome
    and from the spliced sequence, and the bases on each side of the cut."""
    if bases == "*":
        return "no_sequence", ".", ".", 0, 0
    sequence = place["region_sequence"]
    first = place["region_start"]
    anchor = max(blocks, key=lambda block: block[2])
    offset = anchor[1] - anchor[0]
    low, high = anchor[1], anchor[1] + anchor[2] - 1
    length = end - start + 1

    def differing(shift) -> int:
        count = 0
        for index, base in enumerate(bases.upper()):
            position = shift(index + offset) - first
            if base != "N" and 0 <= position < len(sequence) and sequence[position] != base:
                count += 1
        return count

    there = [index + offset for index in range(len(bases))]
    ways = []
    if low <= start - 1:  # the left exon stays, and what follows it is the right exon
        stays = sum(position <= start - 1 for position in there)
        past = len(there) - stays
        if stays and past:
            ways.append((differing(lambda p: p if p <= start - 1 else p + length), -past, stays))
    if high >= end + 1:
        stays = sum(position >= end + 1 for position in there)
        past = len(there) - stays
        if stays and past:
            ways.append((differing(lambda p: p if p >= end + 1 else p - length), -past, stays))
    genome = differing(lambda p: p)
    if not ways:
        # the longest stretch lies wholly inside the intron. If bases of the record lie
        # past an end of the intron all the same (clipped ones, or a shorter stretch),
        # there is no exon to hold in place, and the record is counted apart
        inside = start <= low and high <= end
        if inside and (there[0] <= start - 1 or there[-1] >= end + 1):
            return "no_anchor_in_an_exon", genome, ".", 0, 0
        return "does_not_reach", genome, ".", 0, 0
    spliced, past, stays = min(ways)
    past = -past
    if spliced <= MISMATCHES and genome - spliced >= MARGIN:
        reading = "spliced"
    elif genome <= MISMATCHES and spliced - genome >= MARGIN:
        reading = "with_intron"
    elif min(genome, spliced) <= MISMATCHES:
        reading = "cannot_tell"
    else:
        reading = "neither"
    return reading, genome, spliced, stays, past


def screen_of(operations, position: int, junction: int) -> str:
    """What the screen of run 019 says of a record on a transcript at a junction. The
    screen asks for ``OVERHANG`` reference bases of the record on each side, by where the
    record begins and ends, and for at most ``MAX_INSERTED`` read bases inserted there."""
    last = position + reference_length(operations) - 1
    left = position + OVERHANG - 1 <= junction
    right = junction <= last - OVERHANG
    if not left and not right:
        return "both_short"
    if not left:
        return "left_short"
    if not right:
        return "right_short"
    if junction_window(operations, position, junction, OVERHANG).inserted > MAX_INSERTED:
        return "too_many_inserted"
    return "passes"


def counted_at(blocks: list[Block], clips: tuple[int, int], start: int, end: int) -> list[str]:
    """What a record does at the places of an intron, as ``place:measure:bin``."""
    found = []
    for (read, reference, length), following in zip(blocks, blocks[1:], strict=False):
        if reference + length == start and following[1] == end + 1:
            if read + length == following[0]:
                side = binned(min(length, following[2]), SIDES)
                found.append(f"junction:aligned_over_the_junction:{side}")
            else:
                found.append("junction:aligned_over_the_junction_with_inserted_bases:all")
    places = [("left_end", start - 1), ("right_end", end)]
    places += [(f"left_{distance}", start - 1 - distance) for distance in COMPARISON]
    places += [(f"right_{distance}", end + distance) for distance in COMPARISON]
    last = blocks[-1][1] + blocks[-1][2] - 1
    for place, point in places:
        for _read, reference, length in blocks:
            if reference <= point < reference + length - 1:
                side = binned(min(point - reference + 1, reference + length - 1 - point), SIDES)
                found.append(f"{place}:aligned_over:{side}")
        # the end of an exon is on one side only: of the two ends of an intron, a record
        # can end at the left one and begin after the right one
        if last == point and place != "right_end":
            found.append(f"{place}:ends_there:{binned(clips[1], CLIPS)}")
        if blocks[0][1] == point + 1 and place != "left_end":
            found.append(f"{place}:begins_there:{binned(clips[0], CLIPS)}")
    return found


def records(options) -> dict:
    place = read_locus(options.locus)
    exons = {name: t["exons"] for name, t in place["transcripts"].items()}
    introns = [(i["intron"], i["start"], i["end"], i["junctions"]) for i in place["introns"]]
    read = written = 0
    with open(options.out, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(RECORD_COLUMNS)
        for number, line in enumerate(sys.stdin, start=1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 11:
                raise Refused(f"record {number} has {len(fields)} fields")
            name, flag, reference, position, quality, cigar = fields[:6]
            flag, position, quality = int(flag), int(position), int(quality)
            if flag & 4 or cigar == "*":
                raise Refused(f"record {number} is not mapped")
            groups = [tag[5:] for tag in fields[11:] if tag.startswith("RG:Z:")]
            if len(groups) != 1 or groups[0] not in RUNS:
                raise Refused(f"record {number} has the read group {groups}")
            operations = parse_cigar(cigar)
            blocks = blocks_of(operations, position)
            if options.space == "transcripts":
                if reference not in exons:
                    raise Refused(f"record {number} is of {reference}")
                blocks = on_the_genome(blocks, exons[reference])
            elif reference != CONTIG or not REGION[0] <= position <= REGION[1]:
                raise Refused(f"record {number} is at {reference}:{position}")
            blocks = joined(blocks)
            if not blocks:
                raise Refused(f"record {number} has no aligned base")
            read += 1
            clips = clip_lengths(operations)
            for intron, start, end, junctions in introns:
                near = any(
                    b[1] <= end + WINDOW and b[1] + b[2] - 1 >= start - WINDOW for b in blocks
                )
                counted = counted_at(blocks, clips, start, end)
                screen = ""
                if options.space == "transcripts" and reference in junctions:
                    # the screen of run 019 goes by where a record begins and ends, and
                    # not by its aligned bases. So it is applied to every record at every
                    # junction of its transcript, and a record that passes is kept and
                    # counted also when no aligned base of it lies near the intron
                    screen = screen_of(operations, position, junctions[reference])
                    if near or screen == "passes":
                        counted.append(f"junction:screen_of_run_019:{screen}")
                if not near and not counted:
                    continue
                result = ("", ".", ".", 0, 0)
                if near:
                    result = reading_of(fields[9], blocks, place, start, end)
                    counted.append("intron:near:all")
                    counted.append(f"intron:near_by_mapping_quality:{binned(quality, QUALITIES)}")
                    if result[0] == "spliced":
                        side = binned(min(result[3], result[4]), SIDES)
                        counted.append(f"junction:reads_as_spliced_by_shorter_side:{side}")
                writer.writerow(
                    (
                        options.space,
                        groups[0],
                        name,
                        1 if flag & 64 else 2 if flag & 128 else 0,
                        flag,
                        "no" if flag & 0x900 else "yes",
                        quality,
                        intron,
                        "yes" if near else "no",
                        *result,
                        screen,
                        ";".join(counted),
                    )
                )
                written += 1
    return {
        "step": "records",
        "space": options.space,
        "records_read": read,
        "rows_written": written,
        "locus_sha256": sha256_of(options.locus),
        "records_table_sha256": sha256_of(options.out),
        "code_revision": code_revision(),
    }


# --------------------------------------------------------------------------- tables


def measures() -> list[tuple[str, str, tuple[str, ...]]]:
    """Every place, measure, and bin of the points table, in its order."""
    found = [
        ("intron", "near", ("all",)),
        ("intron", "near_by_mapping_quality", QUALITIES),
        ("junction", "aligned_over_the_junction", SIDES),
        ("junction", "aligned_over_the_junction_with_inserted_bases", ("all",)),
        ("junction", "reads_as_spliced_by_shorter_side", SIDES),
        ("junction", "screen_of_run_019", SCREEN),
    ]
    for point in POINTS[2:]:
        found.append((point, "aligned_over", SIDES))
        if point != "right_end":
            found.append((point, "ends_there", CLIPS))
        if point != "left_end":
            found.append((point, "begins_there", CLIPS))
    return found


def of_a_molecule(readings: set[str]) -> str:
    if {"spliced", "with_intron"} <= readings:
        return BOTH
    return next(reading for reading in READINGS if reading in readings)


def molecules_of(rows: list[dict]) -> dict[tuple[str, str], tuple[str, int]]:
    """For rows of one intron: the reading of each molecule, and the mapping quality of
    its best record of that reading."""
    by_molecule: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in rows:
        by_molecule[row["run"], row["read_name"]].append(row)
    found = {}
    for molecule, its in by_molecule.items():
        reading = of_a_molecule({row["reading"] for row in its})
        wanted = {"spliced", "with_intron"} if reading == BOTH else {reading}
        best = max(int(row["mapping_quality"]) for row in its if row["reading"] in wanted)
        found[molecule] = (reading, best)
    return found


def rows_near(rows: list[dict], space: str, intron: str) -> list[dict]:
    return [
        row
        for row in rows
        if row["intron"] == intron and row["near"] == "yes" and space in (row["space"], "either")
    ]


def readings_counted(rows: list[dict], introns) -> Counter:
    """Molecules by mapping, intron, run, reading, and mapping quality, from these rows
    and no others. It is called once with every row and once with the primary ones."""
    counted: Counter = Counter()
    for space in SPACES:
        for intron in introns:
            for (run, _name), (reading, best) in molecules_of(
                rows_near(rows, space, intron)
            ).items():
                for a_run in (run, "all"):
                    for quality in ("all", binned(best, QUALITIES)):
                        counted[space, intron, a_run, reading, quality] += 1
    return counted


def of_the_screen(rows: list[dict]) -> str:
    """How the records of one molecule that reads as spliced fared in the screen of run
    019, from its rows on the transcripts at one intron."""
    on_transcripts = [row for row in rows if row["space"] == "transcripts" and row["screen"]]
    if not on_transcripts:
        return "no_nearby_record_on_a_transcript_with_this_junction"
    found = {row["screen"] for row in on_transcripts if row["reading"] == "spliced"}
    if not found:
        return "no_such_record_reads_as_spliced"
    if "passes" in found:
        return "a_record_passes"
    return found.pop() if len(found) == 1 else "mixed"


def write_table(path: Path, header: tuple[str, ...], rows: list[tuple]) -> None:
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def tables(options) -> dict:
    place = read_locus(options.locus)
    introns = {i["intron"]: i["place"] for i in place["introns"]}
    rows = []
    of_the_tables = []
    for path in options.records:
        with open(path, newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if tuple(reader.fieldnames or ()) != RECORD_COLUMNS:
                raise Refused(f"{path} is not a table of the records step")
            its = list(reader)
        of_the_tables.append({row["space"] for row in its})
        rows.extend(its)
    # one table of each mapping. A mapping without any record of the gene has no row
    if any(len(spaces) > 1 for spaces in of_the_tables) or (
        of_the_tables[0] and of_the_tables[0] == of_the_tables[1]
    ):
        raise Refused("the two tables are not one of each mapping")
    for row in rows:
        if row["intron"] not in introns or row["run"] not in RUNS:
            raise Refused(f"a row is of {row['intron']} and {row['run']}")
    outdir = Path(options.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    every_run = (*RUNS, "all")

    # the reading: molecules from every record, and again from the primary records alone
    every = readings_counted(rows, introns)
    primary = readings_counted([row for row in rows if row["primary"] == "yes"], introns)
    records: Counter = Counter()
    for space in SPACES:
        for intron in introns:
            for row in rows_near(rows, space, intron):
                for run in (row["run"], "all"):
                    for quality in ("all", binned(int(row["mapping_quality"]), QUALITIES)):
                        records[space, intron, run, row["reading"], quality] += 1
    reading_rows = []
    for space in SPACES:
        for intron, where in introns.items():
            for run in every_run:
                for reading in READINGS:
                    for quality in ("all", *QUALITIES):
                        key = (space, intron, run, reading, quality)
                        reading_rows.append(
                            (space, where, intron, run, reading, quality)
                            + (every[key], primary[key], records[key])
                        )
    write_table(
        outdir / "t09.reading.tsv",
        ("space", "place", "intron", "run", "reading", "mapping_quality")
        + ("molecules", "molecules_from_primary_records_alone", "records"),
        reading_rows,
    )

    # what the records do at the places of each intron
    point_rows = []
    for space in SPACES[:2]:
        for intron, where in introns.items():
            for run in every_run:
                seen: dict[str, list[dict]] = defaultdict(list)
                for row in rows:
                    if (row["space"], row["intron"]) == (space, intron):
                        if run in (row["run"], "all"):
                            for entry in filter(None, row["counted"].split(";")):
                                seen[entry].append(row)
                for point, measure, bins in measures():
                    for name in bins:
                        its = seen.get(f"{point}:{measure}:{name}", [])
                        first = [r for r in its if r["primary"] == "yes"]
                        point_rows.append(
                            (space, where, intron, point, run, measure, name)
                            + (
                                len({(r["run"], r["read_name"]) for r in its}),
                                len({(r["run"], r["read_name"]) for r in first}),
                                len(its),
                                len(its) - len(first),
                            )
                        )
    write_table(
        outdir / "t09.points.tsv",
        ("space", "place", "intron", "point", "run", "measure", "bin")
        + ("molecules", "molecules_by_a_primary_record", "records", "records_not_primary"),
        point_rows,
    )

    # the molecules that read as spliced, set against the screen of run 019
    screen_rows = []
    for intron, where in introns.items():
        its = rows_near(rows, "either", intron)
        by_molecule: dict[tuple[str, str], list[dict]] = defaultdict(list)
        for row in its:
            by_molecule[row["run"], row["read_name"]].append(row)
        fared: Counter = Counter()
        for molecule, (reading, _best) in molecules_of(its).items():
            if reading in ("spliced", BOTH):
                for run in (molecule[0], "all"):
                    fared[run, reading, of_the_screen(by_molecule[molecule])] += 1
        for run in every_run:
            for reading in ("spliced", BOTH):
                counts = [fared[run, reading, how] for how in OF_A_SPLICED_MOLECULE]
                if sum(counts) != every["either", intron, run, reading, "all"]:
                    raise Refused(f"{intron}: the molecules of the screen do not add up")
                for how, molecules in zip(OF_A_SPLICED_MOLECULE, counts, strict=True):
                    screen_rows.append((where, intron, run, reading, how, molecules))
    write_table(
        outdir / "t09.screen.tsv",
        ("place", "intron", "run", "reading", "in_the_screen_of_run_019", "molecules"),
        screen_rows,
    )

    of_the_place = {where: intron for intron, where in introns.items() if where != "other"}

    def molecules(where: str, reading: str, run: str = "all") -> int:
        return every["either", of_the_place[where], run, reading, "all"]

    # the outcome goes by molecules with one reading. A molecule that reads both ways
    # opens no gate, and it keeps the outcome from saying that nothing read as spliced
    spliced, both = molecules("target", "spliced"), molecules("target", BOTH)
    if molecules("comparator", "spliced") < ENOUGH:
        outcome = "unresolved_few_spliced_at_the_comparator"
    elif molecules("target", "with_intron") < ENOUGH:
        outcome = "unresolved_few_with_the_intron_at_the_assay_junction"
    elif spliced >= ENOUGH:
        outcome = "molecules_met_the_spliced_criterion"
    elif spliced or both:
        outcome = "unresolved_few_or_conflicting_spliced_readings"
    else:
        outcome = "no_record_met_the_spliced_criterion"
    passing = [
        row
        for row in rows
        if (row["space"], row["intron"], row["screen"])
        == ("transcripts", of_the_place["target"], "passes")
    ]
    return {
        "step": "tables",
        "line": LINE,
        "gene_id": GENE,
        "outcome": outcome,
        "the_result_of_run_019_is_unchanged": True,
        "enough_molecules": ENOUGH,
        "mismatches_allowed": MISMATCHES,
        "margin": MARGIN,
        "molecules_in_either_mapping": {
            where: {
                run: {
                    "spliced_alone": molecules(where, "spliced", run),
                    "with_intron_alone": molecules(where, "with_intron", run),
                    BOTH: molecules(where, BOTH, run),
                    "spliced_with_those_that_read_both_ways": molecules(where, "spliced", run)
                    + molecules(where, BOTH, run),
                    "with_intron_with_those_that_read_both_ways": molecules(
                        where, "with_intron", run
                    )
                    + molecules(where, BOTH, run),
                }
                for run in every_run
            }
            for where in ("target", "comparator")
        },
        # run 019 counted no molecule at the junction of the assay. A record that passes
        # its screen there is a disagreement with that zero, to be reported and reviewed
        "at_the_assay_junction_passing_the_screen_of_run_019": {
            "records": len(passing),
            "molecules": len({(row["run"], row["read_name"]) for row in passing}),
        },
        "agrees_with_the_zero_of_run_019": not passing,
        "records_tables_sha256": {str(path): sha256_of(path) for path in options.records},
        "locus_sha256": sha256_of(options.locus),
        "reading_table_sha256": sha256_of(outdir / "t09.reading.tsv"),
        "points_table_sha256": sha256_of(outdir / "t09.points.tsv"),
        "screen_table_sha256": sha256_of(outdir / "t09.screen.tsv"),
        "code_revision": code_revision(),
    }


def rows_of_the_gene(options) -> dict:
    found = sha256_of(options.table)
    if found != options.sha256:
        raise Refused(f"{options.table} has the SHA-256 {found}")
    kept = 0
    with open(options.table, newline="") as source, open(options.out, "w", newline="") as out:
        reader = csv.reader(source, delimiter="\t")
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        header = next(reader)
        column = header.index("gene_id")
        writer.writerow(header)
        for row in reader:
            if row[column] == GENE:
                writer.writerow(row)
                kept += 1
    return {
        "step": "rows-of-the-gene",
        "table_sha256": found,
        "rows_of_the_gene": kept,
        "rows_table_sha256": sha256_of(options.out),
        "code_revision": code_revision(),
    }


def main(arguments=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    steps = parser.add_subparsers(dest="step", required=True)
    step = steps.add_parser("locus")
    step.add_argument("--junctions", required=True)
    step.add_argument("--transcripts", required=True)
    step.add_argument("--genome", required=True)
    step.add_argument("--out", required=True)
    step = steps.add_parser("records")
    step.add_argument("--space", required=True, choices=("transcripts", "genome"))
    step.add_argument("--locus", required=True)
    step.add_argument("--out", required=True)
    step = steps.add_parser("tables")
    step.add_argument("--locus", required=True)
    step.add_argument("--records", required=True, nargs=2)
    step.add_argument("--outdir", required=True)
    step = steps.add_parser("rows-of-the-gene")
    step.add_argument("--table", required=True)
    step.add_argument("--sha256", required=True)
    step.add_argument("--out", required=True)
    options = parser.parse_args(arguments)
    try:
        if options.step == "locus":
            summary = locus(options)
            out = Path(options.out)
        else:
            summary = {
                "records": records,
                "tables": tables,
                "rows-of-the-gene": rows_of_the_gene,
            }[options.step](options)
            out = (
                Path(options.outdir) / "t09.summary.json"
                if options.step == "tables"
                else Path(str(options.out) + ".summary.json")
            )
    except Refused as refusal:
        print(f"refused: {refusal}", file=sys.stderr)
        return 1
    with open(out, "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    if options.step == "tables":
        print(summary["outcome"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
