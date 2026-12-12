"""The workflow's short-read stage on simulated read pairs, and how its output is scored.

Used by the ``short_read_run`` fixture and by the report script
``docs/dev/benchmarks/short_read_simulation.py``, so that the tests and the published
table come from the same code.

The stage is run as the workflow runs it: bwa mem to the spliced transcripts with the
workflow's options and to the genome with the defaults, ``samtools view -F 4``, sort, and
index, and then the three unmodified workflow scripts with the default thresholds.
"""

from __future__ import annotations

import os
import re
import runpy
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace

from retrodetector import simulate
from retrodetector.annotation import prepare_annotation
from retrodetector.simulate import Scenario, simulate_short_reads, write_simulation

LEGACY_SCRIPTS = Path(__file__).resolve().parents[1] / "workflow/scripts"
# the workflow's defaults: bases an alignment must cover on each side of a junction, the
# inserted bases it may have there, and the reads a junction needs to be called
OVERHANG = 10
MAX_INSERTIONS = 10
READ_SUPPORT = 10
# the short-read settings of workflow/rules/common.smk: matching bases each mate needs to
# be treated as part of a pair, the distance between the mates on the transcript that
# counts as a pair, and the distance on the genome from which a pair that spans a
# junction between its mates is "strong". A junction needs STRONG_SUPPORT strong reads.
SHORT_MIN_MATCHING = 30
SHORT_TRANSCRIPT_TLEN = (215, 485)
STRONG_GENOME_TLEN = 1000
STRONG_SUPPORT = 1
# rule bwa_mem_transcriptome_short. The genome is mapped with bwa mem's defaults.
TRANSCRIPT_BWA_OPTIONS = ("-B", "3", "-D", "0.0", "-X", "10.0", "-h", "1000")
TOOLS = ("bwa", "samtools")

# the event labels of the simulation panel, by what the reference holds for the parent
ABSENT_FROM_REFERENCE = (
    "nonref_hom_full",
    "nonref_het_full",
    "nonref_het_5prime_truncated",
    "nonref_het_3prime_truncated",
    "nonref_het_near_parent",
)
IN_REFERENCE = ("ref_full_forward", "ref_full_reverse")
SHARED_PARENT = ("two_copies_ref", "two_copies_nonref")
INTRON_DELETION = "control_intron_deletion"
# junction groups of the report, with what each one holds
GROUPS = {
    "absent_no_reference_copy": "junctions of a copy that is absent from the reference, "
    "of a parent with no copy in the reference",
    "in_reference": "junctions of a copy that is in the reference, of a parent with no other copy",
    "shared_parent": "junctions of a parent with one copy in the reference and one absent "
    "from it. A call cannot tell the two copies apart.",
    "intron_deletion": "the junction of the control whose intron is deleted at the parent",
    "no_copy": "every other junction of the annotation. No copy in the sample lacks its intron.",
}


def missing_tools() -> list[str]:
    return [tool for tool in TOOLS if shutil.which(tool) is None]


@contextmanager
def _working_directory(path: Path):
    before = Path.cwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(before)


def _run_snakemake_script(name: str, workdir: Path, **snakemake) -> None:
    """Run a workflow script that reads its inputs from a ``snakemake`` object."""
    with _working_directory(workdir):
        runpy.run_path(
            str(LEGACY_SCRIPTS / name), init_globals={"snakemake": SimpleNamespace(**snakemake)}
        )


def tool_version(command: list[str], line_start: str) -> str:
    # bytes, because the build details that samtools prints are not always UTF-8
    done = subprocess.run(command, capture_output=True)
    for line in (done.stdout + done.stderr).decode(errors="replace").splitlines():
        if line.startswith(line_start):
            return line.strip()
    return "unknown"


def versions() -> dict[str, str]:
    return {
        "bwa": tool_version(["bwa"], "Version:"),
        "samtools": tool_version(["samtools", "--version"], "samtools"),
        "htslib": tool_version(["samtools", "--version"], "Using htslib"),
    }


def _map(work: Path, reference: str, options: tuple[str, ...], reads, name: str) -> None:
    """bwa mem, then the workflow's conversion: mapped records only, sorted, indexed."""

    def run(*command: str, **arguments) -> None:
        done = subprocess.run(command, cwd=work, stderr=subprocess.PIPE, **arguments)
        if done.returncode:
            last_lines = done.stderr.decode(errors="replace").splitlines()[-5:]
            raise RuntimeError(
                f"{' '.join(command)} ended with status {done.returncode}:\n"
                + "\n".join(last_lines)
            )

    run("bwa", "index", reference)
    with open(work / f"{name}.sam", "wb") as sam:
        # one thread: bwa mem estimates the insert size per batch of reads, and the batch
        # grows with the number of threads
        run("bwa", "mem", *options, "-t", "1", reference, *map(str, reads), stdout=sam)
    run("samtools", "view", "-F", "4", "-b", "-o", f"{name}.bam", f"{name}.sam")
    run("samtools", "sort", "-o", f"{name}.sorted.bam", f"{name}.bam")
    run("samtools", "index", f"{name}.sorted.bam")


def fragment_junctions(simulation, first_mate) -> tuple:
    """The junctions without their intron that the whole fragment of a pair covers.

    Counted as for a single read: ``left`` and ``right`` are the transcript bases of the
    copy that the fragment holds on each side of the junction. Bases of the fragment
    that lie outside the copy do not count.
    """
    start, end = first_mate.fragment
    if first_mate.source == "cdna":
        transcript = next(t for t in simulation.transcripts if t.transcript_id == first_mate.contig)
        return simulate._cdna_junctions_spanned(transcript, start, end)
    return simulate._junctions_spanned(
        simulation, first_mate.haplotype, first_mate.contig, start, end
    )


def spanning_pairs(simulation, pairs):
    """Pairs that carry a junction without its intron, per (transcript, junction index).

    ``by_mate`` holds the pairs in which one mate covers at least OVERHANG transcript
    bases on each side of the junction. ``by_fragment`` holds the pairs whose fragment
    does, which adds the pairs with the junction in the part between the mates that
    neither of them sequences. Both are keyed by origin: an event ID, or "cdna".
    """
    by_mate = defaultdict(lambda: defaultdict(set))
    by_fragment = defaultdict(lambda: defaultdict(set))
    for name, mates in pairs.items():
        for mate in mates:
            for junction in mate.junctions:
                if min(junction.left, junction.right) >= OVERHANG:
                    where = (junction.transcript_id, junction.index)
                    by_mate[where][junction.origin].add(name)
        for junction in fragment_junctions(simulation, mates[0]):
            if min(junction.left, junction.right) >= OVERHANG:
                where = (junction.transcript_id, junction.index)
                by_fragment[where][junction.origin].add(name)
    return (
        {where: dict(origins) for where, origins in by_mate.items()},
        {where: dict(origins) for where, origins in by_fragment.items()},
    )


SECOND = ".b"  # the end of the name of a second transcript


def add_second_transcripts(gtf: Path, out: Path) -> int:
    """Write the annotation again with a second transcript for every gene of three or
    more exons: the same exons without the first one in the genome. It shares every
    intron of the gene but one. Returns the number of transcripts added.

    The simulation knows nothing of the second transcripts. Reads and copies are those
    of the first one.
    """
    lines = gtf.read_text().splitlines()
    exons: dict[str, list[str]] = defaultdict(list)
    for line in lines:
        fields = line.split("\t")
        if len(fields) > 8 and fields[2] == "exon":
            exons[re.search(r'transcript_id "([^"]+)"', fields[8]).group(1)].append(line)
    added = 0
    for name, of_transcript in exons.items():
        if len(of_transcript) < 3:
            continue
        ordered = sorted(of_transcript, key=lambda line: int(line.split("\t")[3]))
        lines += [
            line.replace(f'transcript_id "{name}"', f'transcript_id "{name}{SECOND}"')
            for line in ordered[1:]
        ]
        added += 1
    out.write_text("\n".join(lines) + "\n")
    return added


# other forms of a gene, each one change away from the transcript that the simulator
# made: the bases by which an exon is longer or shorter at a junction, and the lengths
# of an exon that is added inside an intron. A gene takes one of each by its number.
ALTERNATE_SHIFTS = (3, 6)
ALTERNATE_EXONS = (6, 12, 20, 30)
ALTERNATE_KINDS = ("longer_exon", "shorter_exon", "extra_exon")
# an added exon leaves this much of the intron on each side of it, which is more than
# the insertion allowance, so that the two new introns are informative
_ALTERNATE_FLANK = 15


def add_alternates(gtf: Path, out: Path) -> list[dict]:
    """Write the annotation again with up to three more transcripts for every gene.

    Each differs from the gene's transcript at one place, by genome position:

    ``<name>.longer``
        the second exon begins 3 or 6 bases earlier, in the first intron. A read of a
        copy of the gene lacks those bases, which a record on this transcript shows as
        a deletion that begins at the junction.
    ``<name>.shorter``
        the second exon begins 3 or 6 bases later. A read of a copy has those bases,
        which a record on this transcript shows as read bases inserted at the junction.
    ``<name>.extra``
        an exon of 6, 12, 20, or 30 bases is added in the middle of the last intron.
        A read of a copy lacks it, which a record on this transcript shows as a
        deletion over the whole exon, from one of its junctions to the other. Left out
        when the intron is too short to leave 15 bases on each side.

    The simulation knows nothing of them. Reads and copies are those of the first
    transcript, so **no copy holds a junction that only one of these has.** Returns one
    entry for each new intron: the gene, the transcript, the kind, the size, the intron
    (contig, first base, last base), and the intron of the first transcript that it
    was made from.
    """
    lines = gtf.read_text().splitlines()
    exons: dict[str, list[list[str]]] = defaultdict(list)
    for line in lines:
        fields = line.split("\t")
        if len(fields) > 8 and fields[2] == "exon":
            exons[re.search(r'transcript_id "([^"]+)"', fields[8]).group(1)].append(fields)
    made = []

    def write(name: str, suffix: str, rows: list[list[str]]) -> str:
        new = f"{name}.{suffix}"
        for fields in rows:
            attributes = fields[8].replace(f'transcript_id "{name}"', f'transcript_id "{new}"')
            lines.append("\t".join([*fields[:8], attributes]))
        return new

    def moved(fields: list[str], start: int, end: int) -> list[str]:
        return [*fields[:3], str(start), str(end), *fields[5:]]

    for number, (name, of_transcript) in enumerate(exons.items()):
        ordered = sorted(of_transcript, key=lambda fields: int(fields[3]))
        if len(ordered) < 2:
            continue
        gene = re.search(r'gene_id "([^"]+)"', ordered[0][8]).group(1)
        contig = ordered[0][0]
        spans = [(int(fields[3]), int(fields[4])) for fields in ordered]
        first = (contig, spans[0][1] + 1, spans[1][0] - 1)
        shift = ALTERNATE_SHIFTS[number % len(ALTERNATE_SHIFTS)]
        for kind, by in (("longer_exon", -shift), ("shorter_exon", shift)):
            rows = [*ordered]
            rows[1] = moved(ordered[1], spans[1][0] + by, spans[1][1])
            new = write(name, kind.split("_")[0], rows)
            made.append(
                {
                    "gene_id": gene,
                    "transcript_id": new,
                    "kind": kind,
                    "size": shift,
                    "intron": (contig, first[1], spans[1][0] + by - 1),
                    "made_from": first,
                }
            )
        length = ALTERNATE_EXONS[number % len(ALTERNATE_EXONS)]
        last = (contig, spans[-2][1] + 1, spans[-1][0] - 1)
        room = last[2] - last[1] + 1 - length
        if room < 2 * _ALTERNATE_FLANK:
            continue
        start = last[1] + room // 2
        rows = [*ordered[:-1], moved(ordered[-1], start, start + length - 1), ordered[-1]]
        new = write(name, "extra", rows)
        for intron in ((contig, last[1], start - 1), (contig, start + length, last[2])):
            made.append(
                {
                    "gene_id": gene,
                    "transcript_id": new,
                    "kind": "extra_exon",
                    "size": length,
                    "intron": intron,
                    "made_from": last,
                }
            )
    out.write_text("\n".join(lines) + "\n")
    return made


# the bases by which one end of an intron is moved in another form of the gene, and the
# four ways to move it, by genome position
SHIFTED_BY = (1, 2, 4, 8)
SHIFTED_KINDS = ("start_minus", "start_plus", "end_minus", "end_plus")
SHIFTED = "shifted"


def add_shifted_forms(gtf: Path, out: Path) -> list[dict]:
    """Write the annotation again with sixteen more transcripts for every gene of two
    or more exons. Each has the first intron of the gene, by genome position, with one
    of its ends moved by 1, 2, 4, or 8 bases:

    ``<name>.start_minus<N>``, ``<name>.start_plus<N>``
        the intron begins N bases earlier or later: the exon before it in the genome
        is N bases shorter or longer.
    ``<name>.end_minus<N>``, ``<name>.end_plus<N>``
        the intron ends N bases earlier or later: the exon after it is N bases longer
        or shorter.

    Where the form has more bases than the gene's transcript (``start_plus`` and
    ``end_minus``), a read of a copy lacks them. Where it has fewer, the read has bases
    that the form lacks. The simulation knows nothing of the forms, so **no copy holds
    a junction that only one of these has.** Returns one entry for each new intron, as
    ``add_alternates`` does: the gene, the transcript, the kind, the size, the intron,
    and the intron of the first transcript that it was made from.
    """
    lines = gtf.read_text().splitlines()
    exons: dict[str, list[list[str]]] = defaultdict(list)
    for line in lines:
        fields = line.split("\t")
        if len(fields) > 8 and fields[2] == "exon":
            exons[re.search(r'transcript_id "([^"]+)"', fields[8]).group(1)].append(fields)
    made = []
    for name, of_transcript in exons.items():
        ordered = sorted(of_transcript, key=lambda fields: int(fields[3]))
        if len(ordered) < 2:
            continue
        gene = re.search(r'gene_id "([^"]+)"', ordered[0][8]).group(1)
        contig = ordered[0][0]
        before, after = (int(ordered[0][3]), int(ordered[0][4])), int(ordered[1][3])
        first = (contig, before[1] + 1, after - 1)
        for kind in SHIFTED_KINDS:
            for size in SHIFTED_BY:
                by = size if kind.endswith("plus") else -size
                start, end = first[1] + by * kind.startswith("start"), first[2]
                end += by * kind.startswith("end")
                new = f"{name}.{kind}{size}"
                rows = [*ordered]
                rows[0] = [*ordered[0][:4], str(start - 1), *ordered[0][5:]]
                rows[1] = [*ordered[1][:3], str(end + 1), *ordered[1][4:]]
                for fields in rows:
                    attributes = fields[8].replace(
                        f'transcript_id "{name}"', f'transcript_id "{new}"'
                    )
                    lines.append("\t".join([*fields[:8], attributes]))
                made.append(
                    {
                        "gene_id": gene,
                        "transcript_id": new,
                        "kind": kind,
                        "size": size,
                        "intron": (contig, start, end),
                        "made_from": first,
                    }
                )
    out.write_text("\n".join(lines) + "\n")
    return made


def map_reads(
    root: Path,
    seed: int,
    second_transcripts: bool = False,
    transcript_options: tuple[str, ...] = TRANSCRIPT_BWA_OPTIONS,
    alternates: bool | str = False,
    **scenario,
) -> SimpleNamespace:
    """Simulate one sample at the default 30x and map its read pairs. The slow part.

    ``scenario`` changes the simulation, as ``short_read_length=76`` does. With
    ``second_transcripts`` the annotation that the reads are mapped to has a second
    transcript for the genes of three or more exons (``add_second_transcripts``).
    ``transcript_options`` are the options of ``bwa mem`` for the transcripts, which are
    the workflow's unless others are given. With ``alternates`` the annotation has the
    other forms of ``add_alternates``, or those of ``add_shifted_forms`` when it is
    ``"shifted"``, and what was added is in ``alternates`` of the result.
    """
    if alternates and second_transcripts:
        raise ValueError("second_transcripts and alternates are two annotations")
    # absolute, because bwa and samtools run inside the work directory
    root = Path(root).resolve()
    simulation = write_simulation(Scenario(seed=seed, long_depth=0, **scenario), root / "sim")
    annotation = root / "sim/annotation.gtf"
    if second_transcripts:
        annotation = root / "sim/annotation.second_transcripts.gtf"
        add_second_transcripts(root / "sim/annotation.gtf", annotation)
    added: list[dict] = []
    if alternates == SHIFTED:
        annotation = root / "sim/annotation.shifted.gtf"
        added = add_shifted_forms(root / "sim/annotation.gtf", annotation)
    elif alternates:
        annotation = root / "sim/annotation.alternates.gtf"
        added = add_alternates(root / "sim/annotation.gtf", annotation)
    prepare_annotation(root / "sim/reference.fa", annotation, root / "ref", legacy_tables=True)
    work = root / "work"
    work.mkdir()
    reads = [root / f"sim/reads.short_R{mate}.fastq.gz" for mate in (1, 2)]
    shutil.copy(root / "ref/annotation/annotation.multiexon.fa", work / "transcripts.fa")
    shutil.copy(root / "sim/reference.fa", work / "genome.fa")
    _map(work, "transcripts.fa", transcript_options, reads, "transcripts")
    _map(work, "genome.fa", (), reads, "genome")
    legacy = root / "ref/annotation"
    _run_snakemake_script(
        "find_short_alignments_overlapping_genes.py",
        work,
        wildcards=SimpleNamespace(ref="simulated", sample="sample"),
        input=[
            str(legacy / "annotation.legacy.coords.tsv"),
            "genome.sorted.bam",
            "genome.sorted.bam.bai",
        ],
        output=["parent_reads.tsv"],
    )
    (work / "no_parent_reads.tsv").write_text("")
    pairs = {mates[0].name: mates for mates in simulate_short_reads(simulation)}
    by_mate, by_fragment = spanning_pairs(simulation, pairs)
    return SimpleNamespace(
        seed=seed,
        simulation=simulation,
        root=root,
        work=work,
        legacy=legacy,
        pairs=pairs,
        mate_spanning=by_mate,
        spanning=by_fragment,
        alternates=added,
    )


def junction_evidence(base: SimpleNamespace, parent_filter: bool = True) -> SimpleNamespace:
    """The junction script and the summary script on mapped reads.

    ``parent_filter=False`` gives the junction script an empty table of reads that map
    to the parent gene, which switches that filter off and changes nothing else.
    """
    work, legacy = base.work, base.legacy
    tag = "filtered" if parent_filter else "unfiltered"
    alignments = subprocess.run(
        ["samtools", "view", "-h", "transcripts.sorted.bam"],
        check=True,
        cwd=work,
        capture_output=True,
    ).stdout
    subprocess.run(
        [
            sys.executable,
            str(LEGACY_SCRIPTS / "find_retrogene_alignments_short.py"),
            *map(str, (OVERHANG, MAX_INSERTIONS, SHORT_MIN_MATCHING, *SHORT_TRANSCRIPT_TLEN)),
            str(legacy / "annotation.legacy.junctions.tsv"),
            str(legacy / "annotation.legacy.intronlengths.tsv"),
            "parent_reads.tsv" if parent_filter else "no_parent_reads.tsv",
            f"{tag}.spanning.sam",
            f"{tag}.spanned.tsv",
        ],
        check=True,
        cwd=work,
        input=alignments,
    )
    summaries = [
        f"{tag}.{kind}.{table}.tsv"
        for kind in ("all", "no_non_overlapping", "no_alternate")
        for table in ("coverage", "numspanned")
    ]
    _run_snakemake_script(
        "summarize_spanned_junctions_short.py",
        work,
        input=[str(legacy / "annotation.legacy.junctions.tsv"), f"{tag}.spanned.tsv"],
        output=summaries,
        params=SimpleNamespace(
            short_read_strong_spanning_alignment_expected_genomic_insertion_size_threshold=(
                STRONG_GENOME_TLEN
            ),
            read_support=READ_SUPPORT,
            junction_strong_short_read_support_threshold=STRONG_SUPPORT,
        ),
    )
    simulation = base.simulation
    index_at = {
        (t.transcript_id, junction.position): junction.index
        for t in simulation.transcripts
        for junction in t.junctions
    }
    # per (transcript, junction index) and reported read name: how the pair supports
    # the junction ("overlapping" or "non-overlapping") and the distance between the
    # mates that the script expects on the genome ("." for an overlapping read)
    reported: dict = defaultdict(lambda: defaultdict(set))
    for row in (work / f"{tag}.spanned.tsv").read_text().splitlines():
        _gene, transcript_id, position, name, kind, genome_tlen = row.split("\t")
        where = (transcript_id, index_at[(transcript_id, int(position))])
        reported[where][name].add((kind, genome_tlen))
    parent_reads = {}
    for row in (work / "parent_reads.tsv").read_text().splitlines():
        _gene, transcript_id, *names = row.split("\t")
        parent_reads[transcript_id] = set(names)
    passing = {}
    for row in (work / f"{tag}.all.numspanned.tsv").read_text().splitlines():
        _gene, transcript_id, _junctions, count = row.split("\t")
        passing[transcript_id] = int(count)
    return SimpleNamespace(
        seed=base.seed,
        parent_filter=parent_filter,
        simulation=simulation,
        root=base.root,
        pairs=base.pairs,
        reported={where: dict(names) for where, names in reported.items()},
        # the alignments to the transcripts that the junction script kept
        spanning_sam=work / f"{tag}.spanning.sam",
        parent_reads=parent_reads,
        # junctions per transcript that the summary script counts as passing
        passing=passing,
        mate_spanning=base.mate_spanning,
        spanning=base.spanning,
        transcripts={t.transcript_id: t for t in simulation.transcripts},
        events={event.label: event for event in simulation.events},
    )


# ---- scoring


def junctions_of(run, label: str) -> list[tuple[str, int]]:
    event = run.events[label]
    return [(event.transcript_id, junction.index) for junction in event.retained_junctions]


def truly_spanning(run, where: tuple[str, int], origin: str | None = None) -> set[str]:
    """Pairs whose fragment covers the junction on both sides, from one origin or any."""
    origins = run.spanning.get(where, {})
    if origin is not None:
        return origins.get(origin, set())
    return set().union(*origins.values())


def pair_name(reported_name: str) -> str:
    """The script reports an alternative alignment as ``<read name>_<transcript>``."""
    return reported_name.split("_")[0]


def supporting(run, where: tuple[str, int]) -> set[str]:
    return {pair_name(name) for name in run.reported.get(where, {})}


def is_strong(kinds: set[tuple[str, str]]) -> bool:
    return any(
        kind == "overlapping" or int(genome_tlen) >= STRONG_GENOME_TLEN
        for kind, genome_tlen in kinds
    )


def strong(run, where: tuple[str, int]) -> set[str]:
    return {name for name, kinds in run.reported.get(where, {}).items() if is_strong(kinds)}


def called(run, where: tuple[str, int]) -> bool:
    """The rule of the summary script, for one junction."""
    names = run.reported.get(where, {})
    return len(names) >= READ_SUPPORT and len(strong(run, where)) >= STRONG_SUPPORT


def junction_groups(run) -> dict[tuple[str, int], str]:
    """The group of GROUPS that every junction of the annotation belongs to."""
    groups = {
        (transcript.transcript_id, junction.index): "no_copy"
        for transcript in run.transcripts.values()
        for junction in transcript.junctions
    }
    labelled = (
        *((label, "absent_no_reference_copy") for label in ABSENT_FROM_REFERENCE),
        *((label, "in_reference") for label in IN_REFERENCE),
        *((label, "shared_parent") for label in SHARED_PARENT),
        (INTRON_DELETION, "intron_deletion"),
    )
    for label, group in labelled:
        for where in junctions_of(run, label):
            if groups[where] not in ("no_copy", group):
                raise ValueError(f"{where} is in two groups: {groups[where]} and {group}")
            groups[where] = group
    return groups


JUNCTION_COLUMNS = (
    "junctions",
    "junctions_called",
    "spanning_pairs",
    "spanning_pairs_reported",
    "spanning_pairs_of_absent_copies",
    "spanning_pairs_of_absent_copies_reported",
    "reported_pairs_not_spanning",
    "reported_pairs_not_spanning_strong",
)


def junction_tally(run) -> dict[str, Counter]:
    """Counts per junction group for one run. See JUNCTION_COLUMNS.

    The unit of ``junctions`` is one (transcript, junction) of the annotation. The unit
    of every pair column is one (pair, junction): a pair that spans two junctions counts
    once for each. A copy is "absent" when the reference does not hold it.
    """
    absent = {event.event_id for event in run.simulation.events if not event.in_reference}
    tally = {group: Counter() for group in GROUPS}
    for where, group in junction_groups(run).items():
        counts = tally[group]
        spanning = truly_spanning(run, where)
        of_absent = set().union(
            *(names for origin, names in run.spanning.get(where, {}).items() if origin in absent)
        )
        found = supporting(run, where)
        counts["junctions"] += 1
        counts["junctions_called"] += called(run, where)
        counts["spanning_pairs"] += len(spanning)
        counts["spanning_pairs_reported"] += len(spanning & found)
        counts["spanning_pairs_of_absent_copies"] += len(of_absent)
        counts["spanning_pairs_of_absent_copies_reported"] += len(of_absent & found)
        counts["reported_pairs_not_spanning"] += len(found - spanning)
        counts["reported_pairs_not_spanning_strong"] += len(
            {pair_name(name) for name in strong(run, where)} - spanning
        )
    return tally


_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
PAIR_COLUMNS = ("strength", "intron_in_fragment", "clip", "intron_length", "pairs")


def _clip_distance(records: list[tuple[int, str]], position: int) -> int | None:
    """Bases between the junction and the nearest soft clip of the pair's alignments."""
    nearest = None
    for start, cigar in records:
        operations = [(int(length), kind) for length, kind in _CIGAR.findall(cigar)]
        end = start + sum(length for length, kind in operations if kind in "MDN=X") - 1
        distances = []
        if operations[0][1] == "S":
            distances.append(abs(start - (position + 1)))
        if operations[-1][1] == "S":
            distances.append(abs(end - position))
        for distance in distances:
            nearest = distance if nearest is None else min(nearest, distance)
    return nearest


def not_spanning_tally(run) -> Counter:
    """The reported pairs that do not span their junction, by what they look like.

    Keys are (strength, intron_in_fragment, clip, intron_length):

    * strength: ``strong`` or ``weak``, by the rule of the summary script
    * intron_in_fragment: ``parent`` when the fragment holds the whole intron of this
      junction at the parent gene, on its haplotype. ``duplication`` when the pair
      touches the intron-bearing duplication of the control. ``no`` otherwise.
    * clip: where bwa soft-clipped an alignment of the pair to this transcript, relative
      to the junction: ``at_junction``, ``within_4``, ``farther``, or ``none``
    * intron_length: the annotated intron of the junction
    """
    simulation = run.simulation
    records = defaultdict(list)
    with open(run.spanning_sam) as sam:
        for line in sam:
            if not line.startswith("@"):
                fields = line.split("\t")
                records[(fields[0], fields[2])].append((int(fields[3]), fields[5]))
    duplication = run.events["control_dna_duplication"].event_id
    tally: Counter = Counter()
    for (transcript_id, index), names in run.reported.items():
        spanning = truly_spanning(run, (transcript_id, index))
        transcript = run.transcripts[transcript_id]
        junction = transcript.junctions[index - 1]
        for name, kinds in names.items():
            if pair_name(name) in spanning:
                continue
            mates = run.pairs[pair_name(name)]
            first = mates[0]
            holds = "no"
            if first.source == "genome" and first.contig == transcript.contig:
                low = simulation.haplotype_position(
                    first.haplotype, transcript.contig, junction.intron_start
                )
                high = simulation.haplotype_position(
                    first.haplotype, transcript.contig, junction.intron_end
                )
                if None not in (low, high) and first.fragment[0] < low and high < first.fragment[1]:
                    holds = "parent"
            if holds == "no" and any(duplication in mate.events for mate in mates):
                holds = "duplication"
            distance = _clip_distance(records[(name, transcript_id)], junction.position)
            if distance is None:
                clip = "none"
            elif distance == 0:
                clip = "at_junction"
            else:
                clip = "within_4" if distance <= 4 else "farther"
            key = (
                "strong" if is_strong(kinds) else "weak",
                holds,
                clip,
                junction.intron_end - junction.intron_start + 1,
            )
            tally[key] += 1
    return tally
