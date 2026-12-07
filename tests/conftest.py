"""Shared fixtures: simulated reads aligned with minimap2 and passed through a caller stage."""

from __future__ import annotations

import io
import os
import runpy
import shutil
import subprocess
import sys
from collections import defaultdict
from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import pytest

from retrodetector.annotation import prepare_annotation
from retrodetector.simulate import (
    Scenario,
    simulate_long_reads,
    simulate_short_reads,
    write_simulation,
)

LEGACY_SCRIPTS = Path(__file__).resolve().parents[1] / "workflow/scripts"
LEGACY_LONG_SCRIPT = LEGACY_SCRIPTS / "find_retrogene_alignments_long.py"
# minimap2's "keep all chains" flag, which the workflow sets with -P
ALL_CHAINS = 0x800000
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
# set in CI, so that a missing aligner fails the run instead of skipping these tests
REQUIRE_ALIGNERS = "RETRODETECTOR_REQUIRE_ALIGNERS"


def junction_support(sam_lines: list[str], junction_table: Path, workdir: Path) -> dict:
    """Run the workflow's long-read junction script. Returns reads per (transcript, position)."""
    outputs = [workdir / name for name in ("sam", "txt", "spanned", "flanks")]
    arguments = [LEGACY_LONG_SCRIPT, OVERHANG, MAX_INSERTIONS, junction_table]
    with (
        patch.object(sys, "argv", [str(value) for value in (*arguments, *outputs)]),
        patch.object(sys, "stdin", io.StringIO("".join(sam_lines))),
    ):
        runpy.run_path(str(LEGACY_LONG_SCRIPT))
    support: dict[tuple[str, int], set[str]] = defaultdict(set)
    for row in outputs[2].read_text().splitlines():
        _gene, transcript_id, position, read_name = row.split("\t")
        support[(transcript_id, int(position))].add(read_name)
    return dict(support)


def sam_lines_from_minimap2(aligner, reads) -> list[str]:
    """Align reads with mappy and write each hit as a SAM line, soft-clipping the ends."""
    lines = []
    for read in reads:
        sequence = read.sequence.decode()
        for hit in aligner.map(sequence):
            before, after = hit.q_st, len(sequence) - hit.q_en
            left, right = (before, after) if hit.strand == 1 else (after, before)
            cigar = (f"{left}S" if left else "") + hit.cigar_str + (f"{right}S" if right else "")
            flag = (16 if hit.strand == -1 else 0) | (0 if hit.is_primary else 256)
            lines.append(
                f"{read.name}\t{flag}\t{hit.ctg}\t{hit.r_st + 1}\t{hit.mapq}\t{cigar}"
                "\t*\t0\t0\t*\t*\n"
            )
    return lines


@pytest.fixture(scope="session")
def long_read_run(tmp_path_factory):
    """Return a function that simulates long reads and finds junction support for them.

    The reads are aligned to the spliced transcripts with minimap2, keeping all chains
    as the workflow does, and then passed through the workflow's
    long-read junction script with its default thresholds. Results are cached, since
    several tests look at the same run.

    The default preset is map-ont, which the original workflow used for every long-read
    technology and with which the parent-read defect was found. The workflow now uses
    the preset of the technology.
    """
    mappy = pytest.importorskip("mappy", reason="needs minimap2's Python module")
    cache: dict = {}

    def run(
        seed: int,
        cdna_fraction: float = 0.0,
        long_depth: float = 30.0,
        preset: str = "map-ont",
    ):
        key = (seed, cdna_fraction, long_depth, preset)
        if key in cache:
            return cache[key]
        root = tmp_path_factory.mktemp(f"long{seed}")
        scenario = Scenario(
            seed=seed, long_depth=long_depth, short_depth=0, cdna_fraction=cdna_fraction
        )
        simulation = write_simulation(scenario, root / "sim")
        prepare_annotation(
            root / "sim/reference.fa", root / "sim/annotation.gtf", root / "ref", legacy_tables=True
        )
        aligner = mappy.Aligner(
            str(root / "ref/annotation/annotation.multiexon.fa"),
            preset=preset,
            extra_flags=ALL_CHAINS,
        )
        reads = {read.name: read for read in simulate_long_reads(simulation)}
        lines = sam_lines_from_minimap2(aligner, reads.values())
        by_position = junction_support(
            lines, root / "ref/annotation/annotation.legacy.junctions.tsv", root
        )
        transcripts = {t.transcript_id: t for t in simulation.transcripts}
        index_at = {
            (t.transcript_id, junction.position): junction.index
            for t in simulation.transcripts
            for junction in t.junctions
        }
        # reads that truly cover enough bases on both sides of a junction without its
        # intron, per (transcript, junction index) and origin (an event ID or "cdna")
        spanning: dict[tuple[str, int], dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
        for read in reads.values():
            for junction in read.junctions:
                if min(junction.left, junction.right) >= OVERHANG:
                    where = (junction.transcript_id, junction.index)
                    spanning[where][junction.origin].add(read.name)
        cache[key] = SimpleNamespace(
            simulation=simulation,
            root=root,
            reads=reads,
            sam_lines=lines,
            junction_table=root / "ref/annotation/annotation.legacy.junctions.tsv",
            mappy_version=mappy.__version__,
            # reads the junction stage reports, per (transcript, junction index)
            reported={(t, index_at[(t, p)]): names for (t, p), names in by_position.items()},
            spanning={where: dict(origins) for where, origins in spanning.items()},
            transcripts=transcripts,
            events={event.label: event for event in simulation.events},
        )
        return cache[key]

    return run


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


def _tool_version(command: list[str], line_start: str) -> str:
    # bytes, because the build details that samtools prints are not always UTF-8
    done = subprocess.run(command, capture_output=True)
    for line in (done.stdout + done.stderr).decode(errors="replace").splitlines():
        if line.startswith(line_start):
            return line.strip()
    return "unknown"


def _map_short_reads(work: Path, reference: str, options: tuple[str, ...], reads, name: str):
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


def _short_read_truth(simulation, pairs):
    """Pairs that carry a junction without its intron, per (transcript, junction index).

    ``by_mate`` holds the pairs in which one mate covers at least OVERHANG transcript
    bases on each side of the junction. ``by_fragment`` holds the pairs whose fragment
    does, which adds the pairs with the junction in the part between the mates that
    neither of them sequences. Both are keyed by origin: an event ID, or "cdna".
    """
    by_mate = defaultdict(lambda: defaultdict(set))
    by_fragment = defaultdict(lambda: defaultdict(set))
    sites = defaultdict(list)
    for site in simulation.junction_sites:
        sites[(site.haplotype, site.contig)].append(site)
    transcripts = {t.transcript_id: t for t in simulation.transcripts}
    for name, mates in pairs.items():
        for mate in mates:
            for junction in mate.junctions:
                if min(junction.left, junction.right) >= OVERHANG:
                    where = (junction.transcript_id, junction.index)
                    by_mate[where][junction.origin].add(name)
        first = mates[0]
        start, end = first.fragment
        if first.source == "cdna":
            for junction in transcripts[first.contig].junctions:
                if start + OVERHANG - 1 <= junction.position <= end - OVERHANG:
                    by_fragment[(first.contig, junction.index)]["cdna"].add(name)
            continue
        for site in sites.get((first.haplotype, first.contig), ()):
            # the two intervals touch: the junction lies after the end of the lower one
            boundary = min(site.left[1], site.right[1])
            if start + OVERHANG - 1 <= boundary <= end - OVERHANG:
                by_fragment[(site.transcript_id, site.index)][site.event_id].add(name)
    return (
        {where: dict(origins) for where, origins in by_mate.items()},
        {where: dict(origins) for where, origins in by_fragment.items()},
    )


@pytest.fixture(scope="session")
def short_read_run(tmp_path_factory):
    """Return a function that takes simulated read pairs through the short-read stage.

    The stage is run as the workflow runs it: bwa mem to the spliced transcripts with
    the workflow's options and to the genome with the defaults, ``samtools view -F 4``,
    sort, and index, and then the three unmodified workflow scripts with the default
    thresholds. ``parent_filter=False`` gives the junction script an empty table of
    reads that map to the parent gene, which switches that filter off and changes
    nothing else.

    The tests need ``bwa`` and ``samtools`` on the PATH and are skipped without them.
    """
    missing = [tool for tool in ("bwa", "samtools") if shutil.which(tool) is None]
    if missing:
        message = f"needs {' and '.join(missing)} on the PATH"
        if os.environ.get(REQUIRE_ALIGNERS):
            pytest.fail(f"{REQUIRE_ALIGNERS} is set, and this {message}")
        pytest.skip(message)
    mapped: dict = {}
    cache: dict = {}

    def mapping(seed: int):
        if seed in mapped:
            return mapped[seed]
        root = tmp_path_factory.mktemp(f"short{seed}")
        simulation = write_simulation(Scenario(seed=seed, long_depth=0), root / "sim")
        prepare_annotation(
            root / "sim/reference.fa", root / "sim/annotation.gtf", root / "ref", legacy_tables=True
        )
        work = root / "work"
        work.mkdir()
        reads = [root / f"sim/reads.short_R{mate}.fastq.gz" for mate in (1, 2)]
        shutil.copy(root / "ref/annotation/annotation.multiexon.fa", work / "transcripts.fa")
        shutil.copy(root / "sim/reference.fa", work / "genome.fa")
        _map_short_reads(work, "transcripts.fa", TRANSCRIPT_BWA_OPTIONS, reads, "transcripts")
        _map_short_reads(work, "genome.fa", (), reads, "genome")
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
        by_mate, by_fragment = _short_read_truth(simulation, pairs)
        mapped[seed] = SimpleNamespace(
            simulation=simulation,
            root=root,
            work=work,
            legacy=legacy,
            pairs=pairs,
            mate_spanning=by_mate,
            spanning=by_fragment,
        )
        return mapped[seed]

    def run(seed: int, parent_filter: bool = True):
        key = (seed, parent_filter)
        if key in cache:
            return cache[key]
        base = mapping(seed)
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
        cache[key] = SimpleNamespace(
            simulation=simulation,
            root=base.root,
            pairs=base.pairs,
            reported={where: dict(names) for where, names in reported.items()},
            parent_reads=parent_reads,
            # junctions per transcript that the summary script counts as passing
            passing=passing,
            mate_spanning=base.mate_spanning,
            spanning=base.spanning,
            transcripts={t.transcript_id: t for t in simulation.transcripts},
            events={event.label: event for event in simulation.events},
            bwa_version=_tool_version(["bwa"], "Version:"),
            samtools_version=_tool_version(["samtools", "--version"], "samtools"),
        )
        return cache[key]

    return run
