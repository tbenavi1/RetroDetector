"""Shared fixtures: simulated reads aligned with minimap2 and passed through a caller stage."""

from __future__ import annotations

import io
import os
import runpy
import sys
from collections import defaultdict
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import pytest
import short_read_stage

from retrodetector.annotation import prepare_annotation
from retrodetector.simulate import Scenario, simulate_long_reads, write_simulation

LEGACY_LONG_SCRIPT = short_read_stage.LEGACY_SCRIPTS / "find_retrogene_alignments_long.py"
# minimap2's "keep all chains" flag, which the workflow sets with -P
ALL_CHAINS = 0x800000
# the workflow's defaults: bases an alignment must cover on each side of a junction, the
# inserted bases it may have there, and the reads a junction needs to be called
OVERHANG = short_read_stage.OVERHANG
MAX_INSERTIONS = short_read_stage.MAX_INSERTIONS
READ_SUPPORT = short_read_stage.READ_SUPPORT
# set in CI, so that a missing aligner fails the run instead of skipping the tests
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


def map_long_reads(
    root: Path,
    seed: int,
    cdna_fraction: float = 0.0,
    long_depth: float = 30.0,
    preset: str = "map-ont",
    diverged_copies: tuple[float, ...] = (),
) -> SimpleNamespace:
    """Simulate long reads in ``root`` and find junction support for them.

    The reads are aligned to the spliced transcripts with minimap2, keeping all chains
    as the workflow does, and then passed through the workflow's long-read junction
    script with its default thresholds.
    """
    import mappy

    scenario = Scenario(
        seed=seed,
        long_depth=long_depth,
        short_depth=0,
        cdna_fraction=cdna_fraction,
        diverged_copies=diverged_copies,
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
    return SimpleNamespace(
        seed=seed,
        preset=preset,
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


COPY_COLUMNS = ("junctions", "junctions_called", "spanning_reads", "spanning_reads_reported")


def copy_tally(run, label: str) -> dict[str, int]:
    """How one copy fares in a long-read run, over the junctions it retains.

    ``spanning_reads`` counts (read, junction): a read of the copy that covers two of
    its junctions counts twice. A junction is called with READ_SUPPORT reported reads,
    whether or not they span it.
    """
    event = run.events[label]
    tally = dict.fromkeys(COPY_COLUMNS, 0)
    for junction in event.retained_junctions:
        where = (event.transcript_id, junction.index)
        spanning = run.spanning.get(where, {}).get(event.event_id, set())
        found = run.reported.get(where, set())
        tally["junctions"] += 1
        tally["junctions_called"] += len(found) >= READ_SUPPORT
        tally["spanning_reads"] += len(spanning)
        tally["spanning_reads_reported"] += len(spanning & found)
    return tally


@pytest.fixture(scope="session")
def long_read_run(tmp_path_factory):
    """Return a function that simulates long reads and finds junction support for them.

    See ``map_long_reads``. Results are cached, since several tests look at the same run.

    The default preset is map-ont, which the workflow uses for every long-read
    technology and with which the parent-read defect was found.
    """
    pytest.importorskip("mappy", reason="needs minimap2's Python module")
    cache: dict = {}

    def run(seed: int, **options):
        key = (seed, *sorted(options.items()))
        if key not in cache:
            cache[key] = map_long_reads(tmp_path_factory.mktemp(f"long{seed}"), seed, **options)
        return cache[key]

    return run


@pytest.fixture(scope="session")
def short_read_run(tmp_path_factory):
    """Return a function that takes simulated read pairs through the short-read stage.

    The stage is run as the workflow runs it, by ``short_read_stage``: bwa mem to the
    spliced transcripts with the workflow's options and to the genome with the defaults,
    ``samtools view -F 4``, sort, and index, and then the three unmodified workflow
    scripts with the default thresholds. ``parent_filter=False`` gives the junction
    script an empty table of reads that map to the parent gene, which switches that
    filter off and changes nothing else. Results are cached.

    The tests need ``bwa`` and ``samtools`` on the PATH and are skipped without them.
    """
    missing = short_read_stage.missing_tools()
    if missing:
        message = f"needs {' and '.join(missing)} on the PATH"
        if os.environ.get(REQUIRE_ALIGNERS):
            pytest.fail(f"{REQUIRE_ALIGNERS} is set, and this {message}")
        pytest.skip(message)
    mapped: dict = {}
    cache: dict = {}

    def run(seed: int, parent_filter: bool = True):
        key = (seed, parent_filter)
        if key not in cache:
            if seed not in mapped:
                root = tmp_path_factory.mktemp(f"short{seed}")
                mapped[seed] = short_read_stage.map_reads(root, seed)
            cache[key] = short_read_stage.junction_evidence(mapped[seed], parent_filter)
        return cache[key]

    return run
