"""Known defect: a long-read anchor that lies inside a genomic insertion is lost.

When the transcript-aligned part of a read falls entirely inside an insertion in the
genome alignment, both ends project to the same reference base, and clustering drops
the anchor. That is the expected alignment for a retrocopy absent from the reference.

The case was written by the independent review agent. The test is marked as an expected
failure and is strict, so it will fail loudly once breakpoints are preserved and the
marker should be removed (Phase 3 of docs/dev/PLAN.md).
"""

from __future__ import annotations

import runpy
from pathlib import Path
from types import SimpleNamespace

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "workflow" / "scripts"


def run_rule(script: str, inputs: list[Path], output: Path) -> None:
    job = SimpleNamespace(input=inputs, output=[output])
    runpy.run_path(str(SCRIPTS / script), init_globals={"snakemake": job})


@pytest.fixture
def clusters(tmp_path: Path) -> list[list[str]]:
    transcript_sam, genome_sam, anchors, reduced, clustered = (
        tmp_path / name for name in ("tx", "genome", "anchors", "reduced", "clusters")
    )
    # Read bases 11-30 align to the transcript. In the genome they are a 20 bp insertion.
    transcript_sam.write_text("g\tr\t0\ttx\t1\t60\t10S20M10S\t*\t0\t0\t*\t*\n")
    genome_sam.write_text("g\tr\t0\tchr\t100\t60\t10M20I10M\t*\t0\t0\t*\t*\tAS:i:20\n")
    run_rule("analyze_anchors.py", [transcript_sam, genome_sam], anchors)
    row = anchors.read_text().rstrip("\n").split("\t")[:13]
    # Checked here so that an unrelated projection change cannot satisfy the expected failure.
    assert row[8:11] == ["chr", "109", "109"]
    reduced.write_text("\t".join(row) + "\n")
    run_rule("cluster_anchors.py", [reduced], clustered)
    return [line.split("\t") for line in clustered.read_text().splitlines()]


@pytest.mark.xfail(strict=True, reason="anchors inside an insertion are dropped at clustering")
def test_insertion_breakpoint_is_retained(clusters):
    assert [(row[0], row[2], row[5]) for row in clusters] == [("g", "chr:109-109", "r")]
