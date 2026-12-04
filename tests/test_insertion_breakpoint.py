"""Known defect: a long-read anchor that lies inside a genomic insertion is lost.

When the transcript-aligned part of a read falls entirely inside an insertion in the
genome alignment, both ends project to the same reference base, and clustering drops
the anchor. That is the expected alignment for a retrocopy absent from the reference.

The case was written by the independent review agent. It is split in two so that the
expected failure covers only the loss at clustering:

* the projection is an ordinary test, so a change to it turns the suite red today
* the retention check is a strict expected failure fed with the known projected row,
  so it fails loudly once breakpoints are preserved and the marker should be removed
  (Phase 3 of docs/dev/PLAN.md)
"""

from __future__ import annotations

import runpy
from pathlib import Path
from types import SimpleNamespace

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "workflow" / "scripts"

# geneid, transcript, read, read_start, read_stop, transcript, transcript_start,
# transcript_stop, chrom, ref_start, ref_stop, AS, direction
PROJECTED_ROW = ["g", "tx", "r", "11", "30", "tx", "1", "20", "chr", "109", "109", "20", "forward"]


def run_rule(script: str, inputs: list[Path], output: Path) -> None:
    job = SimpleNamespace(input=inputs, output=[output])
    runpy.run_path(str(SCRIPTS / script), init_globals={"snakemake": job})


def test_segment_inside_an_insertion_projects_to_one_base(tmp_path: Path):
    transcript_sam, genome_sam, anchors = (tmp_path / name for name in ("tx", "genome", "anchors"))
    # Read bases 11-30 align to the transcript. In the genome they are a 20 bp insertion
    # between reference positions 109 and 110.
    transcript_sam.write_text("g\tr\t0\ttx\t1\t60\t10S20M10S\t*\t0\t0\t*\t*\n")
    genome_sam.write_text("g\tr\t0\tchr\t100\t60\t10M20I10M\t*\t0\t0\t*\t*\tAS:i:20\n")
    run_rule("analyze_anchors.py", [transcript_sam, genome_sam], anchors)
    assert anchors.read_text().rstrip("\n").split("\t")[:13] == PROJECTED_ROW


@pytest.mark.xfail(strict=True, reason="anchors inside an insertion are dropped at clustering")
def test_insertion_breakpoint_is_retained(tmp_path: Path):
    projected, clustered = tmp_path / "projected", tmp_path / "clusters"
    projected.write_text("\t".join(PROJECTED_ROW) + "\n")
    run_rule("cluster_anchors.py", [projected], clustered)
    rows = [line.split("\t") for line in clustered.read_text().splitlines()]
    assert [(row[0], row[2], row[5]) for row in rows] == [("g", "chr:109-109", "r")]
