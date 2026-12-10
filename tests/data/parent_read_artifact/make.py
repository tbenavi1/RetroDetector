"""Regenerate the saved alignments of the parent-read artifact. See README.md.

Run from the repository root:

    python tests/data/parent_read_artifact/make.py

The result depends on the minimap2 version. The committed files were made with
minimap2 2.31 (mappy 2.31).
"""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

import mappy

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))

from conftest import ALL_CHAINS, junction_support, sam_lines_from_minimap2  # noqa: E402

from retrodetector.annotation import prepare_annotation  # noqa: E402
from retrodetector.simulate import (  # noqa: E402
    READ_TRUTH_COLUMNS,
    Scenario,
    _read_truth,
    simulate_long_reads,
    write_simulation,
)

SEED, DEPTH, TRANSCRIPT, JUNCTION_INDEX = 14, 30.0, "tx017", 4


def main() -> None:
    root = Path(tempfile.mkdtemp())
    scenario = Scenario(seed=SEED, long_depth=DEPTH, short_depth=0)
    simulation = write_simulation(scenario, root / "sim")
    prepare_annotation(
        root / "sim/reference.fa", root / "sim/annotation.gtf", root / "ref", legacy_tables=True
    )
    aligner = mappy.Aligner(
        str(root / "ref/annotation/annotation.multiexon.fa"),
        preset="map-ont",
        extra_flags=ALL_CHAINS,
    )
    reads = {read.name: read for read in simulate_long_reads(simulation)}
    lines = sam_lines_from_minimap2(aligner, reads.values())
    table = root / "ref/annotation/annotation.legacy.junctions.tsv"
    transcript = next(t for t in simulation.transcripts if t.transcript_id == TRANSCRIPT)
    junction = transcript.junctions[JUNCTION_INDEX - 1]
    names = junction_support(lines, table, root)[(TRANSCRIPT, junction.position)]
    kept = [
        line for line in lines if line.split("\t")[0] in names and line.split("\t")[2] == TRANSCRIPT
    ]
    (HERE / "alignments.sam").write_text("".join(kept))
    (HERE / "junctions.tsv").write_text(
        "".join(
            row
            for row in table.read_text().splitlines(keepends=True)
            if row.split("\t")[1] == TRANSCRIPT
        )
    )
    header = [*READ_TRUTH_COLUMNS, "parent_contig", "exon_base", "intron_base"]
    rows = ["\t".join(header) + "\n"]
    for name in sorted(names):
        read = reads[name]
        # the end of the intron that this read contains, on the haplotype of the read
        for exon_base, intron_base in (
            (junction.intron_start - 1, junction.intron_start),
            (junction.intron_end + 1, junction.intron_end),
        ):
            pair = [
                simulation.haplotype_position(read.haplotype, read.contig, position)
                for position in (exon_base, intron_base)
            ]
            if read.start <= min(pair) and read.end >= max(pair):
                break
        else:
            raise SystemExit(f"{name} does not contain an end of the intron")
        truth = _read_truth(read).decode().rstrip("\n")
        rows.append(f"{truth}\t{transcript.contig}\t{pair[0]}\t{pair[1]}\n")
    (HERE / "reads.tsv").write_text("".join(rows))
    # the same reads aligned to the genome, and where the introns of the transcript lie
    genome = mappy.Aligner(str(root / "sim/reference.fa"), preset="map-ont")
    records = sam_lines_from_minimap2(genome, [reads[name] for name in sorted(names)])
    (HERE / "genome.sam").write_text("".join(records))
    new_table = (root / "ref/annotation/annotation.junctions.tsv").read_text().splitlines(True)
    (HERE / "junctions.genome.tsv").write_text(
        new_table[0] + "".join(row for row in new_table[1:] if row.split("\t")[1] == TRANSCRIPT)
    )
    print(
        f"mappy {mappy.__version__}: {len(names)} reads, {len(kept)} alignments to the "
        f"transcript, {len(records)} to the genome"
    )


if __name__ == "__main__":
    main()
