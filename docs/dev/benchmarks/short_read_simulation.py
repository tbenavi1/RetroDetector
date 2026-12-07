#!/usr/bin/env python3
"""Regenerate the short-read simulation tables of docs/source/simulation.rst.

For each seed this simulates one sample at 30x, takes its read pairs through the
workflow's short-read stage with and without the parent filter, and scores the result
against the simulated truth. It uses the same code as the test suite
(``tests/short_read_stage.py``). ``bwa`` and ``samtools`` must be on the PATH. The
published tables were made with bwa 0.7.17 and samtools 1.16.1.

    python docs/dev/benchmarks/short_read_simulation.py \\
        --seeds 11 12 13 14 15 --outdir docs/dev/benchmarks/short_read_simulation

Two tables are written, each with one row per seed and setting and a ``total`` over the
seeds:

``junctions.tsv``
    Per junction group. The groups are described in ``short_read_stage.GROUPS`` and at
    the top of the file. ``junctions`` counts (transcript, junction) of the annotation.
    Every pair column counts (pair, junction), so a pair that spans two junctions counts
    once for each. A pair spans a junction when its fragment holds at least 10
    transcript bases of a copy on each side of it.

``pairs_not_spanning.tsv``
    The reported pairs that do not span their junction, by strength, by whether the
    fragment holds the intron, and by where bwa clipped the pair. The columns are
    described in ``short_read_stage.not_spanning_tally``.
"""

from __future__ import annotations

import argparse
import sys
import tempfile
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tests"))

import short_read_stage as stage  # noqa: E402

SETTINGS = ((True, "yes"), (False, "no"))


def header(seeds: list[int]) -> list[str]:
    tools = stage.versions()
    return [
        "# made by docs/dev/benchmarks/short_read_simulation.py --seeds "
        + " ".join(str(seed) for seed in seeds),
        f"# bwa {tools['bwa']}. {tools['samtools']}. {tools['htslib']}.",
    ]


def write_tables(seeds: list[int], outdir: Path, workdir: Path) -> None:
    junction_rows: dict[tuple, Counter] = {}
    pair_rows: dict[tuple, int] = {}
    for seed in seeds:
        mapped = stage.map_reads(workdir / f"seed{seed}", seed)
        for parent_filter, setting in SETTINGS:
            run = stage.junction_evidence(mapped, parent_filter)
            for group, counts in stage.junction_tally(run).items():
                junction_rows[(str(seed), setting, group)] = counts
                total = junction_rows.setdefault(("total", setting, group), Counter())
                total.update(counts)
            for key, pairs in stage.not_spanning_tally(run).items():
                pair_rows[(str(seed), setting, *key)] = pairs
                total_key = ("total", setting, *key)
                pair_rows[total_key] = pair_rows.get(total_key, 0) + pairs
    outdir.mkdir(parents=True, exist_ok=True)
    lines = header(seeds)
    lines += [f"# group {group}: {meaning}" for group, meaning in stage.GROUPS.items()]
    lines.append("\t".join(("seed", "parent_filter", "group", *stage.JUNCTION_COLUMNS)))
    for (seed, setting, group), counts in junction_rows.items():
        values = (str(counts[column]) for column in stage.JUNCTION_COLUMNS)
        lines.append("\t".join((seed, setting, group, *values)))
    (outdir / "junctions.tsv").write_text("\n".join(lines) + "\n")
    lines = header(seeds)
    lines.append("\t".join(("seed", "parent_filter", *stage.PAIR_COLUMNS)))

    def order(item):
        (seed, setting, strength, holds, clip, intron), _pairs = item
        return (seed == "total", seed, setting != "yes", strength, holds, clip, intron)

    for key, pairs in sorted(pair_rows.items(), key=order):
        lines.append("\t".join(str(value) for value in (*key, pairs)))
    (outdir / "pairs_not_spanning.tsv").write_text("\n".join(lines) + "\n")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seeds", type=int, nargs="+", required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--workdir", type=Path, help="keep the simulations and alignments here")
    arguments = parser.parse_args()
    missing = stage.missing_tools()
    if missing:
        parser.error(f"needs {' and '.join(missing)} on the PATH")
    if arguments.workdir:
        # absolute, because bwa and samtools run inside the work directory of each seed
        workdir = arguments.workdir.resolve()
        workdir.mkdir(parents=True, exist_ok=True)
        write_tables(arguments.seeds, arguments.outdir, workdir)
    else:
        with tempfile.TemporaryDirectory() as workdir:
            write_tables(arguments.seeds, arguments.outdir, Path(workdir))
    return 0


if __name__ == "__main__":
    sys.exit(main())
