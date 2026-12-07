#!/usr/bin/env python3
"""Regenerate the table of diverged copies in docs/source/simulation.rst.

For each seed this simulates one sample at 30x long-read depth, with one extra copy at
each identity, aligns the reads to the spliced transcripts with each minimap2 preset, and
runs the workflow's long-read junction script. It uses the same code as the test suite
(``tests/conftest.py``) and needs mappy, minimap2's Python module. The published table
was made with mappy 2.31.

    python docs/dev/benchmarks/diverged_copies.py \\
        --seeds 11 12 13 14 15 --out docs/dev/benchmarks/diverged_copies/copies.tsv

One row per seed, preset, and copy, and a ``total`` over the seeds for each preset and
requested identity. The two exact reference copies of the panel are included, with a
requested identity of 1. Columns:

``identity``
    The share of copied transcript bases that the copy has unchanged. Substitutions only.
``junctions``, ``junctions_called``
    Junctions the copy retains, and those with at least 10 reported reads.
``spanning_reads``, ``spanning_reads_reported``
    Counted per (read, junction). A read spans a junction when it covers at least 10
    transcript bases of the copy on each side.
"""

from __future__ import annotations

import argparse
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tests"))

import conftest  # noqa: E402

from retrodetector.simulate import diverged_label  # noqa: E402

IDENTITIES = (0.99, 0.95, 0.9, 0.85, 0.8, 0.75)
PRESETS = ("map-ont", "map-hifi")
EXACT = ("ref_full_forward", "ref_full_reverse")
COLUMNS = ("seed", "preset", "label", "identity_requested", "identity", *conftest.COPY_COLUMNS)


def copy_rows(run) -> list[dict]:
    """The rows of one run: every diverged copy it has, and the two exact reference copies."""
    labels = [(label, 1.0) for label in EXACT]
    labels += [(diverged_label(value), value) for value in run.simulation.scenario.diverged_copies]
    return [
        {
            "seed": str(run.seed),
            "preset": run.preset,
            "label": label,
            "identity_requested": f"{requested:g}",
            "identity": f"{run.events[label].identity:.4f}",
            **conftest.copy_tally(run, label),
        }
        for label, requested in labels
    ]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seeds", type=int, nargs="+", required=True)
    parser.add_argument("--out", type=Path, required=True)
    arguments = parser.parse_args()
    import mappy

    rows = []
    with tempfile.TemporaryDirectory() as workdir:
        for seed in arguments.seeds:
            for preset in PRESETS:
                root = Path(workdir).resolve() / f"seed{seed}.{preset}"
                root.mkdir()
                run = conftest.map_long_reads(root, seed, preset=preset, diverged_copies=IDENTITIES)
                rows += copy_rows(run)
    totals: dict[tuple[str, str], dict] = {}
    for row in rows:
        total = totals.setdefault(
            (row["preset"], row["identity_requested"]),
            {
                "seed": "total",
                "preset": row["preset"],
                "label": ".",
                "identity_requested": row["identity_requested"],
                "identity": ".",
                **dict.fromkeys(conftest.COPY_COLUMNS, 0),
            },
        )
        for column in conftest.COPY_COLUMNS:
            total[column] += row[column]
    lines = [
        "# made by docs/dev/benchmarks/diverged_copies.py --seeds "
        + " ".join(str(seed) for seed in arguments.seeds),
        f"# mappy {mappy.__version__}",
        "\t".join(COLUMNS),
    ]
    lines += [
        "\t".join(str(row[column]) for column in COLUMNS) for row in (*rows, *totals.values())
    ]
    arguments.out.parent.mkdir(parents=True, exist_ok=True)
    arguments.out.write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
