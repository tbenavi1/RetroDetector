#!/usr/bin/env python3
"""What do minimap2 settings for mapping long reads to the transcripts gain and lose?

For each seed and each share of insertions and deletions, this simulates one sample at
30x long-read depth with six diverged copies, aligns the reads to the spliced transcripts
with each setting, and runs the workflow's long-read junction script. It uses the same
code as the test suite (``tests/conftest.py``) and needs mappy, minimap2's Python module.
The published table was made with mappy 2.31.

    python docs/dev/benchmarks/transcript_mapping_settings.py --seeds 11 12 13 14 15 \\
        --out docs/dev/benchmarks/transcript_mapping_settings/reads.tsv

Two things are measured for each setting:

*What it keeps.* ``spanning_reads`` counts (read, junction) for reads that cover at least
10 bases of a copy on each side of a junction, and ``spanning_reads_reported`` those the
junction script reports. Groups: ``exact_copies`` for the retrocopies of the panel, which
are identical to their parents, and ``diverged_99`` to ``diverged_75`` for the copy at
that identity.

*What it lets through.* On the ``all_junctions`` row, ``reads_not_spanning`` counts
(read, junction) for reads that are reported for a junction they do not span, which in
these simulations are reads of the parent gene. ``junctions_whose_call_needs_them``
counts junctions with 10 reported reads and fewer than 10 that span: the call depends
on reads that do not span. Until 10 December 2026 the column was named
``junctions_called_only_by_them``, which said more than it counts.

``indel_share`` is the share of the changes in a diverged copy that are insertions or
deletions of one to three bases, each counted once whatever its length. The identity of
a copy counts each inserted or deleted base as a difference. One row per seed, indel
share, setting, and group, and a ``total`` over the seeds. A setting is named by its
minimap2 options.
"""

from __future__ import annotations

import argparse
import sys
import tempfile
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tests"))

import conftest  # noqa: E402

IDENTITIES = (0.99, 0.95, 0.9, 0.85, 0.8, 0.75)
INDEL_SHARES = (0.0, 0.2, 0.4)
SMALL_SEEDS = (("k", 11), ("w", 3))


def scoring(mismatch: int = 4, gap_open: int = 4) -> tuple:
    """mappy's scoring option: match, mismatch, gap open, gap extend, and the long-gap pair.

    The other values are those of the map-ont preset: -A 2 -E 2,1 and a long-gap open of 24.
    """
    return (("scoring", (2, mismatch, gap_open, 2, 24, 1)),)


# name -> (preset, further mappy.Aligner options). map-ont is -k 15 -w 10 -A 2 -B 4 -O 4,24.
SETTINGS = {
    "-x map-ont": ("map-ont", ()),
    "-x map-ont -k 13 -w 7": ("map-ont", (("k", 13), ("w", 7))),
    "-x map-ont -k 11 -w 3": ("map-ont", SMALL_SEEDS),
    "-x map-ont -k 11 -w 3 -B 5": ("map-ont", SMALL_SEEDS + scoring(mismatch=5)),
    "-x map-ont -k 11 -w 3 -B 6": ("map-ont", SMALL_SEEDS + scoring(mismatch=6)),
    "-x map-ont -k 11 -w 3 -B 8": ("map-ont", SMALL_SEEDS + scoring(mismatch=8)),
    "-x map-ont -k 11 -w 3 -O 6,24": ("map-ont", SMALL_SEEDS + scoring(gap_open=6)),
    "-x map-ont -k 11 -w 3 -O 8,24": ("map-ont", SMALL_SEEDS + scoring(gap_open=8)),
    "-x map-ont -k 11 -w 3 -B 5 -O 6,24": (
        "map-ont",
        SMALL_SEEDS + scoring(mismatch=5, gap_open=6),
    ),
    "-x map-hifi": ("map-hifi", ()),
    "-x map-hifi -k 11 -w 3": ("map-hifi", SMALL_SEEDS),
}
COLUMNS = (
    "seed",
    "indel_share",
    "setting",
    "group",
    "spanning_reads",
    "spanning_reads_reported",
    "reads_not_spanning",
    "junctions_whose_call_needs_them",
)
NOT_COPIES = ("control_dna_duplication", "control_intron_deletion")


def group_of(label: str) -> str | None:
    if label.startswith("ref_diverged_"):
        return "diverged_" + label.removeprefix("ref_diverged_")
    return None if label in NOT_COPIES else "exact_copies"


def tally(run) -> dict[str, Counter]:
    """Counts per group for one run. See the description of the script."""
    counts: dict[str, Counter] = {"all_junctions": Counter(conftest.not_spanning_tally(run))}
    for label in run.events:
        group = group_of(label)
        if group is not None:
            copy = conftest.copy_tally(run, label)
            target = counts.setdefault(group, Counter())
            target["spanning_reads"] += copy["spanning_reads"]
            target["spanning_reads_reported"] += copy["spanning_reads_reported"]
    return counts


def line(key: tuple, counts: Counter) -> str:
    if key[3] == "all_junctions":
        values = (".", ".", counts["reads_not_spanning"], counts["junctions_whose_call_needs_them"])
    else:
        values = (counts["spanning_reads"], counts["spanning_reads_reported"], ".", ".")
    return "\t".join(str(value) for value in (*key, *values))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seeds", type=int, nargs="+", required=True)
    parser.add_argument("--out", type=Path, required=True)
    arguments = parser.parse_args()
    import mappy

    rows: dict[tuple, Counter] = {}
    with tempfile.TemporaryDirectory() as workdir:
        for seed in arguments.seeds:
            for share in INDEL_SHARES:
                root = Path(workdir).resolve() / f"seed{seed}.indels{share:g}"
                root.mkdir()
                base = conftest.simulate_long(
                    root, seed, diverged_copies=IDENTITIES, diverged_indels=share
                )
                for number, (setting, (preset, mapping)) in enumerate(SETTINGS.items()):
                    run = conftest.long_read_junctions(
                        base, preset, mapping, root / f"setting{number}"
                    )
                    for group, counts in tally(run).items():
                        rows[(str(seed), f"{share:g}", setting, group)] = counts
                        total = rows.setdefault(("total", f"{share:g}", setting, group), Counter())
                        total.update(counts)
    lines = [
        "# made by docs/dev/benchmarks/transcript_mapping_settings.py --seeds "
        + " ".join(str(seed) for seed in arguments.seeds),
        f"# mappy {mappy.__version__}, every chain kept",
        "\t".join(COLUMNS),
    ]
    names = list(SETTINGS)

    def order(key):
        seed, share, setting, group = key
        return (seed == "total", seed, share, names.index(setting), group)

    lines += [line(key, rows[key]) for key in sorted(rows, key=order)]
    arguments.out.parent.mkdir(parents=True, exist_ok=True)
    arguments.out.write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
