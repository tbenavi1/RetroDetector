#!/usr/bin/env python3
"""How well does the truth-set script find simulated junctions, by setting?

For each seed and each share of insertions and deletions, this simulates one genome and
sample with six diverged copies, aligns the spliced transcripts to the reference and to
both haplotypes with ``minimap2 -x splice`` at several seed settings, runs
``docs/dev/truth-sets/assembly_junctions.py``, and compares the result with what the
simulation holds. The script is given the annotation and the alignments only. The
comparison opens the simulation's own truth afterward. It uses the same code as the test
suite (``tests/assembly_truth.py``) and needs mappy. The published tables were made with
mappy 2.31.

    python docs/dev/benchmarks/truth_alignment_settings.py \\
        --seeds 11 12 13 14 15 --out docs/dev/benchmarks/truth_alignment_settings/junctions.tsv

    python docs/dev/benchmarks/truth_alignment_settings.py --chosen-only \\
        --seeds $(seq 21 70) \\
        --out docs/dev/benchmarks/truth_alignment_settings/later_seeds.tsv

    python docs/dev/benchmarks/truth_alignment_settings.py --chosen-only \\
        --seeds $(seq 71 80) \\
        --out docs/dev/benchmarks/truth_alignment_settings/held_out_seeds.tsv

The three tables have different roles. Seeds 11 to 15 were used to choose the settings.
Seeds 21 to 70 were run with the chosen settings while the script and this comparison
were still being changed, and what went wrong there led to some of the changes. Seeds 71
to 80 were run once, after the last change, and nothing was changed afterward. All three
tables are made with the script, the simulator, and the comparison as they are now.
``docs/dev/truth-sets/DESIGN.md`` has the history, with the results of two earlier
versions on the seeds that were held out for them. ``--chosen-only`` runs ``k9_w3`` with
the default thresholds and nothing else.

One row per seed, indel share, setting, set of thresholds, and group, and a ``total``
over the seeds. The unit is one junction at one place on one assembly, and the three
assemblies of a seed are added up.

``indel_share``
    The share of the changes in a diverged copy that are insertions or deletions, each
    counted once whatever its length.
``setting``
    The seeds of the alignment: ``k15_w5`` is the default of the splice preset.
``min_aligned``, ``max_gap``, and ``min_flank_identity``
    The script's thresholds: aligned bases needed in the 30-base flank on each side, the
    largest gap that still counts as no intron, and the lowest identity of a flank with
    insertions and deletions counted. Every seed setting is run with 20, 10, and 0.6.
    The two most sensitive ones are also run with every pair of 10, 20, or 30 aligned
    bases and a gap of 0, 3, or 10, and with an identity of 0, 0.5, or 0.7.

Groups:

``exact_copies``
    Junctions without their intron in a copy that is identical to its parent, and at the
    parent where the control deleted an intron.
``diverged_99`` to ``diverged_75``
    The same in the copy at that identity.
``with_intron``
    Junctions with their intron: every gene, and the duplicated gene of the control.

``expected`` counts what the simulation holds and ``found`` what the script reports in
the right state within 3 bases. ``found_nearby`` counts expected junctions with no row
within 3 bases and one within 10: the junction is found at the copy, to the side of where
the simulation holds it. An insertion or deletion next to a junction can be written on
either side of it. Rows and expected junctions are matched one to one. The last two
columns are filled on the ``with_intron`` row and count over the whole run:
``unexpected_rows`` are rows that state a junction with or without its intron where the
simulation holds none within 10 bases, and ``unresolved_rows`` are rows in the state
``other_gap``.
"""

from __future__ import annotations

import argparse
import sys
import tempfile
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tests"))

import assembly_truth  # noqa: E402

from retrodetector.annotation import prepare_annotation  # noqa: E402
from retrodetector.simulate import Scenario, write_simulation  # noqa: E402

IDENTITIES = (0.99, 0.95, 0.9, 0.85, 0.8, 0.75)
INDEL_SHARES = (0.0, 0.2, 0.4)
SETTINGS = {
    "k15_w5": (),
    "k13_w5": (("k", 13),),
    "k11_w5": (("k", 11),),
    "k11_w3": (("k", 11), ("w", 3)),
    "k9_w3": (("k", 9), ("w", 3)),
}
CHOSEN = "k9_w3"
DEFAULT_THRESHOLDS = (20, 10, 0.6)
GRID = (
    *((aligned, gap, 0.6) for aligned in (10, 20, 30) for gap in (0, 3, 10)),
    *((20, 10, identity) for identity in (0.0, 0.5, 0.7)),
)
GRID_SETTINGS = ("k11_w3", "k9_w3")
COLUMNS = (
    "seed",
    "indel_share",
    "setting",
    "min_aligned",
    "max_gap",
    "min_flank_identity",
    "group",
    "expected",
    "found",
    "found_nearby",
    "unexpected_rows",
    "unresolved_rows",
)


def group_of(label: str) -> str:
    if label.startswith("ref_diverged_"):
        return "diverged_" + label.removeprefix("ref_diverged_")
    if label in ("parent", "control_dna_duplication"):
        return "with_intron"
    return "exact_copies"


def tally(simulation, root: Path, alignments: dict, thresholds=DEFAULT_THRESHOLDS) -> dict:
    """Counts per group for one simulation, over the three assemblies.

    ``alignments`` holds the SAM text of ``assembly_truth.transcript_alignments`` per
    assembly, and ``thresholds`` is (min_aligned, max_gap, min_flank_identity).
    """
    options = (
        "--min-aligned",
        str(thresholds[0]),
        "--max-gap",
        str(thresholds[1]),
        "--min-flank-identity",
        str(thresholds[2]),
    )
    counts: dict[str, Counter] = {}
    for assembly, sam in alignments.items():
        rows = assembly_truth.junction_rows(
            simulation, root, assembly, options=options, sam=sam, name="settings"
        )
        expected = assembly_truth.expected_junctions(simulation, assembly)
        result = assembly_truth.compare(rows, expected)
        for outcome in ("found", "nearby", "missed"):
            for label, keys in result[outcome].items():
                group = counts.setdefault(group_of(label), Counter())
                group["expected"] += len(keys)
                group["found"] += len(keys) if outcome == "found" else 0
                group["found_nearby"] += len(keys) if outcome == "nearby" else 0
        whole = counts.setdefault("with_intron", Counter())
        whole["unexpected_rows"] += len(result["unexpected"])
        whole["unresolved_rows"] += len(result["unresolved"])
    return counts


def thresholds_of(setting: str, chosen_only: bool = False) -> tuple:
    """The sets of thresholds that one seed setting is run with."""
    if chosen_only:
        return (DEFAULT_THRESHOLDS,) if setting == CHOSEN else ()
    return GRID if setting in GRID_SETTINGS else (DEFAULT_THRESHOLDS,)


def align(simulation, root: Path, mapping) -> dict[str, str]:
    return {
        assembly: assembly_truth.transcript_alignments(simulation, root, assembly, mapping)
        for assembly in assembly_truth.ASSEMBLIES
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seeds", type=int, nargs="+", required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--chosen-only",
        action="store_true",
        help=f"run {CHOSEN} with the default thresholds and nothing else",
    )
    arguments = parser.parse_args()
    import mappy

    rows: dict[tuple, Counter] = {}
    with tempfile.TemporaryDirectory() as workdir:
        for seed in arguments.seeds:
            for share in INDEL_SHARES:
                root = Path(workdir).resolve() / f"seed{seed}.indels{share:g}"
                scenario = Scenario(
                    seed=seed,
                    long_depth=0,
                    short_depth=0,
                    diverged_copies=IDENTITIES,
                    diverged_indels=share,
                )
                simulation = write_simulation(scenario, root / "sim")
                prepare_annotation(
                    root / "sim/reference.fa", root / "sim/annotation.gtf", root / "ref"
                )
                for setting, mapping in SETTINGS.items():
                    grid = thresholds_of(setting, arguments.chosen_only)
                    if not grid:
                        continue
                    alignments = align(simulation, root, mapping)
                    for thresholds in grid:
                        counts = tally(simulation, root, alignments, thresholds)
                        for group, values in counts.items():
                            key = (f"{share:g}", setting, *(f"{t:g}" for t in thresholds), group)
                            rows[(str(seed), *key)] = values
                            rows.setdefault(("total", *key), Counter()).update(values)
    lines = [
        "# made by docs/dev/benchmarks/truth_alignment_settings.py"
        + (" --chosen-only" if arguments.chosen_only else "")
        + " --seeds "
        + " ".join(str(seed) for seed in arguments.seeds),
        f"# mappy {mappy.__version__}, preset splice, every chain kept, flank 30",
        "\t".join(COLUMNS),
    ]

    def order(key):
        seed, share, setting, aligned, gap, identity, group = key
        place = (list(SETTINGS).index(setting), int(aligned), int(gap), float(identity), group)
        return (seed == "total", seed, share, *place)

    for key in sorted(rows, key=order):
        counts = rows[key]
        whole = key[-1] == "with_intron"
        values = (
            counts["expected"],
            counts["found"],
            counts["found_nearby"],
            counts["unexpected_rows"] if whole else ".",
            counts["unresolved_rows"] if whole else ".",
        )
        lines.append("\t".join((*key, *map(str, values))))
    arguments.out.parent.mkdir(parents=True, exist_ok=True)
    arguments.out.write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
