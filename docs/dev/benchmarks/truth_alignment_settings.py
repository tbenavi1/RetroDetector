#!/usr/bin/env python3
"""How well does the truth-set script find simulated junctions, by minimap2 seed setting?

For each seed this simulates one genome and sample with six diverged copies, aligns the
spliced transcripts to the reference and to both haplotypes with ``minimap2 -x splice``
at several seed settings, runs ``docs/dev/truth-sets/assembly_junctions.py``, and
compares the result with what the simulation holds. It uses the same code as the test
suite (``tests/assembly_truth.py``) and needs mappy. The published table was made with
mappy 2.31.

    python docs/dev/benchmarks/truth_alignment_settings.py \\
        --seeds 11 12 13 14 15 --out docs/dev/benchmarks/truth_alignment_settings/junctions.tsv

One row per seed, setting, and group, and a ``total`` over the seeds. The unit is one
junction at one place on one assembly, and the three assemblies of a seed are added up.
Groups:

``exact_copies``
    Junctions without their intron in a copy that is identical to its parent, and at the
    parent where the control deleted an intron.
``diverged_99`` to ``diverged_75``
    The same in the copy at that identity. Substitutions only.
``with_intron``
    Junctions with their intron: every gene, and the duplicated gene of the control.

``expected`` counts what the simulation holds and ``found`` what the script reports in
the right state within 3 bases. ``unexpected_rows`` is filled on the ``with_intron`` row
and counts every row of the setting that matches nothing.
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
SETTINGS = {
    "k15_w5_default": (),
    "k13_w5": (("k", 13),),
    "k11_w5": (("k", 11),),
    "k11_w3": (("k", 11), ("w", 3)),
    "k9_w3": (("k", 9), ("w", 3)),
}
COLUMNS = ("seed", "setting", "group", "expected", "found", "unexpected_rows")


def group_of(label: str) -> str:
    if label.startswith("ref_diverged_"):
        return "diverged_" + label.removeprefix("ref_diverged_")
    if label in ("parent", "control_dna_duplication"):
        return "with_intron"
    return "exact_copies"


def tally(simulation, root: Path, mapping) -> dict[str, Counter]:
    """Counts per group for one simulation and one setting, over the three assemblies."""
    counts: dict[str, Counter] = {}
    for assembly in assembly_truth.ASSEMBLIES:
        rows = assembly_truth.junction_rows(simulation, root, assembly, mapping)
        expected = assembly_truth.expected_junctions(simulation, assembly)
        result = assembly_truth.compare(rows, expected)
        for outcome in ("found", "missed"):
            for label, keys in result[outcome].items():
                group = counts.setdefault(group_of(label), Counter())
                group["expected"] += len(keys)
                group["found"] += len(keys) if outcome == "found" else 0
        counts.setdefault("with_intron", Counter())["unexpected_rows"] += len(result["unexpected"])
    return counts


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seeds", type=int, nargs="+", required=True)
    parser.add_argument("--out", type=Path, required=True)
    arguments = parser.parse_args()
    import mappy

    rows: dict[tuple, Counter] = {}
    with tempfile.TemporaryDirectory() as workdir:
        for seed in arguments.seeds:
            root = Path(workdir).resolve() / f"seed{seed}"
            scenario = Scenario(seed=seed, long_depth=0, short_depth=0, diverged_copies=IDENTITIES)
            simulation = write_simulation(scenario, root / "sim")
            prepare_annotation(root / "sim/reference.fa", root / "sim/annotation.gtf", root / "ref")
            for setting, mapping in SETTINGS.items():
                for group, counts in tally(simulation, root, mapping).items():
                    rows[(str(seed), setting, group)] = counts
                    rows.setdefault(("total", setting, group), Counter()).update(counts)
    lines = [
        "# made by docs/dev/benchmarks/truth_alignment_settings.py --seeds "
        + " ".join(str(seed) for seed in arguments.seeds),
        f"# mappy {mappy.__version__}, preset splice, every chain kept",
        "\t".join(COLUMNS),
    ]

    def order(key):
        seed, setting, group = key
        return (seed == "total", seed, list(SETTINGS).index(setting), group)

    for key in sorted(rows, key=order):
        counts = rows[key]
        unexpected = str(counts["unexpected_rows"]) if key[2] == "with_intron" else "."
        lines.append("\t".join((*key, str(counts["expected"]), str(counts["found"]), unexpected)))
    arguments.out.parent.mkdir(parents=True, exist_ok=True)
    arguments.out.write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
