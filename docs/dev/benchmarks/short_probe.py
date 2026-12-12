#!/usr/bin/env python3
"""The genome stage before and after a change of its rule, row by row, on reads of
known origin.

``retrodetector genome-evidence`` leaves out a read that holds the intron between two
read bases, each ``--probe`` bases out from the junction. Until 11 December 2026 it
measured its slack against the whole intron, so at a probe of 10 with the slack of 10
one aligned base of the intron was enough to leave a read out (dev code review of
11 December 2026, point 1). The rule now asks for the bases that the read can show,
all but a fifth of them (``genome_evidence.intron_bases_needed``), takes read bases
nearer to the junction than five bases to show nothing, and asks one record to cover
the read between the two bases.

This script runs both rules on the same alignments and counts the rows by the category
before and the category after. ``--before`` is a checkout of the repository from before
the change (commit ``c260bc5``), and the code after it is the checkout that holds this
script. It needs ``mappy`` for the long reads, and ``bwa`` and ``samtools`` on the PATH
for the pairs. The published tables were made with minimap2 2.31, bwa 0.7.17, and
samtools 1.16.1.

    git worktree add /tmp/before c260bc5
    python docs/dev/benchmarks/short_probe.py long --before /tmp/before \\
        --seeds 11 12 13 14 15 16 17 18 19 20 \\
        --out docs/dev/benchmarks/short_probe/long_reads.tsv
    python docs/dev/benchmarks/short_probe.py pairs --before /tmp/before \\
        --seeds 11 12 13 14 --read-lengths 150 76 \\
        --out docs/dev/benchmarks/short_probe/diverged_pairs.tsv

``long``
    the simulated long reads of the test suite (``tests/conftest.map_long_reads``),
    mapped to the genome with ``map-ont``, as ``docs/dev/benchmarks/parent_reads.py``
    maps them. They hold reads of a parent gene that pass the junction stage.
``pairs``
    simulated pairs of copies that differ from their parent (95%, 90%, and 85%
    identity, a fifth of the differences insertions and deletions), with the annotation
    as simulated and with other forms of each gene added, as
    ``docs/dev/benchmarks/anchored_support.py`` makes them.

Columns: ``reads`` (``long`` or ``pairs``), ``read_length`` (``.`` for long reads),
``annotation``, ``probe``, ``spans`` (whether the read or pair spans the junction of
the row by the simulator: ``spans`` or ``does_not_span``), ``category_before``,
``category_after``, and ``rows``. A row is one row of ``genome_evidence.tsv``: one
record at one junction. Every row of every sample is counted, and the script stops if
the two rules do not write the same rows in the same order.

The simulated genome is random sequence, without repeats or gene families. What the
change does on real reads is another question (run specification 013).
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tests"))
sys.path.insert(0, str(REPO / "docs/dev/benchmarks"))

from retrodetector import genome_evidence as after  # noqa: E402
from retrodetector.junction_evidence import write_junction_evidence  # noqa: E402

COLUMNS = (
    "reads",
    "read_length",
    "annotation",
    "probe",
    "spans",
    "category_before",
    "category_after",
    "rows",
)
LONG_PROBES = (0, 5, 10, 20, 50)
PAIR_PROBES = (0, 5, 10, 20)
ROW = ("record_number", "read_name", "transcript_id", "junction_index")


def rule_before(checkout: Path):
    """The genome stage of another checkout, loaded beside the one of this checkout."""
    source = checkout / "src/retrodetector"
    for name in [name for name in sys.modules if name.split(".")[0] == "retrodetector_before"]:
        del sys.modules[name]
    spec = importlib.util.spec_from_file_location(
        "retrodetector_before", source / "__init__.py", submodule_search_locations=[str(source)]
    )
    package = importlib.util.module_from_spec(spec)
    sys.modules["retrodetector_before"] = package
    spec.loader.exec_module(package)
    module = importlib.import_module("retrodetector_before.genome_evidence")
    if hasattr(module, "intron_bases_needed"):
        raise SystemExit(f"{checkout} already has the changed rule")
    return module


def table(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def both(before, genome, junctions: Path, evidence: Path, out: Path, probe: int):
    """The rows of the two rules for one sample at one probe, side by side."""
    rows = {}
    for name, module in (("before", before), ("after", after)):
        module.write_genome_evidence(
            genome, junctions, evidence, out, f"{name}{probe}", probe=probe
        )
        rows[name] = table(out / f"{name}{probe}/{name}{probe}.genome_evidence.tsv")
    if [[row[column] for column in ROW] for row in rows["before"]] != [
        [row[column] for column in ROW] for row in rows["after"]
    ]:
        raise SystemExit(f"probe {probe}: the two rules do not write the same rows")
    return zip(rows["before"], rows["after"], strict=True)


def long_reads(before, seeds: list[int]) -> Counter:
    import conftest
    import mappy

    counts: Counter = Counter()
    for seed in seeds:
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder).resolve()
            run = conftest.map_long_reads(root, seed)
            junctions = root / "ref/annotation/annotation.junctions.tsv"
            write_junction_evidence(run.sam_lines, junctions, root / "out", "tx")
            evidence = root / "out/tx/tx.junction_evidence.tsv"
            spanning = {
                where: set().union(*origins.values()) for where, origins in run.spanning.items()
            }
            aligner = mappy.Aligner(str(root / "sim/reference.fa"), preset="map-ont")
            genome = list(conftest.sam_lines_from_minimap2(aligner, run.reads.values()))
            for probe in LONG_PROBES:
                for was, now in both(before, genome, junctions, evidence, root / "out", probe):
                    where = (now["transcript_id"], int(now["junction_index"]))
                    spans = now["read_name"] in spanning.get(where, set())
                    kind = "spans" if spans else "does_not_span"
                    counts[
                        ("long", ".", "as_simulated", probe, kind, was["category"], now["category"])
                    ] += 1
        print(f"long reads, seed {seed}", file=sys.stderr, flush=True)
    return counts


def pairs(before, seeds: list[int], lengths: list[int]) -> Counter:
    import anchored_support as controls
    import short_read_stage as stage

    missing = stage.missing_tools()
    if missing:
        raise SystemExit(f"needs {' and '.join(missing)} on the PATH")
    counts: Counter = Counter()
    for length in lengths:
        for annotation in controls.ANNOTATIONS:
            for seed in seeds:
                with tempfile.TemporaryDirectory() as folder:
                    mapped = stage.map_reads(
                        Path(folder) / "sample",
                        seed,
                        alternates=annotation == controls.ANNOTATIONS[1],
                        short_read_length=length,
                        diverged_copies=controls.DIVERGED,
                        diverged_indels=controls.INDEL_SHARE,
                    )
                    _group, spanning = controls.groups_of(mapped)
                    junctions = mapped.root / "ref/annotation/annotation.junctions.tsv"

                    def sam(name: str, header: bool, work=mapped.work) -> list[str]:
                        command = ["samtools", "view", *(["-h"] if header else [])]
                        done = subprocess.run(
                            [*command, f"{name}.sorted.bam"],
                            cwd=work,
                            check=True,
                            capture_output=True,
                            text=True,
                        )
                        return done.stdout.splitlines(True)

                    out = mapped.root / "stages"
                    write_junction_evidence(sam("transcripts", True), junctions, out, "tx")
                    evidence = out / "tx/tx.junction_evidence.tsv"
                    genome = sam("genome", False)
                    for probe in PAIR_PROBES:
                        for was, now in both(before, genome, junctions, evidence, out, probe):
                            intron = tuple(
                                now[c] for c in ("gene_id", "contig", "intron_start", "intron_end")
                            )
                            spans = now["read_name"] in spanning[intron]
                            kind = "spans" if spans else "does_not_span"
                            key = ("pairs", length, annotation, probe, kind)
                            counts[(*key, was["category"], now["category"])] += 1
                print(f"pairs of {length}, {annotation}, seed {seed}", file=sys.stderr, flush=True)
    return counts


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("reads", choices=("long", "pairs"))
    parser.add_argument("--before", type=Path, required=True)
    parser.add_argument("--seeds", type=int, nargs="+", required=True)
    parser.add_argument("--read-lengths", type=int, nargs="+", default=[150, 76])
    parser.add_argument("--out", type=Path, required=True)
    options = parser.parse_args()
    before = rule_before(options.before)
    if options.reads == "long":
        counts = long_reads(before, options.seeds)
        said = ""
    else:
        counts = pairs(before, options.seeds, options.read_lengths)
        said = " --read-lengths " + " ".join(map(str, options.read_lengths))
    order = {"long": LONG_PROBES, "pairs": PAIR_PROBES}[options.reads]
    options.out.parent.mkdir(parents=True, exist_ok=True)
    with open(options.out, "w", newline="") as handle:
        handle.write(
            f"# docs/dev/benchmarks/short_probe.py {options.reads} --seeds "
            + " ".join(map(str, options.seeds))
            + said
            + "\n"
        )
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(COLUMNS)
        for key in sorted(counts, key=lambda key: (key[:3], order.index(key[3]), key[4:])):
            writer.writerow([*key, counts[key]])
    return 0


if __name__ == "__main__":
    sys.exit(main())
