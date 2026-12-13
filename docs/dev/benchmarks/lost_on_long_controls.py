#!/usr/bin/env python3
"""Long reads of known origin: the molecules that a flank takes away, and what their
rows have beside the junction, as run 016 counted them on real long reads.

``lost_on_controls.py`` did this on read pairs mapped with ``bwa mem``. The numbers of
run 016 that it was to be set beside are mostly of long reads mapped with minimap2,
so the review agent asked for the same on the long-read controls of
``direct_support.py`` (13 December 2026). **It is a description of simulated samples.
No rule is proposed by it, and a share in it says nothing of a real read.**

    python docs/dev/benchmarks/lost_on_long_controls.py --seeds 11 12 13 14 15 \\
        --scenarios exact_copies --out docs/dev/benchmarks/direct_support/lost_exact_copies.tsv

**The samples are those of** ``direct_support.py``: its three scenarios, each apart
(``exact_copies``, ``exact_copies_noisy_reads``, and ``diverged_copies``), with the
reads mapped to the transcripts with ``map-ont`` and every chain kept, and to the
genome with ``map-ont``. **Each sample is counted with two annotations, apart:** the
annotation as simulated, and the one of ``direct_support.py`` with four other forms of
one intron of every gene with an event, 4 and 8 bases off. **The counter is that of
run 016** (``aligned_at_junction.lost_lines``) with its three pairs of rules.

One line for an intron that the first rule of a pair calls. The columns of
``.lost.tsv`` are as there, and before them:

``site``
    ``annotated`` for an intron of the annotation as simulated, and the form otherwise
    (``start_minus_8`` and so on).
``copy``
    the copies that hold the junction, or the junction that the form is a form of:
    ``exact``, the identity that a diverged copy was asked for, the control with an
    intron deleted in a parent, several joined by ``+``, or ``no_copy``.
``spanned``
    ``ten`` when ten reads of those copies have ten bases on each side of the
    junction, by where the reads came from, and ``fewer`` otherwise.
``source_start``, ``source_end``
    the intron that a form is a form of, and the intron itself otherwise.
``copy_indel``, ``run_left``, ``left_gap``, ``run_right``, ``right_gap``
    as in ``lost_on_controls.py``, for the retrocopy at the junction whose inserted or
    deleted base lies nearest to it. ``.`` where no retrocopy holds the junction.

``--summarize TABLE ... --out SUMMARY`` adds the lines up over the seeds, as
``lost_on_controls.py --summarize`` does, with the scenario in the place of the read
length.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import sys
import tempfile
from collections import defaultdict
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
FLANKS = (1, 3, 5)
ANNOTATIONS = ("as_simulated", "with_other_forms")
KEYS = ("scenario", "seed", "annotation")
OF_COPY = ("run_left", "left_gap", "run_right", "right_gap")
ADDED = ("site", "copy", "spanned", "source_start", "source_end", "copy_indel", *OF_COPY)


def script(name: str):
    path = HERE / f"{name}.py"
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules.setdefault(path.stem, module)
    spec.loader.exec_module(module)
    return module


def one_sample(root: Path, seed: int, options: dict, with_forms: bool) -> list[dict]:
    """The lines of one sample under one annotation."""
    import mappy

    direct, pairs_of, controls = (
        script("direct_support"),
        script("lost_on_controls"),
        script("anchored_support"),
    )
    conftest, aligned = direct.conftest, direct.aligned_at_junction()
    base = conftest.simulate_long(root, seed, **options)
    kinds = direct.kinds_by_event(base)
    annotation = root / "ref"
    if with_forms:
        annotated = direct.table(root / "ref/annotation/annotation.junctions.tsv")
        wanted: dict[str, int] = {}
        for event in base.events.values():
            for junction in event.retained_junctions:
                known = wanted.get(event.transcript_id, junction.index)
                wanted[event.transcript_id] = min(known, junction.index)
        gtf = (root / "sim/annotation.gtf").read_text()
        (root / "forms.gtf").write_text(gtf + direct.other_forms(gtf, annotated, wanted))
        direct.prepare_annotation(root / "sim/reference.fa", root / "forms.gtf", root / "forms")
        annotation = root / "forms"
    junctions = annotation / "annotation/annotation.junctions.tsv"
    # every intron: its site, and the junction of the annotated transcript that it is,
    # or is another form of, with the intron of that junction
    about: dict[tuple, tuple[str, tuple[str, int]]] = {}
    intron_of: dict[tuple[str, int], tuple] = {}
    for row in direct.table(junctions):
        transcript, _dot, form = row["transcript_id"].partition(".")
        intron = (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
        index = int(row["junction_index"])
        if not form:
            about[intron] = (direct.ANNOTATED, (transcript, index))
            intron_of[(transcript, index)] = intron
        elif index == wanted[transcript]:
            about.setdefault(intron, (form, (transcript, index)))
    transcripts = str(annotation / "annotation/annotation.multiexon.fa")
    aligner = mappy.Aligner(transcripts, preset="map-ont", extra_flags=conftest.ALL_CHAINS)
    lines = conftest.sam_lines_from_minimap2(aligner, base.reads.values())
    direct.write_junction_evidence(lines, junctions, root / "out", "tx")
    evidence = root / "out/tx/tx.junction_evidence.tsv"
    genome = mappy.Aligner(str(root / "sim/reference.fa"), preset="map-ont")
    genome_lines = conftest.sam_lines_from_minimap2(genome, base.reads.values())
    direct.write_genome_evidence(genome_lines, junctions, evidence, root / "out", "g")
    aligned.write_records(lines, evidence, root / "out/records.tsv")
    measured = aligned.load_records(str(root / "out/records.tsv"))
    overhang = {at.overhang for at in measured.values()}.pop()
    conditions = aligned.conditions_for(aligned.DEFAULT_ALIGNED, overhang, FLANKS)
    needed = ("record_number", "read_group", "read_name", "mate", "gene_id", "transcript_id")
    needed += ("junction_index", "contig", "intron_start", "intron_end", "category")
    rows_path = str(root / "out/g/g.genome_evidence.tsv")
    rows = aligned.columns_of(rows_path, needed)[1]
    found = aligned.regroup(rows, measured, conditions, rows_path)
    informative = {}
    for row in direct.table(root / "out/g/g.genome_intron_support.tsv"):
        intron = (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
        informative[intron] = row["junction_informative"]
        now = len(found.counting[aligned.AS_NOW].get(intron, ()))
        if now != int(row["supporting_molecules"]):
            raise SystemExit(f"seed {seed}: {intron} has {now} molecules that count here")
    counted = SimpleNamespace(rows=rows, measured=measured, conditions=conditions, found=found)
    pairs = aligned.lost_pairs(pairs_of.PAIRS, conditions)
    made, _breaks = aligned.lost_lines(pairs, counted, informative, direct.SUPPORT)
    # the reads of a copy that hold a junction, and the copies that keep it
    spanning: dict[tuple[str, int], int] = defaultdict(int)
    for read in base.reads.values():
        for junction in read.junctions:
            if junction.origin in kinds and min(junction.left, junction.right) >= conftest.OVERHANG:
                spanning[(junction.transcript_id, junction.index)] += 1
    retained = defaultdict(set)
    beside: dict[tuple[str, int], tuple] = {}
    for event in base.events.values():
        for junction in event.retained_junctions:
            where = (event.transcript_id, junction.index)
            retained[where].add(kinds[event.event_id])
            if event.kind == "retrocopy":
                runs = controls.runs_beside(event, junction.position)
                known = beside.get(where)
                if known is None or min(runs[0], runs[2]) < min(known[0], known[2]):
                    beside[where] = runs
    found_lines = []
    for values in made:
        line = dict(zip(aligned.LOST_COLUMNS, values, strict=True))
        intron = tuple(line[name] for name in aligned.INTRON)
        site, where = about[intron]
        source = intron_of[where]
        runs = beside.get(where)
        here = {"site": site, "copy": "+".join(sorted(retained[where])) or "no_copy"}
        here["spanned"] = "ten" if spanning[where] >= direct.SUPPORT else "fewer"
        here |= {"source_start": source[2], "source_end": source[3]}
        of_copy = None if runs is None else dict(zip(OF_COPY, runs, strict=True))
        here["copy_indel"] = pairs_of.copy_indel(of_copy, controls.FLANK, controls.WINDOW)
        here |= dict.fromkeys(OF_COPY, ".") if of_copy is None else of_copy
        found_lines.append(here | line)
    return found_lines


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seeds", type=int, nargs="+")
    parser.add_argument("--scenarios", nargs="+")
    parser.add_argument("--summarize", nargs="+", metavar="TABLE")
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    if bool(options.summarize) == bool(options.seeds):
        raise SystemExit(
            "give --seeds to count samples, or --summarize with a table of this script"
        )
    pairs_of = script("lost_on_controls")
    if options.summarize:
        lines = [line for path in options.summarize for line in pairs_of.read_table(path)]
        made = pairs_of.summarize(lines, "scenario", "annotated")
        with open(options.out, "w") as out:
            names = " ".join(Path(path).name for path in options.summarize)
            out.write(
                f"# made by docs/dev/benchmarks/lost_on_long_controls.py --summarize {names}\n"
            )
            columns = ("scenario", *pairs_of.SUMMARY_COLUMNS[1:])
            writer = csv.DictWriter(out, columns, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(made)
        return 0
    import mappy

    direct = script("direct_support")
    aligned = direct.aligned_at_junction()
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    lines: list[dict] = []
    for scenario in options.scenarios or direct.SCENARIOS:
        for annotation in ANNOTATIONS:
            for seed in options.seeds:
                with tempfile.TemporaryDirectory() as root:
                    changes = direct.SCENARIOS[scenario]
                    made = one_sample(Path(root), seed, changes, annotation == ANNOTATIONS[1])
                head = {"scenario": scenario, "seed": seed, "annotation": annotation}
                lines.extend(head | line for line in made)
                print(scenario, annotation, seed, file=sys.stderr, flush=True)
    with open(options.out, "w") as out:
        out.write(
            "# made by docs/dev/benchmarks/lost_on_long_controls.py --seeds "
            + " ".join(map(str, options.seeds))
            + (" --scenarios " + " ".join(options.scenarios) if options.scenarios else "")
            + "\n"
        )
        out.write(f"# mappy {mappy.__version__}, map-ont, every chain kept for the transcripts\n")
        columns = (*KEYS, *ADDED, *aligned.LOST_COLUMNS)
        writer = csv.DictWriter(out, columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(lines)
    return 0


if __name__ == "__main__":
    sys.exit(main())
