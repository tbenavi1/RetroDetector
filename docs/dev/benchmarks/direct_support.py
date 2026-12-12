#!/usr/bin/env python3
"""Direct support at a junction, and what is near it, on long reads of known origin.

``retrodetector junction-evidence`` counts a record for a junction when the record
covers ten transcript bases on each side of it. Run 012 measured, on real reads, what
would be left if a record had to hold the junction (``aligned_at_junction.py``), and
the review agent and the implementation nominated a **direct** condition: five aligned
bases on each side and a read base at each of the two bases that meet at the junction.
Two things were left for reads of known origin (review agent, 11 December 2026):
whether a record with read bases **inserted** between the two bases is direct, and
what the descriptive class for a **possible shift** catches. This script measures both
on simulated long reads, where the origin of every read is known. **It describes. It
changes no count and no call of the package.**

    python docs/dev/benchmarks/direct_support.py --seeds 11 12 13 14 15 \\
        --outdir docs/dev/benchmarks/direct_support

**Other annotated forms of an intron.** The simulator gives a gene one transcript. For
every gene with an event that keeps a junction, this script adds four more transcripts
to the annotation, each with **one** intron of the gene beginning 8 or 4 bases earlier
or later in the genome than it does (``start_minus_8``, ``start_minus_4``,
``start_plus_4``, ``start_plus_8``). The intron is the one of the lowest junction that
an event of the gene keeps. No copy was made from such a form: every copy of the
simulation was made from the annotated transcript. So at the intron of another form,
a read of a copy is a read of **a copy with another boundary than this annotation
has**, which is what a copy made from another form of its gene looks like at the
form it was not made from, and what a copy with a small insertion or deletion at its
junction looks like at the annotated one. The reads are mapped to all the transcripts
with ``map-ont`` and every chain kept, as the workflow does, and to the genome with
``map-ont``. Both stages of the package run with their defaults.

**Three scenarios.** ``exact_copies`` is the panel of the simulator, with reads in
which 0.2% of the bases are changed: a third of the changes substitute a base, a
third insert one after it, and a third delete it. ``exact_copies_noisy_reads`` has
the same genome and the same copies with 3% of the bases changed in that way, so
about 2% of the bases of a read have an insertion or a deletion. **Its reads are other
reads:** the places of the fragments and the errors come from one stream of random
numbers, so the two scenarios are no pair of the same fragments. Compare the
conditions within a scenario. ``diverged_copies`` adds three copies that differ from
their transcript, at target identities of 0.99, 0.95, and 0.9. The tables do not say
where in a copy its differences lie.

**The class of a row,** from what its record does at the junction of its transcript
(the measurements of ``aligned_at_junction.py``) and what the genome stage says of it:

``left_out``
    the genome stage says ``parent_with_intron``. The row does not count.
``gapless``
    the two bases that meet at the junction lie in one stretch of the alignment
    without an insertion, a deletion, or a skip, and that stretch has five transcript
    bases on each side of the junction. The read has the ten bases around the junction
    next to each other, as the transcript has them. Substitutions are allowed.
``held``
    not ``gapless``, with five aligned bases on each side, a read base at each of the
    two bases, and no read base inserted between them: an insertion or a deletion lies
    within five bases of the junction and not at it. ``gapless`` and ``held`` together
    are ``aligned_5_and_junction_held`` of run 012.
``inserted``
    the same with read bases inserted between the two. The three together are
    ``aligned_5_and_boundary_aligned``, the condition that was nominated.
``possible_shift``
    not crossed by one deletion or skip, five aligned bases on each side, and a read
    base at exactly one of the two bases.
``crossed``
    one deletion or skip lies over both bases.
``other``
    none of these.

A molecule is a read here. Its class at an intron is the first of ``gapless``,
``held``, ``inserted``, ``possible_shift``, ``crossed``, ``other``, and ``left_out``
that one of its rows there has, at any transcript of the gene with that intron.

**The origin of a molecule at an intron,** from the truth of the simulation, for the
junction of the annotated transcript that the intron is, or is another form of:

``exact``, an identity such as ``0.95``, or ``control_intron_deletion``
    the read is of such a copy (or of the gene that lost the intron) and holds ten
    transcript bases on each side of that junction. A diverged copy has substitutions,
    and a fifth of its changes are insertions and deletions of one to three bases.
``copy_under_10_on_a_side``
    the read is of a copy and holds fewer than ten of its bases on one side.
``no_copy_of_this_junction``
    anything else. It is what is left over, and is no statement that the read is of
    the gene itself.

It writes three tables, each with one line for a seed and a ``total`` over the seeds.
**``molecules.tsv`` and ``spanning.tsv`` count pairs of a read and an intron, and
``introns.tsv`` counts introns.** A read that holds three junctions is three pairs.

``molecules.tsv``
    for a scenario, a form of the intron (``annotated`` or one of the four), an
    origin, and a class: the pairs **that have a row** of the genome stage at the
    intron. A read that holds a junction and has no row there is in no line of this
    table.
``spanning.tsv``
    for a scenario, a form, and a kind of copy: every pair of a read of such a copy
    and an intron where the read holds ten bases on each side of the junction
    (``spanning_pairs``), whether it has a row or not, then those with a row, those
    that count now, and those that pass each of the three conditions.
``introns.tsv``
    for a scenario, a form, and the copies whose junction the intron is (``no_copy``
    when no event keeps it): the introns, those with ten reads of a copy that hold the
    junction, and the introns that would be called (ten molecules, at an intron that
    the genome stage calls informative) when a molecule counts as now, under
    ``aligned_5_and_boundary_aligned`` (``gapless``, ``held``, or ``inserted``), under
    ``aligned_5_and_junction_held`` (``gapless`` or ``held``), and when it must be
    ``gapless``. ``with_10_possible_shift`` counts the introns with ten molecules of
    that class. **Each column is a count of its own.** The table does not say that a
    called intron is one of those with ten reads of a copy. **A call at another form
    is a call at a boundary that no copy of the sample has.**

The script stops when its count of the molecules that count now at an intron is not
that of the intron table of the genome stage.

**What this does not measure.** The genome is random sequence. The benchmark puts no
repeat and no microhomology at a junction on purpose, and a short match can still be
there by chance, for an aligner to slide a gap along. The tables do not show
how many reads of a gene itself reach the junction stage. Real reads have both (runs
006 and 012). Each of the other forms moves the **start** of an intron in the genome,
and not its end. Pairs of short reads, a paralog next to its gene, and the reach of a read into
the intron in the genome are not here.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tests"))

import conftest  # noqa: E402

from retrodetector.annotation import prepare_annotation  # noqa: E402
from retrodetector.cigar import ALIGNED, REFERENCE_CONSUMING, parse_cigar  # noqa: E402
from retrodetector.genome_evidence import write_genome_evidence  # noqa: E402
from retrodetector.junction_evidence import write_junction_evidence  # noqa: E402
from retrodetector.simulate import diverged_label  # noqa: E402

SHIFTS = (-8, -4, 4, 8)
ANNOTATED = "annotated"
IDENTITIES = (0.99, 0.95, 0.9)
NOISY = 0.03
SCENARIOS = {
    "exact_copies": {},
    "exact_copies_noisy_reads": {"long_error_rate": NOISY},
    "diverged_copies": {"diverged_copies": IDENTITIES, "diverged_indels": 0.2},
}
CLASSES = ("gapless", "held", "inserted", "possible_shift", "crossed", "other", "left_out")
FLANK = 5
NOT_COUNTED = "parent_with_intron"
CONTROL = "control_intron_deletion"
SHORT_SIDE = "copy_under_10_on_a_side"
NO_COPY = "no_copy_of_this_junction"
SUPPORT = conftest.READ_SUPPORT
MOLECULE_COLUMNS = ("scenario", "seed", "form", "origin", "class", "molecules")
INTRON_COUNTS = (
    "introns",
    "with_10_reads_of_a_copy",
    "called_as_now",
    "called_boundary_aligned",
    "called_junction_held",
    "called_gapless",
    "with_10_possible_shift",
)
INTRON_COLUMNS = ("scenario", "seed", "form", "copies", *INTRON_COUNTS)
# the pairs of a read of a copy and an intron where it holds the junction, and the
# last class that passes each count
PASSES = (("counting", "other"), ("boundary_aligned", "inserted"))
PASSES += (("junction_held", "held"), ("gapless", "gapless"))
SPANNING_COUNTS = ("spanning_pairs", "with_a_row", *(name for name, _last in PASSES))
SPANNING_COLUMNS = ("scenario", "seed", "form", "copy", *SPANNING_COUNTS)


def aligned_at_junction():
    path = REPO / "docs/dev/benchmarks/aligned_at_junction.py"
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def table(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def gapless(cigar: str, position: int, junction: int) -> tuple[int, int]:
    """The transcript bases before and after a junction in the one stretch of an
    alignment without an insertion, a deletion, or a skip that holds both bases that
    meet there. ``junction`` is the last base before the junction. 0 and 0 when no such
    stretch holds both. ``60M`` from base 1 at a junction after base 20 gives 20 and 40.
    Padding (``P``) is no gap."""
    start = None
    last = position - 1  # last reference base consumed so far
    for length, code in (*parse_cigar(cigar), (0, "S")):
        if code in ALIGNED:
            start = last + 1 if start is None else start
            last += length
            continue
        if code == "P":  # padding is no gap, as in aligned_at_junction.py
            continue
        if start is not None and start <= junction < last:
            return junction - start + 1, last - junction
        start = None
        if code in REFERENCE_CONSUMING:
            last += length
    return 0, 0


def class_of(at, category: str, block: tuple[int, int] = (0, 0)) -> str:
    """The class of one row, from its record at the junction (``at``, and ``block``
    from ``gapless``) and its genome category."""
    if category == NOT_COUNTED:
        return "left_out"
    if min(block) >= FLANK:
        return "gapless"
    flanks = min(at.aligned_left, at.aligned_right) >= FLANK
    if flanks and at.before_aligned and at.after_aligned:
        return "inserted" if at.inserted else "held"
    if flanks and not at.crossed_by and at.before_aligned != at.after_aligned:
        return "possible_shift"
    if at.crossed_by:
        return "crossed"
    return "other"


def form_of(shift: int) -> str:
    return f"start_{'plus' if shift > 0 else 'minus'}_{abs(shift)}"


def other_forms(gtf: str, junctions: list[dict[str, str]], wanted: dict[str, int]) -> str:
    """Lines of a GTF with four more transcripts for each transcript of ``wanted``.
    Each has the intron of the wanted junction beginning ``shift`` bases later in the
    genome: the exon before that intron in the genome ends ``shift`` bases later."""
    exons: dict[str, list[list[str]]] = defaultdict(list)
    for line in gtf.splitlines():
        fields = line.split("\t")
        if len(fields) == 9 and fields[2] == "exon":
            name = fields[8].split('transcript_id "')[1].split('"')[0]
            exons[name].append(fields)
    lines = []
    for transcript, index in sorted(wanted.items()):
        (row,) = [
            row
            for row in junctions
            if row["transcript_id"] == transcript and int(row["junction_index"]) == index
        ]
        before = int(row["intron_start"]) - 1  # the last base of the exon before the intron
        if not any(int(fields[4]) == before for fields in exons[transcript]):
            raise SystemExit(f"{transcript}: no exon ends at {before}")
        for shift in SHIFTS:
            name = f"{transcript}.{form_of(shift)}"
            for fields in exons[transcript]:
                changed = list(fields)
                if int(fields[4]) == before:
                    changed[4] = str(before + shift)
                    if int(changed[4]) - int(changed[3]) < 20:
                        raise SystemExit(f"{name}: the exon is too short for the shift")
                changed[8] = fields[8].replace(f'"{transcript}"', f'"{name}"')
                lines.append("\t".join(changed))
    return "\n".join(lines) + "\n"


def kinds_by_event(base) -> dict[str, str]:
    """What each event with a junction is: ``exact``, an identity, or the control."""
    diverged = {
        diverged_label(value): f"{value:g}" for value in base.simulation.scenario.diverged_copies
    }
    found = {}
    for event in base.events.values():
        if not event.retained_junctions:
            continue
        if event.kind == "retrocopy":
            found[event.event_id] = diverged.get(event.label, "exact")
        elif event.kind == "intron_deletion":
            found[event.event_id] = CONTROL
        else:
            raise SystemExit(f"an event of the kind {event.kind!r} has junctions")
    return found


def one_sample(root: Path, seed: int, options: dict) -> tuple[Counter, Counter, Counter]:
    import mappy

    aligned = aligned_at_junction()
    base = conftest.simulate_long(root, seed, **options)
    annotated = table(root / "ref/annotation/annotation.junctions.tsv")
    kinds = kinds_by_event(base)
    # the junction of each gene whose intron gets other forms
    wanted: dict[str, int] = {}
    for event in base.events.values():
        for junction in event.retained_junctions:
            known = wanted.get(event.transcript_id, junction.index)
            wanted[event.transcript_id] = min(known, junction.index)
    gtf = (root / "sim/annotation.gtf").read_text()
    (root / "forms.gtf").write_text(gtf + other_forms(gtf, annotated, wanted))
    prepare_annotation(root / "sim/reference.fa", root / "forms.gtf", root / "forms")
    junctions = root / "forms/annotation/annotation.junctions.tsv"
    # every intron of the annotation with the other forms: its form, and the junction
    # of the annotated transcript that it is, or is another form of
    about: dict[tuple, tuple[str, tuple[str, int]]] = {}
    for row in table(junctions):
        transcript, _dot, form = row["transcript_id"].partition(".")
        intron = (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
        index = int(row["junction_index"])
        if not form:
            about[intron] = (ANNOTATED, (transcript, index))
        elif index == wanted[transcript]:
            about.setdefault(intron, (form, (transcript, index)))
    transcripts = str(root / "forms/annotation/annotation.multiexon.fa")
    aligner = mappy.Aligner(transcripts, preset="map-ont", extra_flags=conftest.ALL_CHAINS)
    lines = conftest.sam_lines_from_minimap2(aligner, base.reads.values())
    write_junction_evidence(lines, junctions, root / "out", "tx")
    evidence = root / "out/tx/tx.junction_evidence.tsv"
    genome = mappy.Aligner(str(root / "sim/reference.fa"), preset="map-ont")
    genome_lines = conftest.sam_lines_from_minimap2(genome, base.reads.values())
    write_genome_evidence(genome_lines, junctions, evidence, root / "out", "g")
    aligned.write_records(lines, evidence, root / "out/records.tsv")
    measured = aligned.load_records(str(root / "out/records.tsv"))
    # the class of each read at each intron: the first that one of its rows has
    classes: dict[tuple, dict[str, int]] = defaultdict(dict)
    for row in table(root / "out/g/g.genome_evidence.tsv"):
        key = (int(row["record_number"]), row["transcript_id"], row["junction_index"])
        record = lines[key[0] - 1].split("\t")
        if (record[0], record[2]) != (row["read_name"], row["transcript_id"]):
            raise SystemExit(f"seed {seed}: record {key[0]} is not the one of its row")
        block = gapless(record[5], int(record[3]), int(row["junction_position"]))
        rank = CLASSES.index(class_of(measured[key], row["category"], block))
        intron = (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
        of_intron = classes[intron]
        of_intron[row["read_name"]] = min(rank, of_intron.get(row["read_name"], rank))
    stage = {
        (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"]): row
        for row in table(root / "out/g/g.genome_intron_support.tsv")
    }
    # the reads of a copy at a junction of an annotated transcript, by how much they hold
    holds: dict[tuple[str, int], dict[str, tuple[str, int]]] = defaultdict(dict)
    for read in base.reads.values():
        for junction in read.junctions:
            if junction.origin in kinds:
                where = (junction.transcript_id, junction.index)
                holds[where][read.name] = (junction.origin, min(junction.left, junction.right))
    retained = defaultdict(set)
    for event in base.events.values():
        for junction in event.retained_junctions:
            retained[(event.transcript_id, junction.index)].add(kinds[event.event_id])
    molecules: Counter = Counter()
    introns: Counter = Counter()
    pairs: Counter = Counter()
    for intron, (form, where) in about.items():
        of_copies = holds.get(where, {})
        spanning = sum(bases >= conftest.OVERHANG for _origin, bases in of_copies.values())
        found = classes.get(intron, {})
        # every read of a copy that holds the junction, with a row here or without
        for name, (origin, bases) in of_copies.items():
            if bases < conftest.OVERHANG:
                continue
            pairs[(form, kinds[origin], "spanning_pairs")] += 1
            if name in found:
                pairs[(form, kinds[origin], "with_a_row")] += 1
                for column, last in PASSES:
                    pairs[(form, kinds[origin], column)] += found[name] <= CLASSES.index(last)
        tally = Counter()
        for name, rank in found.items():
            origin, bases = of_copies.get(name, ("", 0))
            if not origin:
                said = NO_COPY
            else:
                said = kinds[origin] if bases >= conftest.OVERHANG else SHORT_SIDE
            molecules[(form, said, CLASSES[rank])] += 1
            tally[CLASSES[rank]] += 1
        line = stage.get(intron)
        counting = sum(tally.values()) - tally["left_out"]
        if (line is None) != (not found) or (
            line and int(line["supporting_molecules"]) != counting
        ):
            raise SystemExit(f"seed {seed}: {intron} has {counting} molecules that count here")
        informative = line is not None and line["junction_informative"] != "no"
        if line is not None and (line["meets_min_support"] == "yes") != (
            informative and counting >= SUPPORT
        ):
            raise SystemExit(f"seed {seed}: the call at {intron} is not that of the stage")
        copies = "+".join(sorted(retained[where])) or "no_copy"
        held = tally["gapless"] + tally["held"]
        introns[(form, copies, "introns")] += 1
        introns[(form, copies, "with_10_reads_of_a_copy")] += spanning >= SUPPORT
        introns[(form, copies, "called_as_now")] += informative and counting >= SUPPORT
        for name, count in (
            ("called_boundary_aligned", held + tally["inserted"]),
            ("called_junction_held", held),
            ("called_gapless", tally["gapless"]),
        ):
            introns[(form, copies, name)] += informative and count >= SUPPORT
        introns[(form, copies, "with_10_possible_shift")] += tally["possible_shift"] >= SUPPORT
    return molecules, introns, pairs


def write(path: Path, head: list[str], columns: tuple[str, ...], rows: list[tuple]) -> None:
    lines = [*head, "\t".join(columns), *("\t".join(map(str, row)) for row in rows)]
    path.write_text("\n".join(lines) + "\n")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seeds", type=int, nargs="+", required=True)
    parser.add_argument("--outdir", required=True)
    options = parser.parse_args()
    import mappy

    head = [
        "# docs/dev/benchmarks/direct_support.py --seeds " + " ".join(map(str, options.seeds)),
        f"# mappy {mappy.__version__}, reads to transcripts with map-ont and every chain kept",
    ]
    forms = (ANNOTATED, *map(form_of, SHIFTS))
    molecule_rows, intron_rows, pair_rows = [], [], []
    for scenario, changes in SCENARIOS.items():
        totals = (Counter(), Counter(), Counter())
        for seed in (*options.seeds, "total"):
            if seed == "total":
                molecules, introns, pairs = totals
            else:
                with tempfile.TemporaryDirectory() as root:
                    molecules, introns, pairs = one_sample(Path(root), seed, changes)
                for total, counts in zip(totals, (molecules, introns, pairs), strict=True):
                    total.update(counts)
                print(scenario, seed, file=sys.stderr, flush=True)
            groups = sorted({key[:2] for key in pairs}, key=lambda k: (forms.index(k[0]), k[1]))
            for form, copy in groups:
                counts = [pairs[(form, copy, name)] for name in SPANNING_COUNTS]
                pair_rows.append((scenario, seed, form, copy, *counts))
            for form, origin, kind in sorted(
                molecules, key=lambda key: (forms.index(key[0]), key[1], CLASSES.index(key[2]))
            ):
                count = molecules[(form, origin, kind)]
                molecule_rows.append((scenario, seed, form, origin, kind, count))
            groups = sorted({key[:2] for key in introns}, key=lambda k: (forms.index(k[0]), k[1]))
            for form, copies in groups:
                counts = [introns[(form, copies, name)] for name in INTRON_COUNTS]
                intron_rows.append((scenario, seed, form, copies, *counts))
    outdir = Path(options.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    write(outdir / "molecules.tsv", head, MOLECULE_COLUMNS, molecule_rows)
    write(outdir / "introns.tsv", head, INTRON_COLUMNS, intron_rows)
    write(outdir / "spanning.tsv", head, SPANNING_COLUMNS, pair_rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
