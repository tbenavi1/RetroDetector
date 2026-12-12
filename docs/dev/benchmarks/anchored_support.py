#!/usr/bin/env python3
"""Short read pairs of known origin: what asking for aligned bases at a junction, or
for the junction's own two bases, would remove and what it would cost.

The evidence stage counts a record that covers ten transcript bases on each side of a
junction, whether or not a read base is aligned there. ``aligned_at_junction.py``
measures candidate conditions on the rows of a run. This script runs it on simulated
samples, where it is known which pairs hold which junction.

    python docs/dev/benchmarks/anchored_support.py --seeds 11 12 13 14 15 \\
        --read-lengths 76 --out docs/dev/benchmarks/anchored_support/controls_76.tsv

**The samples.** The panel of the simulator, with three more copies that have diverged
from their parents (95%, 90%, and 85% identity, a fifth of the changes insertions or
deletions of one to three bases). Their pairs are the control for what a condition
costs: a copy with a small deletion at a junction is still a copy.

**The annotations** (``annotation``). ``as_simulated`` is the one that the simulator
wrote, with one transcript for a gene. ``with_alternates`` has up to three more for
every gene, each one change away from the first (``tests/short_read_stage.py``,
``add_alternates``): the second exon 3 or 6 bases longer or shorter at its first
junction, or an exon of 6, 12, 20, or 30 bases added inside the last intron. The
simulation knows nothing of them, so no copy holds a junction that only one of them
has, and every molecule that counts there counts for a junction that it does not hold.
They are the control for what a condition removes.

The pairs are mapped as the workflow maps them (``bwa mem -B 3 -D 0.0 -X 10.0 -h 1000``
to the transcripts, the defaults to the genome), and the stages are
``junction-evidence`` and ``genome-evidence --probe 10``.

One row for a read length, a seed or ``total``, an annotation, a group of introns, and
a condition. **The groups** are set for each sample before anything is tallied:

``intron``
    ``simulated`` for an intron of the first transcript of a gene. For an intron that
    only another form has: its kind and size, as ``extra_exon_20``.
``copy``
    the copy that holds the intron: ``identical``, ``diverged_95``, ``diverged_90``,
    ``diverged_85``, or ``none``. The number is the identity that was asked for, and
    the one that a copy came out with is another. For an intron of another form, the
    copy that holds the intron of the first transcript that it was made from.

    **Without ``--events apart`` two things are pooled, as on 11 December 2026**
    (review agent, 12 December 2026). ``identical`` is then also the intron that the
    panel deletes from a parent on one haplotype (``control_intron_deletion``). Pairs
    of that haplotype hold the junction, and no retrocopy is there. And ``none`` is
    then every intron that no event holds, whether or not a truncated copy of the gene
    holds another of its introns. ``controls_*.tsv`` were made that way, and stay.

    With ``--events apart`` they are told apart before anything is counted:
    ``parent_deletion`` for the intron of the deletion control, ``other_intron`` for an
    intron that no event holds in a gene where an event holds another (a truncated
    copy, or the deletion), and ``none`` for an intron of a gene without any event
    that holds a junction. ``identical`` is then an intron of a retrocopy only.
``spanned``
    how many pairs of a copy span that junction by one mate, with ten bases of the
    copy on each side, by the simulator: ``ten`` or more, ``fewer``, or ``none``. For
    an intron of another form, again of the intron that it was made from.

**A right call** is a called intron of ``simulated`` with ``ten``. A call of
``simulated`` with ``none`` has no copy behind it. A call of an intron of another form
is for a boundary that the transcript that the copy was made from does not have,
whatever is beside it. With ``--events apart`` a right call of ``identical`` or of a
diverged copy is a call of a retrocopy, and one of ``parent_deletion`` is a junction
that is found in a parent, which is no retrocopy.

**The conditions** are those of ``aligned_at_junction.py``: ``as_now``, a minimum of
1, 5, or 10 aligned read bases on each side of the junction, no deletion over both
bases that meet at the junction (``not_crossed``), a read base aligned to each of the
two (``boundary_aligned``), and pairs of those. ``junction_held`` asks in addition that
no read base is inserted between the two, which the others leave to the insertion
allowance of the evidence stage. Each is applied to the rows before the molecules of
an intron are counted again.

The columns of counts:

``introns``
    the introns of the group. The same on every row of a group.
``called``
    those with ten molecules that count under the condition.
``rows``, ``counting_rows``
    the rows of the genome stage at those introns that the condition leaves, and
    those of them whose category counts. A row is one record at one junction.
``molecules``
    pairs of a molecule and an intron that count under the condition. What is missing
    from ``as_now`` are the molecules that lost their last row that qualifies there.
``spanning_molecules``
    of those, the pairs that span a junction of the intron by the simulator. The
    others count for a junction that they do not hold. **For an intron of another
    form this is of that intron itself,** which no copy holds, so it is 0 there, while
    ``spanned`` is of the intron that the form was made from. A 0 does not say where
    the pairs came from.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tests"))

import short_read_stage as stage  # noqa: E402

from retrodetector.genome_evidence import write_genome_evidence  # noqa: E402
from retrodetector.junction_evidence import write_junction_evidence  # noqa: E402
from retrodetector.simulate import diverged_label  # noqa: E402

DIVERGED = (0.95, 0.9, 0.85)
INDEL_SHARE = 0.2
ANNOTATIONS = ("as_simulated", "with_alternates", "with_shifted_forms")
# what ``stage.map_reads`` takes as ``alternates`` for each
ALTERNATES = dict(zip(ANNOTATIONS, (False, True, stage.SHIFTED), strict=True))
SPANNED = ("ten", "fewer", "none")
EVENTS = ("pooled", "apart")
IDENTICAL, DELETION, OTHER_INTRON, NONE = "identical", "parent_deletion", "other_intron", "none"
COUNTS = ("introns", "called", "rows", "counting_rows", "molecules", "spanning_molecules")
KEYS = ("read_length", "seed", "annotation", "intron", "copy", "spanned", "condition")
COLUMNS = (*KEYS, *COUNTS)
PROBE = 10
SUPPORT = stage.READ_SUPPORT


def script(name: str):
    path = REPO / f"docs/dev/benchmarks/{name}.py"
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def table(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def pooled(copy: str) -> str:
    """The value of ``copy`` without ``--events apart`` for one with it."""
    return {DELETION: IDENTICAL, OTHER_INTRON: NONE}.get(copy, copy)


def groups_of(mapped, apart: bool = False) -> tuple[dict, dict]:
    """The group of every intron of the annotation, and the pairs that span it.

    With ``apart`` the deletion of an intron from a parent is a kind of its own, and so
    is an intron that no event holds in a gene where an event holds another."""
    junctions = mapped.root / "ref/annotation/annotation.junctions.tsv"
    simulation = mapped.simulation
    first = {transcript.transcript_id for transcript in simulation.transcripts}
    intron_of, junctions_at = {}, defaultdict(set)
    for row in table(junctions):
        intron = (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
        intron_of[(row["transcript_id"], row["junction_index"])] = intron
        junctions_at[intron].add((row["transcript_id"], int(row["junction_index"])))
    labels = {diverged_label(value): f"diverged_{value * 100:g}" for value in DIVERGED}
    copy_of: dict[tuple, str] = {}
    for event in simulation.events:
        if not event.retained_junctions:
            continue
        if event.kind == "retrocopy":
            kind = labels.get(event.label, IDENTICAL)
        elif event.kind == "intron_deletion":
            kind = DELETION if apart else IDENTICAL
        else:
            raise SystemExit(f"an event of the kind {event.kind!r} has junctions")
        for junction in event.retained_junctions:
            intron = intron_of[(event.transcript_id, str(junction.index))]
            # a parent with two kinds of event at one intron does not occur
            if copy_of.setdefault(intron, kind) != kind:
                raise SystemExit(f"{intron}: held by events of two kinds")
    with_event = {intron[0] for intron in copy_of}
    spanning = {}
    for intron, at in junctions_at.items():
        names = set()
        for junction in at:
            names.update(*mapped.mate_spanning.get(junction, {}).values())
        spanning[intron] = names

    def spanned(intron) -> str:
        count = len(spanning[intron])
        return SPANNED[0] if count >= SUPPORT else SPANNED[1] if count else SPANNED[2]

    group = {}
    for intron, at in junctions_at.items():
        if any(transcript in first for transcript, _index in at):
            elsewhere = OTHER_INTRON if apart and intron[0] in with_event else NONE
            group[intron] = ("simulated", copy_of.get(intron, elsewhere), spanned(intron))
    for added in mapped.alternates:
        contig, start, end = added["intron"]
        intron = (added["gene_id"], contig, str(start), str(end))
        source = (added["gene_id"], *map(str, added["made_from"]))
        if intron in group or intron not in junctions_at or source not in group:
            raise SystemExit(f"{intron}: not an intron that only another form has")
        _, copy, by = group[source]
        group[intron] = (f"{added['kind']}_{added['size']}", copy, by)
    missing = set(junctions_at) - set(group)
    if missing:
        raise SystemExit(f"{len(missing)} introns of the annotation are in no group")
    return group, spanning


def measure(mapped, flanks: tuple[int, ...] = (), apart: bool = False) -> dict[tuple, Counter]:
    """Counts by group and condition for one mapped sample. ``flanks`` adds the
    conditions ``gapless_K``, and ``apart`` is that of ``groups_of``."""
    work = mapped.work
    aligned = script("aligned_at_junction")
    group, spanning = groups_of(mapped, apart)
    junctions = mapped.root / "ref/annotation/annotation.junctions.tsv"

    def sam(name: str, header: bool) -> list[str]:
        command = ["samtools", "view", *(["-h"] if header else []), f"{name}.sorted.bam"]
        done = subprocess.run(command, cwd=work, check=True, capture_output=True, text=True)
        return done.stdout.splitlines(True)

    transcripts = sam("transcripts", True)
    out = mapped.root / "stages"
    write_junction_evidence(transcripts, junctions, out, "tx")
    evidence = out / "tx/tx.junction_evidence.tsv"
    write_genome_evidence(sam("genome", False), junctions, evidence, out, "g", probe=PROBE)
    aligned.write_records(transcripts, evidence, out / "records.tsv")
    measured = aligned.load_records(str(out / "records.tsv"))
    conditions = aligned.conditions_for(
        aligned.DEFAULT_ALIGNED, aligned.DEFAULT_OVERHANG, tuple(flanks)
    )
    rows = table(out / "g/g.genome_evidence.tsv")
    found = aligned.regroup(rows, measured, conditions)

    counts: dict[tuple, Counter] = defaultdict(Counter)
    informative = {}
    for row in table(out / "g/g.genome_intron_support.tsv"):
        intron = (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
        informative[intron] = row["junction_informative"] != "no"
        now = len(found.counting[aligned.AS_NOW].get(intron, ()))
        if now != int(row["supporting_molecules"]) or (row["meets_min_support"] == "yes") != (
            now >= SUPPORT and informative[intron]
        ):
            raise SystemExit(f"{intron}: counted otherwise than the genome stage counts")
    for intron, key in group.items():
        for name in conditions:
            here = counts[(*key, name)]
            here["introns"] += 1
            molecules = found.counting[name].get(intron, set())
            here["called"] += len(molecules) >= SUPPORT and informative.get(intron, True)
            here["molecules"] += len(molecules)
            here["spanning_molecules"] += sum(
                molecule[1] in spanning[intron] for molecule in molecules
            )
    for row in rows:
        intron = (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
        at = measured[(int(row["record_number"]), row["transcript_id"], row["junction_index"])]
        for name, test in conditions.items():
            if test(at):
                here = counts[(*group[intron], name)]
                here["rows"] += 1
                here["counting_rows"] += row["category"] != aligned.NOT_COUNTED
    return counts


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seeds", type=int, nargs="+", required=True)
    parser.add_argument("--read-lengths", type=int, nargs="+", default=[76])
    parser.add_argument("--annotations", nargs="+", choices=ANNOTATIONS, default=ANNOTATIONS[:2])
    parser.add_argument("--gapless", type=int, nargs="+", default=[])
    parser.add_argument(
        "--events",
        choices=EVENTS,
        default=EVENTS[0],
        help="pooled (the default, as on 11 December 2026): the intron that the panel "
        "deletes from a parent is with the identical copies. apart: it is a group of its "
        "own. Use apart for anything that is said about retrocopies",
    )
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    missing = stage.missing_tools()
    if missing:
        raise SystemExit(f"needs {' and '.join(missing)} on the PATH")
    lines = []
    for length in options.read_lengths:
        for annotation in options.annotations:
            totals: dict[tuple, Counter] = defaultdict(Counter)
            for seed in options.seeds:
                with tempfile.TemporaryDirectory() as folder:
                    mapped = stage.map_reads(
                        Path(folder) / "sample",
                        seed,
                        alternates=ALTERNATES[annotation],
                        short_read_length=length,
                        diverged_copies=DIVERGED,
                        diverged_indels=INDEL_SHARE,
                    )
                    found = measure(mapped, tuple(options.gapless), options.events == EVENTS[1])
                order = {
                    name: index for index, name in enumerate(dict.fromkeys(k[3] for k in found))
                }
                for key in sorted(found, key=lambda key: (key[:3], order[key[3]])):
                    totals[key].update(found[key])
                    values = [found[key][column] for column in COUNTS]
                    lines.append([length, seed, annotation, *key, *values])
                print(
                    f"read length {length}, {annotation}, seed {seed}",
                    file=sys.stderr,
                    flush=True,
                )
            for key in sorted(totals, key=lambda key: (key[:3], order[key[3]])):
                values = [totals[key][column] for column in COUNTS]
                lines.append([length, "total", annotation, *key, *values])
    tools = stage.versions()
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    with open(options.out, "w") as out:
        out.write(
            "# made by docs/dev/benchmarks/anchored_support.py --seeds "
            + " ".join(map(str, options.seeds))
            + " --read-lengths "
            + " ".join(map(str, options.read_lengths))
            + (
                " --annotations " + " ".join(options.annotations)
                if tuple(options.annotations) != ANNOTATIONS[:2]
                else ""
            )
            + (" --gapless " + " ".join(map(str, options.gapless)) if options.gapless else "")
            + (f" --events {options.events}" if options.events != EVENTS[0] else "")
            + "\n"
        )
        out.write(f"# bwa {tools['bwa']}. {tools['samtools']}. {tools['htslib']}.\n")
        out.write("\t".join(COLUMNS) + "\n")
        for line in lines:
            out.write("\t".join(map(str, line)) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
