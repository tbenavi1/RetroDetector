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

``--copies TABLE`` writes a second table, with one line for every intron that a
retrocopy holds and every form made from one, in each annotation. It must be another
file than ``--out``. Its columns beyond the groups:

``event``
    the label of **one** event that holds the intron, the first of the simulation.
    Two copies of one parent hold the same introns and are identical here, so the
    comparison of sequences is that of both. It is no list of the events.
``spanning_pairs``
    the pairs that span the junction by the simulator, **of every event that holds
    it**, as ``spanned`` counts them. For a form, of the intron that it was made from.
``run_left``, ``left_gap``, ``run_right``, ``right_gap``
    see ``runs_beside``: what the copy itself has beside the junction, by the edits
    that the simulator keeps.
``own_differences``, ``form_differences``, ``fits``
    see ``differences``: the ten bases around the junction of the gene's own
    transcript and of the form, each set against the copy without a gap, and which of
    the two has fewer differing bases. **Each is the fewest over the places that are
    tried, and the two can be at different places,** so a ``tie`` does not say that
    the copy has both at one place. It is a local sign and no attribution.
``molecules_...``
    the molecules that count at the intron under each rule of ``COPY_RULES``.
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
from types import SimpleNamespace

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tests"))

import short_read_stage as stage  # noqa: E402

from retrodetector.annotation import read_fasta  # noqa: E402
from retrodetector.genome_evidence import write_genome_evidence  # noqa: E402
from retrodetector.junction_evidence import write_junction_evidence  # noqa: E402
from retrodetector.simulate import apply_copy_edits, diverged_label  # noqa: E402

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
# the table of ``--copies``
WINDOW = 10  # bases beside a junction that are looked at, as the evidence stage does
FLANK = 5  # the flank of the sequence comparison, as in gapless_5
REACH = 12  # how far from its place in the copy a form's junction is looked for
COPY_RULES = ("as_now", "aligned_5_and_boundary_aligned", "aligned_5_and_junction_held")
COPY_RULES += ("gapless_5",)
COPY_KEYS = ("read_length", "seed", "annotation", "gene_id", "intron_start", "intron_end")
COPY_COLUMNS = (*COPY_KEYS, "intron", "copy", "event", "spanning_pairs", "run_left", "left_gap")
COPY_COLUMNS += ("run_right", "right_gap", "own_differences", "form_differences", "fits")
COPY_COLUMNS += tuple(f"molecules_{rule}" for rule in COPY_RULES)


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


def runs_beside(event, position: int) -> tuple[int, str, int, str]:
    """How far the copy of an event goes from a junction on each side before an inserted
    or a deleted base of its own, and what that is.

    ``position`` is the last transcript base before the junction. The two runs are
    counted in transcript bases next to the junction, up to ``WINDOW``, and a run of
    ``WINDOW`` has no such edit within it. The two gaps are ``I`` or ``D`` with the
    length, or ``.``. Inserted bases between the two bases that meet at the junction
    end both runs at 0, and so does a deletion that removes a base on each side.
    Substitutions end nothing.
    """
    left, left_gap, right, right_gap = WINDOW, ".", WINDOW, "."
    for edit in event.copy_edits:
        first = edit.transcript_position
        # the copy has the transcript bases up to ``before`` and from ``after`` on, and
        # they are not in one stretch
        if edit.operation == "insertion":
            said, before, after = f"I{edit.length}", first, first + 1
        elif edit.operation == "deletion":
            said, before, after = f"D{edit.length}", first - 1, first + edit.length
        else:
            continue
        if after <= position + 1:
            run = position + 1 - after
        else:
            run = 0 if before < position else WINDOW
        if run < left:
            left, left_gap = run, said
        if before >= position:
            run = before - position
        else:
            run = 0 if after > position + 1 else WINDOW
        if run < right:
            right, right_gap = run, said
    return left, left_gap, right, right_gap


def differences(window: bytes, copy: bytes, place: int) -> int | None:
    """The fewest bases in which ``window`` differs from a stretch of the copy of its
    length, without a gap, over the stretches that begin within ``REACH`` bases of
    where the window would lie with its middle at ``place`` bases into the copy."""
    half = len(window) // 2
    best = None
    for start in range(place - half - REACH, place - half + REACH + 1):
        if start < 0 or start + len(window) > len(copy):
            continue
        count = sum(a != b for a, b in zip(window, copy[start : start + len(window)], strict=True))
        best = count if best is None else min(best, count)
    return best


def copies_of(mapped, group: dict, spanning: dict) -> dict[tuple, dict]:
    """For every intron that a retrocopy holds, and every form made from one: the event,
    what its copy has beside the junction, and which transcript its sequence fits."""
    simulation = mapped.simulation
    sequences = dict(read_fasta(mapped.work / "transcripts.fa"))
    intron_of, position_of, at_intron = {}, {}, defaultdict(list)
    for row in table(mapped.root / "ref/annotation/annotation.junctions.tsv"):
        intron = (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
        key = (row["transcript_id"], int(row["junction_index"]))
        intron_of[key] = intron
        position_of[key] = int(row["junction_position"])
        at_intron[intron].append(key)
    held: dict[tuple, tuple] = {}
    for event in simulation.events:
        if event.kind != "retrocopy":
            continue
        for junction in event.retained_junctions:
            # the first event that holds an intron: two copies of one parent are identical
            held.setdefault(intron_of[(event.transcript_id, junction.index)], (event, junction))
    source_of = {intron: intron for intron in held}
    for added in mapped.alternates:
        contig, start, end = added["intron"]
        source = (added["gene_id"], *map(str, added["made_from"]))
        if source in held:
            source_of[(added["gene_id"], contig, str(start), str(end))] = source
    found = {}
    for intron, source in source_of.items():
        event, junction = held[source]
        copy = apply_copy_edits(sequences[event.transcript_id], event)

        def window(key: tuple) -> bytes | None:
            sequence, middle = sequences[key[0]], position_of[key]
            if middle < FLANK or middle + FLANK > len(sequence):
                return None
            return sequence[middle - FLANK : middle + FLANK]

        own = window((event.transcript_id, junction.index))
        # a form has one transcript with this intron
        (form_key,) = (
            at_intron[intron] if intron != source else [(event.transcript_id, junction.index)]
        )
        form = window(form_key)
        own_count = None if own is None else differences(own, copy, junction.left_flank)
        form_count = None if form is None else differences(form, copy, junction.left_flank)
        if own_count is None or form_count is None:
            fits = "."
        elif intron == source:
            fits = "own"
        else:
            fits = "form" if form_count < own_count else "tie" if form_count == own_count else "own"
        left, left_gap, right, right_gap = runs_beside(event, junction.position)
        found[intron] = {
            "intron": group[intron][0],
            "copy": group[intron][1],
            "event": event.label,
            "spanning_pairs": len(spanning[source]),
            "run_left": left,
            "left_gap": left_gap,
            "run_right": right,
            "right_gap": right_gap,
            "own_differences": "." if own_count is None else own_count,
            "form_differences": "." if form_count is None else form_count,
            "fits": fits,
        }
    return found


def one_file(first: Path, second: Path) -> bool:
    """Whether two names are of one file, as far as the names and the files that are
    there can say."""
    if first.resolve() == second.resolve():
        return True
    return first.exists() and second.exists() and first.samefile(second)


def prepare_outputs(out: str, copies: str | None, touch=Path.touch) -> None:
    """Make the folders of the two tables, and refuse two names of one file: the table
    of copies is written first, and the other table would be written over it.

    Two names that are both new can still be one file, where the file system takes
    ``data.tsv`` and ``Data.tsv`` for the same (review agent, 12 December 2026). So a
    table of copies that is not there yet is made empty for a moment, to see whether
    the other name then finds it, and is taken away again."""
    paths = [Path(out)] + ([Path(copies)] if copies else [])
    for path in paths:
        path.parent.mkdir(parents=True, exist_ok=True)
    if not copies:
        return
    first, second = paths
    same = one_file(first, second)
    if not same and not second.exists():
        touch(second)
        try:
            same = one_file(first, second)
        finally:
            second.unlink()
    if same:
        raise SystemExit(f"--out {out} and --copies {copies} are one file. Give two.")


def measure(
    mapped,
    flanks: tuple[int, ...] = (),
    apart: bool = False,
    copies: list | None = None,
    inspect=None,
) -> dict[tuple, Counter]:
    """Counts by group and condition for one mapped sample. ``flanks`` adds the
    conditions ``gapless_K``, and ``apart`` is that of ``groups_of``. With ``copies``, a
    line for each intron of ``copies_of`` is added to that list, with its molecules
    under the rules of ``COPY_RULES`` that are counted. ``inspect`` is called once with
    what was read and counted, for a script that counts something more of the same
    sample (``differing_bases.py``)."""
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
    if inspect is not None:
        inspect(
            SimpleNamespace(
                mapped=mapped,
                aligned=aligned,
                group=group,
                spanning=spanning,
                transcripts=transcripts,
                rows=rows,
                measured=measured,
                conditions=conditions,
                found=found,
                # by intron, for the introns of the support table of the genome stage.
                # A call is ten molecules at an informative junction
                informative=informative,
            )
        )
    if copies is not None:
        for intron, line in sorted(copies_of(mapped, group, spanning).items()):
            for rule in COPY_RULES:
                counted = found.counting.get(rule)
                molecules = "." if counted is None else len(counted.get(intron, ()))
                line[f"molecules_{rule}"] = molecules
            copies.append({"gene_id": intron[0], "intron_start": intron[2], **line})
            copies[-1]["intron_end"] = intron[3]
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
    parser.add_argument(
        "--copies",
        help="a second table: one line for every intron that a retrocopy holds and every "
        "form made from one, with what the copy has beside the junction",
    )
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    # before anything is mapped, so that a run does not end without its tables
    prepare_outputs(options.out, options.copies)
    missing = stage.missing_tools()
    if missing:
        raise SystemExit(f"needs {' and '.join(missing)} on the PATH")
    lines = []
    copies: list[dict] = []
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
                    of_sample: list[dict] | None = [] if options.copies else None
                    found = measure(
                        mapped, tuple(options.gapless), options.events == EVENTS[1], of_sample
                    )
                for line in of_sample or ():
                    copies.append({"read_length": length, "seed": seed, "annotation": annotation})
                    copies[-1].update(line)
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
    if options.copies:
        with open(options.copies, "w") as out:
            out.write(
                f"# made with {Path(options.out).name}, whose first lines say how, by "
                f"--copies {Path(options.copies).name}\n"
            )
            out.write("\t".join(COPY_COLUMNS) + "\n")
            for line in copies:
                out.write("\t".join(str(line[name]) for name in COPY_COLUMNS) + "\n")
        # once more, now that the table of copies is there, before the other is opened
        if one_file(Path(options.out), Path(options.copies)):
            raise SystemExit(
                f"--out {options.out} and --copies {options.copies} are one file. The table "
                "of copies is written, and the other is not."
            )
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
