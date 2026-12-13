#!/usr/bin/env python3
"""Short read pairs of known origin: the molecules that a flank takes away, and what
their rows have beside the junction, as run 016 counted them on real reads.

Run 016 found that at most introns that lose their call at a flank of five, one break
is on nearly every lost molecule. On real reads nobody knows why. The review agent
asked for the same counter on the controls of ``anchored_support.py`` (12 December
2026), where the origin of every read and the edits of every copy are known, so that
those shares have something to be set beside. **It is a description of simulated
samples. No rule is proposed by it, and a share in it says nothing of a real read.**

    python docs/dev/benchmarks/lost_on_controls.py --seeds 11 12 13 14 15 16 17 18 19 20 \\
        --read-lengths 150 --out docs/dev/benchmarks/anchored_support/lost_150.tsv

**The samples, the annotations, and the groups** are those of ``anchored_support.py``
with ``--events apart``: the annotation as simulated and the one with the shifted
forms. **The counter is that of run 016** (``aligned_at_junction.lost_lines``), with
its three pairs of rules: ``gapless_1`` to ``gapless_3``, ``gapless_1`` to
``gapless_5``, and the nominated condition to ``gapless_5``. Each read length, seed,
annotation, and pair of rules is counted apart.

One line for an intron that the first rule of a pair calls. An intron that it does not
call has no line. The columns of ``.lost.tsv`` are as there. Before them:

``site``
    ``simulated`` for an intron of the annotation as simulated, and the kind of a
    shifted form otherwise. **What the site is, and what the copy has, are two
    columns** (review agent): a shifted form can come from a copy with an indel.
``copy``, ``spanned``
    the kind of event that holds the intron, and whether ten pairs span it. For a
    form, those of the intron that it was made from.
``source_start``, ``source_end``
    the intron that a form was made from, and the intron itself otherwise, so that the
    forms of one junction, and one junction at three read lengths, can be told.
``copy_indel``
    for an intron that a retrocopy holds, and a form made from one: ``within_5`` when
    fewer than five bases of the copy lie between the junction and an inserted or a
    deleted base of its own, on either side (a run of 0 to 4, which a flank of five
    does not hold), ``within_10`` when the nearest run is of 5 to 9, and ``none``
    otherwise. ``.`` for an intron that no retrocopy holds. With it
    ``run_left``, ``left_gap``, ``run_right``, ``right_gap``, and ``fits`` of the
    table of ``anchored_support.py --copies``. **A substitution is no indel here,**
    and a read has errors of its own whatever the copy has.

    python docs/dev/benchmarks/lost_on_controls.py --summarize lost_150.tsv lost_76.tsv \\
        lost_45.tsv --out lost_summary.tsv

adds the lines of such tables up, over the seeds. One line for a read length, an
annotation, a pair of rules, a kind of site (``source`` or ``form``), a kind of copy,
``copy_indel``, and an **outcome**: the first rule calls the intron, and the second
does not (``loses_the_call``), or does with fewer molecules (``keeps_it_with_a_loss``),
or with the same (``keeps_it_without_a_loss``). The columns (review agent, 12 December
2026):

``introns``, ``lost``
    the lines, each an intron of a sample, and the molecules that they lose, which are
    **molecules at an intron.**
``one_lost``
    the introns that lose exactly one molecule. **Their top break is on 100% of what
    they lose whatever it is, so they are counted apart** and are in none of the next
    four columns.
``share_90_or_more``, ``share_50_to_90``, ``share_under_50``, ``tied``
    of the introns that lose two molecules or more: where the share of the lost
    molecules with the top break lies, by the counts, and how many have two top breaks
    or more with as many molecules.
``top_is_copy_indel``
    of the introns that lose a molecule, those whose top break has the signature of
    an indel that is recorded for the copy beside the junction: the same side, the
    same kind and length, after the same run of aligned bases, and for bases inserted
    between the two bases of a junction of the annotation, the same insertion with no
    run on either side. ``.`` where no retrocopy holds the intron. **It is a match of
    signatures and assigns no origin.** A top break can be tied with another, and the
    counter then names one of them by a fixed order. A form has the runs of the
    junction that it was made from, measured from that junction, while its break is
    measured from the shifted one, so a break of a form can match this and the shift.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
FLANKS = (1, 3, 5)
NOMINATED = "aligned_5_and_boundary_aligned"
PAIRS = ("gapless_1:gapless_3", "gapless_1:gapless_5", f"{NOMINATED}:gapless_5")
ANNOTATIONS = ("as_simulated", "with_shifted_forms")
KEYS = ("read_length", "seed", "annotation")
OF_COPY = ("run_left", "left_gap", "run_right", "right_gap", "fits")
ADDED = ("site", "copy", "spanned", "source_start", "source_end", "copy_indel", *OF_COPY)


def script(name: str):
    path = HERE / f"{name}.py"
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules.setdefault(path.stem, module)
    spec.loader.exec_module(module)
    return module


def copy_indel(line: dict | None, flank: int = 5, window: int = 10) -> str:
    """Whether a copy has an indel of its own beside the junction, from the two runs of
    the table of copies."""
    if line is None:
        return "."
    nearest = min(int(line["run_left"]), int(line["run_right"]))
    return "within_5" if nearest < flank else "within_10" if nearest < window else "none"


def collect(found, lines: list[dict]) -> None:
    """Add a line for every intron that the first rule of a pair calls."""
    base, aligned = found.base, found.aligned
    pairs = aligned.lost_pairs(PAIRS, found.conditions)
    informative = {intron: "yes" if flag else "no" for intron, flag in found.informative.items()}
    made, _breaks = aligned.lost_lines(pairs, found, informative, base.SUPPORT)
    copies = base.copies_of(found.mapped, found.group, found.spanning)
    source_of = {}
    for added in found.mapped.alternates:
        contig, start, end = added["intron"]
        source_of[(added["gene_id"], contig, str(start), str(end))] = added["made_from"][1:]
    for values in made:
        line = dict(zip(aligned.LOST_COLUMNS, values, strict=True))
        intron = tuple(line[name] for name in aligned.INTRON)
        site, copy, spanned = found.group[intron]
        source = source_of.get(intron, intron[2:])
        of_copy = copies.get(intron)
        here = {"site": site, "copy": copy, "spanned": spanned}
        here |= {"source_start": source[0], "source_end": source[1]}
        here["copy_indel"] = copy_indel(of_copy, base.FLANK, base.WINDOW)
        here |= {name: "." if of_copy is None else of_copy[name] for name in OF_COPY}
        lines.append(here | line)


OUTCOMES = ("loses_the_call", "keeps_it_with_a_loss", "keeps_it_without_a_loss")
SUMMARY_KEYS = ("read_length", "annotation", "from", "to", "site", "copy", "copy_indel")
SUMMARY_COUNTS = ("introns", "lost", "one_lost", "share_90_or_more", "share_50_to_90")
SUMMARY_COUNTS += ("share_under_50", "tied", "top_is_copy_indel")
SUMMARY_COLUMNS = (*SUMMARY_KEYS, "outcome", *SUMMARY_COUNTS)


def read_table(path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader((line for line in handle if line[0] != "#"), delimiter="\t"))


def outcome_of(line: dict[str, str]) -> str:
    if line["called_to"] == "no":
        return OUTCOMES[0]
    return OUTCOMES[1] if int(line["lost"]) else OUTCOMES[2]


def top_is_copy_indel(line: dict[str, str], source: str = "simulated") -> bool:
    """Whether the top break of a line has the signature of an indel that is recorded
    for the copy beside the junction: the side, the kind and length, and the run. It is
    a match of two descriptions, and by itself it says of no break where it came from."""
    side, top = line["top_side"], line["top_ends_with"] + line["top_length"]
    if side == "junction":
        # Bases inserted between the two bases of the junction are recorded for the
        # copy as a run of no base on each side, with the same insertion (review
        # agent, 13 December 2026). Of a junction of the annotation alone: the runs of
        # a form are those of the junction that it was made from.
        runs = (line["run_left"], line["run_right"])
        gaps = {line["left_gap"], line["right_gap"]}
        return line["site"] == source and runs == ("0", "0") and gaps == {top} and top[0] == "I"
    if side not in ("left", "right"):
        return False
    return (line[f"{side}_gap"], line[f"run_{side}"]) == (top, line["top_run"])


def summarize(
    lines: list[dict[str, str]], first: str = "read_length", source: str = "simulated"
) -> list[dict]:
    """The lines of the tables of this script, added up over the seeds. ``first`` is the
    column that the samples differ by beside the annotation, and ``source`` what
    ``site`` says of a junction of the annotation as simulated: ``lost_on_long_controls.py``
    has a scenario and ``annotated`` there."""
    counts: dict[tuple, dict] = {}
    keys = (first, *SUMMARY_KEYS[1:])
    firsts = list(dict.fromkeys(line[first] for line in lines))
    if all(value.isdigit() for value in firsts):
        # read lengths from the longest down, in whatever order the tables are given
        firsts.sort(key=int, reverse=True)
    for line in lines:
        key = tuple(line[name] for name in keys[:4])
        key += ("source" if line["site"] == source else "form", line["copy"])
        key += (line["copy_indel"], outcome_of(line))
        here = counts.setdefault(key, dict.fromkeys(SUMMARY_COUNTS, 0))
        lost = int(line["lost"])
        here["introns"] += 1
        here["lost"] += lost
        here["one_lost"] += lost == 1
        if lost > 1:
            here[f"share_{line['share_class']}"] += 1
            here["tied"] += int(line["tied"]) > 1
        if line["copy_indel"] == ".":
            here["top_is_copy_indel"] = "."
        else:
            here["top_is_copy_indel"] += lost > 0 and top_is_copy_indel(line, source)

    def order(key: tuple) -> tuple:
        return (firsts.index(key[0]), *key[1:7], OUTCOMES.index(key[7]))

    return [
        dict(zip((*keys, "outcome"), key, strict=True)) | counts[key]
        for key in sorted(counts, key=order)
    ]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seeds", type=int, nargs="+")
    parser.add_argument("--read-lengths", type=int, nargs="+", default=[76])
    parser.add_argument("--summarize", nargs="+", metavar="TABLE")
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    if bool(options.summarize) == bool(options.seeds):
        raise SystemExit("give --seeds to count samples, or --summarize with tables of this script")
    if options.summarize:
        lines = [line for path in options.summarize for line in read_table(path)]
        with open(options.out, "w") as out:
            names = " ".join(Path(path).name for path in options.summarize)
            out.write(f"# made by docs/dev/benchmarks/lost_on_controls.py --summarize {names}\n")
            writer = csv.DictWriter(out, SUMMARY_COLUMNS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(summarize(lines))
        return 0
    base = script("anchored_support")
    aligned = base.script("aligned_at_junction")
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    missing = base.stage.missing_tools()
    if missing:
        raise SystemExit(f"needs {' and '.join(missing)} on the PATH")
    lines: list[dict] = []
    for length in options.read_lengths:
        for annotation in ANNOTATIONS:
            for seed in options.seeds:
                of_sample: list[dict] = []
                with tempfile.TemporaryDirectory() as folder:
                    mapped = base.stage.map_reads(
                        Path(folder) / "sample",
                        seed,
                        alternates=base.ALTERNATES[annotation],
                        short_read_length=length,
                        diverged_copies=base.DIVERGED,
                        diverged_indels=base.INDEL_SHARE,
                    )

                    def inspect(found, of_sample=of_sample) -> None:
                        found.base = base
                        collect(found, of_sample)

                    base.measure(mapped, FLANKS, apart=True, inspect=inspect)
                for line in of_sample:
                    lines.append({"read_length": length, "seed": seed, "annotation": annotation})
                    lines[-1].update(line)
                print(
                    f"read length {length}, {annotation}, seed {seed}", file=sys.stderr, flush=True
                )
    tools = base.stage.versions()
    with open(options.out, "w") as out:
        out.write(
            "# made by docs/dev/benchmarks/lost_on_controls.py --seeds "
            + " ".join(map(str, options.seeds))
            + " --read-lengths "
            + " ".join(map(str, options.read_lengths))
            + "\n"
        )
        out.write(f"# bwa {tools['bwa']}. {tools['samtools']}. {tools['htslib']}.\n")
        columns = (*KEYS, *ADDED, *aligned.LOST_COLUMNS)
        writer = csv.DictWriter(out, columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(lines)
    return 0


if __name__ == "__main__":
    sys.exit(main())
