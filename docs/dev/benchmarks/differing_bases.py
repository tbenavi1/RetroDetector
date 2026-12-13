#!/usr/bin/env python3
"""Short read pairs of known origin: the bases that differ beside a junction, in the
rows that hold it in one stretch without a gap.

``gapless_5`` asks that the two bases at a junction lie in one stretch of an alignment
without an insertion, a deletion, or a skip, with five transcript bases of that stretch
on each side. It asks nothing of the bases themselves. On the controls of
``anchored_support.py`` some calls that it leaves at a shifted form of an intron are at
forms that the copy fits less well than its own transcript, and the review agent asked
for this count (12 December 2026): what a limit on differing bases would remove there,
and what it would cost at junctions that a copy really has. **It is a diagnostic. No
rule is proposed by it, and nothing in the package counts differing bases.**

    python docs/dev/benchmarks/differing_bases.py --seeds 11 12 13 14 15 16 17 18 19 20 \\
        --read-lengths 150 --out docs/dev/benchmarks/anchored_support/differing_150.tsv

**The samples, the annotations, and the groups** are those of ``anchored_support.py``
with ``--events apart``: the annotation as simulated and the one with the shifted
forms, and for every intron its kind, the kind of event that holds it, and whether ten
pairs span it.

**What is counted.** For a row of the genome stage that counts and passes
``gapless_5``: of the ten transcript bases around the junction, five on each side, how
many the record aligns another base to. The read bases are those of the alignment
record of the mate and the transcript bases those of the transcript that the row is
of, so **both flanks are of one row.** A molecule has the fewest differing bases of
its rows, and is counted once at an intron.

One line for a read length, a seed, an annotation, and an intron that an event holds
or a form made from one. The columns:

``intron``, ``copy``, ``spanned``
    the groups of ``anchored_support.py``. For a form, ``copy`` and ``spanned`` are of
    the intron that it was made from.
``junction_informative``
    as the genome stage has it for the intron, and ``yes`` for an intron without a row.
``molecules_as_now``, ``molecules_gapless_5``
    the molecules that count at the intron under the package as it is, and under
    ``gapless_5``.
``at_most_0`` to ``at_most_4``
    of the molecules of ``gapless_5``, those with a row that has no more than that
    many differing bases among the ten. ``at_most_0`` asks that all ten are the bases
    of the transcript. Each is no more than the next, and none is more than
    ``molecules_gapless_5``.
``unavailable_rows``
    rows that pass ``gapless_5`` and whose record has no read bases to compare, as a
    secondary record written without them. Such a row is in no ``at_most`` column, so
    a molecule with such rows alone is in ``molecules_gapless_5`` and in none of them.
``rows_gapless_5``
    the rows that count and pass ``gapless_5``, with the unavailable ones.

An intron is called under an allowance when its junction is informative and ten
molecules or more are in its column, which is the rule of the package for a call with
another count in it (review agent, 12 December 2026).
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
FLANK = 5
ALLOWANCES = (0, 1, 2, 3, 4)
ANNOTATIONS = ("as_simulated", "with_shifted_forms")
KEYS = ("read_length", "seed", "annotation", "gene_id", "contig", "intron_start", "intron_end")
COLUMNS = (*KEYS, "intron", "copy", "spanned", "junction_informative", "molecules_as_now")
COLUMNS += ("molecules_gapless_5",)
COLUMNS += tuple(f"at_most_{allowance}" for allowance in ALLOWANCES)
COLUMNS += ("unavailable_rows", "rows_gapless_5")


def script(name: str):
    path = REPO / f"docs/dev/benchmarks/{name}.py"
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules.setdefault(path.stem, module)
    spec.loader.exec_module(module)
    return module


def differing_bases(
    operations, position: int, sequence: str, transcript: bytes, junction: int, flank: int
) -> int | None:
    """Of the ``flank`` transcript bases on each side of a junction, those to which a
    record aligns another base. ``junction`` is the last base before the junction,
    ``position`` the first transcript base of the record, and ``operations`` its CIGAR
    as pairs of a length and a code. ``None`` when the record has no read bases, or
    does not align a base to each of those transcript bases."""
    if not sequence or sequence == "*":
        return None
    first, last = junction - flank + 1, junction + flank
    at, read = position, 0  # the next transcript base, and the next read base
    seen = differing = 0
    for length, code in operations:
        if code in "M=X":
            for offset in range(max(first - at, 0), min(last - at + 1, length)):
                base = sequence[read + offset : read + offset + 1].upper()
                if not base:
                    return None
                seen += 1
                differing += base != chr(transcript[at + offset - 1]).upper()
            at += length
            read += length
        elif code in "IS":
            read += length
        elif code in "DN":
            at += length
    return differing if seen == 2 * flank else None


def collect(found, lines: list[dict]) -> None:
    """Add a line for every intron of a sample that an event holds, or that is a form
    made from one."""
    base, aligned = found.base, found.aligned
    alignments = [line for line in found.transcripts if not line.startswith("@")]
    sequences = dict(base.read_fasta(found.mapped.work / "transcripts.fa"))
    position_of = {
        (row["transcript_id"], row["junction_index"]): int(row["junction_position"])
        for row in base.table(found.mapped.root / "ref/annotation/annotation.junctions.tsv")
    }
    passes = found.conditions[f"gapless_{FLANK}"]
    fewest: dict[tuple, dict[tuple, int]] = defaultdict(dict)
    rows_at: dict[tuple, int] = defaultdict(int)
    unavailable: dict[tuple, int] = defaultdict(int)
    for row in found.rows:
        key = (int(row["record_number"]), row["transcript_id"], row["junction_index"])
        if row["category"] == aligned.NOT_COUNTED or not passes(found.measured[key]):
            continue
        intron = (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
        fields = alignments[key[0] - 1].rstrip("\r\n").split("\t")
        if (fields[0], fields[2]) != (row["read_name"], row["transcript_id"]):
            raise SystemExit(f"record {key[0]} is not the record of the row")
        rows_at[intron] += 1
        count = differing_bases(
            aligned.parse_cigar(fields[5]),
            int(fields[3]),
            fields[9],
            sequences[row["transcript_id"]],
            position_of[key[1:]],
            FLANK,
        )
        if count is None:
            unavailable[intron] += 1
            continue
        molecule = (row["read_group"], row["read_name"])
        fewest[intron][molecule] = min(count, fewest[intron].get(molecule, count))
    counting = found.found.counting
    for intron, (kind, copy, spanned) in sorted(found.group.items()):
        if copy in (base.NONE, base.OTHER_INTRON):
            continue
        kept = counting[f"gapless_{FLANK}"].get(intron, set())
        if not set(fewest[intron]) <= kept:
            raise SystemExit(f"{intron}: a molecule with a row that passes does not count")
        line = {"gene_id": intron[0], "contig": intron[1], "intron_start": intron[2]}
        line |= {"intron_end": intron[3], "intron": kind, "copy": copy, "spanned": spanned}
        line["junction_informative"] = "yes" if found.informative.get(intron, True) else "no"
        line["molecules_as_now"] = len(counting[aligned.AS_NOW].get(intron, ()))
        line["molecules_gapless_5"] = len(kept)
        for allowance in ALLOWANCES:
            line[f"at_most_{allowance}"] = sum(
                count <= allowance for count in fewest[intron].values()
            )
        line["unavailable_rows"] = unavailable[intron]
        line["rows_gapless_5"] = rows_at[intron]
        lines.append(line)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seeds", type=int, nargs="+", required=True)
    parser.add_argument("--read-lengths", type=int, nargs="+", default=[76])
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    base = script("anchored_support")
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

                    base.measure(mapped, (FLANK,), apart=True, inspect=inspect)
                for line in of_sample:
                    lines.append({"read_length": length, "seed": seed, "annotation": annotation})
                    lines[-1].update(line)
                print(
                    f"read length {length}, {annotation}, seed {seed}", file=sys.stderr, flush=True
                )
    tools = base.stage.versions()
    with open(options.out, "w") as out:
        out.write(
            "# made by docs/dev/benchmarks/differing_bases.py --seeds "
            + " ".join(map(str, options.seeds))
            + " --read-lengths "
            + " ".join(map(str, options.read_lengths))
            + "\n"
        )
        out.write(f"# bwa {tools['bwa']}. {tools['samtools']}. {tools['htslib']}.\n")
        writer = csv.DictWriter(out, COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(lines)
    return 0


if __name__ == "__main__":
    sys.exit(main())
