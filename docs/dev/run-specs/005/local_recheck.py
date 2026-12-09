#!/usr/bin/env python3
"""Look again, close up, at places whose sequence is in the other assembly without
any junction row.

    python local_recheck.py prepare A.at_B.alleles.tsv B.fa TRANSCRIPTS.fa OUT_PREFIX \\
        [--reason sequence_in_other_without_junction_rows] [--pad 2000]

    minimap2 -a -x splice -k 11 -w 3 --eqx -P OUT_PREFIX.targets.fa OUT_PREFIX.transcripts.fa \\
        | python docs/dev/truth-sets/assembly_junctions.py JUNCTIONS.tsv OUT_PREFIX.local

    python local_recheck.py report OUT_PREFIX.targets.tsv OUT_PREFIX.local.junctions.tsv \\
        OUT_PREFIX

It needs Python 3.10 and nothing else. ``TRANSCRIPTS.fa`` is the spliced FASTA of
``retrodetector prepare-annotation``, and ``B.fa`` the other assembly, uncompressed.

A place is ``unresolved`` with the reason ``sequence_in_other_without_junction_rows``
when the other assembly holds the place's sequence between the flanks and the junction
script has no row there for any junction of the place. Either the aligner did not align
the transcript there when it had the whole assembly to choose from, or it did and the
junction script wrote no row for what it saw. This tells the two apart. It is a
diagnosis. Its rows are made from another alignment than the tables of the run, and
they replace nothing in them.

``prepare`` takes the places with that state and reason that are not set aside, cuts
the stretch between the flanks out of B with ``--pad`` bases on each side, and writes
the stretches (``targets.fa``, named ``stretch1``, ``stretch2``, and so on), the
transcripts of those places (``transcripts.fa``), and a table of which stretch belongs
to which place (``targets.tsv``).

``report`` reads the rows that the junction script wrote for the alignment of those
transcripts to those stretches alone. For each place it looks at the rows on the
place's own stretch for the junctions of the place that are not set aside, and gives
the first of these that fits:

``without_intron``
    A row without the intron. The junction is there, and the alignment to the whole
    assembly did not show it.
``with_intron``
    Rows with the intron and none without.
``other_rows``
    Rows in other states only.
``no_row``
    No row. Close up, too, the script sees no junction of the place.

Writes ``OUT_PREFIX.recheck.tsv``, one line per place, and ``OUT_PREFIX.recheck.json``.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter

REASON = "sequence_in_other_without_junction_rows"


def read_table(path: str, needed: set[str]) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        lines = (line for line in handle if not line.startswith("#"))
        reader = csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = needed - set(reader.fieldnames or ())
        if missing:
            raise SystemExit(f"{path}: missing columns {', '.join(sorted(missing))}")
        return list(reader)


def fasta_records(path: str):
    name, parts = None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


def members_of(text: str) -> list[tuple[str, str]]:
    members = []
    for member in text.split(";") if text != "." else ():
        name, _, indexes = member.rpartition(":")
        members += [(name, index) for index in indexes.split(",")]
    return members


def written(members: list[tuple[str, str]]) -> str:
    return ";".join(f"{name}:{index}" for name, index in members) or "."


def prepare(options) -> int:
    needed = {"place_id", "members", "members_set_aside", "set_aside", "state", "reason"}
    needed |= {"other_contig", "other_start", "other_end", "other_strand"}
    places = [
        row
        for row in read_table(options.alleles, needed)
        if (row["state"], row["reason"], row["set_aside"]) == ("unresolved", options.reason, ".")
    ]
    by_contig: dict[str, list[tuple[int, dict]]] = {}
    for number, place in enumerate(places, start=1):
        by_contig.setdefault(place["other_contig"], []).append((number, place))
    lines = []
    with open(f"{options.prefix}.targets.fa", "w") as fasta:
        for contig, sequence in fasta_records(options.assembly):
            for number, place in by_contig.pop(contig, ()):
                first = max(1, int(place["other_start"]) - options.pad)
                last = min(len(sequence), int(place["other_end"]) + options.pad)
                fasta.write(f">stretch{number}\n{sequence[first - 1 : last]}\n")
                aside = set(members_of(place["members_set_aside"]))
                counted = [member for member in members_of(place["members"]) if member not in aside]
                lines.append(
                    (number, place["place_id"], contig, first, last, place["other_strand"], counted)
                )
    if by_contig:
        raise SystemExit(f"{options.assembly} has no contig {sorted(by_contig)[0]}")
    wanted = {name for *_, counted in lines for name, _ in counted}
    found = set()
    with open(f"{options.prefix}.transcripts.fa", "w") as fasta:
        for name, sequence in fasta_records(options.transcripts):
            if name in wanted:
                fasta.write(f">{name}\n{sequence}\n")
                found.add(name)
    if wanted - found:
        raise SystemExit(f"{options.transcripts} has no transcript {sorted(wanted - found)[0]}")
    with open(f"{options.prefix}.targets.tsv", "w") as out:
        out.write("stretch\tplace_id\tcontig\tfirst\tlast\tother_strand\tjunctions\n")
        for number, place_id, contig, first, last, strand, counted in sorted(lines):
            values = (f"stretch{number}", place_id, contig, first, last, strand, written(counted))
            out.write("\t".join(map(str, values)) + "\n")
    print(f"{len(lines)} places, {len(found)} transcripts", file=sys.stderr)
    return 0


def report(options) -> int:
    targets = read_table(options.targets, {"stretch", "place_id", "junctions"})
    rows: dict[tuple, Counter] = {}
    columns = {"transcript_id", "junction_index", "contig", "state"}
    for row in read_table(options.rows, columns):
        key = (row["contig"], row["transcript_id"], row["junction_index"])
        rows.setdefault(key, Counter())[row["state"]] += 1
    names = {target["stretch"] for target in targets}
    strangers = sorted({key[0] for key in rows} - names)
    if strangers:
        raise SystemExit(
            f"{options.rows} has rows on {strangers[0]}, which is no stretch of {options.targets}"
        )
    counts: Counter = Counter()
    with open(f"{options.prefix}.recheck.tsv", "w") as out:
        out.write("stretch\tplace_id\tjunctions\tclose_up\trows_by_state\n")
        for target in targets:
            states: Counter = Counter()
            for name, index in members_of(target["junctions"]):
                states.update(rows.get((target["stretch"], name, index), Counter()))
            if states["no_intron"]:
                answer = "without_intron"
            elif states["intron_like"]:
                answer = "with_intron"
            elif states:
                answer = "other_rows"
            else:
                answer = "no_row"
            counts[answer] += 1
            shown = ",".join(f"{state}:{count}" for state, count in sorted(states.items())) or "."
            values = (target["stretch"], target["place_id"], target["junctions"], answer, shown)
            out.write("\t".join(values) + "\n")
    answers = ("without_intron", "with_intron", "other_rows", "no_row")
    with open(f"{options.prefix}.recheck.json", "w") as handle:
        json.dump(
            {"places": len(targets), "close_up": {a: counts[a] for a in answers}}, handle, indent=2
        )
        handle.write("\n")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    first = commands.add_parser("prepare")
    first.add_argument("alleles")
    first.add_argument("assembly")
    first.add_argument("transcripts")
    first.add_argument("prefix")
    first.add_argument("--reason", default=REASON)
    first.add_argument("--pad", type=int, default=2000)
    first.set_defaults(run=prepare)
    second = commands.add_parser("report")
    second.add_argument("targets")
    second.add_argument("rows")
    second.add_argument("prefix")
    second.set_defaults(run=report)
    options = parser.parse_args()
    return options.run(options)


if __name__ == "__main__":
    sys.exit(main())
