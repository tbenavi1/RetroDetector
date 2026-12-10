#!/usr/bin/env python3
"""Look again at places whose sequence is in the other assembly without any junction
row: at what the alignment to the whole assembly held there, and at what an alignment
to that stretch alone shows.

    python local_recheck.py prepare A.at_B.alleles.tsv B.fa TRANSCRIPTS.fa OUT_PREFIX \\
        [--reason sequence_in_other_without_junction_rows] [--pad 2000]

    samtools view -h B.bam | python local_recheck.py original OUT_PREFIX.targets.tsv \\
        JUNCTIONS.tsv B.summary.json OUT_PREFIX

    minimap2 -a -x splice -k 11 -w 3 --eqx -P OUT_PREFIX.targets.fa OUT_PREFIX.transcripts.fa \\
        | python docs/dev/truth-sets/assembly_junctions.py JUNCTIONS.tsv OUT_PREFIX.local

    python local_recheck.py report OUT_PREFIX.targets.tsv OUT_PREFIX.local.junctions.tsv \\
        OUT_PREFIX.local [--original OUT_PREFIX.original.tsv]

It needs Python 3.10, and it loads ``assembly_junctions.py`` and ``locus_alleles.py``
from this checkout, so that their rules are the same code here and not a copy of it.
``TRANSCRIPTS.fa`` is the spliced FASTA of ``retrodetector prepare-annotation``,
``B.fa`` the other assembly, uncompressed, ``B.bam`` the alignments of the transcripts
to B from which the junction rows of B were made, and ``B.summary.json`` the summary
that the junction script wrote with those rows, which holds its settings.

A place is ``unresolved`` with the reason ``sequence_in_other_without_junction_rows``
when the other assembly holds the place's sequence between the flanks and the junction
script has no row between the flanks for any junction of the place. Two things are
asked about such a place, and they are two different things:

*What the alignment to the whole assembly held there* (``original``). This is read
from the records that the rows were made from. It says why there is no row.

*Whether an alignment to the stretch alone shows the junction* (``report``). This is
another alignment. It says what can be recovered close up, and nothing about why the
first alignment has no row. Its rows replace nothing in the tables of the run.

``prepare`` takes the places with that state and reason that are not set aside, cuts
the stretch between the flanks out of B with ``--pad`` bases on each side, and writes
the stretches (``targets.fa``, named ``stretch1``, ``stretch2``, and so on), the
transcripts of those places (``transcripts.fa``), and one line per place
(``targets.tsv``): where the stretch lies in B (``first`` and ``last``), the stretch
between the flanks (``other_start`` and ``other_end``), the stretch in which a row
counts for the place (``counted_start`` and ``counted_end``), the junctions that are
asked about, which are those that are not set aside, and the strand on which each one
is asked for (``junction_strands``). These are what ``locus_alleles.py`` itself used for
the place. They are copied from its table. ``junctions_set_aside`` names the other
junctions of the place. Nothing is asked about them, and ``original`` reads them for
one check, described below.

**Where a row or an alignment lies.** Every position is a position in B. A row of the
close-up alignment is on a stretch, and its two positions are carried back to B. Then
the same is asked as in ``locus_alleles.py``, with the same function:

``where_the_place_would_lie``
    Both positions in the stretch in which a row counts, and the row on the strand
    its junction is asked for. Only such a row is counted.
``on_the_other_strand``
    Both positions in that stretch, and the row on the other strand. (The table of
    records has a column for the strand, and its ``where`` goes by position alone.)
``beside_the_place``
    Between the flanks, and not in that stretch: in a margin, as the parent gene is
    when it lies next to a copy.
``outside_the_flanks``
    Anything else on the stretch. The pad lies outside the flanks.

``original`` reads the SAM records of the transcripts of those places. Every record
of such a transcript on the contig of its place is passed to the function of the
junction script that writes the rows, with the settings of ``B.summary.json``. For each
junction, the function gives the row, or says which requirement the record did not
meet first and where the junction lies in that record: the two positions that its row
would have had, with a gap that the aligner placed beside the junction moved to it, as
in a row. A record has a line for a junction when it has an aligned base between the
flanks, or holds the junction there. An alignment can skip from before one flank to
beyond the other, so that it has no aligned base between them and still holds a
junction there.

**Where comes before why.** A record that holds the junction in a margin, or outside
the flanks, could not have given the place a row whatever its flanks were like. So each
record is first given its place, and only a record with the junction where the place
would lie, on the strand asked for, is asked which requirement it failed.
``OUT_PREFIX.original.records.tsv`` has one line per record and junction, with what was
measured, where the junction lies (``where``), and the answer that this record gives
(``original``). A record that does not cover the junction has no positions, and
``where`` then says where its aligned bases lie: where the place would lie if one of
them does, and beside it otherwise. ``OUT_PREFIX.original.tsv`` has one line per place
and junction with ``original``, the first of these that any of its records gives, and
``all_found``, every one of them:

``flank_identity``
    A record on the strand asked for holds the junction where the place would lie,
    with enough aligned bases, and a flank has an identity under
    ``--min-flank-identity``.
``exon_not_aligned``
    The same, and one of the two exons at the junction is not aligned itself.
``flank_not_aligned``
    The same, and a flank has fewer than ``--min-aligned`` aligned bases.
``junction_not_covered``
    A record on the strand asked for has aligned bases where the place would lie and
    none on one side of the junction.
``alignment_beside_the_place``
    A record on the strand asked for holds the junction between the flanks and not
    where the place would lie, or has aligned bases only there. What it failed is in
    the table of records, and is not the reason why the place has no row.
``junction_aligned_outside_the_flanks``
    Such a record holds the junction, with or without a row, at positions that are
    not between the flanks.
``alignment_on_the_other_strand_only``
    Records have aligned bases between the flanks, and all are on the other strand.
``no_alignment_between_the_flanks``
    No record of the transcript has an aligned base between the flanks, or holds the
    junction there.

**The check that the records are those of the table.** The reason of these places says
that the table of rows holds no row of any junction of the place between the flanks: on
either strand, in the margins as well, in any state, and for the junctions that are set
aside too. So a record that gives such a row contradicts the place, and ``original``
looks for one in every record of every junction of the place, by the two positions of
the row and the rule of the comparison (both between the flanks, to within 10 bases),
wherever the aligned bases of the record lie. Such a junction is
``row_between_the_flanks``. The row is written to the table of records, with
``junction_set_aside`` saying whether the junction is one that is asked about, and the
command ends with an error after it has written its tables. That would be a defect of a
script, or the records are not those the rows were made from. Only a row that was
written does this. A record that failed a requirement never does.

``OUT_PREFIX.original.json`` counts the junctions by ``original``, and the places by
the answer of the junction that came furthest, in the order above.

``report`` gives each place one answer, ``close_up``, the first of these that fits:

``without_intron``
    A row without the intron where the place would lie.
``with_intron``
    Rows with the intron there and none without.
``other_rows``
    Rows in other states there.
``rows_elsewhere_only``
    Rows of the place's junctions on the stretch, and none where the place would lie.
    ``rows`` says where each one lies.
``no_row``
    No row of the place's junctions on the stretch.

Writes ``OUT_PREFIX.recheck.tsv``, one line per place with every row of its junctions
on the stretch (``transcript:junction|state|left|right|strand|where``),
``OUT_PREFIX.recheck.junctions.tsv``, one line per place and junction with the same
answer for that junction alone, and ``OUT_PREFIX.recheck.json``. With ``--original``
each line also holds ``original``: for a place the answer of its junction that came
furthest, and for a junction its own, with ``all_found``.

**To connect the two answers, read the table per junction.** In a place with several
junctions, the junction whose record came furthest and the junction that the close-up
shows can be two different ones. The place table sets the two side by side as a
summary. A sentence such as "the flank identity kept the row out, and the close-up
finds the junction" is about one junction, and is counted in
``junctions_by_original_and_close_up``.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import sys
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

REASON = "sequence_in_other_without_junction_rows"
TRUTH = Path(__file__).resolve().parents[2] / "truth-sets"
# from the answer that came furthest toward a row to the one that came least far
ORIGINAL = (
    "row_between_the_flanks",
    "flank_identity",
    "exon_not_aligned",
    "flank_not_aligned",
    "junction_not_covered",
    "alignment_beside_the_place",
    "junction_aligned_outside_the_flanks",
    "alignment_on_the_other_strand_only",
    "no_alignment_between_the_flanks",
)
CLOSE_UP = ("without_intron", "with_intron", "other_rows", "rows_elsewhere_only", "no_row")
SETTINGS = ("flank", "min_aligned", "max_gap", "max_shift", "min_flank_identity", "short_exon")
TARGET_COLUMNS = (
    "stretch",
    "place_id",
    "contig",
    "first",
    "last",
    "other_start",
    "other_end",
    "other_strand",
    "counted_start",
    "counted_end",
    "junctions",
    "junction_strands",
    "junctions_set_aside",
)


def load(name: str):
    spec = importlib.util.spec_from_file_location(name, TRUTH / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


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
    grouped: dict[str, list[str]] = {}
    for name, value in members:
        grouped.setdefault(name, []).append(value)
    return ";".join(f"{name}:{','.join(values)}" for name, values in grouped.items()) or "."


def read_targets(path: str) -> list[dict]:
    """The places of ``targets.tsv``, with numbers as numbers and, for each junction
    asked about, the strands it is asked for."""
    targets = read_table(path, set(TARGET_COLUMNS))
    for target in targets:
        for column in ("first", "last", "other_start", "other_end"):
            target[column] = int(target[column])
        target["counted"] = (int(target["counted_start"]), int(target["counted_end"]))
        members = members_of(target["junctions"])
        strands = members_of(target["junction_strands"])
        if [name for name, _ in members] != [name for name, _ in strands]:
            raise SystemExit(f"{path}: junctions and junction_strands of {target['place_id']}")
        target["members"] = members
        target["expected"] = {
            member: set(found) for member, (_name, found) in zip(members, strands, strict=True)
        }
        # named with the place and not asked about. Read only for the check that the
        # records give no row between the flanks.
        target["set_aside"] = members_of(target["junctions_set_aside"])
    return targets


def lies(positions: tuple[int, int], target: dict) -> str:
    """Where a pair of positions lies, whatever the strand.

    As ``rows_of_place`` of ``locus_alleles.py`` asks it: between the flanks first, to
    within 10 bases, and then in the stretch in which a row counts.
    """
    low, high = min(positions), max(positions)
    if not (target["other_start"] - 10 <= low and high <= target["other_end"] + 10):
        return "outside_the_flanks"
    if target["counted"][0] <= low and high <= target["counted"][1]:
        return "where_the_place_would_lie"
    return "beside_the_place"


def where(positions: tuple[int, int], strand: str, member: tuple[str, str], target: dict) -> str:
    """Where a row lies, with its strand."""
    found = lies(positions, target)
    if found == "where_the_place_would_lie" and strand not in target["expected"][member]:
        return "on_the_other_strand"
    return found


def shown_value(measured: dict, key: str) -> str:
    value = measured.get(key, ".")
    return f"{value:.4f}" if isinstance(value, float) else str(value)


def prepare(options) -> int:
    needed = {"place_id", "members", "members_set_aside", "set_aside", "state", "reason"}
    needed |= {"other_contig", "other_start", "other_end", "other_strand"}
    needed |= {"other_counted_start", "other_counted_end", "other_member_strands"}
    places = [
        row
        for row in read_table(options.alleles, needed)
        if (row["state"], row["reason"], row["set_aside"]) == ("unresolved", options.reason, ".")
    ]
    by_contig: dict[str, list[tuple[int, dict]]] = {}
    for number, place in enumerate(places, start=1):
        by_contig.setdefault(place["other_contig"], []).append((number, place))
    lines = []
    wanted = set()
    with open(f"{options.prefix}.targets.fa", "w") as fasta:
        for contig, sequence in fasta_records(options.assembly):
            for number, place in by_contig.pop(contig, ()):
                first = max(1, int(place["other_start"]) - options.pad)
                last = min(len(sequence), int(place["other_end"]) + options.pad)
                fasta.write(f">stretch{number}\n{sequence[first - 1 : last]}\n")
                members = members_of(place["members"])
                strands = members_of(place["other_member_strands"])
                if [name for name, _ in members] != [name for name, _ in strands]:
                    raise SystemExit(
                        f"{place['place_id']}: members and other_member_strands do not fit"
                    )
                aside = set(members_of(place["members_set_aside"]))
                kept = [
                    (member, found)
                    for member, (_name, found) in zip(members, strands, strict=True)
                    if member not in aside
                ]
                wanted |= {name for (name, _index), _found in kept}
                lines.append(
                    (
                        number,
                        place["place_id"],
                        contig,
                        first,
                        last,
                        place["other_start"],
                        place["other_end"],
                        place["other_strand"],
                        place["other_counted_start"],
                        place["other_counted_end"],
                        written([member for member, _found in kept]),
                        written([(name, found) for (name, _index), found in kept]),
                        written([member for member in members if member in aside]),
                    )
                )
    if by_contig:
        raise SystemExit(f"{options.assembly} has no contig {sorted(by_contig)[0]}")
    found = set()
    with open(f"{options.prefix}.transcripts.fa", "w") as fasta:
        for name, sequence in fasta_records(options.transcripts):
            if name in wanted:
                fasta.write(f">{name}\n{sequence}\n")
                found.add(name)
    if wanted - found:
        raise SystemExit(f"{options.transcripts} has no transcript {sorted(wanted - found)[0]}")
    with open(f"{options.prefix}.targets.tsv", "w") as out:
        out.write("\t".join(TARGET_COLUMNS) + "\n")
        for number, *values in sorted(lines):
            out.write("\t".join(map(str, (f"stretch{number}", *values))) + "\n")
    print(f"{len(lines)} places, {len(found)} transcripts", file=sys.stderr)
    return 0


def original(options) -> int:
    junction_script = load("assembly_junctions")
    targets = read_targets(options.targets)
    settings = json.loads(Path(options.summary).read_text())
    missing = [name for name in SETTINGS if name not in settings]
    if missing:
        raise SystemExit(f"{options.summary}: no setting {missing[0]}")
    rules = SimpleNamespace(**{name: settings[name] for name in SETTINGS})
    # a summary from before the two kinds of exon were told apart names one length,
    # which held for every exon, and the junction script reads it as that run was made
    rules.short_terminal_exon = settings.get("short_terminal_exon")
    rules.short_terminal_exon = junction_script.short_limits(rules)[1]
    junctions = junction_script.read_junctions(options.junctions)
    # every junction of a place, with whether it is set aside. Those are not asked
    # about, and a row of one between the flanks contradicts the reason all the same.
    asked: dict[str, list[tuple[dict, str, bool]]] = {}
    for target in targets:
        for members, aside in ((target["members"], False), (target["set_aside"], True)):
            for name, index in members:
                if name not in junctions:
                    raise SystemExit(f"{options.junctions} has no transcript {name}")
                known = {str(junction["junction_index"]) for junction in junctions[name]}
                if index not in known:
                    raise SystemExit(f"{options.junctions} has no junction {index} of {name}")
                asked.setdefault(name, []).append((target, index, aside))
    columns = (
        "stretch",
        "place_id",
        "transcript_id",
        "junction_index",
        "junction_set_aside",
        "record",
        "contig",
        "strand",
        "strand_asked_for",
        "alignment_start",
        "alignment_end",
        "found",
        "left_position",
        "right_position",
        "gap",
        "gap_shift",
        "where",
        "original",
        "left_aligned",
        "right_aligned",
        "left_identity",
        "right_identity",
    )
    answers: dict[tuple, set[str]] = {}
    set_aside_rows: set[tuple] = set()
    records = 0
    with open(f"{options.prefix}.original.records.tsv", "w") as out:
        out.write("\t".join(columns) + "\n")
        for line in sys.stdin:
            if line.startswith("@"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 11:
                raise SystemExit(f"SAM record {records + 1} has fewer than 11 columns")
            records += 1
            name, flag, contig, cigar = fields[0], int(fields[1]), fields[2], fields[5]
            if name not in asked or flag & 4 or cigar == "*":
                continue
            try:
                stretches, length = junction_script.segments(cigar, int(fields[3]), bool(flag & 16))
            except ValueError as error:
                raise SystemExit(f"SAM record {records}: {error}") from None
            spans = [
                tuple(sorted((position, position + step * (last - first))))
                for first, last, position, step, _kind in stretches
            ]
            strand = "-" if flag & 16 else "+"
            shown = None
            for target, index, aside in asked[name]:
                if contig != target["contig"]:
                    continue
                if shown is None:
                    # What this record shows at every junction of its transcript, by
                    # the function that writes the rows. Every record on the contig is
                    # read, and none is left out for where its aligned bases lie: an
                    # alignment can jump over the whole stretch and still give a row
                    # whose two positions lie between the flanks.
                    left_out: list[dict] = []
                    try:
                        rows, _below = junction_script.junction_rows(
                            stretches, length, junctions[name], rules, left_out
                        )
                    except ValueError as error:
                        raise SystemExit(f"SAM record {records}: {error}") from None
                    shown = {str(row["junction_index"]): ("row", row) for row in rows}
                    for entry in left_out:
                        shown[str(entry["junction_index"])] = (entry["requirement"], entry)
                found, measured = shown[index]
                member = (name, index)
                reaches_in = any(
                    low <= target["other_end"] and high >= target["other_start"]
                    for low, high in spans
                )
                # Where first, by position alone, since the strand has its own column:
                # the two positions that a row would have had, or, for a record that
                # does not cover the junction, where its aligned bases lie.
                if "left_position" in measured:
                    place = lies((measured["left_position"], measured["right_position"]), target)
                    if place == "outside_the_flanks" and not reaches_in:
                        continue
                elif not reaches_in:
                    continue
                elif any(
                    low <= target["counted"][1] and high >= target["counted"][0]
                    for low, high in spans
                ):
                    place = "where_the_place_would_lie"
                else:
                    place = "beside_the_place"
                contradicts = found == "row" and place != "outside_the_flanks"
                if aside and not contradicts:
                    # a junction that is set aside is read for that one check only
                    continue
                on_strand = not aside and strand in target["expected"][member]
                # then why. Only a record with the junction where the place would lie is
                # asked which requirement it failed.
                if contradicts:
                    answer = "row_between_the_flanks"
                elif not on_strand:
                    answer = "alignment_on_the_other_strand_only"
                elif place == "outside_the_flanks":
                    answer = "junction_aligned_outside_the_flanks"
                elif place == "beside_the_place":
                    answer = "alignment_beside_the_place"
                elif found == "not_covered":
                    answer = "junction_not_covered"
                else:
                    answer = found
                if aside:
                    set_aside_rows.add((target["stretch"], *member))
                else:
                    answers.setdefault((target["stretch"], *member), set()).add(answer)
                values = (
                    target["stretch"],
                    target["place_id"],
                    name,
                    index,
                    "yes" if aside else "no",
                    records,
                    contig,
                    strand,
                    "." if aside else "yes" if on_strand else "no",
                    min(low for low, _high in spans),
                    max(high for _low, high in spans),
                    f"row:{measured['state']}" if found == "row" else found,
                    shown_value(measured, "left_position"),
                    shown_value(measured, "right_position"),
                    shown_value(measured, "gap"),
                    shown_value(measured, "gap_shift"),
                    place,
                    answer,
                    shown_value(measured, "left_aligned"),
                    shown_value(measured, "right_aligned"),
                    shown_value(measured, "left_identity"),
                    shown_value(measured, "right_identity"),
                )
                out.write("\t".join(map(str, values)) + "\n")
    if not records:
        raise SystemExit("no SAM records on standard input")
    by_junction: Counter = Counter()
    by_place: Counter = Counter()
    with open(f"{options.prefix}.original.tsv", "w") as out:
        header = ("stretch", "place_id", "transcript_id", "junction_index", "set_aside")
        out.write("\t".join((*header, "original", "all_found")) + "\n")
        for target in targets:
            furthest = len(ORIGINAL) - 1
            for member in target["members"]:
                found = answers.get((target["stretch"], *member), {ORIGINAL[-1]})
                rank = min(ORIGINAL.index(answer) for answer in found)
                furthest = min(furthest, rank)
                by_junction[ORIGINAL[rank]] += 1
                listed = ",".join(answer for answer in ORIGINAL if answer in found)
                values = (target["stretch"], target["place_id"], *member, "no")
                out.write("\t".join((*values, ORIGINAL[rank], listed)) + "\n")
            # a junction that is set aside has a line only when it contradicts
            for member in target["set_aside"]:
                if (target["stretch"], *member) in set_aside_rows:
                    furthest = 0
                    values = (target["stretch"], target["place_id"], *member, "yes")
                    out.write("\t".join((*values, ORIGINAL[0], ORIGINAL[0])) + "\n")
            by_place[ORIGINAL[furthest]] += 1
    summary = {
        "records": records,
        "settings": {
            **{name: settings[name] for name in SETTINGS},
            "short_terminal_exon": rules.short_terminal_exon,
        },
        "places": len(targets),
        "junctions": sum(by_junction.values()),
        "junctions_by_original": {answer: by_junction[answer] for answer in ORIGINAL},
        "junctions_set_aside_with_a_row_between_the_flanks": len(set_aside_rows),
        "places_by_the_junction_that_came_furthest": {
            answer: by_place[answer] for answer in ORIGINAL
        },
    }
    with open(f"{options.prefix}.original.json", "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    contradictions = by_junction["row_between_the_flanks"] + len(set_aside_rows)
    if contradictions:
        raise SystemExit(
            f"{contradictions} junctions have a row between the flanks in these records "
            f"({len(set_aside_rows)} of them junctions that are set aside), and the reason "
            "of their places says that the table of rows holds none there. See "
            f"{options.prefix}.original.records.tsv. Are the records those the rows were "
            "made from?"
        )
    return 0


def report(options) -> int:
    locus = load("locus_alleles")
    targets = read_targets(options.targets)
    by_stretch = {target["stretch"]: target for target in targets}
    columns = {"transcript_id", "junction_index", "contig", "strand", "state"}
    rows: dict[str, dict[tuple, list[tuple]]] = {name: {} for name in by_stretch}
    for row in read_table(options.rows, columns | {"left_position", "right_position"}):
        if row["contig"] not in by_stretch:
            raise SystemExit(
                f"{options.rows} has rows on {row['contig']}, which is no stretch of "
                f"{options.targets}"
            )
        # from the stretch back to the assembly it was cut out of
        shift = by_stretch[row["contig"]]["first"] - 1
        positions = (int(row["left_position"]) + shift, int(row["right_position"]) + shift)
        member = (row["transcript_id"], row["junction_index"])
        entry = (row["contig"], positions, row["state"], row["strand"])
        rows[row["contig"]].setdefault(member, []).append(entry)
    first_answers = {}
    own_answers: dict[tuple, tuple[str, str]] = {}
    if options.original:
        columns = {"stretch", "transcript_id", "junction_index", "original", "all_found"}
        for row in read_table(options.original, columns | {"set_aside"}):
            if row["set_aside"] == "yes":
                # there only when the records contradicted the place, which ends
                # ``original`` with an error. It is no junction that is asked about.
                continue
            rank = ORIGINAL.index(row["original"])
            first_answers[row["stretch"]] = min(first_answers.get(row["stretch"], rank), rank)
            key = (row["stretch"], row["transcript_id"], row["junction_index"])
            own_answers[key] = (row["original"], row["all_found"])
        asked = {(target["stretch"], *member) for target in targets for member in target["members"]}
        if set(own_answers) != asked:
            raise SystemExit(f"{options.original} is not a table of the junctions of the targets")

    def answer_of(states: Counter, described: list) -> str:
        if states["no_intron"]:
            return "without_intron"
        if states["intron_like"]:
            return "with_intron"
        if states:
            return "other_rows"
        return "rows_elsewhere_only" if described else "no_row"

    def shown_states(states: Counter) -> str:
        return ",".join(f"{state}:{count}" for state, count in sorted(states.items())) or "."

    counts: Counter = Counter()
    both: Counter = Counter()
    junction_counts: Counter = Counter()
    junction_both: Counter = Counter()
    with (
        open(f"{options.prefix}.recheck.tsv", "w") as out,
        open(f"{options.prefix}.recheck.junctions.tsv", "w") as by_junction,
    ):
        header = ["stretch", "place_id", "junctions", "close_up", "rows_by_state", "rows"]
        header += ["original"] if options.original else []
        out.write("\t".join(header) + "\n")
        header = ["stretch", "place_id", "transcript_id", "junction_index", "close_up"]
        header += ["rows_by_state", "rows"]
        header += ["original", "all_found"] if options.original else []
        by_junction.write("\t".join(header) + "\n")
        for target in targets:
            # the same question as in the comparison of the two assemblies, by the
            # function that asks it there
            _between, counted = locus.rows_of_place(
                target["members"],
                target["expected"],
                rows[target["stretch"]],
                target["stretch"],
                (target["other_start"], target["other_end"]),
                target["counted"],
            )
            states = Counter(state for _member, _positions, state, _strand in counted)
            described = []
            for member in target["members"]:
                own_start = len(described)
                for _contig, positions, state, strand in rows[target["stretch"]].get(member, ()):
                    lies = where(positions, strand, member, target)
                    if (lies == "where_the_place_would_lie") != (
                        (member, positions, state, strand) in counted
                    ):
                        raise SystemExit(
                            f"{target['place_id']}: the two scripts differ on a row of "
                            f"{member[0]}:{member[1]}"
                        )
                    described.append(
                        f"{member[0]}:{member[1]}|{state}|{positions[0]}|{positions[1]}"
                        f"|{strand}|{lies}"
                    )
                # the same answer for this junction alone
                own_states = Counter(state for found, _p, state, _s in counted if found == member)
                own_rows = described[own_start:]
                own = answer_of(own_states, own_rows)
                junction_counts[own] += 1
                values = [target["stretch"], target["place_id"], *member, own]
                values += [shown_states(own_states), ";".join(own_rows) or "."]
                if options.original:
                    first, every = own_answers[(target["stretch"], *member)]
                    junction_both[(first, own)] += 1
                    values += [first, every]
                by_junction.write("\t".join(values) + "\n")
            answer = answer_of(states, described)
            counts[answer] += 1
            values = [
                target["stretch"],
                target["place_id"],
                target["junctions"],
                answer,
                shown_states(states),
                ";".join(described) or ".",
            ]
            if options.original:
                first = ORIGINAL[first_answers[target["stretch"]]]
                both[(first, answer)] += 1
                values.append(first)
            out.write("\t".join(values) + "\n")
    summary: dict = {
        "places": len(targets),
        "close_up": {a: counts[a] for a in CLOSE_UP},
        "junctions": sum(junction_counts.values()),
        "junctions_by_close_up": {a: junction_counts[a] for a in CLOSE_UP},
    }
    if options.original:
        for title, found in (
            ("junctions_by_original_and_close_up", junction_both),
            ("places_by_the_furthest_original_and_close_up", both),
        ):
            summary[title] = {
                first: {answer: found[(first, answer)] for answer in CLOSE_UP}
                for first in ORIGINAL
                if any(found[(first, answer)] for answer in CLOSE_UP)
            }
    with open(f"{options.prefix}.recheck.json", "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    commands = parser.add_subparsers(dest="command", required=True)
    first = commands.add_parser("prepare")
    first.add_argument("alleles")
    first.add_argument("assembly")
    first.add_argument("transcripts")
    first.add_argument("prefix")
    first.add_argument("--reason", default=REASON)
    first.add_argument("--pad", type=int, default=2000)
    first.set_defaults(run=prepare)
    second = commands.add_parser("original")
    second.add_argument("targets")
    second.add_argument("junctions")
    second.add_argument("summary")
    second.add_argument("prefix")
    second.set_defaults(run=original)
    third = commands.add_parser("report")
    third.add_argument("targets")
    third.add_argument("rows")
    third.add_argument("prefix")
    third.add_argument("--original")
    third.set_defaults(run=report)
    options = parser.parse_args()
    return options.run(options)


if __name__ == "__main__":
    sys.exit(main())
