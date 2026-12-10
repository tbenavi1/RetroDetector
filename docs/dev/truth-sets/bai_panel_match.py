#!/usr/bin/env python3
"""Set a result beside the frozen panel of Bai et al., by a rule fixed beforehand.

The rule is written out in ``bai-panel-matching.md`` beside this script, and this
script is that rule. It has no option that changes what matches. It reads the panel
from ``bai-panel-curation/`` after checking it against its checksums, and it compares
by places in the genome only: the introns of the parent gene and the span of the
retrogene, as the panel gives them. No gene name is compared but the identifier of the
parent gene in ``rows``, which comes from the same annotation as the panel.

    python bai_panel_match.py rows ROWS.junctions.tsv ROWS.per_junction.tsv JUNCTION_TABLE \\
        OUT_PREFIX [--places PLACES.tsv] [--alleles NAME=ALLELES.tsv ...]
    python bai_panel_match.py support SUPPORT.tsv JUNCTION_TABLE OUT_PREFIX
    python bai_panel_match.py calls FINAL_RESULTS.tsv OUT_PREFIX

``rows``
    The assembly truth method on Release 6: the rows and the table per junction of
    ``assembly_junctions.py`` for the assembly the annotation belongs to, the junction
    table they were made from, and optionally the places of ``locus_alleles.py places``
    and what other assemblies hold at them (``locus_alleles.py compare``).
``support``
    The detector, parent detection: a support table of ``retrodetector
    junction-evidence`` or ``genome-evidence``, and the junction table of that run,
    which must say where each intron lies (``contig``, ``intron_start``,
    ``intron_end``).
``calls``
    The legacy workflow, parent and place: its final results table, nine columns
    without a header.

Each mode writes ``OUT_PREFIX.entries.tsv`` with one line for each of the 97 entries of
the panel, ``OUT_PREFIX.summary.json``, and, but for ``calls``,
``OUT_PREFIX.junctions.tsv`` with one line for each of the 200 junctions of the panel.
It refuses to write over a file that exists. It needs Python 3.10 and nothing else.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

PANEL = Path(__file__).resolve().parent / "bai-panel-curation"
PANEL_DIGEST = "9da285ca0ae37e9c032ad00f9fc47a1b8716ef71e20c281299f04ebeb692eb0c"
PANEL_FILES = ("entries.tsv", "junctions.tsv", "genes.tsv")
RULE_VERSION = 1  # a change to what matches is a new version, under a new number
TOLERANCE = 10  # bases between where the panel has a junction and where a row has it
CLOSER = (0, 3)  # the distances that are counted beside the tolerance
OUTCOMES = ("verified", "ambiguous", "intron_present", "not_assessable")
JUDGMENT = "not_found(judgment)"  # a parent that FlyBase does not hold under its name


def checksum(path: Path | str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def columns_of(path: Path | str) -> list[str]:
    """The names of the columns of a table, which say what it measures."""
    with open(path) as handle:
        for line in handle:
            if not line.startswith("#"):
                return line.rstrip("\n").split("\t")
    return []


def read_table(path: Path | str, needed: tuple[str, ...]) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        lines = (line for line in handle if not line.startswith("#"))
        reader = csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE)
        rows = list(reader)
        missing = [name for name in needed if name not in (reader.fieldnames or ())]
    if missing:
        raise SystemExit(f"{path}: missing columns {', '.join(missing)}")
    return rows


def junction_points(interval: str) -> tuple[int, int]:
    """The first and last base that a junction of the panel can lie directly after.

    ``between:A|B`` says that the junction lies between the neighboring bases A and B.
    ``X-Y`` says that it lies somewhere from just before X to just after Y.
    """
    if interval.startswith("between:"):
        first, second = (int(value) for value in interval[8:].split("|"))
        if second != first + 1:
            raise SystemExit(f"the panel has an interval that is not understood: {interval}")
        return first, first
    first, _, second = interval.partition("-")
    if not (first.isdigit() and second.isdigit() and int(first) <= int(second)):
        raise SystemExit(f"the panel has an interval that is not understood: {interval}")
    return int(first) - 1, int(second)


def load_panel(folder: Path) -> dict:
    """The entries, junctions, and gene spans of the panel, after the checksum check."""
    sums = folder / "SHA256SUMS"
    if checksum(sums) != PANEL_DIGEST:
        raise SystemExit(f"{sums} is not the list that the curator froze")
    listed = dict(reversed(line.split("  ", 1)) for line in sums.read_text().splitlines())
    for name in PANEL_FILES:
        if checksum(folder / name) != listed[f"./{name}"]:
            raise SystemExit(f"{folder / name} is not the file that the curator froze")
    entries = read_table(folder / "entries.tsv", ("entry", "outcome", "parent_gene_id"))
    junctions = read_table(folder / "junctions.tsv", ("entry", "junction", "junction_interval"))
    spans = {}
    for row in read_table(folder / "genes.tsv", ("entry", "role", "contig", "arm", "start", "end")):
        names = {row["contig"], row["arm"]}
        spans[(row["entry"], row["role"])] = (names, int(row["start"]), int(row["end"]))
    if len(entries) != 97 or len(junctions) != 200 or len(spans) != 194:
        raise SystemExit("the panel does not have 97 entries, 200 junctions, and 194 genes")
    by_entry = defaultdict(list)
    for junction in junctions:
        by_entry[junction["entry"]].append(junction)
        first, last = junction_points(junction["junction_interval"])
        if junction["junction_shows"] == "retrocopy" and last - first > TOLERANCE:
            raise SystemExit(
                f"junction {junction['junction']} of the panel shows a retrocopy over a stretch "
                f"of more than {TOLERANCE} bases, which this rule does not cover"
            )
    return {"entries": entries, "junctions": junctions, "spans": spans, "by_entry": by_entry}


def introns_of(path: str) -> tuple[dict, dict]:
    """The junctions of a junction table by the place of their intron, and their genes."""
    needed = ("gene_id", "transcript_id", "junction_index", "contig", "intron_start", "intron_end")
    by_intron = defaultdict(list)
    gene_of = {}
    for row in read_table(path, needed):
        start, end = int(row["intron_start"]), int(row["intron_end"])
        if "intron_length" in row and row["intron_length"] not in ("", ".", str(end - start + 1)):
            raise SystemExit(
                f"{path}: intron_start and intron_end of {row['transcript_id']} junction "
                f"{row['junction_index']} are not the first and last base of an intron of "
                f"{row['intron_length']} bases. The comparison is by these positions."
            )
        where = (row["transcript_id"], row["junction_index"])
        by_intron[(row["contig"], start, end)].append(where)
        gene_of[where] = row["gene_id"]
    return by_intron, gene_of


def some(flags) -> str:
    """Whether a thing holds for all, for none, or for some of the junctions of an intron."""
    found = set(flags)
    if not found:
        return "."
    return "some" if len(found) == 2 else "yes" if True in found else "no"


def written(junctions: list[tuple[str, str]]) -> str:
    return ";".join(f"{name}:{index}" for name, index in sorted(junctions)) or "."


def entry_start(entry: dict[str, str], panel: dict) -> dict[str, str]:
    """The columns of the panel that every table of entries repeats."""
    junctions = panel["by_entry"].get(entry["entry"], [])
    shows = Counter(junction["junction_shows"] for junction in junctions)
    return {
        "entry": entry["entry"],
        "retrogene_gene_id": entry["retrogene_gene_id"],
        "parent_gene_id": entry["parent_gene_id"],
        "outcome": entry["outcome"],
        "reason": entry["reason"],
        "parent": entry["parent"],
        "placement": entry["placement"],
        "parent_resolved": entry["parent_resolved"],
        "junctions_spanned": str(len(junctions)),
        "junctions_show_retrocopy": str(shows["retrocopy"]),
        "mixed_junction_evidence": "yes" if shows["retrocopy"] and shows["intron"] else "no",
    }


def write_table(path: str, rows: list[dict[str, str]]) -> None:
    with open(path, "x") as out:
        out.write("\t".join(rows[0]) + "\n")
        for row in rows:
            out.write("\t".join(str(value) for value in row.values()) + "\n")


def by_outcome(rows: list[dict[str, str]], column: str) -> dict:
    """The answers in one column, for each outcome of the panel and for two readings."""
    counted: dict[str, Counter] = {name: Counter() for name in OUTCOMES}
    strict = Counter()
    for row in rows:
        counted[row["outcome"]][row[column]] += 1
        if row["outcome"] == "verified" and row["parent_resolved"] != JUDGMENT:
            strict[row[column]] += 1
    found = {name: dict(sorted(counts.items())) for name, counts in counted.items()}
    found["verified_without_the_parents_that_no_list_holds"] = dict(sorted(strict.items()))
    return found


def finish(options, mode: str, panel: dict, rows: list[dict[str, str]], summary: dict) -> None:
    inputs = {
        name: checksum(value)
        for name, value in vars(options).items()
        if name not in ("mode", "prefix", "alleles") and isinstance(value, str)
    }
    for name, path in getattr(options, "alleles", None) or []:
        inputs[f"alleles:{name}"] = checksum(path)
    outcomes = Counter(row["outcome"] for row in rows)
    start = {
        "rule": "docs/dev/truth-sets/bai-panel-matching.md",
        "rule_version": RULE_VERSION,
        "mode": mode,
        "panel_digest": PANEL_DIGEST,
        "tolerance": TOLERANCE,
        "inputs_sha256": inputs,
        "entries": len(rows),
        "entries_by_outcome": {name: outcomes[name] for name in OUTCOMES},
        "entries_with_mixed_junction_evidence": [
            row["entry"] for row in rows if row["mixed_junction_evidence"] == "yes"
        ],
    }
    with open(f"{options.prefix}.summary.json", "x") as out:
        json.dump({**start, **summary}, out, indent=2)
        out.write("\n")


def at_a_junction(first: int, last: int, rows: list[tuple[int, int, str, bool, bool]]) -> dict:
    """The rows of one junction of the panel that lie where the panel has it.

    The junction lies after one of the bases ``first`` to ``last``, which are at most
    the tolerance apart. A row is ``(low, high, state, set aside, on the strand of the
    retrogene)``, with the bases before and after the junction on the assembly.
    """
    found = {"at": [], "joined": [], "aside": 0, "other_strand": 0, "beside": 0}
    for low, high, state, aside, on_strand in rows:
        # the base before the junction on either side of what lies between
        sides = {low, max(low, high - 1)}
        distance = min(
            0 if first <= side <= last else min(abs(side - first), abs(side - last))
            for side in sides
        )
        if distance > TOLERANCE:
            found["beside"] += on_strand
        elif not on_strand:
            found["other_strand"] += state == "no_intron" and not aside
        else:
            found["at"].append(state)
            if state == "no_intron":
                if aside:
                    found["aside"] += 1
                else:
                    found["joined"].append(distance)
    return found


def at_a_stretch(first: int, last: int, rows: list[tuple[int, int, str, bool, bool]]) -> str:
    """What the rows of a junction show where the panel has a stretch of the retrogene
    between the two exons: an intron that the retrogene kept, or bases that the
    curation could not place.

    A row that joins the two exons inside the stretch is not a junction found, and a
    row in another state with the stretch between its two sides agrees with the panel
    that something lies there. Only rows on the strand of the retrogene are looked at.
    """
    results = set()
    for low, high, state, aside, on_strand in rows:
        if not on_strand:
            continue
        upper = max(low, high - 1)
        if state != "no_intron":
            if abs(low - first) <= TOLERANCE and abs(upper - last) <= TOLERANCE:
                results.add("gap_between_the_ends_of_the_stretch")
        elif not aside:
            # a joined row can have its junction after either of two bases, when the
            # aligner left a few bases between its two sides. Each is asked of each end.
            sides = (low, upper)
            if any(abs(side - end) <= TOLERANCE for side in sides for end in (first, last)):
                results.add("joined_at_an_end_of_the_stretch")
            elif any(first < side < last for side in sides):
                results.add("joined_inside_the_stretch")
    for name in (
        "gap_between_the_ends_of_the_stretch",
        "joined_at_an_end_of_the_stretch",
        "joined_inside_the_stretch",
    ):
        if name in results:
            return name
    return "nothing_at_the_stretch"


def rows_mode(options, panel: dict) -> None:
    by_intron, gene_of = introns_of(options.junction_table)
    needed = ("transcript_id", "junction_index", "junction_informative", "set_aside")
    per_junction = {
        (row["transcript_id"], row["junction_index"]): row
        for row in read_table(options.per_junction, needed)
    }
    wanted = {}
    for junction in panel["junctions"]:
        intron = (
            junction["intron_contig"],
            int(junction["intron_first"]),
            int(junction["intron_last"]),
        )
        wanted[junction["junction"]] = by_intron.get(intron, [])
    asked = {where for found in wanted.values() for where in found}
    missing = sorted(asked - set(per_junction))
    if missing:
        raise SystemExit(
            f"{options.per_junction} does not hold {written(missing[:3])}, which the junction "
            "table holds. The two tables must be of one run."
        )
    needed = ("transcript_id", "junction_index", "contig", "strand", "left_position")
    found_rows = defaultdict(list)
    for row in read_table(options.rows, (*needed, "right_position", "state", "set_aside")):
        where = (row["transcript_id"], row["junction_index"])
        if where in asked:
            if row["strand"] not in ("+", "-"):
                raise SystemExit(f"{options.rows}: a strand that is not + or -: {row['strand']}")
            found_rows[where].append(row)
    places = []
    if options.places:
        needed = ("place_id", "contig", "start", "end", "gene_ids", "members", "set_aside")
        places = read_table(options.places, needed)
    states = {}
    for name, path in options.alleles or []:
        states[name] = {
            row["place_id"]: row["state"] for row in read_table(path, ("place_id", "state"))
        }
    junction_lines = []
    entry_lines = []
    totals = Counter()
    for entry in panel["entries"]:
        names, start, end = panel["spans"][(entry["entry"], "retrogene")]
        counts = Counter()
        for junction in panel["by_entry"].get(entry["entry"], []):
            # every transcript of the parent gene that has this intron, and no transcript
            # of another gene: a row of another gene is not the parent's junction found
            shared = wanted[junction["junction"]]
            keys = [where for where in shared if gene_of[where] == junction["parent_gene_id"]]
            others = [where for where in shared if gene_of[where] != junction["parent_gene_id"]]
            first, last = junction_points(junction["junction_interval"])
            set_aside = some(per_junction[where]["set_aside"] != "." for where in keys)
            informative = some(
                per_junction[where]["junction_informative"] == "yes" for where in keys
            )
            totals["introns_also_under_another_gene"] += bool(others)

            def rows_of(junctions, entry=entry, names=names, start=start, end=end) -> list:
                """Their rows on the contig of the retrogene, inside its span."""
                rows = []
                for where in junctions:
                    for row in found_rows[where]:
                        low, high = sorted((int(row["left_position"]), int(row["right_position"])))
                        if (
                            row["contig"] in names
                            and low <= end + TOLERANCE
                            and high >= start - TOLERANCE
                        ):
                            rows.append(
                                (
                                    low,
                                    high,
                                    row["state"],
                                    row["set_aside"] != ".",
                                    row["strand"] == entry["retrogene_strand"],
                                )
                            )
                return rows

            rows = rows_of(keys)
            shows = junction["junction_shows"]
            wide = last - first > TOLERANCE
            found = at_a_junction(first, last, [] if wide else rows)
            joined = sorted(found["joined"])
            # what rows of other genes with the same intron show there, as a diagnostic
            of_others = len(at_a_junction(first, last, [] if wide else rows_of(others))["joined"])
            if not shared:
                result = "intron_not_in_the_junction_table"
            elif not keys:
                result = "intron_only_under_another_gene"
            elif wide:
                result = at_a_stretch(first, last, rows)
            elif joined:
                result = "joined"
            elif found["other_strand"]:
                result = "joined_on_the_other_strand"
            elif found["aside"]:
                result = "joined_in_a_row_that_is_set_aside"
            elif found["at"]:
                result = "row_in_another_state"
            elif found["beside"]:
                result = "row_elsewhere_in_the_retrogene"
            else:
                result = "no_row"
            counts[(shows, result)] += 1
            if shows == "retrocopy":
                totals["joined_only_in_a_row_of_another_gene"] += bool(of_others and not joined)
                counts["retrocopy_set_aside"] += set_aside == "yes"
                counts["retrocopy_uninformative"] += informative == "no"
                totals["set_aside"] += set_aside == "yes"
                totals["uninformative"] += informative == "no"
                eligible = bool(keys) and set_aside != "yes" and informative != "no"
                counts["retrocopy_eligible"] += eligible
                if joined:
                    for limit in CLOSER:
                        counts[f"joined_within_{limit}"] += joined[0] <= limit
            junction_lines.append(
                {
                    "entry": entry["entry"],
                    "junction": junction["junction"],
                    "outcome": entry["outcome"],
                    "junction_shows": shows,
                    "control": junction["control"],
                    "intron": f"{junction['intron_contig']}:{junction['intron_first']}-"
                    f"{junction['intron_last']}",
                    "junction_interval": junction["junction_interval"],
                    "retrogene_strand": entry["retrogene_strand"],
                    "annotation_junctions": written(keys),
                    "junctions_of_other_genes": written(others),
                    "other_genes": ";".join(sorted({gene_of[where] for where in others})) or ".",
                    "set_aside": set_aside,
                    "informative": informative,
                    "result": result,
                    "distance": joined[0] if joined else ".",
                    "rows_at_the_junction": len(found["at"]),
                    "states_at_the_junction": ";".join(sorted(set(found["at"]))) or ".",
                    "joined_rows_on_the_other_strand": found["other_strand"],
                    "joined_rows_of_other_genes": of_others,
                    "rows_elsewhere_in_the_retrogene": found["beside"],
                }
            )
        retrocopy = sum(n for (shows, _), n in _pairs(counts) if shows == "retrocopy")
        joined_n = counts[("retrocopy", "joined")]
        line = entry_start(entry, panel)
        line.update(
            {
                "retrocopy_junctions_joined": joined_n,
                "retrocopy_junctions_joined_exactly": counts["joined_within_0"],
                "retrocopy_junctions_joined_within_3": counts["joined_within_3"],
                "retrocopy_junctions_joined_on_the_other_strand": counts[
                    ("retrocopy", "joined_on_the_other_strand")
                ],
                "retrocopy_junctions_joined_in_a_row_that_is_set_aside": counts[
                    ("retrocopy", "joined_in_a_row_that_is_set_aside")
                ],
                "retrocopy_junctions_in_another_state": counts[
                    ("retrocopy", "row_in_another_state")
                ],
                "retrocopy_junctions_elsewhere": counts[
                    ("retrocopy", "row_elsewhere_in_the_retrogene")
                ],
                "retrocopy_junctions_without_a_row": counts[("retrocopy", "no_row")],
                "retrocopy_junctions_not_in_the_table": counts[
                    ("retrocopy", "intron_not_in_the_junction_table")
                ],
                "retrocopy_junctions_only_under_another_gene": counts[
                    ("retrocopy", "intron_only_under_another_gene")
                ],
                "retrocopy_junctions_set_aside": counts["retrocopy_set_aside"],
                "retrocopy_junctions_uninformative": counts["retrocopy_uninformative"],
                "retrocopy_junctions_eligible": counts["retrocopy_eligible"],
                "other_junctions_joined": sum(
                    n
                    for (shows, result), n in _pairs(counts)
                    if shows != "retrocopy" and result == "joined"
                ),
                "junctions_at_a_stretch": ";".join(
                    sorted(
                        result for (_, result), n in _pairs(counts) if result.endswith("_stretch")
                    )
                )
                or ".",
                "found_by_a_junction": "yes"
                if joined_n
                else "no"
                if counts["retrocopy_eligible"]
                else ".",
            }
        )
        for (shows, result), n in _pairs(counts):
            totals[result if shows == "retrocopy" else f"other:{result}"] += n
        totals["retrocopy_junctions"] += retrocopy
        totals["joined_within_0"] += counts["joined_within_0"]
        totals["joined_within_3"] += counts["joined_within_3"]
        totals["eligible"] += counts["retrocopy_eligible"]
        if options.places:
            over = [
                place
                for place in places
                if place["contig"] in names
                and int(place["start"]) <= end
                and int(place["end"]) >= start
            ]
            counting = [place for place in over if place["set_aside"] == "."]
            with_parent = [
                place
                for place in counting
                if entry["parent_gene_id"] in place["gene_ids"].split(";")
            ]
            if with_parent:
                found = "place_of_the_parent"
            elif counting:
                found = "place_of_another_gene"
            elif over:
                found = "place_that_is_set_aside"
            else:
                found = "no_place"
            line["place_at_the_retrogene"] = found
            line["places"] = (
                ";".join(place["place_id"] for place in (with_parent or counting or over)) or "."
            )
            line["genes_of_the_places"] = (
                ";".join(
                    sorted({gene for place in counting for gene in place["gene_ids"].split(";")})
                )
                or "."
            )
            for name, state_of in states.items():
                line[f"state_in_{name}"] = (
                    ";".join(
                        state_of.get(place["place_id"], "not_in_the_table") for place in with_parent
                    )
                    or "."
                )
        entry_lines.append(line)
    write_table(f"{options.prefix}.junctions.tsv", junction_lines)
    write_table(f"{options.prefix}.entries.tsv", entry_lines)
    summary = {
        "retrocopy_junctions": {
            "all": totals["retrocopy_junctions"],
            "eligible": totals["eligible"],
            "joined": totals["joined"],
            "joined_exactly": totals["joined_within_0"],
            "joined_within_3": totals["joined_within_3"],
            "joined_on_the_other_strand": totals["joined_on_the_other_strand"],
            "joined_in_a_row_that_is_set_aside": totals["joined_in_a_row_that_is_set_aside"],
            "row_in_another_state": totals["row_in_another_state"],
            "row_elsewhere_in_the_retrogene": totals["row_elsewhere_in_the_retrogene"],
            "no_row": totals["no_row"],
            "intron_not_in_the_junction_table": totals["intron_not_in_the_junction_table"],
            "intron_only_under_another_gene": totals["intron_only_under_another_gene"],
            "set_aside": totals["set_aside"],
            "uninformative": totals["uninformative"],
            # not found, while a transcript of another gene with the same intron is joined there
            "joined_only_in_a_row_of_another_gene": totals["joined_only_in_a_row_of_another_gene"],
        },
        "other_junctions": {
            name[6:]: count for name, count in sorted(totals.items()) if name.startswith("other:")
        },
        "introns_that_another_gene_has_as_well": totals["introns_also_under_another_gene"],
        "found_by_a_junction": by_outcome(entry_lines, "found_by_a_junction"),
    }
    if options.places:
        summary["place_at_the_retrogene"] = by_outcome(entry_lines, "place_at_the_retrogene")
        for name in states:
            summary[f"state_in_{name}"] = by_outcome(entry_lines, f"state_in_{name}")
    finish(options, "rows", panel, entry_lines, summary)


def _pairs(counts: Counter) -> list[tuple[tuple[str, str], int]]:
    return [(key, n) for key, n in counts.items() if isinstance(key, tuple)]


def support_mode(options, panel: dict) -> None:
    # by the place of the intron alone: a table of the detector can name the genes
    # otherwise than the panel does, so the gene is shown and not asked for
    by_intron, gene_of = introns_of(options.junction_table)
    needed = ("transcript_id", "junction_index", "supporting_molecules", "meets_min_support")
    support = {
        (row["transcript_id"], row["junction_index"]): row
        for row in read_table(options.support, needed)
    }
    # what the table measures is said by its columns, and not by whether a row is found.
    # A table of the genome evidence tells the molecules that are shown to lack the
    # intron from the others, and says what each junction had before that stage.
    columns = columns_of(options.support)
    tells_resolved = "resolved_meets_min_support" in columns
    tells_before = "met_min_support_before" in columns and "molecules" in columns

    def measured(rows: list[dict[str, str]], column: str, told: bool) -> str:
        """Yes or no for a thing the table measures, and a dot for one it does not."""
        if not told:
            return "."
        return "yes" if any(row[column] == "yes" for row in rows) else "no"

    junction_lines = []
    entry_lines = []
    totals = Counter()
    for entry in panel["entries"]:
        counts = Counter()
        for junction in panel["by_entry"].get(entry["entry"], []):
            intron = (
                junction["intron_contig"],
                int(junction["intron_first"]),
                int(junction["intron_last"]),
            )
            keys = by_intron.get(intron, [])
            rows = [support[where] for where in keys if where in support]
            retrocopy = junction["junction_shows"] == "retrocopy"
            if not keys:
                result = "intron_not_in_the_junction_table"
            elif any(row["meets_min_support"] == "yes" for row in rows):
                result = "called"
            elif rows:
                result = "support_below_the_minimum"
            else:
                result = "no_support"
            counts[(junction["junction_shows"], result)] += 1
            # a junction of the table without a row has no support: a measured no
            before = measured(rows, "met_min_support_before", tells_before and bool(keys))
            resolved = measured(rows, "resolved_meets_min_support", tells_resolved and bool(keys))
            counts["retrocopy_called_before"] += retrocopy and before == "yes"
            counts["retrocopy_called_on_resolved"] += retrocopy and resolved == "yes"
            molecules = "."
            if tells_before and keys:
                molecules = max((int(row["molecules"]) for row in rows), default=0)
            junction_lines.append(
                {
                    "entry": entry["entry"],
                    "junction": junction["junction"],
                    "outcome": entry["outcome"],
                    "junction_shows": junction["junction_shows"],
                    "intron": f"{intron[0]}:{intron[1]}-{intron[2]}",
                    "annotation_junctions": written(keys),
                    "genes_of_the_junctions": ";".join(sorted({gene_of[where] for where in keys}))
                    or ".",
                    "result": result,
                    "supporting_molecules": max(
                        (int(row["supporting_molecules"]) for row in rows), default=0
                    ),
                    "molecules": molecules,
                    "met_min_support_before": before,
                    "resolved_meets_min_support": resolved,
                }
            )
        retrocopy = sum(n for (shows, _), n in _pairs(counts) if shows == "retrocopy")
        in_table = retrocopy - counts[("retrocopy", "intron_not_in_the_junction_table")]
        called = counts[("retrocopy", "called")]

        def detected(count: int, told: bool = True, retrocopy=retrocopy, in_table=in_table) -> str:
            if not retrocopy or not told:
                return "."
            if not in_table:
                return "intron_not_in_the_junction_table"
            return "yes" if count else "no"

        line = entry_start(entry, panel)
        line.update(
            {
                "retrocopy_junctions_in_the_table": in_table,
                "retrocopy_junctions_not_in_the_table": retrocopy - in_table,
                "retrocopy_junctions_called": called,
                "retrocopy_junctions_below_the_minimum": counts[
                    ("retrocopy", "support_below_the_minimum")
                ],
                "retrocopy_junctions_without_support": counts[("retrocopy", "no_support")],
                "other_junctions_called": sum(
                    n
                    for (shows, result), n in _pairs(counts)
                    if shows != "retrocopy" and result == "called"
                ),
                "parent_detected": detected(called),
                "retrocopy_junctions_called_before_the_genome_evidence": counts[
                    "retrocopy_called_before"
                ]
                if tells_before
                else ".",
                "retrocopy_junctions_called_on_resolved": counts["retrocopy_called_on_resolved"]
                if tells_resolved
                else ".",
                "parent_detected_on_resolved": detected(
                    counts["retrocopy_called_on_resolved"], tells_resolved
                ),
            }
        )
        for (shows, result), n in _pairs(counts):
            if shows == "retrocopy":
                totals[result] += n
        totals["retrocopy_junctions"] += retrocopy
        entry_lines.append(line)
    write_table(f"{options.prefix}.junctions.tsv", junction_lines)
    write_table(f"{options.prefix}.entries.tsv", entry_lines)
    summary = {
        "the_table_tells_resolved_support": tells_resolved,
        "the_table_tells_support_before_the_genome_evidence": tells_before,
        "retrocopy_junctions": {
            "all": totals["retrocopy_junctions"],
            "called": totals["called"],
            "support_below_the_minimum": totals["support_below_the_minimum"],
            "no_support": totals["no_support"],
            "intron_not_in_the_junction_table": totals["intron_not_in_the_junction_table"],
        },
        "parent_detected": by_outcome(entry_lines, "parent_detected"),
    }
    if tells_resolved:
        # the same with the molecules that are shown to lack the intron, and without
        # those of which nothing is known
        summary["parent_detected_on_resolved"] = by_outcome(
            entry_lines, "parent_detected_on_resolved"
        )
    finish(options, "support", panel, entry_lines, summary)


def a_place(text: str) -> tuple[str, int, int]:
    name, _, span = text.rpartition(":")
    first, _, second = span.partition("-")
    if not (name and first.isdigit() and second.isdigit()):
        raise SystemExit(f"a place that is not understood: {text}")
    low, high = sorted((int(first), int(second)))
    return name, low, high


def calls_mode(options, panel: dict) -> None:
    calls = []
    with open(options.calls, newline="") as handle:
        for number, line in enumerate(handle, 1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise SystemExit(f"{options.calls}, line {number}: expected 9 columns")
            calls.append((fields[0], a_place(fields[1]), a_place(fields[2]), fields[8]))

    known = set().union(*(names for names, _start, _end in panel["spans"].values()))
    named = sum(call[2][0] in known for call in calls)
    if calls and not named:
        raise SystemExit(
            f"{options.calls}: none of the {len(calls)} calls lies on a contig or an arm that "
            f"the panel names ({', '.join(sorted(known))}). The names are not understood."
        )

    def overlaps(place: tuple[str, int, int], span: tuple[set, int, int]) -> bool:
        return place[0] in span[0] and place[1] <= span[2] and place[2] >= span[1]

    entry_lines = []
    for entry in panel["entries"]:
        retrogene = panel["spans"][(entry["entry"], "retrogene")]
        parent = panel["spans"][(entry["entry"], "parent")]
        here = [call for call in calls if overlaps(call[2], retrogene)]
        of_parent = [call for call in here if overlaps(call[1], parent)]
        elsewhere = [
            call for call in calls if overlaps(call[1], parent) and not overlaps(call[2], retrogene)
        ]
        if of_parent:
            result = "call_at_the_retrogene_of_the_parent"
        elif here:
            result = "call_at_the_retrogene_of_another_gene"
        elif elsewhere:
            result = "parent_called_elsewhere_only"
        else:
            result = "no_call"
        line = entry_start(entry, panel)
        shown = of_parent or here or elsewhere
        line.update(
            {
                "call": result,
                "calls_at_the_retrogene": len(here),
                "calls_of_the_parent_elsewhere": len(elsewhere),
                "genes_called": ";".join(sorted({call[0] for call in shown})) or ".",
                "places_called": ";".join(
                    sorted(f"{call[2][0]}:{call[2][1]}-{call[2][2]}" for call in shown)
                )
                or ".",
                "most_reads": max((int(call[3]) for call in shown), default=0),
            }
        )
        entry_lines.append(line)
    matched = set()
    for entry in panel["entries"]:
        retrogene = panel["spans"][(entry["entry"], "retrogene")]
        matched.update(i for i, call in enumerate(calls) if overlaps(call[2], retrogene))
    write_table(f"{options.prefix}.entries.tsv", entry_lines)
    summary = {
        "calls": len(calls),
        "calls_on_a_contig_that_the_panel_names": named,
        "calls_at_a_retrogene_of_the_panel": len(matched),
        "call": by_outcome(entry_lines, "call"),
    }
    finish(options, "calls", panel, entry_lines, summary)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    modes = parser.add_subparsers(dest="mode", required=True)
    rows = modes.add_parser("rows")
    rows.add_argument("rows")
    rows.add_argument("per_junction")
    rows.add_argument("junction_table")
    rows.add_argument("prefix")
    rows.add_argument("--places")
    rows.add_argument("--alleles", action="append", metavar="NAME=ALLELES.tsv")
    support = modes.add_parser("support")
    support.add_argument("support")
    support.add_argument("junction_table")
    support.add_argument("prefix")
    calls = modes.add_parser("calls")
    calls.add_argument("calls")
    calls.add_argument("prefix")
    options = parser.parse_args()
    if getattr(options, "alleles", None):
        if not options.places:
            parser.error("--alleles needs --places")
        pairs = [value.partition("=") for value in options.alleles]
        if any(not (name and path) for name, _, path in pairs):
            parser.error("--alleles takes NAME=ALLELES.tsv")
        options.alleles = [(name, path) for name, _, path in pairs]
    outputs = [
        f"{options.prefix}.{name}" for name in ("entries.tsv", "junctions.tsv", "summary.json")
    ]
    taken = [path for path in outputs if Path(path).exists()]
    if taken:
        raise SystemExit(f"{taken[0]} exists. A comparison is not written over.")
    panel = load_panel(PANEL)
    {"rows": rows_mode, "support": support_mode, "calls": calls_mode}[options.mode](options, panel)
    return 0


if __name__ == "__main__":
    sys.exit(main())
