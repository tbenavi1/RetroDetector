#!/usr/bin/env python3
"""Run specification 004: markdown tables for the report, from the files of the run.

Written by the HPC agent for this run. Standard library only. It reads the outputs of the
run and changes none of them.

    report_tables.py WORK_DIR SECTION [SECTION ...] > tables.md

Sections: pilot, control, candidates, places, alleles, panel, resources. A section whose
files are not there yet is left out with a note. The sections ``candidates``, ``places``,
``alleles``, ``panel`` and ``resources`` read files with ``a4old`` in their names, so they
are run only after the panel of step H has been chosen.
"""

from __future__ import annotations

import csv
import json
import re
import statistics
import sys
from collections import Counter
from pathlib import Path

work = Path(sys.argv[1])
ASSEMBLIES = ("ref", "iso1", "a4", "a4old")
PILOT = ("k15_w5", "k13_w5", "k11_w3", "k9_w3")
OUTCOMES = (
    "exact",
    "exact_after_shift",
    "intron_elsewhere_in_gene",
    "uninformative",
    "no_intron_at_gene",
    "other_gap_at_gene",
    "no_row_at_gene",
)
LOOK_AT = ("no_intron_at_gene", "intron_elsewhere_in_gene", "other_gap_at_gene", "no_row_at_gene")
STATES = ("occupied", "empty", "with_introns", "unresolved", "unknown")


def table(path, comment=None):
    with open(path, newline="") as handle:
        lines = (line for line in handle if not (comment and line.startswith(comment)))
        yield from csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE)


def settings():
    """The seed settings that have a full run."""
    return sorted({p.name.split(".")[0] for p in (work / "summary").glob("k*.ref.summary.json")})


def seconds(text):
    parts = [float(p) for p in text.split(":")]
    while len(parts) < 3:
        parts.insert(0, 0.0)
    return parts[0] * 3600 + parts[1] * 60 + parts[2]


def hms(value):
    value = int(round(value))
    return f"{value // 3600}:{value % 3600 // 60:02d}:{value % 60:02d}"


def timing(path):
    """Wall seconds, CPU seconds, maximum resident set size in GiB, and exit status."""
    text = Path(path).read_text()

    def field(name):
        match = re.search(rf"{re.escape(name)}: (.*)", text)
        return match.group(1).strip() if match else None

    wall = field("Elapsed (wall clock) time (h:mm:ss or m:ss)")
    if wall is None:
        return None
    return {
        "wall": seconds(wall),
        "cpu": float(field("User time (seconds)")) + float(field("System time (seconds)")),
        "rss": int(field("Maximum resident set size (kbytes)")) / 2**20,
        "exit": field("Exit status"),
    }


def share(count, total):
    return f"{100 * count / total:.3f}%" if total else "."


def size(number):
    number = int(number)
    for unit, scale in (("GB", 1e9), ("MB", 1e6), ("kB", 1e3)):
        if number >= scale:
            return f"{number / scale:.2f} {unit}"
    return f"{number} bytes"


def spread(indices_of, n, k=20):
    """k positions spread evenly over n items in file order, or all of them."""
    return list(range(n)) if n <= k else sorted({round(i * (n - 1) / (k - 1)) for i in range(k)})


def quartiles(values):
    values = sorted(values)
    if not values:
        return "."
    if len(values) == 1:
        return f"{values[0]:g} (one value)"
    q = statistics.quantiles(values, n=4, method="inclusive")
    return f"{values[0]:g} / {q[0]:g} / {q[1]:g} / {q[2]:g} / {values[-1]:g}"


# ---------------------------------------------------------------------------------------
def annotation():
    """Per junction: exon lengths on both sides, from the junction and transcript tables."""
    lengths = {
        row["transcript_id"]: (int(row["length"]), row["gene_name"], int(row["n_exons"]))
        for row in table(work / "ann/fly/fly.transcripts.tsv")
    }
    by_transcript: dict[str, list[dict]] = {}
    for row in table(work / "ann/fly/fly.junctions.tsv"):
        by_transcript.setdefault(row["transcript_id"], []).append(row)
    exons = {}
    for transcript, rows in by_transcript.items():
        rows.sort(key=lambda r: int(r["junction_index"]))
        positions = [0, *(int(r["junction_position"]) for r in rows), lengths[transcript][0]]
        for i, row in enumerate(rows):
            exons[(transcript, row["junction_index"])] = (
                positions[i + 1] - positions[i],
                positions[i + 2] - positions[i + 1],
                row,
            )
    return exons, lengths


def control_section(prefix_dir, names, title, pilot=False, tables_only=False):
    exons = lengths = None
    for name in names:
        tag = name if pilot else f"{name}.ref"
        path = work / prefix_dir / (f"summary.{name}.summary.json" if pilot else f"{tag}.summary.json")
        if not path.exists():
            print(f"\n({title} {name}: not there)\n")
            continue
        data = json.loads(path.read_text())["control_at_annotated_genes"]
        print(f"\n#### {title}, `{name}`\n")
        junctions, introns = data["junctions"], data["distinct_introns"]
        total_j, total_i = sum(junctions.values()), sum(introns.values())
        print("| Outcome | Junctions | Share | Distinct introns | Share |")
        print("|---|---:|---:|---:|---:|")
        for outcome in OUTCOMES:
            print(
                f"| `{outcome}` | {junctions[outcome]:,} | {share(junctions[outcome], total_j)} | "
                f"{introns[outcome]:,} | {share(introns[outcome], total_i)} |"
            )
        print(f"| all | {total_j:,} | 100% | {total_i:,} | 100% |")
        good = sum(junctions[o] for o in ("exact", "exact_after_shift", "uninformative"))
        good_i = sum(introns[o] for o in ("exact", "exact_after_shift", "uninformative"))
        print(
            f"\n`exact`, `exact_after_shift`, or `uninformative`: {good:,} of {total_j:,} junctions "
            f"({share(good, total_j)}) and {good_i:,} of {total_i:,} distinct introns ({share(good_i, total_i)}). "
            f"`also_without_intron_at_gene`: {data['also_without_intron_at_gene']:,}. "
            f"Rows at the gene by state: "
            + ", ".join(f"`{k}` {v:,}" for k, v in data["rows_at_gene_by_state"].items())
            + "."
        )
        if pilot or tables_only:
            continue
        # examples and what they have in common
        if exons is None:
            exons, lengths = annotation()
        control = list(table(work / prefix_dir / f"{tag}.control.tsv"))
        all_introns = [int(v[2]["intron_length"]) for v in exons.values()]
        all_short = [min(v[0], v[1]) for v in exons.values()]
        contig_all = Counter(v[2]["contig"] for v in exons.values())
        print(
            f"\nAll {len(exons):,} junctions, for comparison: intron length minimum / quartile 1 / median / "
            f"quartile 3 / maximum {quartiles(all_introns)}; the shorter of the two exons {quartiles(all_short)}; "
            f"junctions with an exon under 20 bases next to them: {sum(v < 20 for v in all_short):,}."
        )
        for outcome in ("exact_after_shift", *LOOK_AT):
            rows = [row for row in control if row["outcome"] == outcome]
            if not rows:
                if outcome in LOOK_AT:
                    print(f"\n`{outcome}`: none.")
                continue
            keys = [(row["transcript_id"], row["junction_index"]) for row in rows]
            introns_here = [int(row["intron_length"]) for row in rows]
            short_here = [min(exons[key][0], exons[key][1]) for key in keys]
            genes = Counter(row["gene_id"] for row in rows)
            contigs = Counter(row["contig"] for row in rows)
            distinct = {(r["contig"], r["strand"], r["intron_start"], r["intron_end"]) for r in rows}
            print(f"\n##### `{outcome}`, `{name}`: {len(rows):,} junctions\n")
            print(
                f"- {len(distinct):,} distinct introns, {len({k[0] for k in keys}):,} transcripts, {len(genes):,} genes.\n"
                f"- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: {quartiles(introns_here)}.\n"
                f"- The shorter of the two exons: {quartiles(short_here)}. "
                f"With an exon under 20 bases: {sum(v < 20 for v in short_here):,} ({share(sum(v < 20 for v in short_here), len(rows))}); "
                f"under 30 bases: {sum(v < 30 for v in short_here):,}.\n"
                f"- Genes with the most such junctions: "
                + ", ".join(f"`{gene}` {count}" for gene, count in genes.most_common(8))
                + ".\n"
                "- By sequence (junctions of this outcome / all junctions annotated on it): "
                + ", ".join(f"`{c}` {n:,} / {contig_all[c]:,}" for c, n in contigs.most_common(8))
                + "."
            )
            states = Counter()
            for row in rows:
                for part in row["rows_at_gene"].split(";"):
                    states[part.split(":")[0] if part != "." else "no row"] += 1
            print("- Rows at the gene, by state: " + ", ".join(f"`{k}` {v:,}" for k, v in states.most_common()) + ".")
            if outcome == "exact_after_shift":
                shifts = Counter()
                for row in rows:
                    for part in row["rows_at_gene"].split(";"):
                        match = re.search(r"shift=(-?\d+)", part)
                        if match and part.startswith("intron_like"):
                            shifts[int(match.group(1))] += 1
                print("- `gap_shift` of the rows with the intron: " + ", ".join(f"{k}: {v:,}" for k, v in sorted(shifts.items())) + ".")
                continue
            picks = spread(None, len(rows))
            print(f"\n{len(picks)} examples, spread evenly over the {len(rows):,} lines of this outcome in the order of `control.tsv`:\n")
            print("| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |")
            print("|---|---|---:|---|---|---|---:|---:|---:|---|")
            for i in picks:
                row = rows[i]
                key = (row["transcript_id"], row["junction_index"])
                found = row["rows_at_gene"].replace(";", "; ")
                if len(found) > 160:
                    found = found[:157] + "..."
                print(
                    f"| `{row['gene_id']}` | `{key[0]}` | {key[1]} of {lengths[key[0]][2] - 1} | `{row['contig']}` | {row['strand']} | "
                    f"{row['intron_start']}-{row['intron_end']} | {int(row['intron_length']):,} | {exons[key][0]:,} | {exons[key][1]:,} | {found} |"
                )


def pilot_section():
    bases = dict(line.split("\t") for line in (work / "logs/pilot.bases.tsv").read_text().split("\n") if line)
    ratio = int(bases["bases_all"]) / int(bases["bases_pilot"])
    counts = {row["setting"]: row for row in table(work / "logs/pilot.counts.tsv")}
    print("\n#### Pilot, one row per setting\n")
    print(
        f"Transcripts in `pilot/tx.fa`: {int(bases['transcripts_pilot']):,} with {int(bases['bases_pilot']):,} bases. "
        f"In `$TX`: {int(bases['transcripts_all']):,} with {int(bases['bases_all']):,} bases. Ratio of bases: {ratio:.2f}. "
        f"Threads: {(work / 'logs/pilot.threads.txt').read_text().strip().split('=')[1]}.\n"
    )
    print("| Setting | minimap2 wall time | minimap2 CPU time (s) | minimap2 maximum resident set size (GiB) | Records in the BAM | Size of the BAM | Rows of the junction table | Junction script wall time (s) | Junction script maximum resident set size (GiB) | Predicted wall time, whole set, one assembly | Predicted BAM, whole set |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for name in PILOT:
        mm = timing(work / f"logs/pilot.{name}.minimap2.time") if (work / f"logs/pilot.{name}.minimap2.time").exists() else None
        if not mm or name not in counts:
            print(f"| `{name}` | not finished | | | | | | | | | |")
            continue
        js = timing(work / f"logs/pilot.{name}.junctions.time")
        c = counts[name]
        print(
            f"| `{name}` | {hms(mm['wall'])} ({mm['wall']:.1f} s) | {mm['cpu']:,.0f} | {mm['rss']:.2f} | {int(c['bam_records']):,} | {size(c['bam_bytes'])} | "
            f"{int(c['junction_rows']):,} | {js['wall']:.1f} | {js['rss']:.2f} | {mm['wall'] * ratio / 3600:.2f} h | {size(int(c['bam_bytes']) * ratio)} |"
        )
    print("\n#### Pilot, control outcomes and candidates (`pilot/summary.NAME.summary.json`)\n")
    print("| Setting | " + " | ".join(f"`{o}`" for o in OUTCOMES) + " | Candidate rows | Candidate junctions | Candidate stretches |")
    print("|---|" + "---:|" * (len(OUTCOMES) + 3))
    for name in PILOT:
        path = work / f"pilot/summary.{name}.summary.json"
        if not path.exists():
            continue
        data = json.loads(path.read_text())
        j, c = data["control_at_annotated_genes"]["junctions"], data["candidates"]
        print(f"| `{name}` | " + " | ".join(f"{j[o]:,}" for o in OUTCOMES) + f" | {c['rows']:,} | {c['junctions']:,} | {c['stretches']:,} |")


def candidates_section():
    for name in settings():
        print(f"\n#### Candidates, `{name}`\n")
        data = {a: json.loads((work / f"summary/{name}.{a}.summary.json").read_text()) for a in ASSEMBLIES}
        rows_summary = {a: json.loads((work / f"rows/{name}.{a}.summary.json").read_text()) for a in ASSEMBLIES}
        print("| | " + " | ".join(f"`{a}`" for a in ASSEMBLIES) + " |")
        print("|---|" + "---:|" * len(ASSEMBLIES))

        def line(label, getter):
            print(f"| {label} | " + " | ".join(getter(a) for a in ASSEMBLIES) + " |")

        line("Records read by the junction script", lambda a: f"{rows_summary[a]['records']:,}")
        line("Alignments covering no junction", lambda a: f"{rows_summary[a]['alignments_covering_no_junction']:,}")
        line("Rows of the junction table", lambda a: f"{data[a]['rows']:,}")
        for state in ("intron_like", "no_intron", "other_gap", "uninformative"):
            line(f"Rows in state `{state}`", lambda a, s=state: f"{data[a]['rows_by_state'].get(s, 0):,}")
        line("Junctions without a row", lambda a: f"{rows_summary[a]['junctions_without_a_row']:,}")
        line("Junctions with a place without the intron", lambda a: f"{rows_summary[a]['junctions_with_a_place_without_the_intron']:,}")
        line("Places left out for the identity of a flank", lambda a: f"{rows_summary[a]['places_left_out_for_the_identity_of_a_flank']:,}")
        line("**Candidate rows**", lambda a: f"{data[a]['candidates']['rows']:,}")
        line("of them with a shifted gap", lambda a: f"{data[a]['candidates']['rows_with_a_shifted_gap']:,}")
        line("Junctions they belong to", lambda a: f"{data[a]['candidates']['junctions']:,}")
        line("Transcripts", lambda a: f"{data[a]['candidates']['transcripts']:,}")
        line("Genes", lambda a: f"{data[a]['candidates']['genes']:,}")
        line("**Stretches of the assembly**", lambda a: f"{data[a]['candidates']['stretches']:,}")
        bands = list(data["ref"]["candidates"]["stretches_by_alignment_identity"])
        for b in bands:
            line(f"Stretches, best alignment identity `{b}`", lambda a, b=b: f"{data[a]['candidates']['stretches_by_alignment_identity'].get(b, 0):,}")
        sizes = sorted({k for a in ASSEMBLIES for k in data[a]["candidates"]["stretches_by_rows_in_them"]})
        for s in sizes:
            line(f"Stretches with {s.replace('_', ' ')} rows", lambda a, s=s: f"{data[a]['candidates']['stretches_by_rows_in_them'].get(s, 0):,}")
        flanks = sorted({k for a in ASSEMBLIES for k in data[a]["candidates"]["rows_by_identity_of_the_weaker_flank"]})
        for f in flanks:
            line(f"Rows, weaker flank identity {f} to under {float(f) + 0.1:.1f}" if f != "1.0" else "Rows, weaker flank identity 1.0", lambda a, f=f: f"{data[a]['candidates']['rows_by_identity_of_the_weaker_flank'].get(f, 0):,}")
        others = sorted({k for a in ASSEMBLIES for k in data[a]["candidates"]["rows_in_other_states_that_are_not_at_the_annotated_gene"]})
        for o in others:
            line(f"Rows in state `{o}` that are not candidates (for `ref`: not at the annotated gene)", lambda a, o=o: f"{data[a]['candidates']['rows_in_other_states_that_are_not_at_the_annotated_gene'].get(o, 0):,}")
        print()
        for a in ASSEMBLIES:
            print(f"- `{a}`: {data[a]['candidates']['meaning']}.")


def places_section():
    for name in settings():
        print(f"\n#### Places, `{name}`\n")
        tables = {a: list(table(work / f"places/{name}.{a}.places.tsv", comment="#")) for a in ASSEMBLIES}
        print("| | " + " | ".join(f"`{a}`" for a in ASSEMBLIES) + " |")
        print("|---|" + "---:|" * len(ASSEMBLIES))
        print("| Places | " + " | ".join(f"{len(tables[a]):,}" for a in ASSEMBLIES) + " |")
        statuses = sorted({row[side] for a in ASSEMBLIES for row in tables[a] for side in ("left_flank", "right_flank")})
        for side in ("left_flank", "right_flank"):
            for status in statuses:
                print(f"| `{side}` is `{status}` | " + " | ".join(f"{sum(row[side] == status for row in tables[a]):,}" for a in ASSEMBLIES) + " |")
        written = {a: sum(1 for line in open(work / f"places/{name}.{a}.flanks.fa") if line.startswith(">")) for a in ASSEMBLIES}
        print("| Flanks written (records in `flanks.fa`) | " + " | ".join(f"{written[a]:,}" for a in ASSEMBLIES) + " |")
        print("| Places with both flanks written | " + " | ".join(f"{sum(row['left_flank'] == row['right_flank'] == statuses_ok(statuses) for row in tables[a]):,}" for a in ASSEMBLIES) + " |")
        for key, label in (("length", "Length of a place"), ("junctions", "Junctions of a place")):
            print(f"| {label}, minimum / quartile 1 / median / quartile 3 / maximum | " + " | ".join(quartiles([int(row[key]) for row in tables[a]]) for a in ASSEMBLIES) + " |")
        for a in ASSEMBLIES:
            lengths = {row["sequence"]: int(row["length"]) for row in table(work / f"fa/{a}.fa.sequences.tsv")}
            per = Counter(row["contig"] for row in tables[a])
            print(f"\nPlaces per sequence of `{a}`, the ten with the most ({len(per):,} of {len(lengths):,} sequences hold a place):\n")
            print("| Sequence | Length | Places | Places per million bases |")
            print("|---|---:|---:|---:|")
            top = per.most_common(10)
            for contig, count in top:
                print(f"| `{contig}` | {lengths[contig]:,} | {count:,} | {count / lengths[contig] * 1e6:.1f} |")
            rest = [c for c in lengths if c not in dict(top)]
            rest_places = sum(per[c] for c in rest)
            rest_length = sum(lengths[c] for c in rest)
            print(f"| everything else ({len(rest):,} sequences) | {rest_length:,} | {rest_places:,} | {rest_places / rest_length * 1e6 if rest_length else 0:.1f} |")
    pairs = sorted({p.name.split(".")[0] for p in (work / "places").glob("*_vs_*.json")})
    if pairs:
        print("\n#### Places of two seed settings against each other (`compare_places.py`)\n")
        print("A place is shared when it overlaps a place of the other table on the same sequence.\n")
        print("| First | Second | Assembly | Places, first | Shared | Only first | Junctions in places only first | Places, second | Shared | Only second | Junctions in places only second |")
        print("|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|")
        for pair in pairs:
            first, second = pair.split("_vs_")
            for a in ASSEMBLIES:
                d = json.loads((work / f"places/{pair}.{a}.json").read_text())
                print(
                    f"| `{first}` | `{second}` | `{a}` | {d['places_first']:,} | {d['shared_first']:,} | {d['only_first']:,} | {d['junctions_in_places_only_first']:,} | "
                    f"{d['places_second']:,} | {d['shared_second']:,} | {d['only_second']:,} | {d['junctions_in_places_only_second']:,} |"
                )


def statuses_ok(statuses):
    """The status that means a flank was written: the one that is neither contig_end nor gap."""
    ok = [s for s in statuses if s not in ("contig_end", "gap")]
    if len(ok) != 1:
        raise SystemExit(f"flank statuses not understood: {statuses}")
    return ok[0]


def alleles_section():
    pairs = [(a, b) for a in ASSEMBLIES for b in ASSEMBLIES if a != b]
    data = {pair: list(table(work / f"alleles/{pair[0]}.at_{pair[1]}.alleles.tsv", comment="#")) for pair in pairs}
    print("\n#### G1. States, one row per comparison\n")
    print("| Places of | Looked up in | Places | " + " | ".join(f"`{s}`" for s in STATES) + " | Stated (first three) |")
    print("|---|---|---:|" + "---:|" * (len(STATES) + 1))
    for (a, b), rows in data.items():
        counts = Counter(row["state"] for row in rows)
        extra = set(counts) - set(STATES)
        if extra:
            raise SystemExit(f"state not known: {extra}")
        stated = sum(counts[s] for s in STATES[:3])
        print(f"| `{a}` | `{b}` | {len(rows):,} | " + " | ".join(f"{counts[s]:,} ({share(counts[s], len(rows))[:-3]}%)" for s in STATES) + f" | {stated:,} ({share(stated, len(rows))[:-3]}%) |")
    print("\n#### G2. Reasons for `unresolved` and `unknown`, per comparison\n")
    for state in ("unknown", "unresolved"):
        reasons = Counter()
        per = {}
        for pair, rows in data.items():
            per[pair] = Counter(row["reason"] for row in rows if row["state"] == state)
            reasons.update(per[pair])
        print(f"\n`{state}` (columns: places of A looked up in B, written A→B)\n")
        print("| Reason | " + " | ".join(f"{a}→{b}" for a, b in pairs) + " |")
        print("|---|" + "---:|" * len(pairs))
        for reason, _ in reasons.most_common():
            print(f"| `{reason}` | " + " | ".join(f"{per[pair][reason]:,}" for pair in pairs) + " |")
        print("| all | " + " | ".join(f"{sum(per[pair].values()):,}" for pair in pairs) + " |")
    # the same with left and right taken together
    print("\n`unknown`, with `left` and `right` taken together\n")
    per = {}
    reasons = Counter()
    for pair, rows in data.items():
        per[pair] = Counter(re.sub(r"^(left|right)_|_(left|right)$|:(left|right)$| (left|right)$", "", row["reason"]) for row in rows if row["state"] == "unknown")
        reasons.update(per[pair])
    print("| Reason | " + " | ".join(f"{a}→{b}" for a, b in pairs) + " |")
    print("|---|" + "---:|" * len(pairs))
    for reason, _ in reasons.most_common():
        print(f"| `{reason}` | " + " | ".join(f"{per[pair][reason]:,}" for pair in pairs) + " |")

    columns = list(data[("ref", "iso1")][0].keys())

    def rows_table(rows, limit):
        print("| " + " | ".join(f"`{c}`" for c in columns) + " |")
        print("|" + "---|" * len(columns))
        for row in rows[:limit]:
            cells = []
            for c in columns:
                value = row[c]
                if len(value) > 60:
                    value = value[:57] + "..."
                cells.append(value.replace("|", "\\|"))
            print("| " + " | ".join(cells) + " |")

    print("\n#### G3. The two ISO1 assemblies against each other\n")
    for a, b in (("ref", "iso1"), ("iso1", "ref")):
        rows = data[(a, b)]
        counts = Counter(row["state"] for row in rows)
        print(f"\n`{a}.at_{b}`: {len(rows):,} places; " + ", ".join(f"`{s}` {counts[s]:,}" for s in STATES) + ".")
        for state in ("empty", "with_introns"):
            chosen = [row for row in rows if row["state"] == state]
            print(f"\n`{a}.at_{b}`, `{state}`: {len(chosen):,} places" + (", the first 50 in the order of the file" if len(chosen) > 50 else "") + ("\n" if chosen else "."))
            if chosen:
                rows_table(chosen, 50)
    print("\n#### G4. Places of `a4`: state in `ref` against state in `iso1`\n")
    first = {row["place_id"]: row["state"] for row in data[("a4", "ref")]}
    second = {row["place_id"]: row["state"] for row in data[("a4", "iso1")]}
    cross = Counter((first[p], second[p]) for p in first)
    print("| State in `ref` ↓ / in `iso1` → | " + " | ".join(f"`{s}`" for s in STATES) + " | all |")
    print("|---|" + "---:|" * (len(STATES) + 1))
    for s in STATES:
        print(f"| `{s}` | " + " | ".join(f"{cross[(s, t)]:,}" for t in STATES) + f" | {sum(cross[(s, t)] for t in STATES):,} |")
    print("| all | " + " | ".join(f"{sum(cross[(s, t)] for s in STATES):,}" for t in STATES) + f" | {len(first):,} |")
    print(f"\n`empty` in both: {cross[('empty', 'empty')]:,} places.")
    print("\n#### G5. `at_annotated_gene`, for the comparisons with `ref` as the other assembly\n")
    print("| Places of | State in `ref` | `yes` | `no` | `.` |")
    print("|---|---|---:|---:|---:|")
    for a in ASSEMBLIES[1:]:
        counts = Counter((row["state"], row["at_annotated_gene"]) for row in data[(a, "ref")])
        extra = {k[1] for k in counts} - {"yes", "no", "."}
        if extra:
            raise SystemExit(f"at_annotated_gene value not known: {extra}")
        for s in STATES:
            print(f"| `{a}` | `{s}` | {counts[(s, 'yes')]:,} | {counts[(s, 'no')]:,} | {counts[(s, '.')]:,} |")
    print("\n#### G6. Twenty rows of each state from `a4.at_ref.alleles.tsv`, in the order of the file\n")
    for s in STATES:
        chosen = [row for row in data[("a4", "ref")] if row["state"] == s]
        print(f"\n`{s}` ({len(chosen):,} places)\n")
        if chosen:
            rows_table(chosen, 20)


def panel_section():
    for name in ("a4.panel.json", "a4.panel_report.json"):
        print(f"\n`panel/{name}`\n\n```json\n{(work / 'panel' / name).read_text().rstrip()}\n```")
    report = json.loads((work / "panel/a4.panel_report.json").read_text())["state_at_older_by_group"]
    print("\nThe same as a table:\n")
    print("| Group | Places | " + " | ".join(f"`{s}`" for s in STATES) + " |")
    print("|---|---:|" + "---:|" * len(STATES))
    for group, counts in report.items():
        print(f"| `{group}` | {sum(counts.values()):,} | " + " | ".join(f"{counts[s]:,}" for s in STATES) + " |")


def resources_section():
    print("\n#### Resources of the `minimap2` and `assembly_junctions.py` commands of steps C to E\n")
    print("| Step | Setting | Assembly | Command | Threads | Wall time | Wall time (s) | CPU time (s) | Maximum resident set size (GiB) | Records | Output | Output size | Exit status |")
    print("|---|---|---|---|---:|---:|---:|---:|---:|---:|---|---:|---:|")
    pilot_threads = (work / "logs/pilot.threads.txt").read_text().strip().split("=")[1]
    pilot_counts = {row["setting"]: row for row in table(work / "logs/pilot.counts.tsv")} if (work / "logs/pilot.counts.tsv").exists() else {}
    for name in PILOT:
        for command, output in (("minimap2", f"pilot/{name}.bam"), ("junctions", f"pilot/rows.{name}.junctions.tsv")):
            path = work / f"logs/pilot.{name}.{command}.time"
            t = timing(path) if path.exists() else None
            if not t:
                print(f"| C | `{name}` | `ref`, pilot | `{command}` | {pilot_threads if command == 'minimap2' else 1} | not finished | | | | | | | |")
                continue
            c = pilot_counts.get(name, {})
            records = c.get("bam_records", ".") if command == "minimap2" else c.get("junction_rows", ".")
            print(
                f"| C | `{name}` | `ref`, pilot | `{'minimap2' if command == 'minimap2' else 'assembly_junctions.py'}` | {pilot_threads if command == 'minimap2' else 1} | {hms(t['wall'])} | {t['wall']:.1f} | {t['cpu']:,.0f} | {t['rss']:.2f} | "
                f"{int(records):,} | `{output}` | {size((work / output).stat().st_size)} | {t['exit']} |"
            )
    for name in settings():
        for a in ASSEMBLIES:
            threads = (work / f"logs/{name}.{a}.threads.txt").read_text().split("THREADS=")[1].split()[0]
            counts = (work / f"logs/{name}.{a}.counts.tsv").read_text().split()
            for step, command, output, records in (
                ("D", "minimap2", f"aln/{name}.{a}.bam", counts[2]),
                ("E", "junctions", f"rows/{name}.{a}.junctions.tsv", counts[4]),
            ):
                t = timing(work / f"logs/{name}.{a}.{command}.time")
                print(
                    f"| {step} | `{name}` | `{a}` | `{'minimap2' if command == 'minimap2' else 'assembly_junctions.py'}` | {threads if command == 'minimap2' else 1} | {hms(t['wall'])} | {t['wall']:.1f} | {t['cpu']:,.0f} | {t['rss']:.2f} | "
                    f"{int(records):,} | `{output}` | {size((work / output).stat().st_size)} | {t['exit']} |"
                )
    path = work / "logs/stepG.seconds.txt"
    if path.exists():
        print("\nStep G (`logs/stepG.seconds.txt`, threads " + (work / "logs/stepG.threads.txt").read_text().strip().split("=")[1] + "): " + "; ".join(path.read_text().strip().split("\n")) + ".")


SECTIONS = {
    "pilot": pilot_section,
    "control": lambda: control_section("summary", settings(), "Control at the annotated genes, Release 6"),
    "control_top": lambda: control_section("summary", ["k11_w3"], "Control at the annotated genes, Release 6", tables_only=True),
    "control_top_extra": lambda: control_section("summary", [n for n in settings() if n != "k11_w3"], "Control at the annotated genes, Release 6", tables_only=True),
    "control_k11": lambda: control_section("summary", ["k11_w3"], "Control at the annotated genes, Release 6"),
    "control_extra": lambda: control_section("summary", [n for n in settings() if n != "k11_w3"], "Control at the annotated genes, Release 6"),
    "pilot_control": lambda: control_section("pilot", PILOT, "Pilot control", pilot=True),
    "candidates": candidates_section,
    "places": places_section,
    "alleles": alleles_section,
    "panel": panel_section,
    "resources": resources_section,
}
for section in sys.argv[2:]:
    print(f"\n<!-- section: {section} -->")
    SECTIONS[section]()
