#!/usr/bin/env python3
"""Run 004: tables that the specification does not ask for, written by the HPC agent.

They describe the outputs. They change no output and no setting, and they leave no place out.

    extra_tables.py WORK_DIR GTF.gz SECTION [SECTION ...] > tables.md

Sections: settings (the seed settings side by side), genes (the genes with the most places),
groups (places and states by gene group), artifacts (places at the annotated gene), introns
(`with_introns` and `empty` places), hsc70 (the places of the Hsc70 group and the genes they overlap), short_exons (`occupied` places
with a short exon at a member junction).
"""

from __future__ import annotations

import csv
import gzip
import json
import re
import sys
from collections import Counter
from pathlib import Path

work = Path(sys.argv[1])
gtf = sys.argv[2]
ASSEMBLIES = ("ref", "iso1", "a4", "a4old")
SETTINGS = ("k15_w5", "k13_w5", "k11_w3")
STATES = ("occupied", "empty", "with_introns", "unresolved", "unknown")
OUTCOMES = ("exact", "exact_after_shift", "intron_elsewhere_in_gene", "uninformative", "no_intron_at_gene", "other_gap_at_gene", "no_row_at_gene")
# gene groups, by what the GTF says about the gene (symbol and biotype)
GROUPS = (
    ("`lncRNA:CR46482`", {"Dmel_CR46482"}),
    ("`lncRNA:flam`", {"Dmel_CR46037"}),
    ("28S rRNA pseudogenes `CR40596`, `CR45851`", {"Dmel_CR40596", "Dmel_CR45851"}),
    ("`His3.3A`, `His3.3B`, `His4r`", {"Dmel_CG5825", "Dmel_CG8989", "Dmel_CG3379"}),
    ("`Hsc70-1`, `Hsc70-2`, `Hsc70-3`", {"Dmel_CG8937", "Dmel_CG7756", "Dmel_CG4147"}),
)
OTHER = "all other genes"


def table(path):
    with open(path, newline="") as handle:
        lines = (line for line in handle if not line.startswith("#"))
        yield from csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE)


def group_of(gene_ids):
    genes = set(gene_ids.split(";"))
    for name, members in GROUPS:
        if genes & members:
            return name
    return OTHER


def timing(path):
    text = Path(path).read_text()

    def field(name):
        return re.search(rf"{re.escape(name)}: (.*)", text).group(1).strip()

    parts = [float(p) for p in field("Elapsed (wall clock) time (h:mm:ss or m:ss)").split(":")]
    while len(parts) < 3:
        parts.insert(0, 0.0)
    return parts[0] * 3600 + parts[1] * 60 + parts[2], int(field("Maximum resident set size (kbytes)")) / 2**20, float(field("User time (seconds)")) + float(field("System time (seconds)"))


def hms(value):
    value = int(round(value))
    return f"{value // 3600}:{value % 3600 // 60:02d}:{value % 60:02d}"


def gene_facts():
    facts = {}
    with gzip.open(gtf, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[2] != "gene":
                continue
            get = lambda key: (re.search(rf'{key} "([^"]*)"', fields[8]) or [None, "."])[1]  # noqa: E731
            facts[get("gene_id")] = (get("gene"), get("description"), get("gene_biotype"), f"{fields[0]}:{fields[3]}-{fields[4]}")
    return facts


def settings_section():
    print("\n#### The three seed settings side by side\n")
    print("| | " + " | ".join(f"`{s}`" for s in SETTINGS) + " |")
    print("|---|" + "---:|" * len(SETTINGS))
    control = {s: json.loads((work / f"summary/{s}.ref.summary.json").read_text())["control_at_annotated_genes"] for s in SETTINGS}
    total = sum(control[SETTINGS[0]]["junctions"].values())
    good = {s: sum(control[s]["junctions"][o] for o in OUTCOMES[:2] + ("uninformative",)) for s in SETTINGS}
    print("| Release 6 control: `exact`, `exact_after_shift`, or `uninformative` | " + " | ".join(f"{good[s]:,} ({100 * good[s] / total:.3f}%)" for s in SETTINGS) + " |")
    for o in OUTCOMES:
        print(f"| Release 6 control: `{o}` | " + " | ".join(f"{control[s]['junctions'][o]:,}" for s in SETTINGS) + " |")
    print("| Release 6 control: `also_without_intron_at_gene` | " + " | ".join(f"{control[s]['also_without_intron_at_gene']:,}" for s in SETTINGS) + " |")
    for a in ASSEMBLIES:
        cand = {s: json.loads((work / f"summary/{s}.{a}.summary.json").read_text())["candidates"] for s in SETTINGS}
        for key, label in (("rows", "candidate rows"), ("junctions", "candidate junctions"), ("genes", "genes with a candidate"), ("stretches", "candidate stretches")):
            print(f"| `{a}`: {label} | " + " | ".join(f"{cand[s][key]:,}" for s in SETTINGS) + " |")
        for band in cand[SETTINGS[0]]["stretches_by_alignment_identity"]:
            print(f"| `{a}`: stretches, best alignment identity `{band}` | " + " | ".join(f"{cand[s]['stretches_by_alignment_identity'][band]:,}" for s in SETTINGS) + " |")
        places = {s: sum(1 for _ in table(work / f"places/{s}.{a}.places.tsv")) for s in SETTINGS}
        print(f"| `{a}`: places | " + " | ".join(f"{places[s]:,}" for s in SETTINGS) + " |")
    for a in ASSEMBLIES:
        cells = []
        for s in SETTINGS:
            wall, rss, cpu = timing(work / f"logs/{s}.{a}.minimap2.time")
            threads = (work / f"logs/{s}.{a}.threads.txt").read_text().split("THREADS=")[1].split()[0]
            cells.append(f"{hms(wall)}, {cpu / 3600:.2f} CPU hours, {rss:.1f} GiB, {threads} threads")
        print(f"| `{a}`: minimap2 wall time, CPU time, maximum resident set size, threads | " + " | ".join(cells) + " |")


def genes_section():
    facts = gene_facts()
    print("\n#### The genes with the most places, `k11_w3`\n")
    print("A place that names several genes is counted for each of them. Symbol, description, and biotype are from the GTF.\n")
    counts = {}
    for a in ASSEMBLIES:
        counts[a] = Counter()
        for row in table(work / f"places/k11_w3.{a}.places.tsv"):
            for gene in set(row["gene_ids"].split(";")):
                counts[a][gene] += 1
    genes = []
    for a in ASSEMBLIES:
        # ties in the order of the gene identifier, so that two runs give the same table
        for gene, _ in sorted(counts[a].items(), key=lambda item: (-item[1], item[0]))[:12]:
            if gene not in genes:
                genes.append(gene)
    genes.sort(key=lambda g: (-max(counts[a][g] for a in ASSEMBLIES), g))
    print("| Gene | Symbol | Description | Biotype | Annotated at | " + " | ".join(f"Places in `{a}`" for a in ASSEMBLIES) + " |")
    print("|---|---|---|---|---|" + "---:|" * len(ASSEMBLIES))
    for gene in genes:
        symbol, description, biotype, where = facts.get(gene, (".", ".", ".", "."))
        print(f"| `{gene}` | `{symbol}` | {description} | {biotype} | `{where}` | " + " | ".join(f"{counts[a][gene]:,}" for a in ASSEMBLIES) + " |")
    print("| genes named by a place | | | | | " + " | ".join(f"{len(counts[a]):,}" for a in ASSEMBLIES) + " |")
    print("| of them with one place | | | | | " + " | ".join(f"{sum(1 for v in counts[a].values() if v == 1):,}" for a in ASSEMBLIES) + " |")
    print("| with two to four | | | | | " + " | ".join(f"{sum(1 for v in counts[a].values() if 2 <= v <= 4):,}" for a in ASSEMBLIES) + " |")
    print("| with five or more | | | | | " + " | ".join(f"{sum(1 for v in counts[a].values() if v >= 5):,}" for a in ASSEMBLIES) + " |")


def groups_section():
    names = [name for name, _ in GROUPS] + [OTHER]
    print("\n#### Places by gene group, per setting and assembly\n")
    print("A place belongs to the first group in this order that one of its genes is in.\n")
    print("| Setting | Assembly | Places | " + " | ".join(names) + " |")
    print("|---|---|---:|" + "---:|" * len(names))
    for s in SETTINGS:
        for a in ASSEMBLIES:
            rows = list(table(work / f"places/{s}.{a}.places.tsv"))
            c = Counter(group_of(row["gene_ids"]) for row in rows)
            print(f"| `{s}` | `{a}` | {len(rows):,} | " + " | ".join(f"{c[n]:,}" for n in names) + " |")
    print("\n#### Places that only one of two settings finds, by gene group\n")
    print("| Places only of | and not of | Assembly | Places | " + " | ".join(names) + " |")
    print("|---|---|---|---:|" + "---:|" * len(names))
    for first, second in (("k11_w3", "k13_w5"), ("k11_w3", "k15_w5"), ("k13_w5", "k15_w5")):
        for which, mine, other in (("first", first, second), ("second", second, first)):
            for a in ASSEMBLIES:
                rows = list(table(work / f"places/{first}_vs_{second}.{a}.only_{which}.tsv"))
                c = Counter(group_of(row["gene_ids"]) for row in rows)
                print(f"| `{mine}` | `{other}` | `{a}` | {len(rows):,} | " + " | ".join(f"{c[n]:,}" for n in names) + " |")
    print("\n#### States by gene group, per comparison (`k11_w3`)\n")
    print("| Places of | Looked up in | Gene group | Places | " + " | ".join(f"`{s}`" for s in STATES) + " |")
    print("|---|---|---|---:|" + "---:|" * len(STATES))
    for a in ASSEMBLIES:
        for b in ASSEMBLIES:
            if a == b:
                continue
            rows = list(table(work / f"alleles/{a}.at_{b}.alleles.tsv"))
            for n in names:
                c = Counter(row["state"] for row in rows if group_of(row["gene_ids"]) == n)
                if sum(c.values()):
                    print(f"| `{a}` | `{b}` | {n} | {sum(c.values()):,} | " + " | ".join(f"{c[s]:,}" for s in STATES) + " |")
    print("\n#### Reasons for `unknown`, places of all other genes only (`k11_w3`)\n")
    pairs = [(a, b) for a in ASSEMBLIES for b in ASSEMBLIES if a != b]
    per = {}
    reasons = Counter()
    for a, b in pairs:
        per[(a, b)] = Counter(
            re.sub(r"^(left|right)_", "", row["reason"])
            for row in table(work / f"alleles/{a}.at_{b}.alleles.tsv")
            if row["state"] == "unknown" and group_of(row["gene_ids"]) == OTHER
        )
        reasons.update(per[(a, b)])
    print("| Reason (`left` and `right` together) | " + " | ".join(f"{a}→{b}" for a, b in pairs) + " |")
    print("|---|" + "---:|" * len(pairs))
    for reason, _ in reasons.most_common():
        print(f"| `{reason}` | " + " | ".join(f"{per[pair][reason]:,}" for pair in pairs) + " |")
    print("| all | " + " | ".join(f"{sum(per[pair].values()):,}" for pair in pairs) + " |")


def artifacts_section():
    print("\n#### Places of `ref` that lie at the annotated gene (`at_annotated_locus` is `yes`), `k11_w3`\n")
    places = {row["place_id"]: row for row in table(work / "places/k11_w3.ref.places.tsv")}
    at_gene = {p for p, row in places.items() if row["at_annotated_locus"] == "yes"}
    print(f"{len(at_gene):,} of {len(places):,} places of `ref` lie at the annotated gene of one of their junctions. On the annotated assembly such a junction has its intron, so each of these places is one of the errors that the control counts.\n")
    print("| Looked up in | " + " | ".join(f"`{s}`" for s in STATES) + " |")
    print("|---|" + "---:|" * len(STATES))
    for b in ASSEMBLIES[1:]:
        c = Counter(row["state"] for row in table(work / f"alleles/ref.at_{b}.alleles.tsv") if row["place_id"] in at_gene)
        print(f"| `{b}` | " + " | ".join(f"{c[s]:,}" for s in STATES) + " |")
    for s in SETTINGS:
        rows = list(table(work / f"places/{s}.ref.places.tsv"))
        print(f"\n`{s}`: {sum(row['at_annotated_locus'] == 'yes' for row in rows):,} of {len(rows):,} places of `ref` lie at the annotated gene.")

    # Added after the review of pull request 22: what the member junctions of these places are.
    # control.tsv lists every junction whose outcome is not `exact`, so a junction that is missing from it is `exact`
    listed = {(row["transcript_id"], row["junction_index"]): row["outcome"] for row in table(work / "summary/k11_w3.ref.control.tsv")}
    annotated = {(row["transcript_id"], row["junction_index"]) for row in table(work / "ann/fly/fly.junctions.tsv")}
    outcome = {key: listed.get(key, "exact") for key in annotated}
    short = short_exon_junctions()
    members = {p: member_junctions(places[p]["members"]) for p in at_gene}

    def kind(p):
        found = {outcome[m] for m in members[p]}
        if "no_intron_at_gene" in found:
            return "a member junction with the control outcome `no_intron_at_gene`"
        if found <= {"exact"}:
            return "only member junctions with the control outcome `exact`"
        return "other control outcomes: " + ", ".join(f"`{o}`" for o in sorted(found))

    states = {b: {row["place_id"]: row["state"] for row in table(work / f"alleles/ref.at_{b}.alleles.tsv")} for b in ASSEMBLIES[1:]}
    print("\nThe same 77 places by the control outcomes of their member junctions, and by whether a member junction lies next to an exon under 20 bases:\n")
    print("| Places at the annotated gene | Places | `occupied` in `iso1` | `occupied` in `a4` | `occupied` in `a4old` |")
    print("|---|---:|---:|---:|---:|")
    by_kind = Counter(kind(p) for p in at_gene)
    for name, n in by_kind.most_common():
        cells = [sum(kind(p) == name and states[b][p] == "occupied" for p in at_gene) for b in ASSEMBLIES[1:]]
        print(f"| {name} | {n} | " + " | ".join(str(c) for c in cells) + " |")
    for name, test in (("a member junction next to an exon under 20 bases", True), ("no member junction next to an exon under 20 bases", False)):
        chosen = [p for p in at_gene if any(m in short for m in members[p]) == test]
        cells = [sum(states[b][p] == "occupied" for p in chosen) for b in ASSEMBLIES[1:]]
        print(f"| {name} | {len(chosen)} | " + " | ".join(str(c) for c in cells) + " |")
    cells = [sum(states[b][p] == "occupied" for p in at_gene) for b in ASSEMBLIES[1:]]
    print(f"| all | {len(at_gene)} | " + " | ".join(str(c) for c in cells) + " |")
    rest = sorted(p for p in at_gene if "no_intron_at_gene" not in {outcome[m] for m in members[p]})
    print("\nThe places without a `no_intron_at_gene` member:\n")
    print("| Place | Gene | Members and their control outcomes | State in `iso1` |")
    print("|---|---|---|---|")
    for p in rest:
        print(f"| `{p}` | `{places[p]['gene_ids']}` | " + "; ".join(f"`{t}:{j}` `{outcome[(t, j)]}`" for t, j in members[p]) + f" | `{states['iso1'][p]}` |")


def member_junctions(text):
    """`members` of a place, `transcript:1,2;transcript:4`, as (transcript, junction index) pairs."""
    pairs = []
    for member in text.split(";"):
        transcript, indices = member.rsplit(":", 1)
        pairs.extend((transcript, index) for index in indices.split(","))
    return pairs


def short_exon_section():
    """Added after the review of pull request 22: `occupied` places with a short exon at a member junction."""
    short = short_exon_junctions()
    print("\n#### `occupied` places with a member junction next to an exon under 20 bases, `k11_w3`\n")
    print("| Places of | Looked up in | `occupied` | of them with such a member junction |")
    print("|---|---|---:|---:|")
    for a in ASSEMBLIES:
        for b in ASSEMBLIES:
            if a == b:
                continue
            rows = [row for row in table(work / f"alleles/{a}.at_{b}.alleles.tsv") if row["state"] == "occupied"]
            n = sum(any(m in short for m in member_junctions(row["members"])) for row in rows)
            print(f"| `{a}` | `{b}` | {len(rows):,} | {n:,} |")
    rows = [row for row in table(work / "alleles/a4.at_ref.alleles.tsv") if row["state"] == "with_introns"]
    n = sum(any(m in short for m in member_junctions(row["members"])) for row in rows)
    print(f"\nOf the {len(rows)} places of `a4` that are `with_introns` in `ref`, {n} have such a member junction.")


def short_exon_junctions(limit=20):
    """The junctions (transcript, index) that have an exon under `limit` bases next to them."""
    length = {row["transcript_id"]: int(row["length"]) for row in table(work / "ann/fly/fly.transcripts.tsv")}
    positions = {}
    for row in table(work / "ann/fly/fly.junctions.tsv"):
        positions.setdefault(row["transcript_id"], []).append((int(row["junction_index"]), int(row["junction_position"])))
    short = set()
    for t, found in positions.items():
        found.sort()
        ends = [0] + [p for _, p in found] + [length[t]]
        for i, (index, _) in enumerate(found):
            if min(ends[i + 1] - ends[i], ends[i + 2] - ends[i + 1]) < limit:
                short.add((t, str(index)))
    return short


def annotated_genes():
    """Per sequence: (start, end, gene_id, symbol, biotype, exons of the transcript with the most, with the fewest)."""
    genes, exons = {}, {}
    with gzip.open(gtf, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            get = lambda key: (re.search(rf'{key} "([^"]*)"', fields[8]) or [None, "."])[1]  # noqa: E731, B023
            if fields[2] == "gene":
                genes[get("gene_id")] = (fields[0], int(fields[3]), int(fields[4]), get("gene"), get("gene_biotype"))
            elif fields[2] == "exon":
                exons.setdefault(get("gene_id"), Counter())[get("transcript_id")] += 1
    by_contig = {}
    for gene, (contig, start, end, symbol, biotype) in genes.items():
        counts = exons.get(gene, Counter())
        by_contig.setdefault(contig, []).append((start, end, gene, symbol, biotype, max(counts.values(), default=0), min(counts.values(), default=0)))
    return by_contig


def hsc70_section():
    name, group = GROUPS[4]
    print(f"\n#### The places of `ref` of the group {name}, and the annotated genes they overlap, `k11_w3`\n")
    print("Genes overlapped: every gene of the GTF whose span shares a base with the place, on either strand, with the number of exons of its transcripts.\n")
    by_contig = annotated_genes()
    facts = gene_facts()

    def genes_named(text):
        return ", ".join(f"`{facts.get(g, (g,))[0]}`" for g in text.split(";"))

    states = {b: {row["place_id"]: row["state"] for row in table(work / f"alleles/ref.at_{b}.alleles.tsv")} for b in ASSEMBLIES[1:]}
    print("| Place | Length | Genes of the member junctions | `at_annotated_locus` | Genes overlapped | State in `iso1` | State in `a4` | State in `a4old` |")
    print("|---|---:|---|---|---|---|---|---|")
    tally = Counter()
    for row in table(work / "places/k11_w3.ref.places.tsv"):
        if not set(row["gene_ids"].split(";")) & group:
            continue
        start, end = int(row["start"]), int(row["end"])
        hits = [g for g in by_contig.get(row["contig"], []) if g[0] <= end and g[1] >= start]
        cells = []
        for _, _, gene, symbol, biotype, most, fewest in sorted(hits):
            exons = f"{most} exon" + ("s" if most != 1 else "") if most == fewest else f"{fewest} to {most} exons"
            cells.append(f"`{symbol}` (`{gene}`, {biotype}, {exons})")
        if not hits:
            tally["no annotated gene"] += 1
        elif all(g[5] == 1 for g in hits):
            tally["only genes whose transcripts all have one exon"] += 1
        else:
            tally["a gene with a transcript of two or more exons"] += 1
        print(
            f"| `{row['place_id']}` | {int(row['length']):,} | {genes_named(row['gene_ids'])} | {row['at_annotated_locus']} | " + ("; ".join(cells) or "none")
            + " | " + " | ".join(f"`{states[b][row['place_id']]}`" for b in ASSEMBLIES[1:]) + " |"
        )
    print("\nPlaces by what they overlap: " + ", ".join(f"{k} {v}" for k, v in tally.most_common()) + ".")


def introns_section():
    facts = gene_facts()
    print("\n#### Places of `a4` that `ref` holds with introns (`a4.at_ref`, state `with_introns`), `k11_w3`\n")
    at = {b: {row["place_id"]: row for row in table(work / f"alleles/a4.at_{b}.alleles.tsv")} for b in ("ref", "iso1", "a4old")}
    rows = [row for row in at["ref"].values() if row["state"] == "with_introns"]
    print("| Place | Gene | Symbol | Members | Length of the place | Annotated introns of its junctions (bases) | Junctions with introns in the alignment | `at_annotated_gene` | State in `iso1` | State in `a4old` |")
    print("|---|---|---|---|---:|---:|---:|---|---|---|")
    for row in rows:
        p = row["place_id"]
        members = row["members"] if len(row["members"]) <= 40 else row["members"][:37] + "..."
        print(
            f"| `{p}` | `{row['gene_ids']}` | `{facts.get(row['gene_ids'], ('.',))[0]}` | `{members}` | {int(row['length']):,} | {int(row['introns']):,} | "
            f"{row['junctions_with_introns_in_alignment']} | {row['at_annotated_gene']} | `{at['iso1'][p]['state']}` | `{at['a4old'][p]['state']}` |"
        )
    lengths = sorted(int(row["introns"]) for row in rows)
    print(f"\nAnnotated intron lengths, sorted: {', '.join(f'{v:,}' for v in lengths)}.")
    print(f"\nOf the {len(lengths)}: {sum(5000 <= v < 5500 for v in lengths)} are 5,000 to 5,499 bases, {sum(7300 <= v < 7900 for v in lengths)} are 7,300 to 7,899, and {sum(9000 <= v < 9200 for v in lengths)} are 9,000 to 9,199.")
    print("\n#### All `empty` places, every comparison, `k11_w3`\n")
    print("| Places of | Looked up in | `empty` places | Genes | Length of the place, minimum to maximum | `one_stretch_left_out`, minimum |")
    print("|---|---|---:|---|---:|---:|")
    for a in ASSEMBLIES:
        for b in ASSEMBLIES:
            if a == b:
                continue
            rows = [row for row in table(work / f"alleles/{a}.at_{b}.alleles.tsv") if row["state"] == "empty"]
            if not rows:
                print(f"| `{a}` | `{b}` | 0 | | | |")
                continue
            genes = Counter(facts.get(row["gene_ids"], (row["gene_ids"],))[0] for row in rows)
            lengths = [int(row["length"]) for row in rows]
            print(
                f"| `{a}` | `{b}` | {len(rows)} | " + ", ".join(f"`{g}` {n}" for g, n in genes.most_common()) + f" | {min(lengths)} to {max(lengths)} | "
                f"{min(float(row['one_stretch_left_out']) for row in rows):.2f} |"
            )


SECTIONS = {"settings": settings_section, "genes": genes_section, "groups": groups_section, "artifacts": artifacts_section, "introns": introns_section, "hsc70": hsc70_section, "short_exons": short_exon_section}
for section in sys.argv[3:]:
    print(f"\n<!-- section: {section} -->")
    SECTIONS[section]()
