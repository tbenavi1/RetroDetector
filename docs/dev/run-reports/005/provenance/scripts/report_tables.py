#!/usr/bin/env python3
"""Run 005: the tables of the report, made from the files of the run.

    report_tables.py WORK_DIR CHECKOUT GTF.gz OUT_DIR

Writes one Markdown file per part of the report into OUT_DIR. ``build_report.py`` puts them
into the template. Every number comes from a file under WORK_DIR, or, where a heading says
"run 004", from the archived tables of that run in the checkout
(``docs/dev/run-reports/004``). Nothing is changed in any of them, no place is left out, and
no threshold is applied that the scripts of the run did not apply.

A sentence that this script writes ends with its label: **[ran]** for a count of a file of
the run, **[read]** for something taken from a script, the specification, or the report of
run 004. Tables are counts of files and carry no label of their own.
"""

from __future__ import annotations

import csv
import gzip
import json
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

work, checkout, gtf, out = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], Path(sys.argv[4])
rep4 = checkout / "docs/dev/run-reports/004"
out.mkdir(parents=True, exist_ok=True)

ASSEMBLIES = ("ref", "iso1", "a4", "a4old")
SETTINGS = ("k11_w3", "k13_w5")
STATES = ("occupied", "empty", "with_introns", "unresolved", "unknown")
SHORT = {"occupied": "occ", "empty": "emp", "with_introns": "intr", "unresolved": "unres", "unknown": "unk"}
PAIRS = [(a, b) for a in ASSEMBLIES for b in ASSEMBLIES if a != b]
RECHECK_PAIRS = (("a4", "ref"), ("a4", "iso1"), ("ref", "a4"), ("iso1", "a4"))
# the five groups of genes of the report of run 004 (its section 11.2), by gene identifier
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
        return list(csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE))


def load(path):
    return json.loads(Path(path).read_text())


def cell(value):
    return str(value).replace("|", "\\|")


def md(header, rows, right=()):
    lines = ["| " + " | ".join(header) + " |"]
    lines.append("|" + "|".join("---:" if i in right else "---" for i in range(len(header))) + "|")
    for row in rows:
        lines.append("| " + " | ".join(cell(v) for v in row) + " |")
    return "\n".join(lines) + "\n"


def tsv_md(path, keep=None, limit=None, columns=None):
    """A table file as a Markdown table, whole unless ``keep`` or ``limit`` is given."""
    rows = table(path)
    header = columns or list(rows[0].keys() if rows else next(csv.reader(open(path), delimiter="\t")))
    if keep:
        rows = [r for r in rows if keep(r)]
    if limit is not None:
        rows = rows[:limit]
    return md([f"`{h}`" for h in header], [[r[h] for h in header] for r in rows])


def code(text, lang=""):
    return f"```{lang}\n{text.rstrip()}\n```\n"


def n(value):
    return f"{value:,}"


def group_of(gene_ids):
    genes = set(re.split("[;,]", gene_ids))
    for name, members in GROUPS:
        if genes & members:
            return name
    return OTHER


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
            facts[get("gene_id")] = (get("gene"), get("gene_biotype"))
    return facts


FACTS = gene_facts()


def symbols(gene_ids):
    return ", ".join(FACTS.get(g, (".", "."))[0] for g in re.split("[;,]", gene_ids))


def write(name, parts):
    (out / f"{name}.md").write_text("\n".join(parts).rstrip() + "\n")


# ---------------------------------------------------------------------------------- step D
def step_d():
    top = []
    for s in SETTINGS:
        for which, what in (("by_cutoff", "by cutoff"), ("by_length", "by the length of the shorter exon")):
            top.append(f"#### `control/{s}.ref.{which}.tsv`: the control on Release 6, {what}, `{s}`\n")
            top.append(tsv_md(work / f"control/{s}.ref.{which}.tsv"))
    write("D_top", top)

    more = ["#### Outcomes, and junctions with any row without the intron at their own gene\n"]
    rows = []
    control = {s: load(work / f"control/{s}.ref.json") for s in SETTINGS}
    summary = {s: load(work / f"summary/{s}.ref.summary.json")["control_at_annotated_genes"] for s in SETTINGS}
    for outcome in control[SETTINGS[0]]["outcomes"]:
        rows.append([f"`{outcome}`"] + [x for s in SETTINGS for x in (n(control[s]["outcomes"][outcome]), n(control[s]["any_no_intron_at_gene_by_outcome"][outcome]))])
    rows.append(["all junctions"] + [x for s in SETTINGS for x in (n(control[s]["junctions"]), n(control[s]["any_no_intron_at_gene"]))])
    more.append(md(["Outcome"] + [x for s in SETTINGS for x in (f"`{s}`: junctions (`outcomes`)", f"`{s}`: `any_no_intron_at_gene_by_outcome`")], rows, right=range(1, 5)))
    for s in SETTINGS:
        a, b = control[s]["any_no_intron_at_gene_by_outcome"]["exact"], summary[s]["also_without_intron_at_gene"]
        more.append(f"- `{s}`: `any_no_intron_at_gene_by_outcome` for `exact` in `control/{s}.ref.json` is {a}, and `also_without_intron_at_gene` in `summary/{s}.ref.summary.json` is {b}: {'the same number' if a == b else 'THE TWO DIFFER'}. `set_aside_in_the_rows` of the same file: {json.dumps(control[s]['set_aside_in_the_rows'])}. **[ran]**")
    more.append("")

    # examples, in the order of summary/k11_w3.ref.control.tsv
    s = "k11_w3"
    lengths = {(r["transcript_id"], r["junction_index"]): r for r in table(work / f"rows/{s}.ref.per_junction.tsv")}
    last = Counter()
    for key in lengths:
        last[key[0]] = max(last[key[0]], int(key[1]))
    ranges = (("15-19", 15, 19), ("20-24", 20, 24), ("25-29", 25, 29), ("30-39", 30, 39))
    found = {name: [] for name, _, _ in ranges}
    check = Counter()
    for row in table(work / f"summary/{s}.ref.control.tsv"):
        if row["outcome"] in ("exact", "exact_after_shift"):
            continue
        per = lengths[(row["transcript_id"], row["junction_index"])]
        left, right = int(per["left_exon_length"]), int(per["right_exon_length"])
        shorter = min(left, right)
        index = int(row["junction_index"])
        terminal = (left <= right and index == 1) or (right < left and index == last[row["transcript_id"]])
        kind = "terminal" if terminal else "internal"
        for name, low, high in ranges:
            if low <= shorter <= high:
                check[(kind, name)] += 1
                found[name].append((row, left, right, kind))
    by_length = {(r["kind"], r["shorter_exon"]): r for r in table(work / f"control/{s}.ref.by_length.tsv")}
    agree = True
    for name, _, _ in ranges:
        for kind in ("internal", "terminal"):
            r = by_length[(kind, name)]
            agree &= check[(kind, name)] == int(r["junctions"]) - int(r["right"])
    more.append(f"#### Junctions that are not right, by range of the shorter exon, `{s}`\n")
    more.append(f"Up to 10 per range, in the order of `summary/{s}.ref.control.tsv`. The shorter exon and its kind are worked out here from the two lengths in `rows/{s}.ref.per_junction.tsv` by the rule of the docstring of `control_by_exon_length.py`, and the number of junctions that this gives for each kind and range is {'the same as' if agree else 'NOT THE SAME AS'} `junctions` minus `right` in `control/{s}.ref.by_length.tsv`. **[ran]**\n")
    for name, _, _ in ranges:
        total = len(found[name])
        more.append(f"##### Shorter exon of {name} bases: {total} junctions that are not right, {min(total, 10)} shown\n")
        if not total:
            more.append("None. **[ran]**\n")
            continue
        rows = []
        for row, left, right, kind in found[name][:10]:
            gene = row["gene_id"]
            rows.append([f"`{gene}` (`{FACTS.get(gene, ('.',))[0]}`)", f"`{row['transcript_id']}`", row["junction_index"], left, right, kind, row["intron_length"], f"`{row['outcome']}`", f"`{row['rows_at_gene']}`"])
        more.append(md(["Gene", "Transcript", "Junction", "Left exon", "Right exon", "Kind of the shorter exon", "Intron length", "Outcome", "Rows found at the gene"], rows, right=(2, 3, 4, 6)))
        outcomes = Counter(r[0]["outcome"] for r in found[name])
        biotypes = Counter(FACTS.get(r[0]["gene_id"], (".", "."))[1] for r in found[name])
        more.append(f"All {total} by outcome: " + ", ".join(f"`{k}` {v}" for k, v in sorted(outcomes.items(), key=lambda i: -i[1])) + ". By the biotype of the gene in the GTF: " + ", ".join(f"{k} {v}" for k, v in sorted(biotypes.items(), key=lambda i: -i[1])) + ". **[ran]**\n")
    write("D_more", more)


# ---------------------------------------------------------------------------------- step C
def step_c():
    parts = ["#### Rows per setting and assembly (`rows/SETTING.NAME.summary.json`)\n"]
    rows = []
    for s in SETTINGS:
        for a in ASSEMBLIES:
            d = load(work / f"rows/{s}.{a}.summary.json")
            old = load(rep4 / f"rows/{s}.{a}.summary.json")
            same = all(d[k] == old[k] for k in ("records", "alignments", "rows", "rows_by_state"))
            st, ns = d["rows_by_state"], d["rows_by_state_not_set_aside"]
            rows.append([f"`{s}`", f"`{a}`", n(d["records"]), n(d["alignments"]), n(d["rows"]), n(st["intron_like"]), n(st["no_intron"]), n(st["other_gap"]),
                         n(d["junctions_set_aside"]), d["junctions_set_aside_unknown"], n(d["rows_set_aside"]), n(ns["intron_like"]), n(ns["no_intron"]), n(ns["other_gap"]),
                         n(d["junctions_with_a_place_without_the_intron"]), n(d["junctions_with_a_place_without_the_intron_not_set_aside"]), "yes" if same else "NO"])
    parts.append(md(["Setting", "Assembly", "Records", "Alignments", "Rows", "`intron_like`", "`no_intron`", "`other_gap`", "Junctions set aside", "Set aside `unknown`", "Rows set aside",
                     "Not set aside: `intron_like`", "Not set aside: `no_intron`", "Not set aside: `other_gap`", "Junctions with a `no_intron` row", "Of them not set aside", "Records, alignments, rows, and rows by state as in run 004"], rows, right=range(2, 16)))
    parts.append("#### Rows that are set aside, by state\n")
    rows = []
    for s in SETTINGS:
        for a in ASSEMBLIES:
            d = load(work / f"rows/{s}.{a}.summary.json")
            st, ns = d["rows_by_state"], d["rows_by_state_not_set_aside"]
            rows.append([f"`{s}`", f"`{a}`", n(d["rows_set_aside"])] + [n(st[k] - ns[k]) for k in ("intron_like", "no_intron", "other_gap")])
    parts.append(md(["Setting", "Assembly", "Rows set aside", "`intron_like`", "`no_intron`", "`other_gap`"], rows, right=range(2, 6)))
    parts.append("The last three columns are `rows_by_state` minus `rows_by_state_not_set_aside`. **[ran]**\n")

    parts.append("#### The control at the annotated genes, Release 6 (`summary/SETTING.ref.summary.json`), every junction, set aside or not\n")
    c = {s: load(work / f"summary/{s}.ref.summary.json")["control_at_annotated_genes"] for s in SETTINGS}
    o = {s: load(rep4 / f"summary/{s}.ref.summary.json")["control_at_annotated_genes"] for s in SETTINGS}
    rows = []
    for outcome in c[SETTINGS[0]]["junctions"]:
        rows.append([f"`{outcome}`"] + [x for s in SETTINGS for x in (n(c[s]["junctions"][outcome]), n(c[s]["distinct_introns"][outcome]))])
    rows.append(["`also_without_intron_at_gene`"] + [x for s in SETTINGS for x in (n(c[s]["also_without_intron_at_gene"]), "")])
    for state, value in c[SETTINGS[0]]["rows_at_gene_by_state"].items():
        rows.append([f"rows at the gene, `{state}`"] + [x for s in SETTINGS for x in (n(c[s]["rows_at_gene_by_state"][state]), "")])
    parts.append(md(["Outcome"] + [x for s in SETTINGS for x in (f"`{s}`: junctions", f"`{s}`: distinct introns")], rows, right=range(1, 5)))
    for s in SETTINGS:
        parts.append(f"- `{s}`: `control_at_annotated_genes` is {'the same as' if c[s] == o[s] else 'NOT THE SAME AS'} in the archived `summary/{s}.ref.summary.json` of run 004, and `summary/{s}.ref.control.tsv` is {'the same file as' if (work / f'summary/{s}.ref.control.tsv').read_bytes() == (rep4 / f'summary/{s}.ref.control.tsv').read_bytes() else 'NOT THE SAME FILE AS'} the archived one. **[ran]**")
    parts.append("")
    parts.append("#### Candidates (`summary/SETTING.NAME.summary.json`), counted with every row as in run 004\n")
    rows = []
    for s in SETTINGS:
        for a in ASSEMBLIES:
            d = load(work / f"summary/{s}.{a}.summary.json")
            old = load(rep4 / f"summary/{s}.{a}.summary.json")
            k = d["candidates"]
            rows.append([f"`{s}`", f"`{a}`", n(k["rows"]), n(k["junctions"]), n(k["transcripts"]), n(k["genes"]), n(k["stretches"]), "yes" if d["candidates"] == old["candidates"] else "NO"])
    parts.append(md(["Setting", "Assembly", "Candidate rows", "Junctions", "Transcripts", "Genes", "Stretches", "`candidates` as in the archived summary of run 004"], rows, right=range(2, 7)))
    write("C", parts)


# ---------------------------------------------------------------------------------- step E
def reason_counts(d, reason):
    return sum(v for k, v in d["reasons"].items() if k.split(":", 1)[1] == reason)


def step_e():
    parts = ["#### E1. Places, places set aside, and flanks written\n"]
    rows = []
    for s in SETTINGS:
        for a in ASSEMBLIES:
            text = (work / f"logs/{s}.{a}.places.txt").read_text().strip()
            m = re.fullmatch(r"(\d+) places, (\d+) of them set aside, (\d+) flanks written", text)
            old = len(table(rep4 / f"places/{s}.{a}.places.tsv"))
            rows.append([f"`{s}`", f"`{a}`", n(int(m[1])), n(int(m[2])), n(int(m[1]) - int(m[2])), n(int(m[3])), n(old)])
    parts.append(md(["Setting", "Assembly", "Places", "Set aside", "Not set aside", "Flanks written", "Places in run 004 (archived `places/SETTING.NAME.places.tsv`)"], rows, right=range(2, 7)))

    parts.append("#### E1. The places of this run against the archived places of run 004, place by place\n")
    rows = []
    for s in SETTINGS:
        for a in ASSEMBLIES:
            new = {r["place_id"]: r for r in table(work / f"places/{s}.{a}.places.tsv")}
            old = {r["place_id"]: r for r in table(rep4 / f"places/{s}.{a}.places.tsv")}
            shared = [c for c in next(iter(old.values())) if c in next(iter(new.values()))]
            both = set(new) & set(old)
            equal = sum(all(new[p][c] == old[p][c] for c in shared) for p in both)
            mixed = sum(r["members_set_aside"] != "." and r["set_aside"] == "." for r in new.values())
            rows.append([f"`{s}`", f"`{a}`", n(len(new)), n(len(old)), n(len(both)), n(len(set(new) - set(old))), n(len(set(old) - set(new))), n(equal), len(shared),
                         n(sum(r["set_aside"] != "." for r in new.values())), n(sum(r["members_set_aside"] != "." for r in new.values())), n(mixed)])
    parts.append(md(["Setting", "Assembly", "Places now", "Places in run 004", "Same `place_id` in both", "Only now", "Only in run 004", "Of the shared, every column that both tables have is the same", "Columns that both tables have",
                     "Places set aside", "Places that name a member that is set aside (`members_set_aside`)", "Of them not set aside"], rows, right=range(2, 12)))
    rows = []
    for a, b in PAIRS:
        new = {r["place_id"]: r for r in table(work / f"alleles/k11_w3/{a}.at_{b}.alleles.tsv")}
        old = {r["place_id"]: r for r in table(rep4 / f"alleles/{a}.at_{b}.alleles.tsv")}
        if set(new) != set(old):
            raise SystemExit(f"E1: the places of {a} at {b} are not those of run 004")
        rows.append([f"`{a}`", f"`{b}`", n(len(new)), sum(new[p]["state"] != old[p]["state"] for p in new), sum(new[p]["reason"] != old[p]["reason"] for p in new)])
    parts.append("The states and reasons of `k11_w3`, place by place, against the archived `alleles/A.at_B.alleles.tsv` of run 004:\n")
    parts.append(md(["Places of", "In", "Places", "`state` differs", "`reason` differs"], rows, right=(2, 3, 4)))

    for s in SETTINGS:
        parts.append(f"#### E2. States, one row per comparison, `{s}` (`alleles/{s}/A.at_B.summary.json`)\n")
        rows = []
        for a, b in PAIRS:
            d = load(work / f"alleles/{s}/{a}.at_{b}.summary.json")
            rows.append([f"`{a}`", f"`{b}`", n(d["places"]), n(d["places_set_aside"])] + [n(d["states"][k]) for k in STATES] + [n(d["states_not_set_aside"][k]) for k in STATES])
        parts.append(md(["Places of", "In", "Places", "Set aside"] + [f"all: `{k}`" for k in STATES] + [f"not set aside: `{k}`" for k in STATES], rows, right=range(2, 14)))
    parts.append("#### E2, for comparison: the states of run 004, `k11_w3` (archived `alleles/A.at_B.summary.json`, table G1 of that report)\n")
    rows = []
    for a, b in PAIRS:
        d = load(rep4 / f"alleles/{a}.at_{b}.summary.json")
        new = load(work / f"alleles/k11_w3/{a}.at_{b}.summary.json")
        rows.append([f"`{a}`", f"`{b}`", n(d["places"])] + [n(d["states"][k]) for k in STATES] + ["yes" if d["states"] == new["states"] else "no"])
    parts.append(md(["Places of", "In", "Places"] + [f"`{k}`" for k in STATES] + ["Same five numbers as `states` of this run"], rows, right=range(2, 8)))

    for s in SETTINGS:
        parts.append(f"#### E3. Reasons for `unresolved` and `unknown`, per comparison, `{s}`\n")
        data = {(a, b): load(work / f"alleles/{s}/{a}.at_{b}.summary.json")["reasons"] for a, b in PAIRS}
        reasons = sorted({k for d in data.values() for k in d})
        rows = [[f"`{r}`"] + [n(data[p].get(r, 0)) for p in PAIRS] for r in reasons]
        parts.append(md(["Reason"] + [f"`{a}` in `{b}`" for a, b in PAIRS], rows, right=range(1, 13)))
        parts.append("The reasons count every place, set aside or not, as the `reasons` of the summary files do. **[ran]**\n")

    for s in SETTINGS:
        in_ref = {r["place_id"]: r for r in table(work / f"alleles/{s}/a4.at_ref.alleles.tsv")}
        in_iso = {r["place_id"]: r for r in table(work / f"alleles/{s}/a4.at_iso1.alleles.tsv")}
        cross = Counter((in_ref[p]["state"], in_iso[p]["state"]) for p in in_ref if in_ref[p]["set_aside"] == ".")
        parts.append(f"#### E4. Places of `a4` that are not set aside: state in `ref` (rows) against state in `iso1` (columns), `{s}`\n")
        rows = [[f"`{x}`"] + [n(cross[(x, y)]) for y in STATES] + [n(sum(cross[(x, y)] for y in STATES))] for x in STATES]
        rows.append(["total"] + [n(sum(cross[(x, y)] for x in STATES)) for y in STATES] + [n(sum(cross.values()))])
        parts.append(md(["In `ref` / in `iso1`"] + [f"`{y}`" for y in STATES] + ["total"], rows, right=range(1, 7)))
        empty = [r for r in in_ref.values() if r["state"] == "empty"]
        groups = Counter(group_of(r["gene_ids"]) for r in empty if r["set_aside"] == ".")
        parts.append(f"Places of `a4` that are `empty` in `ref`, `{s}`: {len(empty)}, of them not set aside {sum(groups.values())}. By gene group of run 004 (the first group that a gene of the place is in), not set aside: " + (", ".join(f"{k} {v}" for k, v in groups.items()) or "none") + f". Outside the five groups: {groups[OTHER]}. **[ran]**\n")
        rows = [[f"`{r['place_id']}`", r["length"], f"`{r['gene_ids']}`", symbols(r["gene_ids"]), r["set_aside"], f"`{r['members']}`", f"`{r['reason']}`", f"`{in_iso[r['place_id']]['state']}`"] for r in empty]
        parts.append(md(["Place of `a4`", "Length", "`gene_ids`", "Symbols", "`set_aside`", "`members`", "`reason` in `ref`", "State in `iso1`"], rows, right=(1,)))

    parts.append("#### E5. The two new reasons, and `introns_in_other_and_size_fits_another_transcript`, per comparison\n")
    names = ("only_junctions_that_are_set_aside_in_other", "only_set_aside_junction_rows_at_an_empty_site", "introns_in_other_and_size_fits_another_transcript")
    rows = []
    for s in SETTINGS:
        for a, b in PAIRS:
            d = load(work / f"alleles/{s}/{a}.at_{b}.summary.json")
            rows.append([f"`{s}`", f"`{a}`", f"`{b}`"] + [n(reason_counts(d, r)) for r in names])
    parts.append(md(["Setting", "Places of", "In"] + [f"`{r}`" for r in names], rows, right=(3, 4, 5)))
    # which state each of the three reasons belongs to, from the tables
    seen = Counter()
    for s in SETTINGS:
        for a, b in PAIRS:
            for key, value in load(work / f"alleles/{s}/{a}.at_{b}.summary.json")["reasons"].items():
                if key.split(":", 1)[1] in names:
                    seen[key] += value
    parts.append("Summed over the 24 comparisons, with the state that each reason goes with: " + (", ".join(f"`{k}` {v}" for k, v in sorted(seen.items())) or "none of the three occurs") + ". **[ran]**\n")

    parts.append("#### E6. Places of the two seed settings against each other (`compare_places.py`)\n")
    rows = []
    for a in ASSEMBLIES:
        for label, name, source in (("every place", f"places/k11_w3_vs_k13_w5.{a}.json", work), ("not set aside", f"places/k11_w3_vs_k13_w5.{a}.not_set_aside.json", work), ("run 004, every place", f"places/k11_w3_vs_k13_w5.{a}.json", rep4)):
            d = load(source / name)
            rows.append([f"`{a}`", label, n(d["places_first"]), n(d["shared_first"]), n(d["only_first"]), n(d["junctions_in_places_only_first"]), n(d["places_second"]), n(d["shared_second"]), n(d["only_second"]), n(d["junctions_in_places_only_second"])])
    parts.append(md(["Assembly", "Comparison", "Places `k11_w3`", "Shared", "Only `k11_w3`", "Junctions in them", "Places `k13_w5`", "Shared", "Only `k13_w5`", "Junctions in them"], rows, right=range(2, 10)))
    for a in ASSEMBLIES:
        every = load(work / f"places/k11_w3_vs_k13_w5.{a}.json")
        kept = load(work / f"places/k11_w3_vs_k13_w5.{a}.not_set_aside.json")
        left = kept["places_set_aside_left_out"]
        diffs = [f"`{k}` {every[k]} and {kept[k]}" for k in every if k not in ("first", "second") and every[k] != kept[k]]
        same = [f"`{k}`" for k in every if k not in ("first", "second") and every[k] == kept[k]]
        only_same = all((work / f"places/k11_w3_vs_k13_w5.{a}.only_{w}.tsv").read_bytes() == (work / f"places/k11_w3_vs_k13_w5.{a}.not_set_aside.only_{w}.tsv").read_bytes() for w in ("first", "second"))
        parts.append(f"- `{a}`: the second comparison leaves out {left['first']} places of `k11_w3` and {left['second']} of `k13_w5` that are set aside. The two differ in " + ", ".join(diffs) + ". The same in both: " + ", ".join(same) + f". The two `only_first.tsv` and the two `only_second.tsv` files are {'the same files' if only_same else 'not the same files'}. **[ran]**")
    parts.append("")
    parts.append("The eight files as they are:\n")
    for a in ASSEMBLIES:
        for name in (f"places/k11_w3_vs_k13_w5.{a}.json", f"places/k11_w3_vs_k13_w5.{a}.not_set_aside.json"):
            parts.append(f"`{name}`\n")
            parts.append(code((work / name).read_text(), "json"))
    write("E", parts)


# ---------------------------------------------------------------------------------- step F
def strata_table(block, others):
    header = ["Class", "Places"] + [f"`{b}`: {SHORT[k]}" for b in others for k in STATES]
    rows = []
    for name, d in block.items():
        rows.append([f"`{name}`", n(d["places"])] + [n(d[b][k]) for b in others for k in STATES])
    return md(header, rows, right=range(1, len(header)))


def step_f():
    parts = ["#### F1. Soft-masking of the four assemblies\n"]
    rows = []
    for a in ASSEMBLIES:
        d = {s: load(work / f"strata/{s}.{a}.strata.json") for s in SETTINGS}
        same = all(d[s][k] == d[SETTINGS[0]][k] for s in SETTINGS for k in ("assembly_bases", "soft_masked", "lowercase_share_of_the_assembly"))
        x = d[SETTINGS[0]]
        rows.append([f"`{a}`", n(x["assembly_bases"]), x["soft_masked"], x["lowercase_share_of_the_assembly"], "yes" if same else "NO"])
    parts.append(md(["Assembly", "`assembly_bases`", "`soft_masked`", "`lowercase_share_of_the_assembly`", "Same in the files of both settings"], rows, right=(1, 3)))
    parts.append("In the tables below, the columns of each other assembly are the states of the places there: occ `occupied`, emp `empty`, intr `with_introns`, unres `unresolved`, unk `unknown`. **[read]**\n")
    for s in SETTINGS:
        for a in ("a4", "ref"):
            d = load(work / f"strata/{s}.{a}.strata.json")
            others = d["other_assemblies"]
            parts.append(f"#### F2. `strata/{s}.{a}.strata.json`: {n(d['places'])} places, {n(d['places_not_set_aside'])} not set aside\n")
            for name, block in d["strata"].items():
                which = "every place" if name in ("set_aside", "lowercase_in_the_flanks") else "places that are not set aside, from members that are not set aside"
                parts.append(f"##### `strata`, by `{name}` ({which}), `{s}`, `{a}`\n")
                parts.append(strata_table(block, others))
            for name, block in d["strata_all_members"].items():
                parts.append(f"##### `strata_all_members`, by `{name}` (every place, from every member), `{s}`, `{a}`\n")
                parts.append(strata_table(block, others))
        for a in ("iso1", "a4old"):
            d = load(work / f"strata/{s}.{a}.strata.json")
            others = d["other_assemblies"]
            parts.append(f"#### F2. `strata/{s}.{a}.strata.json`: {n(d['places'])} places, {n(d['places_not_set_aside'])} not set aside\n")
            for name in ("set_aside", "places_of_gene"):
                parts.append(f"##### `strata`, by `{name}`, `{s}`, `{a}`\n")
                parts.append(strata_table(d["strata"][name], others))

    parts.append("#### F3. Places of `a4` that are not set aside, with `gene_types` `protein_coding` and `places_of_gene` of at most 5\n")
    command = """awk -F '\\t' -v other=OTHER 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next}
    $c["set_aside"] == "." && $c["gene_types"] == "protein_coding" && $c["places_of_gene"] + 0 <= 5 {n[$c["state_in_" other]]++}
    END {for (s in n) print s "\\t" n[s]}' strata/SETTING.a4.strata.tsv | sort"""
    parts.append("Counted with this command, with `OTHER` as `ref` and as `iso1`, in the run directory: **[ran]**\n")
    parts.append(code(command, "sh"))
    rows = []
    for s in SETTINGS:
        for b in ("ref", "iso1"):
            script = command.replace("OTHER", b).replace("SETTING", s)
            result = subprocess.run(["bash", "-c", script], cwd=work, capture_output=True, text=True, check=True).stdout
            counts = dict(line.split("\t") for line in result.splitlines())
            tsv = table(work / f"strata/{s}.a4.strata.tsv")
            mine = Counter(r[f"state_in_{b}"] for r in tsv if r["set_aside"] == "." and r["gene_types"] == "protein_coding" and int(r["places_of_gene"]) <= 5)
            if {k: int(v) for k, v in counts.items()} != dict(mine):
                raise SystemExit(f"F3: awk and Python differ for {s} {b}")
            rows.append([f"`{s}`", f"`{b}`"] + [counts.get(k, "0") for k in STATES] + [sum(int(v) for v in counts.values())])
    parts.append(md(["Setting", "Places of `a4` in"] + [f"`{k}`" for k in STATES] + ["Total"], rows, right=range(2, 8)))
    rows = []
    for s in SETTINGS:
        for a in ASSEMBLIES:
            tsv = table(work / f"strata/{s}.{a}.strata.tsv")
            kept = [r for r in tsv if r["set_aside"] == "."]
            rows.append([f"`{s}`", f"`{a}`", n(len(tsv)), n(sum(r["gene_types"] != r["gene_types_all_members"] for r in tsv)), n(len(kept)), n(sum(r["gene_types"] != r["gene_types_all_members"] for r in kept)),
                         n(sum(r["places_of_gene"] != r["places_of_gene_all_members"] for r in kept))])
    parts.append("Places whose `gene_types` is not their `gene_types_all_members`. A place that is set aside holds a dot in `gene_types`, so it differs by construction: **[ran]**\n")
    parts.append(md(["Setting", "Assembly", "Places", "`gene_types` differs", "Places not set aside", "Of them `gene_types` differs", "Of them `places_of_gene` differs from `places_of_gene_all_members`"], rows, right=range(2, 7)))
    s = "k11_w3"
    differ = [r for r in table(work / f"strata/{s}.a4.strata.tsv") if r["set_aside"] == "." and r["gene_types"] != r["gene_types_all_members"]]
    if differ:
        parts.append(f"The places of `a4` that are not set aside and differ, `{s}`: **[ran]**\n")
        parts.append(md(["Place", "`gene_ids`", "`genes`", "`gene_types`", "`gene_types_all_members`"], [[f"`{r['place_id']}`", f"`{r['gene_ids']}`", f"`{r['genes']}`", r["gene_types"], r["gene_types_all_members"]] for r in differ[:20]]))

    parts.append("#### F4. The 20 genes with the most places\n")
    parts.append("On the left by `genes` of `strata/SETTING.NAME.strata.tsv`, over the places that are not set aside. On the right by `gene_ids`, over every place, as in run 004. A place that names several genes is counted for each of them, and ties are in the order of the gene identifier. Symbol and biotype are from the GTF. **[ran]** for the counts, **[read]** for the names\n")
    for s in SETTINGS:
        for a in ASSEMBLIES:
            tsv = table(work / f"strata/{s}.{a}.strata.tsv")
            first, second = Counter(), Counter()
            for r in tsv:
                if r["set_aside"] == ".":
                    for g in set(re.split("[;,]", r["genes"])):
                        first[g] += 1
                for g in set(re.split("[;,]", r["gene_ids"])):
                    second[g] += 1
            top1 = sorted(first.items(), key=lambda i: (-i[1], i[0]))[:20]
            top2 = sorted(second.items(), key=lambda i: (-i[1], i[0]))[:20]
            rows = []
            for i in range(20):
                g1, c1 = top1[i] if i < len(top1) else (".", 0)
                g2, c2 = top2[i] if i < len(top2) else (".", 0)
                f1, f2 = FACTS.get(g1, (".", ".")), FACTS.get(g2, (".", "."))
                rows.append([i + 1, f"`{g1}`", f"`{f1[0]}`", f1[1], c1, f"`{g2}`", f"`{f2[0]}`", f2[1], c2])
            parts.append(f"##### `{s}`, `{a}`: {n(len(first))} genes named by `genes` of places that are not set aside, {n(len(second))} by `gene_ids` of every place\n")
            parts.append(md(["Rank", "By `genes`", "Symbol", "Biotype", "Places not set aside", "By `gene_ids`", "Symbol", "Biotype", "Places"], rows, right=(0, 4, 8)))
    write("F", parts)


# ---------------------------------------------------------------------------------- step G
def step_g():
    parts = ["#### G1. Flanks by outcome, the eight files side by side\n"]
    data = {(s, a): load(work / f"diagnosis/{s}.{a}.flanks.json") for s in SETTINGS for a in ASSEMBLIES}
    outcomes = ["placed_once", "several_full_placements", "a_second_copy_of_part_of_the_flank", "no_alignment", "own_place_not_among_the_alignments", "own_alignment_too_short", "own_alignment_identity_low", "own_alignment_clipped"]
    extra = sorted({k for d in data.values() for k in d["flanks_by_outcome"]} - set(outcomes))
    rows = []
    for (s, a), d in data.items():
        rows.append([f"`{s}`", f"`{a}`", n(d["places"]), n(d["flanks_written"]), json.dumps(d["flanks_not_written"])] + [n(d["flanks_by_outcome"].get(o, 0)) for o in outcomes + extra] + [n(d["places_by_the_outcomes_of_their_flanks"].get("both_flanks_placed_once", 0))])
    parts.append(md(["Setting", "Assembly", "Places", "Flanks written", "`flanks_not_written`"] + [f"`{o}`" for o in outcomes + extra] + ["Places with `both_flanks_placed_once`"], rows, right=[2, 3] + list(range(5, 14 + len(extra)))))
    parts.append("An outcome that a file does not name is shown as 0. **[ran]**\n")
    parts.append("#### G2. The eight `diagnosis/*.flanks.json` files as they are\n")
    for s in SETTINGS:
        for a in ASSEMBLIES:
            parts.append(f"`diagnosis/{s}.{a}.flanks.json`\n")
            parts.append(code((work / f"diagnosis/{s}.{a}.flanks.json").read_text(), "json"))
    flanks = table(work / "diagnosis/k11_w3.a4.flanks.tsv")
    parts.append("#### G3. Outcomes of the flanks of `k11_w3.a4`, by whether the place is set aside\n")
    c = Counter((r["outcome"], "not set aside" if r["set_aside"] == "." else "set aside") for r in flanks)
    seen = sorted({k[0] for k in c}, key=lambda o: -sum(c[(o, x)] for x in ("not set aside", "set aside")))
    rows = [[f"`{o}`", n(c[(o, "not set aside")]), n(c[(o, "set aside")]), n(c[(o, "not set aside")] + c[(o, "set aside")])] for o in seen]
    rows.append(["all flanks written", n(sum(v for k, v in c.items() if k[1] == "not set aside")), n(sum(v for k, v in c.items() if k[1] == "set aside")), n(len(flanks))])
    parts.append(md(["Outcome", "Flanks of places not set aside", "Flanks of places set aside", "All"], rows, right=(1, 2, 3)))
    places = defaultdict(list)
    for r in flanks:
        places[(r["place_id"], r["set_aside"])].append(r["outcome"])
    both = Counter(("not set aside" if key[1] == "." else "set aside", len(v) == 2 and all(o == "placed_once" for o in v)) for key, v in places.items())
    parts.append(f"Places of `k11_w3.a4` with a flank in this table: {len(places)}. Both flanks written and `placed_once`: {both[('not set aside', True)]} of {both[('not set aside', True)] + both[('not set aside', False)]} places that are not set aside, and {both[('set aside', True)]} of {both[('set aside', True)] + both[('set aside', False)]} that are set aside. **[ran]**\n")
    parts.append("#### G4. Ten flanks of each outcome other than `placed_once`, `diagnosis/k11_w3.a4.flanks.tsv`, in the order of the file\n")
    for o in seen:
        if o == "placed_once":
            continue
        parts.append(f"##### `{o}`: {n(sum(1 for r in flanks if r['outcome'] == o))} flanks, the first 10\n")
        parts.append(tsv_md(work / "diagnosis/k11_w3.a4.flanks.tsv", keep=lambda r, o=o: r["outcome"] == o, limit=10))
    # not asked for: the flanks by outcome and by their own lowercase share, and by gene group
    strata = {r["place_id"]: r for r in table(work / "strata/k11_w3.a4.strata.tsv")}

    def lower(r):
        value = strata[r["place_id"]][f"lowercase_{r['side']}_flank"]
        if value == ".":
            return "."
        value = float(value)
        return "under 0.1" if value < 0.1 else "0.1 to under 0.5" if value < 0.5 else "0.5 to under 0.9" if value < 0.9 else "0.9 or more"

    classes = ("under 0.1", "0.1 to under 0.5", "0.5 to under 0.9", "0.9 or more")
    c = Counter((r["outcome"], lower(r)) for r in flanks)
    if any(k[1] == "." for k in c):
        raise SystemExit("G5: a flank that was written has no lowercase share")
    parts.append("#### G5. Not asked for: the flanks of `k11_w3.a4` by outcome and by the lowercase share of the flank itself (`lowercase_left_flank` or `lowercase_right_flank` of `strata/k11_w3.a4.strata.tsv`)\n")
    parts.append(md(["Outcome"] + [f"Lowercase {k}" for k in classes] + ["All"], [[f"`{o}`"] + [n(c[(o, k)]) for k in classes] + [n(sum(c[(o, k)] for k in classes))] for o in seen], right=range(1, 6)))
    names = [name for name, _ in GROUPS] + [OTHER]
    c = Counter((r["outcome"], group_of(strata[r["place_id"]]["gene_ids"])) for r in flanks)
    parts.append("#### G5. Not asked for: the same flanks by outcome and by the gene group of their place (the five groups of the report of run 004, by `gene_ids`)\n")
    parts.append(md(["Outcome"] + names + ["All"], [[f"`{o}`"] + [n(c[(o, k)]) for k in names] + [n(sum(c[(o, k)] for k in names))] for o in seen], right=range(1, 8)))
    write("G", parts)


# ---------------------------------------------------------------------------------- step H
def step_h():
    parts = ["#### H1. `original`: junctions by what the alignment to the whole assembly held, the eight comparisons side by side\n"]
    data = {(s, a, b): load(work / f"recheck/{s}.{a}.at_{b}.original.json") for s in SETTINGS for a, b in RECHECK_PAIRS}
    answers = list(next(iter(data.values()))["junctions_by_original"])
    rows = [[f"`{s}`", f"`{a}`", f"`{b}`", d["places"], d["junctions"]] + [d["junctions_by_original"][k] for k in answers] + [d["junctions_set_aside_with_a_row_between_the_flanks"]] for (s, a, b), d in data.items()]
    parts.append(md(["Setting", "Places of", "In", "Places", "Junctions"] + [f"`{k}`" for k in answers] + ["`junctions_set_aside_with_a_row_between_the_flanks`"], rows, right=range(3, 15)))
    parts.append("#### H1. The same by place, by the junction that came furthest (`places_by_the_junction_that_came_furthest`)\n")
    rows = [[f"`{s}`", f"`{a}`", f"`{b}`", d["places"]] + [d["places_by_the_junction_that_came_furthest"][k] for k in answers] for (s, a, b), d in data.items()]
    parts.append(md(["Setting", "Places of", "In", "Places"] + [f"`{k}`" for k in answers], rows, right=range(3, 13)))
    rows = []
    for s in SETTINGS:
        for a, b in RECHECK_PAIRS:
            al = table(work / f"alleles/{s}/{a}.at_{b}.alleles.tsv")
            with_reason = [r for r in al if r["reason"] == "sequence_in_other_without_junction_rows"]
            rows.append([f"`{s}`", f"`{a}`", f"`{b}`", len(with_reason), sum(r["set_aside"] != "." for r in with_reason), data[(s, a, b)]["places"], (work / f"recheck/{s}.{a}.at_{b}.prepare.txt").read_text().strip()])
    parts.append("#### H1. Places with the reason `sequence_in_other_without_junction_rows`, and the places that `prepare` took\n")
    parts.append(md(["Setting", "Places of", "In", "Places with the reason", "Of them set aside", "Places in `targets.tsv`", "What `prepare` printed"], rows, right=(3, 4, 5)))
    parts.append("#### H1. `recheck/k11_w3.a4.at_ref.original.tsv`, whole\n")
    parts.append(tsv_md(work / "recheck/k11_w3.a4.at_ref.original.tsv"))
    parts.append("#### H2. Lines of `recheck/k11_w3.a4.at_ref.original.records.tsv`, by the answer of the record (`original`), up to 10 each, in the order of the file\n")
    records = table(work / "recheck/k11_w3.a4.at_ref.original.records.tsv")
    c = Counter(r["original"] for r in records)
    parts.append(f"The table has {len(records)} lines, one per record and junction: " + ", ".join(f"`{k}` {v}" for k, v in c.items()) + ". **[ran]**\n")
    for answer in answers:
        if answer == "no_alignment_between_the_flanks":
            continue
        count = c.get(answer, 0)
        parts.append(f"##### `{answer}`: {count} lines" + (f", the first {min(count, 10)}" if count else "") + "\n")
        if count:
            parts.append(tsv_md(work / "recheck/k11_w3.a4.at_ref.original.records.tsv", keep=lambda r, x=answer: r["original"] == x, limit=10))
        else:
            parts.append("No line. **[ran]**\n")

    parts.append("#### H3. `report`: the close-up alignments, places and junctions by `close_up`, the twelve files side by side\n")
    passes = [(s, a, b, p) for s in SETTINGS for a, b in RECHECK_PAIRS for p in ([s] if s == "k11_w3" else [s, "k11_w3"])]
    rdata = {key: load(work / f"recheck/{key[0]}.{key[1]}.at_{key[2]}.local_{key[3]}.recheck.json") for key in passes}
    ups = list(next(iter(rdata.values()))["close_up"])
    rows = [[f"`{s}`", f"`{a}`", f"`{b}`", f"`local_{p}`", d["places"]] + [d["close_up"][k] for k in ups] + [d["junctions"]] + [d["junctions_by_close_up"][k] for k in ups] for (s, a, b, p), d in rdata.items()]
    parts.append(md(["Table of", "Places of", "In", "Pass", "Places"] + [f"places: `{k}`" for k in ups] + ["Junctions"] + [f"junctions: `{k}`" for k in ups], rows, right=range(4, 16)))
    parts.append("#### H3. The two answers junction by junction (`junctions_by_original_and_close_up`)\n")
    parts.append("One row per comparison, pass, and answer of `original` that a junction has. Each number is a count of junctions: the same place, transcript, and junction in both answers. **[ran]**\n")
    rows = []
    for (s, a, b, p), d in rdata.items():
        for answer, by in d["junctions_by_original_and_close_up"].items():
            if sum(by.values()):
                rows.append([f"`{s}`", f"`{a}`", f"`{b}`", f"`local_{p}`", f"`{answer}`", sum(by.values())] + [by[k] for k in ups])
    parts.append(md(["Table of", "Places of", "In", "Pass", "`original`", "Junctions"] + [f"`{k}`" for k in ups], rows, right=range(5, 11)))
    parts.append("#### H3. `recheck/k11_w3.a4.at_ref.local_k11_w3.recheck.tsv`, whole\n")
    parts.append(tsv_md(work / "recheck/k11_w3.a4.at_ref.local_k11_w3.recheck.tsv"))
    parts.append("#### H3. `recheck/k11_w3.a4.at_ref.local_k11_w3.recheck.junctions.tsv`, whole\n")
    parts.append(tsv_md(work / "recheck/k11_w3.a4.at_ref.local_k11_w3.recheck.junctions.tsv"))

    parts.append("#### H4. `k13_w5`: the two passes side by side, per comparison\n")
    rows = []
    for a, b in RECHECK_PAIRS:
        one, two = rdata[("k13_w5", a, b, "k13_w5")], rdata[("k13_w5", a, b, "k11_w3")]
        for what, key in (("places", "close_up"), ("junctions", "junctions_by_close_up")):
            for k in ups:
                rows.append([f"`{a}`", f"`{b}`", what, f"`{k}`", one[key][k], two[key][k]])
    parts.append(md(["Places of", "In", "Counted", "`close_up`", "Pass `local_k13_w5`", "Pass `local_k11_w3`"], rows, right=(4, 5)))
    parts.append("#### H4. `k13_w5`: each junction in the two passes (rows `local_k13_w5`, columns `local_k11_w3`), from the two `recheck.junctions.tsv` tables\n")
    for a, b in RECHECK_PAIRS:
        one = {(r["place_id"], r["transcript_id"], r["junction_index"]): r["close_up"] for r in table(work / f"recheck/k13_w5.{a}.at_{b}.local_k13_w5.recheck.junctions.tsv")}
        two = {(r["place_id"], r["transcript_id"], r["junction_index"]): r["close_up"] for r in table(work / f"recheck/k13_w5.{a}.at_{b}.local_k11_w3.recheck.junctions.tsv")}
        if set(one) != set(two):
            raise SystemExit(f"H4: the two passes of {a} at {b} do not list the same junctions")
        cross = Counter((one[k], two[k]) for k in one)
        used = [k for k in ups if any(cross[(k, y)] or cross[(y, k)] for y in ups)]
        parts.append(f"##### Places of `{a}` in `{b}`: {len(one)} junctions\n")
        parts.append(md(["`local_k13_w5` / `local_k11_w3`"] + [f"`{y}`" for y in used], [[f"`{x}`"] + [cross[(x, y)] for y in used] for x in used], right=range(1, len(used) + 1)))
    parts.append("#### H. The files as they are\n")
    for s in SETTINGS:
        for a, b in RECHECK_PAIRS:
            name = f"recheck/{s}.{a}.at_{b}.original.json"
            parts.append(f"`{name}`\n")
            parts.append(code((work / name).read_text(), "json"))
    for s, a, b, p in passes:
        name = f"recheck/{s}.{a}.at_{b}.local_{p}.recheck.json"
        parts.append(f"`{name}`\n")
        parts.append(code((work / name).read_text(), "json"))
    write("H", parts)


# ---------------------------------------------------------------------------------- step I
def ninety(rows, column):
    return {r["query"]: r[column] for r in rows}


def step_i():
    parts = []
    lists = (("run004", "the 31 places as run 004 listed them"), ("k11_w3", "the places of this run, `k11_w3`"), ("k13_w5", "the places of this run, `k13_w5`"))
    summary_rows = []
    for name, what in lists:
        prefix = work / f"introns/{name}.a4.at_ref"
        parts.append(f"### List `{name}`: {what}\n")
        parts.append(f"#### I1. `introns/{name}.a4.at_ref.introns.json`, as it is\n")
        parts.append(code(Path(f"{prefix}.introns.json").read_text(), "json"))
        parts.append(f"#### I1. `introns/{name}.a4.at_ref.places.tsv`, whole\n")
        parts.append(tsv_md(f"{prefix}.places.tsv"))
        links = table(f"{prefix}.links.tsv")
        other = [r for r in links if r["match"] != "annotated"]
        parts.append(f"#### I1. Lines of `introns/{name}.a4.at_ref.links.tsv` whose `match` is not `annotated`: {len(other)} of {len(links)}\n")
        parts.append(tsv_md(f"{prefix}.links.tsv", keep=lambda r: r["match"] != "annotated") if other else "None. **[ran]**\n")
        named = [r for r in links if r["gene_id"] in ("Dmel_CG2637", "Dmel_CG1358")]
        parts.append(f"#### I1. Lines of `introns/{name}.a4.at_ref.links.tsv` of `CG2637` and `CG1358`: {len(named)}\n")
        parts.append(tsv_md(f"{prefix}.links.tsv", keep=lambda r: r["gene_id"] in ("Dmel_CG2637", "Dmel_CG1358")) if named else "None. **[ran]**\n")
        places = {r["place_id"]: r for r in table(f"{prefix}.places.tsv")}
        ids = sorted({r["place_id"] for r in named})
        if ids:
            parts.append(md(["Place", "`at_annotated_gene`", "`members`", "`introns`", "`links`", "`annotated`", "`shifted`", "`elsewhere`", "`note`"],
                            [[f"`{p}`"] + [places[p][k] for k in ("at_annotated_gene", "members", "introns", "links", "annotated", "shifted", "elsewhere", "note")] for p in ids]))

        introns = table(f"{prefix}.introns.tsv")
        each = {r["query"]: r for r in table(f"{prefix}.each_other.tsv")}
        elements_path = Path(f"{prefix}.elements.tsv")
        elements = {r["query"]: r for r in table(elements_path)} if elements_path.exists() else {}
        parts.append(f"#### I2. One row per intron, list `{name}`: {len(introns)} introns\n")
        header = ["Intron", "Genes", "Strands", "Length", "`match`", "`ends`", "`repeat_before`", "`repeat_after`", "`lowercase`",
                  "Other introns: `covered`", "Best other intron", "Its `best_target_covered`", "`covered_90_by_one_target` (introns)",
                  "Elements: `covered`", "Best element", "`best_target_covered_bases`", "`best_target_covered`", "`best_target_spanned`", "`best_target_identity`", "`best_target_identity_with_gaps`",
                  "Widest element", "`widest_target_spanned`", "`covered_90_by_one_target` (elements)", "`spanned_90_by_one_target` (elements)", "`other_targets` (elements)"]
        rows = []
        for r in introns:
            e, t = each[r["intron"]], elements.get(r["intron"])
            row = [f"`{r['intron']}`", symbols(r["genes"]), r["strands"], r["length"], r["match"], f"`{r['ends']}`", r["repeat_before"], r["repeat_after"], r["lowercase"],
                   e["covered"], f"`{e['best_target']}`", e["best_target_covered"], e["covered_90_by_one_target"]]
            row += [t["covered"], f"`{t['best_target']}`", t["best_target_covered_bases"], t["best_target_covered"], t["best_target_spanned"], t["best_target_identity"], t["best_target_identity_with_gaps"],
                    f"`{t['widest_target']}`", t["widest_target_spanned"], t["covered_90_by_one_target"], t["spanned_90_by_one_target"], f"`{t['other_targets']}`"] if t else ["."] * 12
            rows.append(row)
        parts.append(md(header, rows, right=(3, 6, 7, 8, 9, 11, 13, 15, 16, 17, 18, 19, 21)))

        parts.append(f"#### I3. Counts by the two columns that say `yes` or `no`, list `{name}`\n")
        for column in ("covered_90_by_one_target", "spanned_90_by_one_target"):
            el, io = ninety(elements.values(), column), ninety(each.values(), column)
            cross = Counter((el[r["intron"]], io[r["intron"]]) for r in introns)
            parts.append(f"##### `{column}`: one element (rows) against one other intron (columns), list `{name}`\n")
            parts.append(md(["One element / one other intron", "`yes`", "`no`", "total"],
                            [[f"`{x}`", cross[(x, "yes")], cross[(x, "no")], cross[(x, "yes")] + cross[(x, "no")]] for x in ("yes", "no")] + [["total", cross[("yes", "yes")] + cross[("no", "yes")], cross[("yes", "no")] + cross[("no", "no")], len(introns)]], right=(1, 2, 3)))
            summary_rows.append([f"`{name}`", f"`{column}`", len(introns), cross[("yes", "yes")] + cross[("yes", "no")], cross[("yes", "yes")] + cross[("no", "yes")], cross[("no", "no")]])
        # the best element of the introns, and whether all elements together reach 90%
        best = Counter((t["best_target"], t["covered_90_by_one_target"]) for t in elements.values())
        parts.append(f"##### Best element of each intron, list `{name}`\n")
        names = sorted({k[0] for k in best}, key=lambda x: (-(best[(x, "yes")] + best[(x, "no")]), x))
        by_intron = Counter(t["best_target"] for q, t in elements.items() if each[q]["covered_90_by_one_target"] == "yes")
        parts.append(md(["Best element", "Introns", "`covered_90_by_one_target` `yes` (elements)", "`no` (elements)", "`covered_90_by_one_target` `yes` (one other intron)", "`other_targets` of the introns with `no` (elements)"],
                        [[f"`{x}`", best[(x, "yes")] + best[(x, "no")], best[(x, "yes")], best[(x, "no")], by_intron[x], "; ".join(sorted({f"`{t['other_targets']}`" for t in elements.values() if t["best_target"] == x and t["covered_90_by_one_target"] == "no"})) or "."] for x in names], right=(1, 2, 3, 4)))
        neither = [r for r in introns if elements[r["intron"]]["covered_90_by_one_target"] == "no" and each[r["intron"]]["covered_90_by_one_target"] == "no"]
        parts.append(f"##### The {len(neither)} introns with `no` in `covered_90_by_one_target` for the elements and for the other introns, list `{name}`\n")
        parts.append(md(["Intron", "Genes", "Length", "Elements: `covered`", "Best element", "`best_target_covered_bases`", "`best_target_covered`", "`other_targets`", "Other introns: `covered`"],
                        [[f"`{r['intron']}`", symbols(r["genes"]), r["length"], elements[r["intron"]]["covered"], f"`{elements[r['intron']]['best_target']}`", elements[r["intron"]]["best_target_covered_bases"], elements[r["intron"]]["best_target_covered"], f"`{elements[r['intron']]['other_targets']}`", each[r["intron"]]["covered"]] for r in neither], right=(2, 3, 5, 6, 8)))
        together = sum(10 * int(t["covered_bases"]) >= 9 * int(t["length"]) for t in elements.values())
        no_ltr = sum(1 for t in elements.values() if t["covered_90_by_one_target"] == "no" and "_LTR:" in t["other_targets"] + ":")
        nos = sum(1 for t in elements.values() if t["covered_90_by_one_target"] == "no")
        parts.append(f"Not asked for by the specification: of the {len(introns)} introns of list `{name}`, {together} have ten times `covered_bases` at least nine times `length` in `elements.tsv`, which is 90% of their bases opposite bases of the elements of the library taken together. Of the {nos} introns with `no` in `covered_90_by_one_target`, {no_ltr} name a record that ends in `_LTR` among their `other_targets`. **[ran]**\n")

    parts.append("#### I3. The counts of the three lists side by side\n")
    parts.append(md(["List", "Column", "Introns", "`yes` for one element", "`yes` for one other intron", "`no` for both"], summary_rows, right=(2, 3, 4, 5)))

    write("I", parts)
    parts = []

    # ---- the two library commands once more, with the set that FlyBase distributes ----
    records = {r["record"]: r for r in table(work / "introns/flybase/library.records.tsv")}

    def fb_name(record):
        if record == ".":
            return "."
        r = records[record]
        return f"`{record}` ({r['name'] if r['name'] != '.' else r['dmel_file_header']})"

    def fb_others(text):
        if text == ".":
            return "."
        return ", ".join(f"{fb_name(x.rsplit(':', 1)[0])}:{x.rsplit(':', 1)[1]}" for x in text.split(","))

    parts.append("#### The files of the libraries, record by record\n")
    compare = subprocess.run(["/usr/bin/python3", "-I", str(Path(__file__).with_name("library_compare.py")), "flybase=introns/flybase-source/transposon_sequence_set.fa.gz",
                              "repository_all=introns/bergman-source/transposon_sequence_set.fa", "repository_dmel=introns/bergman-source/D_mel_transposon_sequence_set.fa",
                              "dfam=introns/library.dfam_drosophila.fa"], cwd=work, capture_output=True, text=True, check=True).stdout
    parts.append("What `provenance/scripts/library_compare.py` printed for the file from FlyBase, the two files of `bergmanlab/drosophila-transposons`, and the Dfam library of the main job. Sequences are compared with case ignored: **[ran]**\n")
    parts.append(code(compare))
    by_kind = Counter((r["type"], r["dmel_file_header"] != ".") for r in records.values())
    parts.append(f"`introns/flybase/library.records.tsv` lists the {len(records)} records with the name, type, and subtype that the GFF file of the repository gives them. {sum(r['name'] == '.' for r in records.values())} records have no line in the GFF file, and {sum(r['dmel_file_header'] != '.' for r in records.values())} have the same sequence as a record of the *D. melanogaster* file. By `type`: " + ", ".join(f"{k} {v}" for k, v in sorted(Counter(r['type'] for r in records.values()).items(), key=lambda i: -i[1])) + ". **[ran]**\n")
    fb_summary = []
    for name, what in lists:
        prefix = work / f"introns/{name}.a4.at_ref"
        introns = table(f"{prefix}.introns.tsv")
        each = {r["query"]: r for r in table(f"{prefix}.each_other.tsv")}
        dfam = {r["query"]: r for r in table(f"{prefix}.elements.tsv")}
        fly = {r["query"]: r for r in table(work / f"introns/flybase/{name}.a4.at_ref.elements.tsv")}
        if set(fly) != {r["intron"] for r in introns}:
            raise SystemExit(f"the FlyBase table of {name} does not list the introns of the list")
        parts.append(f"#### One row per intron against the FlyBase set, list `{name}`: {len(introns)} introns (`introns/flybase/{name}.a4.at_ref.elements.tsv`)\n")
        header = ["Intron", "Genes", "Length", "`covered`", "Best element", "`best_target_covered_bases`", "`best_target_covered`", "`best_target_spanned`", "`best_target_identity`", "`best_target_identity_with_gaps`",
                  "Widest element", "`widest_target_spanned`", "`covered_90_by_one_target`", "`spanned_90_by_one_target`", "`other_targets`",
                  "Dfam: best record", "Dfam: `best_target_covered`", "Dfam: `covered_90_by_one_target`", "One other intron: `covered_90_by_one_target`"]
        rows = []
        for r in introns:
            t, d, e = fly[r["intron"]], dfam[r["intron"]], each[r["intron"]]
            rows.append([f"`{r['intron']}`", symbols(r["genes"]), r["length"], t["covered"], fb_name(t["best_target"]), t["best_target_covered_bases"], t["best_target_covered"], t["best_target_spanned"], t["best_target_identity"],
                         t["best_target_identity_with_gaps"], fb_name(t["widest_target"]), t["widest_target_spanned"], t["covered_90_by_one_target"], t["spanned_90_by_one_target"], fb_others(t["other_targets"]),
                         f"`{d['best_target']}`", d["best_target_covered"], d["covered_90_by_one_target"], e["covered_90_by_one_target"]])
        parts.append(md(header, rows, right=(2, 3, 5, 6, 7, 8, 9, 11, 16)))
        for column in ("covered_90_by_one_target", "spanned_90_by_one_target"):
            cross = Counter((fly[q][column], dfam[q][column]) for q in fly)
            parts.append(f"##### `{column}`: one record of the FlyBase set (rows) against one record of the Dfam library (columns), list `{name}`\n")
            parts.append(md(["FlyBase / Dfam", "`yes`", "`no`", "total"],
                            [[f"`{x}`", cross[(x, "yes")], cross[(x, "no")], cross[(x, "yes")] + cross[(x, "no")]] for x in ("yes", "no")] + [["total", cross[("yes", "yes")] + cross[("no", "yes")], cross[("yes", "no")] + cross[("no", "no")], len(fly)]], right=(1, 2, 3)))
            cross2 = Counter((fly[q][column], each[q][column]) for q in fly)
            parts.append(f"##### `{column}`: one record of the FlyBase set (rows) against one other intron (columns), list `{name}`\n")
            parts.append(md(["FlyBase / one other intron", "`yes`", "`no`", "total"],
                            [[f"`{x}`", cross2[(x, "yes")], cross2[(x, "no")], cross2[(x, "yes")] + cross2[(x, "no")]] for x in ("yes", "no")] + [["total", cross2[("yes", "yes")] + cross2[("no", "yes")], cross2[("yes", "no")] + cross2[("no", "no")], len(fly)]], right=(1, 2, 3)))
            fb_summary.append([f"`{name}`", f"`{column}`", len(fly), cross[("yes", "yes")] + cross[("yes", "no")], cross[("yes", "yes")] + cross[("no", "yes")], len(fly) - cross[("no", "no")],
                               cross2[("yes", "yes")] + cross2[("no", "yes")], sum(1 for q in fly if fly[q][column] == "no" and dfam[q][column] == "no" and each[q][column] == "no")])
        best = Counter(t["best_target"] for t in fly.values())
        yes = Counter(t["best_target"] for t in fly.values() if t["covered_90_by_one_target"] == "yes")
        parts.append(f"##### Best element of each intron in the FlyBase set, list `{name}`\n")
        parts.append(md(["Best element", "Type and subtype (GFF file)", "Length of the record", "Introns", "`covered_90_by_one_target` `yes`", "Lowest and highest `best_target_identity_with_gaps`"],
                        [[fb_name(x), f"{records[x]['type']} {records[x]['subtype']}", records[x]["length"], c, yes[x],
                          f"{min(t['best_target_identity_with_gaps'] for t in fly.values() if t['best_target'] == x)} to {max(t['best_target_identity_with_gaps'] for t in fly.values() if t['best_target'] == x)}"]
                         for x, c in sorted(best.items(), key=lambda i: (-i[1], i[0]))], right=(2, 3, 4)))
    parts.append("#### The counts of the three lists side by side, both libraries\n")
    parts.append(md(["List", "Column", "Introns", "`yes` for one record of the FlyBase set", "`yes` for one record of the Dfam library", "`yes` for either", "`yes` for one other intron", "`no` for all three"], fb_summary, right=range(2, 8)))
    write("I_flybase", parts)
    parts = []

    parts.append("### The crosswalks from the 31 places of run 004 to the places of this run\n")
    for s in SETTINGS:
        prefix = work / f"introns/run004_and_{s}.a4.at_ref"
        parts.append(f"#### `introns/run004_and_{s}.a4.at_ref.crosswalk.json`, as it is\n")
        parts.append(code(Path(f"{prefix}.crosswalk.json").read_text(), "json"))
        parts.append(f"#### `introns/run004_and_{s}.a4.at_ref.crosswalk.tsv`, whole\n")
        parts.append(tsv_md(f"{prefix}.crosswalk.tsv"))
    parts.append("### The check of the aligner\n")
    parts.append("`introns/check.tsv`, as it is:\n")
    parts.append(tsv_md(work / "introns/check.tsv"))
    write("I_crosswalk", parts)


# ---------------------------------------------------------------------------------- step J
def timing(path):
    text = Path(path).read_text()

    def field(name):
        return re.search(rf"{re.escape(name)}: (.*)", text).group(1).strip()

    clock = [float(p) for p in field("Elapsed (wall clock) time (h:mm:ss or m:ss)").split(":")]
    while len(clock) < 3:
        clock.insert(0, 0.0)
    return clock[0] * 3600 + clock[1] * 60 + clock[2], int(field("Maximum resident set size (kbytes)")), float(field("User time (seconds)")) + float(field("System time (seconds)"))


def step_j():
    parts = ["#### Resources of the `assembly_junctions.py` commands of step C (`provenance/run-logs/SETTING.NAME.junctions.time`)\n"]
    rows = []
    for s in SETTINGS:
        for a in ASSEMBLIES:
            wall, rss, cpu = timing(work / f"logs/{s}.{a}.junctions.time")
            rows.append([f"`{s}`", f"`{a}`", f"{wall:.2f}", f"{cpu:.2f}", f"{rss:,}", f"{rss / 2**20:.2f}"])
    parts.append(md(["Setting", "Assembly", "Wall time, seconds", "User and system time, seconds", "Maximum resident set size, kB", "The same in GiB"], rows, right=(2, 3, 4, 5)))
    parts.append("#### Wall time of the flank alignments of step E, per setting (16 `minimap2` commands each)\n")
    parts.append(md(["Setting", "What the job printed"], [[f"`{s}`", (work / f"logs/{s}.flanks.seconds.txt").read_text().strip()] for s in SETTINGS]))
    wall, rss, cpu = timing(work / "logs/stepB.prepare-annotation.time")
    parts.append(f"`retrodetector prepare-annotation` of step B: {wall:.2f} seconds of wall time, {rss / 2**20:.2f} GiB maximum resident set size (`provenance/run-logs/stepB.prepare-annotation.time`). **[ran]**\n")
    steps = [line.split() for line in next(work.glob("logs/steps.seconds.*.txt")).read_text().splitlines()]
    parts.append("#### Wall time of each step of the main job\n")
    parts.append(md(["Step", "Seconds"], steps, right=(1,)))
    write("J", parts)


step_d()
step_c()
step_e()
step_f()
step_g()
step_h()
step_i()
step_j()
print("tables written to", out)
