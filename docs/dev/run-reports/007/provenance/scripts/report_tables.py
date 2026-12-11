#!/usr/bin/env python3
"""Run 007: make the tables of the report from the files of the run.

    report_tables.py WORK_DIR CHECKOUT OUT_DIR

Writes one Markdown fragment per part of the report into OUT_DIR. Every number comes from a file
of the run directory or of the checkout (the archived files of run report 005), and each fragment
names the file. Nothing is decided here, and no entry of the panel is judged: the tables of
``panel/`` are counted and listed as the matching script wrote them.
"""

from __future__ import annotations

import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path

work, checkout, out = (Path(p) for p in sys.argv[1:4])
out.mkdir(parents=True, exist_ok=True)
rep5 = checkout / "docs/dev/run-reports/005"
bench = checkout / "docs/dev/benchmarks"
SETTINGS = ("k11_w3", "k13_w5")
ASSEMBLIES = ("ref", "iso1", "a4", "a4old")
PAIRS = [(a, b) for a in ASSEMBLIES for b in ASSEMBLIES if a != b]
STATES = ("occupied", "empty", "with_introns", "unresolved", "unknown")
OUTCOMES = (("verified", "the 65 verified entries"), ("ambiguous", "the 13 ambiguous entries"),
            ("verified_without_the_parents_that_no_list_holds", "the 62 verified entries of the strict reading"))
STRICT_OUT = {"17", "47", "82"}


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


def code(text, lang=""):
    return f"```{lang}\n{str(text).rstrip()}\n```\n"


def n(value):
    return f"{int(value):,}"


def write(name, parts):
    (out / f"{name}.md").write_text("\n".join(parts).rstrip() + "\n")


def beside(new, old):
    return n(new) if new == old else f"{n(new)} ({n(old)})"


# ---------------------------------------------------------------------------------- step B
def step_b():
    parts = ["Rows per setting and assembly, from `rows/SETTING.NAME.summary.json`. Where a number differs from run 005, that of run 005 follows in brackets (the archived `rows/SETTING.NAME.summary.json` of run report 005, its table \"Rows per setting and assembly\" in section 10).\n"]
    rows = []
    for s in SETTINGS:
        for a in ASSEMBLIES:
            d = load(work / f"rows/{s}.{a}.summary.json")
            o = load(rep5 / f"rows/{s}.{a}.summary.json")
            st, ns, os_, ons = d["rows_by_state"], d["rows_by_state_not_set_aside"], o["rows_by_state"], o["rows_by_state_not_set_aside"]
            rows.append([f"`{s}`", f"`{a}`", beside(d["records"], o["records"]), beside(d["alignments"], o["alignments"]), beside(d["rows"], o["rows"]),
                         *(beside(st[k], os_[k]) for k in ("intron_like", "no_intron", "other_gap")),
                         beside(d["junctions_set_aside"], o["junctions_set_aside"]), d["junctions_set_aside_unknown"], beside(d["rows_set_aside"], o["rows_set_aside"]),
                         *(beside(ns[k], ons[k]) for k in ("intron_like", "no_intron", "other_gap")),
                         f"{d['short_exon']} and {d['short_terminal_exon']} ({o['short_exon']} and {o.get('short_terminal_exon', o['short_exon'])})"])
    parts.append(md(["Setting", "Assembly", "Records", "Alignments", "Rows", "`intron_like`", "`no_intron`", "`other_gap`", "Junctions set aside", "Set aside `unknown`", "Rows set aside",
                     "Not set aside: `intron_like`", "Not set aside: `no_intron`", "Not set aside: `other_gap`", "`short_exon` and `short_terminal_exon`"], rows, right=range(2, 14)))
    parts.append("Rows that are set aside, by state: `rows_by_state` minus `rows_by_state_not_set_aside`, with run 005 in brackets where it differs.\n")
    rows = []
    for s in SETTINGS:
        for a in ASSEMBLIES:
            d = load(work / f"rows/{s}.{a}.summary.json")
            o = load(rep5 / f"rows/{s}.{a}.summary.json")
            rows.append([f"`{s}`", f"`{a}`", beside(d["rows_set_aside"], o["rows_set_aside"])]
                        + [beside(d["rows_by_state"][k] - d["rows_by_state_not_set_aside"][k], o["rows_by_state"][k] - o["rows_by_state_not_set_aside"][k]) for k in ("intron_like", "no_intron", "other_gap")]
                        + [beside(d["junctions_with_a_place_without_the_intron_not_set_aside"], o["junctions_with_a_place_without_the_intron_not_set_aside"])])
    parts.append(md(["Setting", "Assembly", "Rows set aside", "`intron_like`", "`no_intron`", "`other_gap`", "Junctions with a `no_intron` row, not set aside"], rows, right=range(2, 7)))
    write("B", parts)


# ---------------------------------------------------------------------------------- step C
def step_c():
    parts = []
    for s in SETTINGS:
        parts.append(f"`control/{s}.ref.tsv`, whole:\n")
        parts.append(code((work / f"control/{s}.ref.tsv").read_text()))
        committed = [line for line in (bench / f"short_exon_rules/{s}.ref.tsv").read_text().splitlines() if line.startswith("22\t20\t")]
        parts.append(f"The line for 22 and 20 of the committed `docs/dev/benchmarks/short_exon_rules/{s}.ref.tsv`:\n")
        parts.append(code("\n".join(committed)))
    write("C", parts)


# ---------------------------------------------------------------------------------- step D
def step_d():
    parts = ["#### D1. Places, places set aside, and flanks written (`logs/SETTING.NAME.places.txt`), beside run 005 (its table E1, from the archived `places/SETTING.NAME.places.tsv`)\n"]
    rows = []
    for s in SETTINGS:
        for a in ASSEMBLIES:
            text = (work / f"logs/{s}.{a}.places.txt").read_text().strip()
            m = re.fullmatch(r"(\d+) places, (\d+) of them set aside, (\d+) flanks written", text)
            new = {r["place_id"]: r for r in table(work / f"places/{s}.{a}.places.tsv")}
            old = {r["place_id"]: r for r in table(rep5 / f"places/{s}.{a}.places.tsv")}
            if len(new) != int(m[1]) or sum(r["set_aside"] != "." for r in new.values()) != int(m[2]):
                raise SystemExit(f"D1: the places table of {s} {a} is not what was printed")
            old_aside = sum(r["set_aside"] != "." for r in old.values())
            newly = sum(new[p]["set_aside"] != "." and old[p]["set_aside"] == "." for p in set(new) & set(old))
            back = sum(new[p]["set_aside"] == "." and old[p]["set_aside"] != "." for p in set(new) & set(old))
            rows.append([f"`{s}`", f"`{a}`", n(m[1]), n(len(old)), n(len(set(new) & set(old))), n(len(set(new) ^ set(old))), n(m[2]), n(old_aside), n(newly), n(back),
                         n(int(m[1]) - int(m[2])), n(len(old) - old_aside), n(m[3])])
    parts.append(md(["Setting", "Assembly", "Places", "Run 005: places", "Same `place_id` in both", "In one only", "Set aside", "Run 005: set aside", "Set aside now and not in run 005",
                     "Set aside in run 005 and not now", "Not set aside", "Run 005: not set aside", "Flanks written"], rows, right=range(2, 13)))

    for s in SETTINGS:
        parts.append(f"#### D2. States, one row per comparison, `{s}` (`alleles/{s}/A.at_B.summary.json`), beside run 005 (its table E2 for `{s}`). Where a number differs, that of run 005 follows in brackets\n")
        rows = []
        for a, b in PAIRS:
            d = load(work / f"alleles/{s}/{a}.at_{b}.summary.json")
            o = load(rep5 / f"alleles/{s}/{a}.at_{b}.summary.json")
            rows.append([f"`{a}`", f"`{b}`", beside(d["places"], o["places"]), beside(d["places_set_aside"], o["places_set_aside"])]
                        + [beside(d["states"][k], o["states"][k]) for k in STATES] + [beside(d["states_not_set_aside"][k], o["states_not_set_aside"][k]) for k in STATES])
        parts.append(md(["Places of", "In", "Places", "Set aside"] + [f"all: `{k}`" for k in STATES] + [f"not set aside: `{k}`" for k in STATES], rows, right=range(2, 14)))

    for s in SETTINGS:
        parts.append(f"#### D3. Reasons for `unresolved` and `unknown`, per comparison, `{s}`, beside run 005 (its table E3 for `{s}`). Where a number differs, that of run 005 follows in brackets\n")
        data = {(a, b): load(work / f"alleles/{s}/{a}.at_{b}.summary.json")["reasons"] for a, b in PAIRS}
        olds = {(a, b): load(rep5 / f"alleles/{s}/{a}.at_{b}.summary.json")["reasons"] for a, b in PAIRS}
        reasons = sorted({k for d in (*data.values(), *olds.values()) for k in d})
        rows = [[f"`{r}`"] + [beside(data[p].get(r, 0), olds[p].get(r, 0)) for p in PAIRS] for r in reasons]
        parts.append(md(["Reason"] + [f"`{a}` in `{b}`" for a, b in PAIRS], rows, right=range(1, 13)))
    parts.append("The reasons count every place, set aside or not, as the `reasons` of the summary files do. **[ran]**\n")

    for s in SETTINGS:
        in_ref = {r["place_id"]: r for r in table(work / f"alleles/{s}/a4.at_ref.alleles.tsv")}
        in_iso = {r["place_id"]: r for r in table(work / f"alleles/{s}/a4.at_iso1.alleles.tsv")}
        old_ref = {r["place_id"]: r for r in table(rep5 / f"alleles/{s}/a4.at_ref.alleles.tsv")}
        old_iso = {r["place_id"]: r for r in table(rep5 / f"alleles/{s}/a4.at_iso1.alleles.tsv")}
        cross = Counter((in_ref[p]["state"], in_iso[p]["state"]) for p in in_ref if in_ref[p]["set_aside"] == ".")
        old = Counter((old_ref[p]["state"], old_iso[p]["state"]) for p in old_ref if old_ref[p]["set_aside"] == ".")
        parts.append(f"#### D4. Places of `a4` that are not set aside: state in `ref` (rows) against state in `iso1` (columns), `{s}`, beside run 005 (its table E4 for `{s}`, counted again from the archived tables). Where a number differs, that of run 005 follows in brackets\n")
        rows = [[f"`{x}`"] + [beside(cross[(x, y)], old[(x, y)]) for y in STATES] + [beside(sum(cross[(x, y)] for y in STATES), sum(old[(x, y)] for y in STATES))] for x in STATES]
        rows.append(["total"] + [beside(sum(cross[(x, y)] for x in STATES), sum(old[(x, y)] for x in STATES)) for y in STATES] + [beside(sum(cross.values()), sum(old.values()))])
        parts.append(md(["In `ref` / in `iso1`"] + [f"`{y}`" for y in STATES] + ["total"], rows, right=range(1, 7)))
        # the states of the places that both runs hold, place by place
        changed = Counter()
        for a, b in PAIRS:
            new_t = {r["place_id"]: r for r in table(work / f"alleles/{s}/{a}.at_{b}.alleles.tsv")}
            old_t = {r["place_id"]: r for r in table(rep5 / f"alleles/{s}/{a}.at_{b}.alleles.tsv")}
            if set(new_t) != set(old_t):
                raise SystemExit(f"D4: the places of {s} {a} at {b} are not those of run 005")
            changed["places"] += len(new_t)
            changed["state"] += sum(new_t[p]["state"] != old_t[p]["state"] for p in new_t)
            changed["reason"] += sum(new_t[p]["reason"] != old_t[p]["reason"] for p in new_t)
            changed["set_aside"] += sum(new_t[p]["set_aside"] != old_t[p]["set_aside"] for p in new_t)
        parts.append(f"Not asked for, `{s}`: over the twelve comparisons, the tables of this run and the archived ones of run 005 hold the same places ({n(changed['places'])} lines). `state` differs on {n(changed['state'])} lines, `reason` on {n(changed['reason'])}, and `set_aside` on {n(changed['set_aside'])}. **[ran]**\n")

    parts.append("#### D5. Places of the two seed settings against each other, places that are not set aside (`compare_places.py --not-set-aside`), beside run 005 (its table E6)\n")
    rows = []
    for a in ASSEMBLIES:
        for label, source in (("this run", work), ("run 005", rep5)):
            d = load(source / f"places/k11_w3_vs_k13_w5.{a}.not_set_aside.json")
            left = d["places_set_aside_left_out"]
            rows.append([f"`{a}`", label, f"{left['first']} and {left['second']}", n(d["places_first"]), n(d["shared_first"]), n(d["only_first"]), n(d["junctions_in_places_only_first"]),
                         n(d["places_second"]), n(d["shared_second"]), n(d["only_second"]), n(d["junctions_in_places_only_second"])])
    parts.append(md(["Assembly", "Run", "Places set aside and left out, `k11_w3` and `k13_w5`", "Places `k11_w3`", "Shared", "Only `k11_w3`", "Junctions in them", "Places `k13_w5`", "Shared", "Only `k13_w5`", "Junctions in them"], rows, right=range(3, 11)))
    parts.append("The four files as they are:\n")
    for a in ASSEMBLIES:
        name = f"places/k11_w3_vs_k13_w5.{a}.not_set_aside.json"
        parts.append(f"`{name}`\n")
        parts.append(code((work / name).read_text(), "json"))
    write("D", parts)


# ---------------------------------------------------------------------------------- step F
def counts_line(block, keys):
    return [n(block.get(k, 0)) for k in keys]


def step_f():
    sums = {s: load(work / f"panel/truth.{s}.summary.json") for s in SETTINGS}
    entries = {s: table(work / f"panel/truth.{s}.entries.tsv") for s in SETTINGS}
    junctions = {s: table(work / f"panel/truth.{s}.junctions.tsv") for s in SETTINGS}
    parts = []
    for s in SETTINGS:
        parts.append(f"`panel/truth.{s}.summary.json`, whole:\n")
        parts.append(code((work / f"panel/truth.{s}.summary.json").read_text(), "json"))
    write("F_summaries", parts)

    parts = ["#### F1. `found_by_a_junction`, the primary endpoint (`panel/truth.SETTING.summary.json`)\n"]
    rows = []
    for key, label in OUTCOMES:
        for s in SETTINGS:
            block = sums[s]["found_by_a_junction"][key]
            total = sum(block.values())
            rows.append([label, f"`{s}`", n(total), *counts_line(block, ("yes", "no", "."))])
    parts.append(md(["Entries", "Setting", "Entries", "`yes`", "`no`", "dot"], rows, right=(2, 3, 4, 5)))
    parts.append("#### F2. `place_at_the_retrogene`, the secondary measure\n")
    results = ("place_of_the_parent", "place_of_another_gene", "place_that_is_set_aside", "no_place")
    rows = []
    for key, label in OUTCOMES:
        for s in SETTINGS:
            block = sums[s]["place_at_the_retrogene"][key]
            rows.append([label, f"`{s}`", n(sum(block.values())), *counts_line(block, results)])
    parts.append(md(["Entries", "Setting", "Entries", *(f"`{r}`" for r in results)], rows, right=(2, 3, 4, 5, 6)))
    parts.append("#### F3. For the entries with a place of the parent: the state of that place in the other assemblies, as counted\n")
    rows = []
    for key, label in OUTCOMES:
        for s in SETTINGS:
            for other in ("iso1", "a4", "a4old"):
                block = dict(sums[s][f"state_in_{other}"][key])
                without = block.pop(".", 0)
                names = sorted(block)
                rows.append([label, f"`{s}`", f"`state_in_{other}`", n(sum(block.values())), ", ".join(f"`{k}` {block[k]}" for k in names) or "none", n(without)])
    parts.append(md(["Entries", "Setting", "Column", "Entries with a place of the parent", "States", "Entries with a dot"], rows, right=(3, 5)))

    parts.append("#### F4. The 185 junctions that the panel shows as a retrocopy (`retrocopy_junctions` of the summary)\n")
    keys = list(sums["k11_w3"]["retrocopy_junctions"])
    within10 = {s: sum(r["junction_shows"] == "retrocopy" and r["result"] == "joined" and int(r["distance"]) <= 10 for r in junctions[s]) for s in SETTINGS}
    rows = []
    for k in keys:
        rows.append([f"`{k}`", *(n(sums[s]["retrocopy_junctions"][k]) for s in SETTINGS)])
        if k == "joined_within_3":
            rows.append(["`joined`, within 10 bases (`distance` of `panel/truth.SETTING.junctions.tsv`)", *(n(within10[s]) for s in SETTINGS)])
    rows.append(["`introns_that_another_gene_has_as_well`", *(n(sums[s]["introns_that_another_gene_has_as_well"]) for s in SETTINGS)])
    parts.append(md(["Count", "`k11_w3`", "`k13_w5`"], rows, right=(1, 2)))
    dist = {s: Counter(int(r["distance"]) for r in junctions[s] if r["junction_shows"] == "retrocopy" and r["result"] == "joined") for s in SETTINGS}
    parts.append("The `distance` of the joined junctions: " + "; ".join(f"`{s}`: " + ", ".join(f"{d} bases {c}" for d, c in sorted(dist[s].items())) for s in SETTINGS) + ". **[ran]**\n")
    parts.append("The 185 junctions by the outcome of their entry and their result, from `panel/truth.SETTING.junctions.tsv`:\n")
    rows = []
    for s in SETTINGS:
        cross = Counter((r["outcome"], r["result"]) for r in junctions[s] if r["junction_shows"] == "retrocopy")
        for (outcome, result), count in sorted(cross.items()):
            rows.append([f"`{s}`", f"`{outcome}`", f"`{result}`", n(count)])
    parts.append(md(["Setting", "Outcome of the entry", "`result`", "Junctions"], rows, right=(3,)))
    for s in SETTINGS:
        listed = [r for r in junctions[s] if r["junction_shows"] == "retrocopy" and r["result"] != "joined" and int(r["joined_rows_of_other_genes"] or 0) > 0]
        parts.append(f"`joined_only_in_a_row_of_another_gene`, `{s}`: {sums[s]['retrocopy_junctions']['joined_only_in_a_row_of_another_gene']}. Junctions that are not `joined` and have a joined row of another gene, listed from the table of junctions: " + (", ".join(r["junction"] for r in listed) or "none") + ". **[ran]**\n")
        under = [r for r in junctions[s] if r["result"] == "intron_only_under_another_gene"]
        parts.append(f"`intron_only_under_another_gene`, `{s}`: {len(under)} junctions" + (": " + ", ".join(r["junction"] for r in under) if under else "") + ". **[ran]**\n")
    parts.append("`other_junctions` as it is:\n")
    rows = []
    for s in SETTINGS:
        rows.append([f"`{s}`", f"`{json.dumps(sums[s]['other_junctions'])}`"])
    parts.append(md(["Setting", "`other_junctions`"], rows))
    header = list(junctions["k11_w3"][0])
    for s in SETTINGS:
        others = [r["junction"] for r in junctions[s] if r["junction_shows"] != "retrocopy" and r["result"] != "no_row"]
        if others != ["36.2", "86.2"]:
            raise SystemExit(f"F: the junctions of {s} that show no retrocopy and have a result are {others}")
    parts.append("In both settings, the junctions that do not show a retrocopy and have another result than `no_row` are 36.2 and 86.2 and no other. **[ran]**\n")
    stretch = [[f"`{s}`", *(r[h] for h in header)] for s in SETTINGS for r in junctions[s] if r["junction"] in ("36.2", "86.2")]
    parts.append("The two junctions over a longer stretch, 36.2 and 86.2, with every column of `panel/truth.SETTING.junctions.tsv`:\n")
    parts.append(md(["Setting", *(f"`{h}`" for h in header)], stretch))
    write("F_counts", parts)

    parts = []
    columns = list(entries["k11_w3"][0])
    for s in SETTINGS:
        missed = [r for r in entries[s] if r["outcome"] == "verified" and r["found_by_a_junction"] != "yes"]
        parts.append(f"#### F5. Verified entries that are not found by a junction, `{s}`: {len(missed)} (`panel/truth.{s}.entries.tsv`, every column)\n")
        parts.append(md([f"`{c}`" for c in columns], [[r[c] for c in columns] for r in missed]))
    for s in SETTINGS:
        without = [r for r in entries[s] if r["outcome"] == "verified" and r["place_at_the_retrogene"] != "place_of_the_parent"]
        found_not = {r["entry"] for r in entries[s] if r["outcome"] == "verified" and r["found_by_a_junction"] != "yes"}
        same = {r["entry"] for r in without} == found_not
        parts.append(f"#### F6. Verified entries without a place of the parent, `{s}`: {len(without)}\n")
        if same:
            parts.append(f"They are the same {len(without)} entries as in the table F5 for `{s}`, so the table is not repeated: " + ", ".join(r["entry"] for r in without) + ". **[ran]**\n")
        else:
            parts.append(md([f"`{c}`" for c in columns], [[r[c] for c in columns] for r in without]))
        cross = Counter((r["found_by_a_junction"], r["place_at_the_retrogene"]) for r in entries[s] if r["outcome"] == "verified")
        parts.append(f"The 65 verified entries by the two measures, `{s}`: " + ", ".join(f"`{a}` and `{b}` {c}" for (a, b), c in sorted(cross.items())) + ". **[ran]**\n")
    first = {r["entry"]: r for r in entries["k11_w3"]}
    second = {r["entry"]: r for r in entries["k13_w5"]}
    differ = [e for e in first if first[e]["found_by_a_junction"] != second[e]["found_by_a_junction"] or first[e]["place_at_the_retrogene"] != second[e]["place_at_the_retrogene"]]
    parts.append(f"#### F7. Entries for which the two seed settings differ in `found_by_a_junction` or in `place_at_the_retrogene`: {len(differ)}\n")
    shown = ("entry", "retrogene_gene_id", "parent_gene_id", "outcome", "junctions_show_retrocopy")
    pair = ("retrocopy_junctions_joined", "retrocopy_junctions_without_a_row", "found_by_a_junction", "place_at_the_retrogene", "genes_of_the_places")
    parts.append(md([*(f"`{c}`" for c in shown), *(f"`k11_w3`: `{c}`" for c in pair), *(f"`k13_w5`: `{c}`" for c in pair)],
                    [[*(first[e][c] for c in shown), *(first[e][c] for c in pair), *(second[e][c] for c in pair)] for e in differ]))
    by_outcome = Counter(first[e]["outcome"] for e in differ)
    kinds = Counter((first[e]["found_by_a_junction"], second[e]["found_by_a_junction"]) for e in differ)
    parts.append("By outcome: " + ", ".join(f"`{k}` {v}" for k, v in sorted(by_outcome.items())) + ". By `found_by_a_junction` in `k11_w3` and in `k13_w5`: " + ", ".join(f"`{a}` and `{b}` {c}" for (a, b), c in sorted(kinds.items())) + ". **[ran]**\n")
    na = Counter((s, r["found_by_a_junction"], r["place_at_the_retrogene"]) for s in SETTINGS for r in entries[s] if r["outcome"] == "not_assessable")
    parts.append("The 19 entries that are not assessable are in no share. As counted: " + "; ".join(f"`{s}`: " + ", ".join(f"`found_by_a_junction` `{a}` with `{b}` {c}" for (t, a, b), c in sorted(na.items()) if t == s) for s in SETTINGS) + ". **[ran]**\n")
    write("F_lists", parts)


# ---------------------------------------------------------------------------------- step G
def step_g():
    s = load(work / "panel/detector.run003.summary.json")
    entries = table(work / "panel/detector.run003.entries.tsv")
    junctions = table(work / "panel/detector.run003.junctions.tsv")
    parts = ["`panel/detector.run003.summary.json`, whole:\n", code((work / "panel/detector.run003.summary.json").read_text(), "json")]
    rows = []
    for key, label in OUTCOMES:
        block = s["parent_detected"][key]
        total = sum(block.values())
        could_not = block.get("intron_not_in_the_junction_table", 0)
        rows.append([label, n(total), n(total - could_not - block.get(".", 0)), n(could_not), n(block.get("yes", 0)), n(block.get("no", 0)), n(block.get(".", 0))])
    parts.append("#### G1. `parent_detected` (`panel/detector.run003.summary.json`)\n")
    parts.append(md(["Entries", "Entries", "The junction table could assess", "`intron_not_in_the_junction_table`", "`parent_detected` `yes`", "`no`", "dot"], rows, right=range(1, 7)))
    parts.append("#### G2. The 185 junctions that the panel shows as a retrocopy\n")
    block = s["retrocopy_junctions"]
    parts.append(md(["Count", "Junctions"], [["all", n(block["all"])], ["`called`", n(block["called"])], ["`support_below_the_minimum`", n(block["support_below_the_minimum"])],
                                             ["`no_support`", n(block["no_support"])], ["`intron_not_in_the_junction_table`", n(block["intron_not_in_the_junction_table"])]], right=(1,)))
    cross = Counter((r["outcome"], r["result"]) for r in junctions if r["junction_shows"] == "retrocopy")
    parts.append("By the outcome of the entry, from `panel/detector.run003.junctions.tsv`:\n")
    parts.append(md(["Outcome of the entry", "`result`", "Junctions"], [[f"`{a}`", f"`{b}`", n(c)] for (a, b), c in sorted(cross.items())], right=(2,)))
    resolved = Counter(r["parent_detected_on_resolved"] for r in entries)
    parts.append(f"`parent_detected_on_resolved` in `panel/detector.run003.entries.tsv`: " + ", ".join(f"{'a dot' if k == '.' else '`' + k + '`'} for {v} entries" for k, v in resolved.items())
                 + f". The summary has `the_table_tells_resolved_support` {json.dumps(s['the_table_tells_resolved_support'])} and no count of it. **[ran]**\n")
    other = Counter(r["other_junctions_called"] for r in entries)
    parts.append("`other_junctions_called` in the table of entries: " + ", ".join(f"{k} for {v} entries" for k, v in sorted(other.items())) + ". **[ran]**\n")
    write("G", parts)


# ---------------------------------------------------------------------------------- step H
def step_h():
    s = load(work / "panel/legacy.run001.summary.json")
    parts = ["`panel/legacy.run001.summary.json`, whole:\n", code((work / "panel/legacy.run001.summary.json").read_text(), "json")]
    results = ("call_at_the_retrogene_of_the_parent", "call_at_the_retrogene_of_another_gene", "parent_called_elsewhere_only", "no_call")
    rows = []
    for key, label in OUTCOMES:
        block = s["call"][key]
        rows.append([label, n(sum(block.values())), *counts_line(block, results)])
    parts.append("#### H1. `call` (`panel/legacy.run001.summary.json`)\n")
    parts.append(md(["Entries", "Entries", *(f"`{r}`" for r in results)], rows, right=range(1, 6)))
    parts.append(md(["Count", "Value"], [["`calls`", n(s["calls"])], ["`calls_on_a_contig_that_the_panel_names`", n(s["calls_on_a_contig_that_the_panel_names"])],
                                         ["`calls_at_a_retrogene_of_the_panel`", n(s["calls_at_a_retrogene_of_the_panel"])]], right=(1,)))
    write("H", parts)


# ---------------------------------------------------------------------------------- step I
def timing(path):
    text = Path(path).read_text()

    def field(name):
        return re.search(rf"{re.escape(name)}: (.*)", text).group(1).strip()

    clock = [float(p) for p in field("Elapsed (wall clock) time (h:mm:ss or m:ss)").split(":")]
    while len(clock) < 3:
        clock.insert(0, 0.0)
    return clock[0] * 3600 + clock[1] * 60 + clock[2], int(field("Maximum resident set size (kbytes)")), float(field("User time (seconds)")) + float(field("System time (seconds)"))


def step_i():
    parts = ["#### Resources of the `assembly_junctions.py` commands of step B (`provenance/run-logs/SETTING.NAME.junctions.time`, from `/usr/bin/time -v`)\n"]
    rows = []
    for s in SETTINGS:
        for a in ASSEMBLIES:
            wall, rss, cpu = timing(work / f"logs/{s}.{a}.junctions.time")
            rows.append([f"`{s}`", f"`{a}`", f"{wall:.2f}", f"{cpu:.2f}", f"{rss:,}", f"{rss / 2**20:.2f}"])
    parts.append(md(["Setting", "Assembly", "Wall time, seconds", "User and system time, seconds", "Maximum resident set size, kB", "The same in GiB"], rows, right=(2, 3, 4, 5)))
    parts.append("#### Wall time of the flank alignments of step D, per setting (16 `minimap2` commands each)\n")
    parts.append(md(["Setting", "What the job printed"], [[f"`{s}`", (work / f"logs/{s}.flanks.seconds.txt").read_text().strip()] for s in SETTINGS]))
    parts.append("#### Wall time of each step, as the two job scripts counted it\n")
    rows = []
    for path in sorted([*work.glob("logs/main.seconds.*.txt"), *work.glob("logs/panel.seconds.*.txt")]):
        for line in path.read_text().splitlines():
            m = re.fullmatch(r"step (\S+): (\d+) seconds", line)
            rows.append([m[1], m[2], f"`provenance/run-logs/{path.name}`"])
    parts.append(md(["Step", "Seconds", "File"], rows, right=(1,)))
    write("I", parts)


step_b()
step_c()
step_d()
step_f()
step_g()
step_h()
step_i()
print("tables written to", out)
