#!/usr/bin/env python3
"""Run specification 003: markdown tables for the report, from the files of the run.

Written by the HPC agent for this run. Standard library only.

    report_tables.py WORK_DIR > report-tables.md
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
PREFIXES = ("ont_run001", "ont_eqx", "hifi_eqx")
CLASSES = (
    "intron_present",
    "intron_deleted",
    "conflicting",
    "unclear",
    "mapped_elsewhere",
    "no_genome_alignment",
    "none",
)


def table(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def seconds(text):
    parts = [float(p) for p in text.split(":")]
    while len(parts) < 3:
        parts.insert(0, 0.0)
    return parts[0] * 3600 + parts[1] * 60 + parts[2]


print("### time and memory\n")
print("| Step | Command | Wall time | Wall time (s) | Maximum resident set size (GiB) | CPU time (s) | Exit status |")
print("|---|---|---:|---:|---:|---:|---:|")
for path in sorted((work / "time").glob("*.txt")):
    text = path.read_text()

    def field(name):
        match = re.search(rf"{re.escape(name)}: (.*)", text)
        return match.group(1).strip() if match else "?"

    command = field("Command being timed").strip('"')
    command = re.sub(r"/scratch/rranallo-benavidez/retrodetector-work/[A-Za-z0-9_./-]*/", "", command)
    command = command.split(" from retrodetector")[0]
    if len(command) > 70:
        command = command[:67] + "..."
    wall = field("Elapsed (wall clock) time (h:mm:ss or m:ss)")
    rss = int(field("Maximum resident set size (kbytes)")) / 2**20
    cpu = float(field("User time (seconds)")) + float(field("System time (seconds)"))
    print(
        f"| {path.stem} | `{command}` | {wall} | {seconds(wall):.0f} | {rss:.2f} | {cpu:.0f} | {field('Exit status')} |"
    )

for prefix in PREFIXES:
    path = work / "reach" / f"{prefix}.summary.json"
    if not path.exists():
        continue
    data = json.loads(path.read_text())
    print(f"\n### reach, {prefix}\n")
    print(f"supporting records {data['supporting_records']:,}, CIGAR strings read {data['cigars_read']:,}\n")
    print("| Group | Junctions with support | Called junctions | Median reach of 15 or less | Still called when only reach over 15 counts | over 20 | over 30 | over 50 |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|")
    for group in ("parent_only", "distant", "none"):
        g = data["groups"].get(group)
        if not g:
            continue
        print(
            f"| `{group}` | {g['junctions_with_support']:,} | {g['called_junctions']:,} | {g['called_with_median_reach_15_or_less']:,} | "
            + " | ".join(f"{g[f'still_called_counting_only_reach_over_{t}']:,}" for t in (15, 20, 30, 50))
            + " |"
        )

for prefix in PREFIXES:
    path = work / "introns" / f"{prefix}.summary.json"
    if not path.exists():
        continue
    data = json.loads(path.read_text())
    print(f"\n### introns, {prefix}\n")
    chosen, mapped = data["chosen_reads"], data["chosen_reads_with_a_mapped_genome_record"]
    print(
        f"chosen_reads {chosen:,}; chosen_reads_with_a_mapped_genome_record {mapped:,} "
        f"({chosen - mapped} without, {100 * (chosen - mapped) / chosen:.4f}%); "
        f"genome_records_of_chosen_reads {data['genome_records_of_chosen_reads']:,}; junctions {data['junctions']:,}\n"
    )
    print("read_junction_pairs: " + ", ".join(f"{k} {v:,}" for k, v in data["read_junction_pairs"].items()) + "\n")
    print("| Group and median reach | Junctions | " + " | ".join(f"`{c}`" for c in CLASSES) + " |")
    print("|---|---:|" + "---:|" * len(CLASSES))
    for where, counts in data["junctions_by_group_reach_and_majority"].items():
        print(f"| {where} | {counts['junctions']:,} | " + " | ".join(f"{counts[c]:,}" for c in CLASSES) + " |")
    print("| all (`junctions_by_majority`) | " + f"{data['junctions']:,} | " + " | ".join(f"{data['junctions_by_majority'][c]:,}" for c in CLASSES) + " |")

# examples: parent_only with long reach, 10 per class that occurs
for prefix in PREFIXES:
    reach_path = work / "reach" / f"{prefix}.junctions.tsv"
    introns_path = work / "introns" / f"{prefix}.junctions.tsv"
    if not (reach_path.exists() and introns_path.exists()):
        continue
    reach = {(r["transcript_id"], r["junction_index"]): r for r in table(reach_path)}
    rows = []
    for row in table(introns_path):
        r = reach[(row["transcript_id"], row["junction_index"])]
        if r["group"] == "parent_only" and float(r["median_reach"]) > 15:
            rows.append((row, r))
    print(f"\n### parent_only with median reach over 15, examples by majority class, {prefix}\n")
    print(f"{len(rows)} junctions. Up to 10 per class, spread evenly over the junctions of the class in file order.\n")
    print("| Majority | Gene | Transcript | Junction | Intron | Molecules | Median reach | Reads examined | present | deleted | conflicting | unclear | elsewhere | no genome alignment |")
    print("|---|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for name in CLASSES:
        members = [pair for pair in rows if pair[0]["majority"] == name]
        if not members:
            continue
        n = len(members)
        picks = sorted({round(i * (n - 1) / 9) for i in range(10)}) if n > 10 else range(n)
        for i in picks:
            row, r = members[i]
            print(
                f"| `{name}` | `{row['gene_id']}` | `{row['transcript_id'].split('mrna_')[-1]}` | {row['junction_index']} | "
                f"`{row['contig']}:{row['intron_start']}-{row['intron_end']}` | {r['molecules']} | {float(r['median_reach']):g} | {row['reads_examined']} | "
                + " | ".join(row[c] for c in CLASSES[:-1])
                + " |"
            )
    genes = Counter()
    for row, r in rows:
        genes[row["majority"]] += 0
    by_class_genes = {name: len({row["gene_id"] for row, _ in rows if row["majority"] == name}) for name in CLASSES}
    print("\nGenes per class: " + ", ".join(f"{k} {v}" for k, v in by_class_genes.items() if v))

# preset comparison
path = work / "presets" / "ont_vs_hifi.json"
if path.exists():
    print("\n### presets/ont_vs_hifi.json\n")
    print("```json")
    print(path.read_text().rstrip())
    print("```")
    for label in ("lost", "gained"):
        rows = table(work / "presets" / f"ont_vs_hifi.{label}.tsv")
        counts = Counter(row["group"] for row in rows)
        print(f"\n`{label}.tsv`: {len(rows)} junctions; by group: " + ", ".join(f"{k} {v}" for k, v in sorted(counts.items())))
    lost = [row for row in table(work / "presets" / "ont_vs_hifi.lost.tsv") if row["group"] == "distant"]
    print(f"\n### distant junctions lost with map-hifi: {len(lost)}\n")
    print("Up to 10, spread evenly over the list in file order.\n")
    print("| Gene | Transcript | Junction | Molecules `ont_eqx` | Median reach `ont_eqx` | Molecules `hifi_eqx` | Called `hifi_eqx` | Median reach `hifi_eqx` |")
    print("|---|---|---:|---:|---:|---:|---|---:|")
    n = len(lost)
    picks = sorted({round(i * (n - 1) / 9) for i in range(10)}) if n > 10 else range(n)
    for i in picks:
        row = lost[i]
        print(
            f"| `{row['gene_id']}` | `{row['transcript_id'].split('mrna_')[-1]}` | {row['junction_index']} | {row['ont_eqx_molecules']} | "
            f"{row['ont_eqx_median_reach']} | {row['hifi_eqx_molecules']} | {row['hifi_eqx_meets_min_support']} | {row['hifi_eqx_median_reach']} |"
        )
    hifi_molecules = Counter()
    for row in lost:
        hifi_molecules["no support" if row["hifi_eqx_molecules"] == "." else row["hifi_eqx_molecules"]] += 1
    print("\nMolecules with `hifi_eqx` among the lost distant junctions: " + ", ".join(f"{k}: {v}" for k, v in sorted(hifi_molecules.items(), key=lambda kv: (kv[0] == "no support", int(kv[0]) if kv[0].isdigit() else 0))))

# mismatches and indel bases in the short stretch
for prefix in ("ont_eqx", "hifi_eqx"):
    path = work / "reach" / f"{prefix}.junctions.tsv"
    if not path.exists():
        continue
    rows = [r for r in table(path) if r["meets_min_support"] == "yes" and float(r["median_reach"]) <= 15]
    print(f"\n### edits in the short stretch, called junctions with median reach of 15 or less, {prefix}\n")
    for column in ("median_mismatches", "median_indel_bases"):
        print(f"`{column}`\n")
        bins = ("0", "0.5 to 1", "1.5 to 2", "2.5 to 3", "3.5 to 5", "over 5")

        def bin_of(value):
            v = float(value)
            if v == 0:
                return bins[0]
            for limit, name in ((1, bins[1]), (2, bins[2]), (3, bins[3]), (5, bins[4])):
                if v <= limit:
                    return name
            return bins[5]

        print("| Group | Junctions | " + " | ".join(bins) + " | Minimum | Quartile 1 | Median | Quartile 3 | Maximum |")
        print("|---|---:|" + "---:|" * (len(bins) + 5))
        for group in ("parent_only", "distant", "none"):
            values = [r[column] for r in rows if r["group"] == group and r[column] != "."]
            if not values:
                continue
            counts = Counter(bin_of(v) for v in values)
            numbers = sorted(float(v) for v in values)
            q = statistics.quantiles(numbers, n=4, method="inclusive") if len(numbers) > 1 else [numbers[0]] * 3
            print(
                f"| `{group}` | {len(values)} | " + " | ".join(str(counts[b]) for b in bins)
                + f" | {numbers[0]:g} | {q[0]:g} | {q[1]:g} | {q[2]:g} | {numbers[-1]:g} |"
            )
        print()
    # both together: junctions with no edit at all in the short stretch
    print("Median edits (mismatches plus indel bases, each a median over molecules):\n")
    print("| Group | Junctions | 0 | over 0 to 1 | over 1 to 2 | over 2 |")
    print("|---|---:|---:|---:|---:|---:|")
    for group in ("parent_only", "distant", "none"):
        values = [float(r["median_mismatches"]) + float(r["median_indel_bases"]) for r in rows if r["group"] == group and r["median_mismatches"] != "."]
        if not values:
            continue
        print(
            f"| `{group}` | {len(values)} | {sum(v == 0 for v in values)} | {sum(0 < v <= 1 for v in values)} | "
            f"{sum(1 < v <= 2 for v in values)} | {sum(v > 2 for v in values)} |"
        )
