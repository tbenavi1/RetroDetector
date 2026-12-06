#!/usr/bin/env python3
"""Run specification 001: print markdown tables for the report from the collected files.
Usage: make_report_tables.py RUN_DIR COLLECT_DIR
"""
import csv
import sys

run, collect = sys.argv[1], sys.argv[2]


def gib(n):
    return f"{int(n) / 2**30:.2f}"


print("### rule timings\n")
print("| Rule | Threads requested | Start (s after first rule) | Wall time (s) |")
print("|---|---:|---:|---:|")
for r in csv.DictReader(open(f"{run}/rule-timings.tsv"), delimiter="\t"):
    print(f"| `{r['rule']}` | {r['threads']} | {r['start_offset_s']} | {r['wall_s']} |")

print("\n### kept files\n")
print("| Path | Bytes | GiB |")
print("|---|---:|---:|")
total = 0
for line in open(f"{collect}/kept_files.sizes.tsv"):
    size, path = line.rstrip("\n").split("\t")
    total += int(size)
    print(f"| `{path}` | {int(size):,} | {gib(size)} |")
print(f"| Total | {total:,} | {gib(total)} |")

print("\n### directory sizes\n")
print("| Directory | Bytes | GiB |")
print("|---|---:|---:|")
for line in open(f"{collect}/dir_sizes.tsv"):
    size, path = line.rstrip("\n").split("\t")
    print(f"| `{path}` | {int(size):,} | {gib(size)} |")

print("\n### bam counts\n")
print("| Merged BAM | Alignment records (`samtools view -c`) |")
print("|---|---:|")
for line in open(f"{collect}/bam_counts.tsv"):
    n, path = line.rstrip("\n").split("\t")
    print(f"| `{path}` | {int(n):,} |")
print()
for line in open(f"{collect}/bam_counts.other.tsv"):
    n, path = line.rstrip("\n").split("\t")
    print(f"| `{path}` | {int(n):,} |")
