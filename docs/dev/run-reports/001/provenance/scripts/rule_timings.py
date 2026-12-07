#!/usr/bin/env python3
"""Per-rule start, end and wall time from a Snakemake log. Usage: rule_timings.py SNAKEMAKE_LOG > rule-timings.tsv"""
import datetime
import re
import sys

ts_re = re.compile(r"^\[(\w{3} \w{3} +\d+ \d\d:\d\d:\d\d \d{4})\]$")
jobs, cur, ts = {}, None, None
for line in open(sys.argv[1], errors="replace"):
    line = line.rstrip("\n")
    m = ts_re.match(line)
    if m:
        ts = datetime.datetime.strptime(m.group(1), "%a %b %d %H:%M:%S %Y")
        continue
    m = re.match(r"^(?:local)?rule (\w+):", line)
    if m and ts:
        cur = {"rule": m.group(1), "start": ts, "threads": 1}
        continue
    m = re.match(r"^\s+jobid: (\d+)", line)
    if m and cur is not None and "jobid" not in cur:
        cur["jobid"] = int(m.group(1))
        jobs[cur["jobid"]] = cur
        continue
    m = re.match(r"^\s+threads: (\d+)", line)
    if m and cur is not None:
        cur["threads"] = int(m.group(1))
        continue
    m = re.match(r"^Finished jobid: (\d+)", line)
    if m and ts:
        jobs[int(m.group(1))]["end"] = ts
t0 = min(j["start"] for j in jobs.values())
print("rule\tjobid\tthreads\tstart\tend\tstart_offset_s\tend_offset_s\twall_s")
for j in sorted(jobs.values(), key=lambda j: (j["start"], j["jobid"])):
    e = j.get("end")
    print(
        j["rule"], j["jobid"], j["threads"], j["start"].isoformat(), e.isoformat() if e else "NA",
        int((j["start"] - t0).total_seconds()), int((e - t0).total_seconds()) if e else "NA",
        int((e - j["start"]).total_seconds()) if e else "NA", sep="\t",
    )
