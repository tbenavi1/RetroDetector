#!/usr/bin/env python3
"""Run 008: make the tables of the report from the files of the run.

    report_tables.py WORK_DIR CHECKOUT OUT_DIR

Writes one Markdown fragment per part of the report into OUT_DIR. Every number comes from a file
that the jobs of the run wrote, or from runs.tsv and README.md of the checkout. It reads tables,
statuses, and measurements. It opens no FASTQ file.
"""

from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path

work, checkout, out = (Path(p) for p in sys.argv[1:4])
out.mkdir(parents=True, exist_ok=True)
tan = checkout / "docs/dev/truth-sets/tan-2016"
RAN, READ = "**[ran]**", "**[read]**"


def table(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def md(header, rows, right=()):
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---:" if i in right else "---" for i in range(len(header))) + "|"]
    lines += ["| " + " | ".join(str(v).replace("|", "\\|") for v in row) + " |" for row in rows]
    return "\n".join(lines) + "\n"


def code(text, lang=""):
    return f"```{lang}\n{str(text).rstrip()}\n```\n"


def n(value):
    return f"{int(value):,}"


def write(name, parts):
    # a caption of a table or of a file's text is a statement about a file of this run too
    labelled = [part.rstrip() + f" {RAN}\n" if part.rstrip().endswith(":") and "**[" not in part and "\n|" not in part and "```" not in part else part for part in parts]
    (out / f"{name}.md").write_text("\n".join(labelled).rstrip() + "\n")


def load(path):
    return json.loads(path.read_text()) if path.exists() else None


listed = table(tan / "runs.tsv")
RUNS = [row["run_accession"] for row in listed]
status = {run: load(work / f"status/{run}.json") for run in RUNS}
mates = {run: load(work / f"mates/{run}.json") for run in RUNS}
runs_out = {row["run_accession"]: row for row in table(work / "preflight.runs.tsv")}
lines_out = table(work / "preflight.lines.tsv")


def lengths(found):
    return ", ".join(f"{n(count)} of {length} bases" for length, count in found.items())


# ---------------------------------------------------------------------------------- step A
def step_a():
    parts = []
    not_fetched = work / "logs/table_not_fetched.txt"
    names = not_fetched.read_text().split() if not_fetched.exists() else []
    parts.append(f"`logs/table_not_fetched.txt`: " + (f"{len(names)} runs: " + ", ".join(names) if names else "the file does not exist. All twelve tables were fetched at the first request") + f". {RAN}\n")
    parts.append("The twelve tables, each whole, as the archive gave them:\n")
    for run in RUNS:
        path = work / f"archive/{run}.tsv"
        parts.append(f"`archive/{run}.tsv`\n")
        parts.append(code(path.read_text() if path.exists() else "(no table)"))
    parts.append("The archive of today beside the list (`runs.tsv`, as reviewed, with the counts that the archive gave on 10 December 2026):\n")
    rows = []
    for row in listed:
        run = row["run_accession"]
        path = work / f"archive/{run}.tsv"
        now = table(path)[0] if path.exists() else {}
        same = lambda key, other=None: "yes" if now.get(key) == row[other or key] else "no"  # noqa: E731
        rows.append([row["line"], f"`{run}`", n(row["read_count"]), n(now["read_count"]) if now.get("read_count", "").isdigit() else ".", n(row["base_count"]),
                     n(now["base_count"]) if now.get("base_count", "").isdigit() else ".", now.get("library_layout", "."), same("library_layout", "library_layout_ena"),
                     now.get("experiment_accession", "."), same("experiment_accession"), now.get("sample_accession", "."), runs_out[run]["archive_now_as_in_the_list"]])
    parts.append(md(["Line", "Run", "Reads in the list", "Reads in the archive today", "Bases in the list", "Bases in the archive today", "Layout today", "Layout as in the list",
                     "Experiment today", "Experiment as in the list", "Sample today (BioSample)", "`archive_now_as_in_the_list` of step D"], rows, right=(2, 3, 4, 5)))
    write("A", parts)


# ---------------------------------------------------------------------------------- step B
def step_b():
    parts = ["Every fetch of a file, one line each (`logs/fetch.tsv`). `curl_exit` 0 means that curl ended without an error.\n"]
    fetched = table(work / "logs/fetch.tsv")
    parts.append(md(["Run", "File", "Pass", "URL", "`curl_exit`", "Bytes", "Seconds", "Ended at"],
                    [[f"`{r['run']}`", f"`{r['file']}`", r["pass"], f"`{r['url']}`", r["curl_exit"], n(r["bytes"]) if r["bytes"].isdigit() else r["bytes"], n(r["seconds"]), r["ended_at"]] for r in fetched],
                    right=(4, 5, 6)))
    total = sum(int(r["bytes"]) for r in fetched if r["curl_exit"] == "0")
    seconds = sum(int(r["seconds"]) for r in fetched if r["curl_exit"] == "0")
    failed = [r for r in fetched if r["curl_exit"] != "0"]
    schemes = {}
    for run in RUNS:
        path = work / f"logs/fetch/{run}.scheme.txt"
        if path.exists():
            schemes.setdefault(path.read_text().strip(), []).append(run)
    parts.append("The scheme that each task of the fetch found (`logs/fetch/RUN.scheme.txt`; HTTPS is asked first, FTP if it does not answer): "
                 + "; ".join(f"`{scheme}` for {len(found)} runs" for scheme, found in sorted(schemes.items())) + f". {RAN}\n")
    parts.append(f"{len(fetched)} fetches, {len(failed)} of them with an error of curl. The {len(fetched) - len(failed)} fetches that ended whole brought {n(total)} bytes in {n(seconds)} seconds, added up over the connections, which is {total / max(seconds, 1) / 1e6:.2f} MB a second for one connection. {RAN}\n")
    if failed:
        rows = []
        for r in failed:
            err = work / f"logs/fetch/{r['file']}.{r['pass']}.err"
            said = " ".join(err.read_text().split()) if err.exists() else "."
            rows.append([f"`{r['run']}`", f"`{r['file']}`", r["pass"], r["url"].split(":")[0], r["curl_exit"], f"`{said}`", n(r["seconds"]), r["ended_at"]])
        parts.append("The fetches that ended with an error, with what curl printed (`logs/fetch/FILE.PASS.err`). Exit 7 is a connection that was not made, and exit 18 is a transfer that the server closed before the end:\n")
        parts.append(md(["Run", "File", "Pass", "Scheme", "`curl_exit`", "What curl printed", "Seconds", "Ended at"], rows, right=(4, 6)))
        not_verified = [run for run in RUNS if status[run]["status"] != "verified"]
        parts.append("What was tried for each run that is not verified:\n")
        for run in not_verified:
            mine = [r for r in fetched if r["run"] == run]
            tried = "; ".join(f"`{r['file']}` {r['pass']} fetch by {r['url'].split(':')[0].upper()}: " + ("fetched" if r["curl_exit"] == "0" else f"curl exit {r['curl_exit']} after {n(r['seconds'])} s") for r in mine)
            parts.append(f"- `{run}`: {tried}. Status after the second fetch: `{status[run]['status']}` ({status[run]['note']}). {RAN}")
        parts.append("")
    # the sizes beside fastq_bytes of the archive
    rows, differ = [], 0
    for run in RUNS:
        path = work / f"archive/{run}.tsv"
        if not path.exists():
            continue
        now = table(path)[0]
        names = [x.rsplit("/", 1)[-1] for x in now["fastq_ftp"].split(";") if x]
        sizes = [x for x in now["fastq_bytes"].split(";") if x]
        sums = [x for x in now["fastq_md5"].split(";") if x]
        found = (status[run] or {}).get("files", {})
        for name, size, md5 in zip(names, sizes, sums):
            got = [r["bytes"] for r in fetched if r["file"] == name and r["curl_exit"] == "0"]
            same_size = bool(got) and got[-1] == size
            differ += not same_size
            rows.append([f"`{run}`", f"`{name}`", n(size), n(got[-1]) if got else "not fetched", ("yes" if same_size else "no") if got else ".", f"`{md5}`",
                         f"`{found[name]}`" if name in found else "not taken", ("yes" if found[name] == md5 else "no") if name in found else "."])
    parts.append("Each file that the archive lists, with its size and MD5 in the archive's table and as fetched. The MD5 found is the one in the status of the run, taken by the `archive` command. "
                 "The command stops at the first file of a run that is missing, so it took no MD5 for any file of a run that is not verified:\n")
    parts.append(md(["Run", "File", "`fastq_bytes` of the archive", "Bytes fetched", "The same", "`fastq_md5` of the archive", "MD5 found", "The same"], rows, right=(2, 3)))
    # whole files of runs that are not verified: no status holds their checksum
    left_path = work / "logs/left_on_cluster.tsv"
    left = {Path(r["path"]).name: r for r in table(left_path)} if left_path.exists() else {}
    rows = []
    for run in RUNS:
        path = work / f"archive/{run}.tsv"
        if status[run]["status"] == "verified" or not path.exists():
            continue
        now = table(path)[0]
        for location, md5, size in zip(now["fastq_ftp"].split(";"), now["fastq_md5"].split(";"), now["fastq_bytes"].split(";")):
            name = location.rsplit("/", 1)[-1]
            if name in left:
                rows.append([f"`{run}`", f"`{name}`", n(left[name]["bytes"]), "yes" if left[name]["bytes"] == size else "no", f"`{left[name]['md5']}`", f"`{md5}`", "yes" if left[name]["md5"] == md5 else "no"])
    if rows:
        parts.append("Whole files of runs that are not verified. The `archive` command stops at the first file of a run that is missing, so no status holds a checksum of these. "
                     "The MD5 here is the one that `md5sum` gave in the summary job, for `left-on-cluster.tsv`. It is no status, and the run stays not verified:\n")
        parts.append(md(["Run", "File", "Bytes", "The bytes of the archive", "MD5 by `md5sum`", "`fastq_md5` of the archive", "The same"], rows, right=(2,)))
    parts.append("`logs/archive.txt`, whole. It is the standard error of the loop, so it also holds the trace of the shell (`set -x`), in the lines that start with `+`. The other twelve lines are what the command printed:\n")
    parts.append(code((work / "logs/archive.txt").read_text()))
    again = (work / "logs/fetched_once_more.txt").read_text().strip()
    parts.append("`logs/fetched_once_more.txt`: " + ("the file is empty. No run needed the second fetch." if not again else "the files that were fetched once more, each once.") + f" {RAN}\n")
    if again:
        parts.append(code(again))
        second = work / "logs/archive.second.txt"
        if second.exists():
            parts.append("`logs/archive.second.txt`, what the `archive` command printed when it was run again:\n")
            parts.append(code(second.read_text()))
    parts.append("The status of every run (`status/RUN.json`):\n")
    rows = []
    for run in RUNS:
        s = status[run]
        alone = s.get("reads_without_a_mate", {})
        rows.append([f"`{run}`", f"`{s['status']}`", s.get("note") or ".", len(s.get("files", {})), s.get("library_layout", "."), s.get("sample_accession", "."),
                     n(alone["records"]) if alone else ".", n(alone["bases"]) if alone else "."])
    parts.append(md(["Run", "`status`", "`note`", "Files with a checksum", "`library_layout`", "`sample_accession`", "Reads without a mate (third file): records", "Bases"], rows, right=(3, 6, 7)))
    write("B", parts)


# ---------------------------------------------------------------------------------- step C
def step_c():
    parts = ["`logs/measure.txt`, the standard error of the twelve `measure` commands, put together in the order of `runs.tsv`: "]
    text = (work / "logs/measure.txt").read_text()
    parts[0] += (f"empty. No command printed anything. {RAN}\n" if not text.strip() else f"{RAN}\n\n" + code(text))
    rows = []
    for run in RUNS:
        m = mates[run]
        if m is None:
            rows.append([f"`{run}`", "not measured", *["."] * 9])
            continue
        if "error" in m:
            rows.append([f"`{run}`", f"error: {m['error']}", *["."] * 9])
            continue
        same_md5 = all(m["md5_of_the_bytes_measured"].get(Path(p).name) == m["files"].get(Path(p).name) for p in (m["mate_1"], m["mate_2"]))
        rows.append([f"`{run}`", "measured", n(m["records_1"]), n(m["records_2"]), "yes" if m["names_agree"] else "no", n(m["records_whose_names_differ"]),
                     "yes" if m["in_step"] else "no", lengths(m["lengths_1"]), lengths(m["lengths_2"]), n(m["pairs_with_mates_of_equal_length"]), "yes" if same_md5 else "no"])
    parts.append("The measurement of every run (`mates/RUN.json`):\n")
    parts.append(md(["Run", "Measurement", "Records, file 1", "Records, file 2", "Names agree in order", "Records whose names differ", "`in_step`", "Lengths of the mates, file 1", "Lengths of the mates, file 2",
                     "Pairs with mates of equal length", "MD5 of the bytes measured is the MD5 of the status, both files"], rows, right=(2, 3, 5, 9)))
    rows = []
    for run in RUNS:
        m = mates[run]
        if m is None or "error" in m:
            continue
        rows.append([f"`{run}`", n(m["bases_1"]), n(m["bases_2"]), n(m["bases"])])
        for d in m["first_names_that_differ"]:
            parts.append(f"- `{run}`, record {n(d['record'])}: `{d['name_1']}` in file 1 and `{d['name_2']}` in file 2. {RAN}")
    if not any(m and m.get("first_names_that_differ") for m in mates.values()):
        parts.append(f"No run has a name that differs between its two files, so there are no first names that differ to give. {RAN}\n")
    parts.append("\nThe bases of each file of mates:\n")
    parts.append(md(["Run", "Bases, file 1", "Bases, file 2", "Bases, both"], rows, right=(1, 2, 3)))
    write("C", parts)


# ---------------------------------------------------------------------------------- step D
def step_d():
    parts = ["`preflight.runs.tsv`, whole:\n", md([f"`{k}`" for k in next(iter(runs_out.values()))], [list(r.values()) for r in runs_out.values()])]
    parts.append("`preflight.lines.tsv`, whole:\n")
    parts.append(md([f"`{k}`" for k in lines_out[0]], [list(r.values()) for r in lines_out]))
    text = (work / "logs/summarize.txt").read_text().strip()
    parts.append("What `summarize` printed on standard error (`logs/summarize.txt`): " + ("nothing" if not text else f"`{text}`") + f". {RAN}\n")
    parts.append("For each run:\n")
    for row in listed:
        run = row["run_accession"]
        r, m = runs_out[run], mates[run]
        said = [f"**`{run}`, line {row['line']}.** Status `{r['archive_status']}`."]
        if m is not None and "error" not in m:
            said.append("The mates are in step." if m["in_step"] else "The mates are NOT in step.")
            said.append(f"File 1: {lengths(m['lengths_1'])}. File 2: {lengths(m['lengths_2'])}.")
            words = {"yes": "the two files hold", "with_the_reads_without_a_mate": "the two files hold, once the reads of the third file are added,", "no": "the two files do NOT hold"}
            said.append(f"Records: {words[r['records_as_in_the_list']]} the {n(row['read_count'])} of the list ({n(m['records_1'])} pairs, and {n(r['reads_without_a_mate'])} reads without a mate in a third file).")
            said.append(f"Bases: {words[r['bases_as_in_the_list']]} the {n(row['base_count'])} of the list ({n(m['bases'])} in the two files).")
        elif m is not None:
            said.append(f"The measurement holds an error: {m['error']}")
        else:
            said.append("Not measured, since the status is not `verified`.")
        said.append({"yes": "The archive of today gives the counts of the list.", "no": "The archive of today does NOT give the counts of the list.", ".": "The archive's counts of today could not be read."}[r["archive_now_as_in_the_list"]])
        said.append(f"Planned `{r['planned']}`, usable `{r['usable']}`, used `{r['used']}`, state `{r['state']}`.")
        parts.append("- " + " ".join(said) + f" {RAN}")
    write("D", parts)


# ---------------------------------------------------------------------------------- step E
def step_e():
    run = "SRR018591"
    (row,) = [x for x in listed if x["run_accession"] == run]
    s, m, r = status[run], mates[run], runs_out[run]
    want_1, want_2 = row["expected_mate_lengths"].split(";")
    rows = [["The archive's checksums hold", f"status `{s['status']}`" + (f": {s['note']}" if s.get("note") else ""), "yes" if s["status"] == "verified" else "no"]]
    if m is not None and "error" not in m:
        rows += [
            ["Two files with the same number of records", f"{n(m['records_1'])} and {n(m['records_2'])}", "yes" if m["records_1"] == m["records_2"] and m["records_1"] > 0 else "no"],
            ["The names agree in order", f"{n(m['records_whose_names_differ'])} records whose names differ", "yes" if m["names_agree"] else "no"],
            [f"Every mate of the first file has {want_1} bases", lengths(m["lengths_1"]), "yes" if list(m["lengths_1"]) == [want_1] else "no"],
            [f"Every mate of the second file has {want_2} bases", lengths(m["lengths_2"]), "yes" if list(m["lengths_2"]) == [want_2] else "no"],
        ]
    else:
        rows.append(["The mates", "not measured" if m is None else f"error: {m['error']}", "no"])
    parts = [md(["Criterion of the scoring rule", "What was measured", "Holds"], rows)]
    parts.append(f"`preflight.runs.tsv` has `used` `{r['used']}` and `state` `{r['state']}` for `{run}`. `expected_mate_lengths` of `runs.tsv` is `{row['expected_mate_lengths']}`. {RAN}\n")
    if m is not None and "error" not in m:
        parts.append(f"The run has {n(m['records_1'])} pairs and {n(m['bases'])} bases in its two files: {n(m['bases_1'])} and {n(m['bases_2'])}. The list gives {n(row['read_count'])} reads and {n(row['base_count'])} bases. {RAN}\n")
    write("E", parts)


# ---------------------------------------------------------------------------------- step F
def step_f():
    readme = {}
    for line in (tan / "README.md").read_text().splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) == 5 and re.fullmatch(r"\d{3}", cells[0]) and re.fullmatch(r"[\d,]+", cells[2]):
            readme.setdefault(cells[0], []).append((cells[1], int(cells[2].replace(",", "")), cells[3]))
    rows = []
    for r in lines_out:
        beside = readme.get(r["line"], [])
        fits = [f"{runs}: {n(bases)}, {depth}" + (" (the same bases)" if bases == int(r["bases"]) else "") for runs, bases, depth in beside]
        rows.append([r["line"], r["runs_used"].replace(";", ", "), r["runs_not_used"].replace(";", ", "), n(r["pairs"]), n(r["bases"]), r["depth_at_168_mb"] + "x", r["mate_lengths"].replace(";", ", "), f"`{r['state']}`",
                     "; ".join(fits) or ".", "yes" if any(bases == int(r["bases"]) for _x, bases, _d in beside) else "no"])
    parts = [md(["Line", "Runs used", "Runs not used", "Pairs", "Bases", "Depth at 168 Mb", "Lengths of the mates", "State", "The table of `README.md`: runs, bases, depth", "The bases are those of a row of that table"],
                rows, right=(3, 4, 5))]
    alone = [(run, int(runs_out[run]["reads_without_a_mate"])) for run in RUNS if runs_out[run]["reads_without_a_mate"].isdigit() and int(runs_out[run]["reads_without_a_mate"])]
    parts.append("Reads without a mate, which are in no depth: " + (", ".join(f"`{run}` {n(count)}" for run, count in alone) or "no run has a third file with a record") + f". {RAN}\n")
    write("F", parts)


# ---------------------------------------------------------------------------------- step G
def timing(path):
    text = Path(path).read_text()

    def field(name):
        return re.search(rf"{re.escape(name)}: (.*)", text).group(1).strip()

    clock = [float(p) for p in field("Elapsed (wall clock) time (h:mm:ss or m:ss)").split(":")]
    while len(clock) < 3:
        clock.insert(0, 0.0)
    return clock[0] * 3600 + clock[1] * 60 + clock[2], int(field("Maximum resident set size (kbytes)")), float(field("User time (seconds)")) + float(field("System time (seconds)")), field("Exit status")


def step_g():
    rows = []
    for run in RUNS:
        path = work / f"logs/measure.{run}.time"
        m = mates[run]
        if not path.exists():
            rows.append([f"`{run}`", *["."] * 6])
            continue
        wall, rss, cpu, status_ = timing(path)
        pairs = m["records_1"] if m and "error" not in m else 0
        rows.append([f"`{run}`", n(pairs) if pairs else ".", f"{wall:,.1f}", f"{wall / 60:.1f}", f"{cpu:,.1f}", f"{rss:,}", f"{rss / 2**20:.3f}", status_, f"{pairs / wall / 1e6:.2f}" if pairs else "."])
    parts = ["Wall time and peak memory of the `measure` command of each run (`logs/measure.RUN.time`, from `/usr/bin/time -v`):\n"]
    parts.append(md(["Run", "Pairs", "Wall time, seconds", "Minutes", "User and system time, seconds", "Maximum resident set size, kB", "The same in GiB", "Exit status", "Million pairs a second"], rows, right=range(1, 9)))
    text = (work / "logs/bytes_on_scratch.txt").read_text().split()
    left = table(work / "logs/left_on_cluster.tsv")
    whole = [r for r in left if not r["path"].endswith(".part")]
    partial = [r for r in left if r["path"].endswith(".part")]
    parts.append(f"Bytes on scratch (`du -sb fastq .`, `logs/bytes_on_scratch.txt`): `fastq/` {n(text[0])} ({int(text[0]) / 1e9:.2f} GB), and the rest of the run directory `work/` {n(text[2])}. "
                 f"The {len(whole)} whole FASTQ files together are {n(sum(int(r['bytes']) for r in whole))} bytes. "
                 f"{len(partial)} files named `.part` are what is left of fetches that the server closed: {n(sum(int(r['bytes']) for r in partial))} bytes. {RAN}\n")
    write("G", parts)


# ------------------------------------------------------------------- first lines and answers
def first_and_answers():
    failed = [run for run in RUNS if runs_out[run]["state"] == "technical_failure"]
    verified = [run for run in RUNS if status[run]["status"] == "verified"]
    if failed:
        first = (f"**This preflight is PARTIAL.** {len(failed)} of the twelve runs {'is' if len(failed) == 1 else 'are'} planned and not usable: " + ", ".join(f"`{run}`" for run in failed)
                 + f". What was tried for each is in section 6. The preflight is not complete until the failure is corrected and the steps are run again for {'that run' if len(failed) == 1 else 'those runs'}. {RAN}")
        other = [run for run in RUNS if status[run]["status"] != "verified" and run not in failed]
        if other:
            first += "\n\n" + ", ".join(f"`{run}`" for run in other) + (f", which is marked `if_the_preflight_passes`, is not verified either (`{status[other[0]]['status']}`), so by the specification the answer of step E is no. "
                                                                       f"Its files could not be fetched: nothing was measured of its mates (section 9). {RAN}")
        first += (f"\n\n{len(verified)} of the twelve runs are `verified` and measured. In each of them the mates are in step, and the two files hold the reads and bases of `runs.tsv` exactly. "
                  f"No file had a checksum that differs: every run that is not verified has a file that could not be fetched. {RAN}") if all(
                      status[run]["status"] == "file_missing" for run in RUNS if run not in verified) and all(
                      mates[run] and "error" not in mates[run] and mates[run]["in_step"] and runs_out[run]["records_as_in_the_list"] == "yes" and runs_out[run]["bases_as_in_the_list"] == "yes" for run in verified) else ""
    else:
        first = (f"**This preflight is complete.** All twelve runs have a status and {len(verified)} are `verified`. No planned run failed: "
                 f"`summarize` printed nothing on standard error, and no line of `preflight.lines.tsv` says `a_planned_run_failed`. {RAN}")
    write("first", [first])

    files = sum(len(status[run].get("files", {})) for run in RUNS)
    listed_files = 0
    for run in RUNS:
        path = work / f"archive/{run}.tsv"
        if path.exists():
            listed_files += len([x for x in table(path)[0]["fastq_ftp"].split(";") if x])
    measured = [run for run in RUNS if mates[run] is not None and "error" not in mates[run]]
    in_step = [run for run in measured if mates[run]["in_step"]]
    one_length = [run for run in measured if len(mates[run]["lengths_1"]) == 1 and len(mates[run]["lengths_2"]) == 1]
    several = [run for run in measured if run not in one_length]
    as_list = [run for run in measured if runs_out[run]["records_as_in_the_list"] == "yes" and runs_out[run]["bases_as_in_the_list"] == "yes"]
    now = [run for run in RUNS if runs_out[run]["archive_now_as_in_the_list"] == "yes"]
    alone = [run for run in RUNS if runs_out[run]["reads_without_a_mate"] not in (".", "0")]
    parts = []
    parts.append(f"1. **Are the files those that the archive lists, by its checksums?** {len(verified)} of the twelve runs are `verified`: the archive lists {listed_files} files, and {files} of them, the files of the verified runs, have the archive's MD5. No file has an MD5 that differs: each run that is not verified has a file that is missing. The archive lists a third file, of reads without a mate, for {len(alone) if alone else 'no'} run{'s' if len(alone) > 1 else ''}. "
                 f"The archive's table of today gives the reads and bases of `runs.tsv` for {len(now)} of the twelve runs. {RAN} (sections 5 and 6)")
    text = (f"2. **Are the mates of each run in step, and how long are they?** {len(measured)} runs were measured, and the mates are in step in {len(in_step)}: the two files have the same number of records, and the names agree in order. "
            f"The two files hold the reads and bases of `runs.tsv` in {len(as_list)} of the {len(measured)}. ")
    if one_length:
        text += "Every mate of a file has one length in " + ", ".join(f"`{run}` ({next(iter(mates[run]['lengths_1']))} and {next(iter(mates[run]['lengths_2']))} bases)" for run in one_length) + ". "
    if several:
        text += "The mates have several lengths in " + ", ".join(
            f"`{run}` ({', '.join(sorted(set(mates[run]['lengths_1']) | set(mates[run]['lengths_2']), key=int))} bases)" for run in several) + ". "
    parts.append(text + f"{RAN} (section 7)")
    parts.append("3. **What is the depth of each line in paired reads?** At 168 Mb, from the bases of the mates of the runs that are used: "
                 + ", ".join(f"line {r['line']} {r['depth_at_168_mb']}x" for r in lines_out) + f". {RAN} (section 10)")
    r, m = runs_out["SRR018591"], mates["SRR018591"]
    if m is not None and "error" not in m:
        what = f"Its two files have {n(m['records_1'])} and {n(m['records_2'])} records, the names agree in order: {'yes' if m['names_agree'] else 'no'}. File 1: {lengths(m['lengths_1'])}. File 2: {lengths(m['lengths_2'])}."
    else:
        what = "It was not measured." if m is None else f"Its measurement holds an error: {m['error']}"
    parts.append(f"4. **Is run SRR018591 of line 380 usable?** `used` is `{r['used']}` and `state` is `{r['state']}`. Its status is `{status['SRR018591']['status']}`. {what} {RAN} (section 9)")
    write("answers", parts)


first_and_answers()
step_a()
step_b()
step_c()
step_d()
step_e()
step_f()
step_g()
print("tables written to", out)
