#!/usr/bin/env python3
"""Run 008: make the tables of the report from the files of the run.

    report_tables.py WORK_DIR CHECKOUT OUT_DIR

Writes one Markdown fragment per part of the report into OUT_DIR. Every number comes from a file
that the jobs of the run wrote, or from runs.tsv and README.md of the checkout. It reads tables,
statuses, and measurements. It opens no FASTQ file.

The run had five parts, and the folders of WORK_DIR hold the statuses, measurements, tables, and
logs as they were after each:

    WORK_DIR/first-pass             after the first pass, which the partial report gave (commit 61ad68f)
    WORK_DIR/after-correction       after the correction of five runs
    WORK_DIR/after-first-refetch    after the first file was fetched again from its first byte
    WORK_DIR/after-second-refetch   after the second file was fetched again from its first byte
    WORK_DIR itself                 now, after that file was put together from its two copies

The fragments B, "correction", "refetch", "first", and "changes" read the earlier states, and the
other fragments read the last. The version of this script that made the partial report is
provenance/report/report_tables.partial-report.py.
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
# the first pass
FP = work / "first-pass"
fp_status = {run: load(FP / f"status/{run}.json") for run in RUNS}
fp_runs = {row["run_accession"]: row for row in table(FP / "preflight.runs.tsv")}
fp_lines = table(FP / "preflight.lines.tsv")
CORRECTED = [run for run in RUNS if (work / f"logs/status-before-correction/{run}.json").exists()]
# after the correction, before the file that was fetched again from its first byte
AC = work / "after-correction"
ac_status = {run: load(AC / f"status/{run}.json") for run in RUNS}
ac_runs = {row["run_accession"]: row for row in table(AC / "preflight.runs.tsv")}
ac_lines = table(AC / "preflight.lines.tsv")
# after the first file that was fetched again from its first byte, before the second
AF = work / "after-first-refetch"
af_status = {run: load(AF / f"status/{run}.json") for run in RUNS}
af_runs = {row["run_accession"]: row for row in table(AF / "preflight.runs.tsv")}
af_lines = table(AF / "preflight.lines.tsv")
# the runs with a file that was fetched again from its first byte, in the order in which the archive command was run again for them
REFETCHED = sorted((p.name[: -len(".archive.txt")] for p in (work / "logs/refetch").glob("*.archive.txt")), key=lambda run: (work / f"logs/refetch/{run}.archive.txt").stat().st_mtime)
# after the second file that was fetched again from its first byte, before it was put together from its two copies
AS = work / "after-second-refetch"
as_status = {run: load(AS / f"status/{run}.json") for run in RUNS}
as_runs = {row["run_accession"]: row for row in table(AS / "preflight.runs.tsv")}
as_lines = table(AS / "preflight.lines.tsv")
STATES = [("first pass", FP, fp_status, fp_runs, fp_lines), ("after the correction", AC, ac_status, ac_runs, ac_lines),
          ("after the first file fetched again", AF, af_status, af_runs, af_lines), ("after the second file fetched again", AS, as_status, as_runs, as_lines),
          ("now", work, status, runs_out, lines_out)]
REPAIRED = sorted(p.name[: -len(".patched.tsv")] for p in (work / "logs/repair").glob("*.patched.tsv")) if (work / "logs/repair").exists() else []
WORDS = {"0": "ended without an error", "7": "a connection that was not made", "18": "a transfer that the server closed before the end",
         "28": "a transfer slower than 1,000 bytes a second for 300 seconds, or a connection that took too long",
         "36": "a part from which the transfer could not go on", "56": "a connection that failed while receiving"}


def files_of(run):
    """(name, md5, size) of each file that the archive's table lists for the run."""
    now = table(work / f"archive/{run}.tsv")[0]
    return [(location.rsplit("/", 1)[-1], md5, size) for location, md5, size in zip(now["fastq_ftp"].split(";"), now["fastq_md5"].split(";"), now["fastq_bytes"].split(";")) if location]


def how_ended(rows, scheme, code):
    counts = {}
    for row in rows:
        counts[(row[scheme], row[code])] = counts.get((row[scheme], row[code]), 0) + 1
    return ", ".join(f"{count} by {s.upper()} with curl exit {c}" for (s, c), count in sorted(counts.items())) or "."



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
    fetched = table(FP / "logs/fetch.tsv")
    parts.append(md(["Run", "File", "Pass", "URL", "`curl_exit`", "Bytes", "Seconds", "Ended at"],
                    [[f"`{r['run']}`", f"`{r['file']}`", r["pass"], f"`{r['url']}`", r["curl_exit"], n(r["bytes"]) if r["bytes"].isdigit() else r["bytes"], n(r["seconds"]), r["ended_at"]] for r in fetched],
                    right=(4, 5, 6)))
    total = sum(int(r["bytes"]) for r in fetched if r["curl_exit"] == "0")
    seconds = sum(int(r["seconds"]) for r in fetched if r["curl_exit"] == "0")
    failed = [r for r in fetched if r["curl_exit"] != "0"]
    schemes = {}
    for run in RUNS:
        path = FP / f"logs/fetch/{run}.scheme.txt"
        if path.exists():
            schemes.setdefault(path.read_text().strip(), []).append(run)
    parts.append("The scheme that each task of the fetch found (`logs/fetch/RUN.scheme.txt`; HTTPS is asked first, FTP if it does not answer): "
                 + "; ".join(f"`{scheme}` for {len(found)} runs" for scheme, found in sorted(schemes.items())) + f". {RAN}\n")
    parts.append(f"{len(fetched)} fetches, {len(failed)} of them with an error of curl. The {len(fetched) - len(failed)} fetches that ended whole brought {n(total)} bytes in {n(seconds)} seconds, added up over the connections, which is {total / max(seconds, 1) / 1e6:.2f} MB a second for one connection. {RAN}\n")
    if failed:
        rows = []
        for r in failed:
            err = FP / f"logs/fetch/{r['file']}.{r['pass']}.err"
            said = " ".join(err.read_text().split()) if err.exists() else "."
            rows.append([f"`{r['run']}`", f"`{r['file']}`", r["pass"], r["url"].split(":")[0], r["curl_exit"], f"`{said}`", n(r["seconds"]), r["ended_at"]])
        parts.append("The fetches that ended with an error, with what curl printed (`logs/fetch/FILE.PASS.err`). Exit 7 is a connection that was not made, and exit 18 is a transfer that the server closed before the end:\n")
        parts.append(md(["Run", "File", "Pass", "Scheme", "`curl_exit`", "What curl printed", "Seconds", "Ended at"], rows, right=(4, 6)))
        not_verified = [run for run in RUNS if fp_status[run]["status"] != "verified"]
        parts.append("What was tried in the first pass for each run that was then not verified:\n")
        for run in not_verified:
            mine = [r for r in fetched if r["run"] == run]
            tried = "; ".join(f"`{r['file']}` {r['pass']} fetch by {r['url'].split(':')[0].upper()}: " + ("fetched" if r["curl_exit"] == "0" else f"curl exit {r['curl_exit']} after {n(r['seconds'])} s") for r in mine)
            parts.append(f"- `{run}`: {tried}. Status after the second fetch: `{fp_status[run]['status']}` ({fp_status[run]['note']}). {RAN}")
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
        found = (fp_status[run] or {}).get("files", {})
        for name, size, md5 in zip(names, sizes, sums):
            got = [r["bytes"] for r in fetched if r["file"] == name and r["curl_exit"] == "0"]
            same_size = bool(got) and got[-1] == size
            differ += not same_size
            rows.append([f"`{run}`", f"`{name}`", n(size), n(got[-1]) if got else "not fetched", ("yes" if same_size else "no") if got else ".", f"`{md5}`",
                         f"`{found[name]}`" if name in found else "not taken", ("yes" if found[name] == md5 else "no") if name in found else "."])
    parts.append("Each file that the archive lists, with its size and MD5 in the archive's table and as fetched. The MD5 found is the one in the status of the run, taken by the `archive` command. "
                 "The command stops at the first file of a run that is missing, so in the first pass it took no MD5 for any file of a run that was not verified:\n")
    parts.append(md(["Run", "File", "`fastq_bytes` of the archive", "Bytes fetched", "The same", "`fastq_md5` of the archive", "MD5 found", "The same"], rows, right=(2, 3)))
    # whole files of runs that are not verified: no status holds their checksum
    left_path = FP / "logs/left_on_cluster.tsv"
    left = {Path(r["path"]).name: r for r in table(left_path)} if left_path.exists() else {}
    rows = []
    for run in RUNS:
        path = work / f"archive/{run}.tsv"
        if fp_status[run]["status"] == "verified" or not path.exists():
            continue
        now = table(path)[0]
        for location, md5, size in zip(now["fastq_ftp"].split(";"), now["fastq_md5"].split(";"), now["fastq_bytes"].split(";")):
            name = location.rsplit("/", 1)[-1]
            if name in left:
                rows.append([f"`{run}`", f"`{name}`", n(left[name]["bytes"]), "yes" if left[name]["bytes"] == size else "no", f"`{left[name]['md5']}`", f"`{md5}`", "yes" if left[name]["md5"] == md5 else "no"])
    if rows:
        parts.append("Whole files of runs that were not verified after the first pass. The `archive` command stops at the first file of a run that is missing, so no status of the first pass holds a checksum of these. "
                     "The MD5 here is the one that `md5sum` gave in the summary job of the first pass. It is no status:\n")
        parts.append(md(["Run", "File", "Bytes", "The bytes of the archive", "MD5 by `md5sum`", "`fastq_md5` of the archive", "The same"], rows, right=(2,)))
    parts.append("`logs/archive.txt`, whole. It is the standard error of the loop, so it also holds the trace of the shell (`set -x`), in the lines that start with `+`. The other twelve lines are what the command printed:\n")
    parts.append(code((FP / "logs/archive.txt").read_text()))
    again = (FP / "logs/fetched_once_more.txt").read_text().strip()
    parts.append("`logs/fetched_once_more.txt`: " + ("the file is empty. No run needed the second fetch." if not again else "the files that were fetched once more, each once.") + f" {RAN}\n")
    if again:
        parts.append(code(again))
        second = FP / "logs/archive.second.txt"
        if second.exists():
            parts.append("`logs/archive.second.txt`, what the `archive` command printed when it was run again:\n")
            parts.append(code(second.read_text()))
    parts.append("The status of every run after the first pass (`first-pass/status/RUN.json`):\n")
    rows = []
    for run in RUNS:
        s = fp_status[run]
        alone = s.get("reads_without_a_mate", {})
        rows.append([f"`{run}`", f"`{s['status']}`", s.get("note") or ".", len(s.get("files", {})), s.get("library_layout", "."), s.get("sample_accession", "."),
                     n(alone["records"]) if alone else ".", n(alone["bases"]) if alone else "."])
    parts.append(md(["Run", "`status`", "`note`", "Files with a checksum", "`library_layout`", "`sample_accession`", "Reads without a mate (third file): records", "Bases"], rows, right=(3, 6, 7)))
    write("B", parts)


# ---------------------------------------------------------------------------------- the correction
def correction():
    fp_left = {Path(r["path"]).name: r for r in table(FP / "logs/left_on_cluster.tsv")}
    parts, rows = [], []
    exits = {}
    for run in CORRECTED:
        now = table(work / f"archive/{run}.tsv")[0]
        for location, md5, size in zip(now["fastq_ftp"].split(";"), now["fastq_md5"].split(";"), now["fastq_bytes"].split(";")):
            name = location.rsplit("/", 1)[-1]
            line = work / f"logs/correction/{name}.line"
            before = fp_left.get(name + ".part")
            if not line.exists():
                was = fp_left.get(name)
                rows.append([f"`{run}`", f"`{name}`", "whole since the first pass, not fetched again" if was else "not fetched", ".", ".", n(was["bytes"]) if was else ".", n(size), ("yes" if was["bytes"] == size else "no") if was else ".", "."])
                continue
            _run, _name, attempts, have, _size, seconds, ended = line.read_text().rstrip("\n").split("\t")
            mine = [x.split("\t") for x in (work / f"logs/correction/{name}.attempts.tsv").read_text().splitlines()]
            counts = {}
            for _n, _attempt, scheme, exit_code, _bytes, _when in mine:
                counts[(scheme, exit_code)] = counts.get((scheme, exit_code), 0) + 1
                exits[exit_code] = exits.get(exit_code, 0) + 1
            said = ", ".join(f"{count} by {scheme.upper()} with curl exit {exit_code}" for (scheme, exit_code), count in sorted(counts.items()))
            rows.append([f"`{run}`", f"`{name}`", f"went on from a part of {n(before['bytes'])} bytes" if before else "from the first byte", len(mine), said, n(have), n(size), "yes" if have == size else "no", f"{n(seconds)} s, ended {ended}"])
    parts.append("Each file of the runs of the correction (`logs/correction/FILE.line` and `FILE.attempts.tsv`). An attempt is one `curl -C -` command, which goes on from the bytes that are there. "
                 "A file gets its name when it has the bytes of the archive's table:\n")
    parts.append(md(["Run", "File", "What the correction started from", "Attempts", "How the attempts ended", "Bytes at the end", "`fastq_bytes` of the archive", "The same", "Time"], rows, right=(3, 5, 6)))
    parts.append("All attempts by how curl ended: " + "; ".join(f"exit {code} ({WORDS.get(code, 'see the manual of curl')}) {n(count)} times" for code, count in sorted(exits.items(), key=lambda x: int(x[0]))) + f". {RAN}\n")
    parts.append("What the `archive` command printed when it was run again for each of these runs (`logs/correction/RUN.archive.txt`):\n")
    parts.append(code("".join((work / f"logs/correction/{run}.archive.txt").read_text() for run in CORRECTED)))
    rows = []
    for run in RUNS:
        now = table(work / f"archive/{run}.tsv")[0]
        found = ac_status[run].get("files", {})
        for location, md5 in zip(now["fastq_ftp"].split(";"), now["fastq_md5"].split(";")):
            name = location.rsplit("/", 1)[-1]
            rows.append([f"`{run}`", f"`{name}`", f"`{md5}`", f"`{found[name]}`" if name in found else "not taken", ("yes" if found[name] == md5 else "no") if name in found else ".",
                         "the correction" if run in CORRECTED else "the first pass"])
    parts.append("Every file that the archive lists, with the MD5 in the status of its run after the correction (`after-correction/status/RUN.json`):\n")
    parts.append(md(["Run", "File", "`fastq_md5` of the archive", "MD5 in the status", "The same", "The status is of"], rows))
    rows = []
    for run in RUNS:
        s, was = ac_status[run], fp_status[run]
        alone = s.get("reads_without_a_mate", {})
        rows.append([f"`{run}`", f"`{was['status']}`", f"`{s['status']}`", s.get("note") or ".", len(s.get("files", {})), n(alone["records"]) if alone else "."])
    parts.append("The status of every run, after the first pass and after the correction:\n")
    parts.append(md(["Run", "`status` after the first pass", "`status` after the correction", "`note` after the correction", "Files with a checksum", "Reads without a mate (third file): records"], rows, right=(4, 5)))
    text = (AC / "logs/summarize.txt").read_text().strip()
    parts.append("What `summarize` printed on standard error after the correction (`after-correction/run-logs/summarize.txt`): " + ("nothing" if not text else f"`{text}`") + f". {RAN}\n")
    write("correction", parts)

    # the files that were fetched again from the first byte
    parts, rows = [], []
    for run in REFETCHED:
        before = load(work / f"set-aside/{run}.status.checksum_differs.json")
        for name, md5, size in files_of(run):
            line = work / f"logs/refetch/{name}.line"
            ranges = work / f"logs/refetch-ranges/{name}.ranges.tsv"
            if line.exists():
                _run, _name, _attempts, have, _size, seconds, ended = line.read_text().rstrip("\n").split("\t")
                mine = [x.split("\t") for x in (work / f"logs/refetch/{name}.attempts.tsv").read_text().splitlines()]
                parts.append(f"**`{name}` of `{run}`, on one connection.** The attempts of the fetch from the first byte (`run-logs/refetch/{name}.attempts.tsv`). Each is one `curl -C -` command, which goes on from the part that this same fetch had written:\n")
                parts.append(md(["Attempt", "Scheme", "curl exit", "Bytes of the part after it", "Ended at"], [[x[1], x[2].upper(), x[3], n(x[4]), x[5]] for x in mine], right=(0, 2, 3)))
                parts.append(f"{len(mine)} attempts in {n(seconds)} seconds, ended {ended}. The file has {n(have)} bytes, and the archive's table gives {n(size)}: {'the same' if have == size else 'NOT the same'}. {RAN}\n")
            elif ranges.exists():
                L = work / "logs/refetch-ranges"
                first_job = table(L / f"{name}.attempts.tsv")
                rest_path = L / f"{name}.attempts.rest.tsv"
                rest = table(rest_path) if rest_path.exists() else []
                split = table(L / f"{name}.parts.tsv") if (L / f"{name}.parts.tsv").exists() else []
                parts.append(f"**`{name}` of `{run}`, in {len(table(ranges))} byte ranges at the same time.** Each range was asked for on a connection of its own (`curl -r FIRST-LAST`), and a transfer that ended early went on from the next byte that was missing. "
                             f"The ranges and the attempts of the first job (`run-logs/refetch-ranges/{name}.ranges.tsv` and `{name}.attempts.tsv`). An attempt is one `curl` command:\n")
                out = []
                for r in table(ranges):
                    mine = [x for x in first_job if x["range"] == r["range"]]
                    got = mine[-1]["bytes_of_the_range"] if mine else "0"
                    out.append([r["range"], n(r["first_byte"]), n(r["last_byte"]), n(r["bytes"]), len(mine), how_ended(mine, "scheme", "curl_exit"), n(got), "yes" if got == r["bytes"] else "no",
                                mine[0]["time"][11:19] if mine else ".", mine[-1]["time"][11:19] if mine else "."])
                parts.append(md(["Range", "First byte", "Last byte", "Bytes", "Attempts", "How the attempts ended", "Bytes after the last attempt", "The whole range", "First attempt ended", "Last attempt ended"], out, right=(0, 1, 2, 3, 4, 6)))
                first_line = L / f"{name}.line"
                if first_line.exists():
                    _run, _name, attempts, have, _size, seconds, ended = first_line.read_text().rstrip("\n").split("\t")
                    parts.append(f"The first job made {n(attempts)} attempts in {n(seconds)} seconds and ended {ended}. " + (f"It put the file together: {n(have)} bytes." if have == size else "It did not put the file together, since not every range had its bytes.") + f" {RAN}\n")
                if split:
                    parts.append(f"The ranges that the first job gave up on after 100 attempts were asked for again by a second job, each in parts at the same time (`run-logs/refetch-ranges/{name}.parts.tsv` and `{name}.attempts.rest.tsv`):\n")
                    out = []
                    for r in split:
                        label = f"{r['range']}.{r['part']}"
                        mine = [x for x in rest if x["part"] == label]
                        got = mine[-1]["bytes_of_the_part"] if mine else "0"
                        out.append([r["range"], r["part"], n(r["first_byte"]), n(r["last_byte"]), n(r["bytes"]), len(mine), how_ended(mine, "scheme", "curl_exit"), n(got), "yes" if got == r["bytes"] else "no",
                                    mine[0]["time"][11:19] if mine else ".", mine[-1]["time"][11:19] if mine else "."])
                    parts.append(md(["Range", "Part", "First byte", "Last byte", "Bytes", "Attempts", "How the attempts ended", "Bytes after the last attempt", "The whole part", "First attempt ended", "Last attempt ended"], out, right=(0, 1, 2, 3, 4, 5, 7)))
                rest_line = L / f"{name}.rest.line"
                if rest_line.exists():
                    _run, _name, attempts, have, _size, ended = rest_line.read_text().rstrip("\n").split("\t")
                    parts.append(f"The second job made {n(attempts)} attempts. When every range had its bytes it put the ranges together in their order and ended {ended}. "
                                 f"The file has {n(have)} bytes, and the archive's table gives {n(size)}: {'the same' if have == size else 'NOT the same'}. {RAN}\n")
                codes = {}
                for x in first_job + rest:
                    codes[x["curl_exit"]] = codes.get(x["curl_exit"], 0) + 1
                parts.append("All attempts of the two jobs by how curl ended: " + "; ".join(f"exit {c} ({WORDS.get(c, 'see the manual of curl')}) {n(count)} times" for c, count in sorted(codes.items(), key=lambda x: int(x[0]))) + f". {RAN}\n")
            else:
                continue
            was_md5 = (before or {}).get("files", {}).get(name)
            # the status after this fetch: the one of now, or for a file that was put together later, the one that was kept before that
            after = load(work / f"set-aside/{run}.status.checksum_differs.second.json") if name in REPAIRED else status[run]
            got = after.get("files", {}).get(name)
            rows.append([f"`{run}`", f"`{name}`", f"`{md5}`", f"`{was_md5}`" if was_md5 else ".", f"`{got}`" if got else "not taken", ("yes" if got == md5 else "no") if got else "."])
            compared = (AS if name in REPAIRED else work) / f"logs/refetch/{name}.cmp.txt"
            if compared.exists():
                parts.append(f"The file that was set aside beside the new one (`{'after-second-refetch/' if name in REPAIRED else ''}run-logs/refetch/{name}.cmp.txt`: the sizes by `stat`, and what `cmp` printed, which stops at the first byte that differs and prints nothing when there is none):\n")
                parts.append(code(compared.read_text()))
        later = any(name in REPAIRED for name, _m, _s in files_of(run))
        where = "after-second-refetch/run-logs/refetch" if later else "run-logs/refetch"
        parts.append(f"What the `archive` command printed when it was run again for `{run}` after this fetch (`{where}/{run}.archive.txt`):\n")
        parts.append(code(((AS if later else work) / f"logs/refetch/{run}.archive.txt").read_text()))
    parts.append("The MD5 of each of these files: in the archive's table, in the status after the correction (`after-correction/status/RUN.json`), and in the status after the file was fetched again:\n")
    parts.append(md(["Run", "File", "`fastq_md5` of the archive", "MD5 after the correction", "MD5 after the fetch from the first byte", "The same as the archive's"], rows))
    write("refetch", parts)

    rows = []
    for run in RUNS:
        found = status[run].get("files", {})
        for name, md5, _size in files_of(run):
            of = "the file put together from two copies" if any(x in REPAIRED for x, _m, _s in files_of(run)) else "a fetch from the first byte" if run in REFETCHED else "the correction" if run in CORRECTED else "the first pass"
            rows.append([f"`{run}`", f"`{name}`", f"`{md5}`", f"`{found[name]}`" if name in found else "not taken", ("yes" if found[name] == md5 else "no") if name in found else ".", of])
    write("now", ["Every file that the archive lists, with the MD5 in the status of its run as it is now (`status/RUN.json`):\n",
                  md(["Run", "File", "`fastq_md5` of the archive", "MD5 in the status", "The same", "The status of the run is of"], rows)])

    # what changed: the four states
    names = [name for name, *_ in STATES]
    parts = ["The five states are: after the first pass (`first-pass/`), after the correction (`after-correction/`), after the first file was fetched again (`after-first-refetch/`), "
             "after the second file was fetched again (`after-second-refetch/`), and now, after that file was put together from its two copies (the folder itself). "
             "The status of each run in each (`status/RUN.json`):\n"]
    parts.append(md(["Line", "Run", "Planned", *names], [[runs_out[run]["line"], f"`{run}`", runs_out[run]["planned"], *(f"`{st[run]['status']}`" for _n, _d, st, _r, _l in STATES)] for run in RUNS]))
    parts.append("`used` and `state` of each run in each (`preflight.runs.tsv`):\n")
    parts.append(md(["Line", "Run", *names], [[runs_out[run]["line"], f"`{run}`", *(f"`{rs[run]['used']}`, `{rs[run]['state']}`" for _n, _d, _s, rs, _l in STATES)] for run in RUNS]))

    def same_files(run, folder):
        def same(kind):
            a, b = folder / f"{kind}/{run}.json", work / f"{kind}/{run}.json"
            return a.exists() == b.exists() and (not a.exists() or a.read_bytes() == b.read_bytes())
        return same("status") and same("mates")

    untouched = [run for run in RUNS if run not in CORRECTED]
    same_rows = [run for run in untouched if all(rs[run] == runs_out[run] for _n, _d, _s, rs, _l in STATES)]
    same_all = [run for run in untouched if same_files(run, FP)]
    parts.append(f"The {len(untouched)} runs that neither the correction nor a fetch from the first byte touched: the line of `preflight.runs.tsv` is the same in all five states for {len(same_rows)}, "
                 f"and the status and the measurement are the same files as after the first pass, byte for byte, for {len(same_all)}. {RAN}\n")
    kept = [run for run in CORRECTED if run not in REFETCHED]
    same_kept = [run for run in kept if ac_runs[run] == af_runs[run] == as_runs[run] == runs_out[run] and same_files(run, AC)]
    parts.append(f"The {len(kept)} runs of the correction that were not fetched again after it: the line, the status, and the measurement are the same as after the correction for {len(same_kept)}. {RAN}\n")
    if len(REFETCHED) > 1:
        first = REFETCHED[0]
        parts.append(f"`{first}`, whose file was fetched again first: the line, the status, and the measurement are " + ("the same" if af_runs[first] == as_runs[first] == runs_out[first] and same_files(first, AF) else "NOT the same")
                     + f" now as after that fetch. {RAN}\n")
    parts.append("The runs that are used for each line, in the five states (`preflight.lines.tsv`):\n")
    per = [{r["line"]: r for r in ls} for _n, _d, _s, _r, ls in STATES]
    parts.append(md(["Line", *names], [[r["line"], *(p[r["line"]]["runs_used"].replace(";", ", ") or "." for p in per)] for r in lines_out]))
    parts.append("The depth at 168 Mb and the state of each line:\n")
    parts.append(md(["Line", *(f"Depth: {x}" for x in names), *(f"State: {x}" for x in names)],
                    [[r["line"], *(p[r["line"]]["depth_at_168_mb"] + "x" for p in per), *(f"`{p[r['line']]['state']}`" for p in per)] for r in lines_out], right=(1, 2, 3, 4, 5)))
    write("changes", parts)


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
    parts.append(f"Bytes on scratch after the last summary job (`du -sb fastq .`, `run-logs/bytes_on_scratch.txt`): `fastq/` {n(text[0])} ({int(text[0]) / 1e9:.2f} GB), and the rest of the run directory `work/` {n(text[2])} ({int(text[2]) / 1e9:.2f} GB): `du` counts a folder once, so its line for `.` is without `fastq/`. "
                 f"Together {n(int(text[0]) + int(text[2]))} bytes ({(int(text[0]) + int(text[2])) / 1e9:.2f} GB). "
                 f"The {len(whole)} whole FASTQ files together are {n(sum(int(r['bytes']) for r in whole))} bytes. "
                 + (f"{len(partial)} files named `.part` are left: {n(sum(int(r['bytes']) for r in partial))} bytes. " if partial else "No file named `.part` is left in `fastq/`. ") + f"{RAN}\n")
    aside_path = work / "logs/set_aside.tsv"
    if aside_path.exists():
        aside = table(aside_path)
        kept = [r for r in aside if "/set-aside/" in r["path"]]
        ranges = [r for r in aside if "/fetch-ranges/" in r["path"]]
        parts.append(f"Outside `fastq/`, the run directory holds bytes of FASTQ files in two folders (`run-logs/set_aside.tsv`): `set-aside/` with {len(kept)} files of {n(sum(int(r['bytes']) for r in kept))} bytes "
                     f"({sum(int(r['bytes']) for r in kept) / 1e9:.2f} GB), which are the copies with another MD5, and `fetch-ranges/` with {len(ranges)} files of {n(sum(int(r['bytes']) for r in ranges))} bytes "
                     f"({sum(int(r['bytes']) for r in ranges) / 1e9:.2f} GB), which are the byte ranges of the file that was fetched again in ranges, and the parts of the ranges that were fetched in parts. {RAN}\n")
    write("G", parts)

    if aside_path.exists():
        names = {r["path"].rsplit("/", 1)[-1]: r for r in table(aside_path)}
        rows = [[f"`{Path(r['path']).parent.name}/{Path(r['path']).name}`", n(r["bytes"]), f"`{r['md5']}`", f"`{r['sha256']}`"] for r in table(aside_path)]
        out_parts = ["The files outside `fastq/` that hold bytes of a FASTQ file (`run-logs/set_aside.tsv`, from job `rd008_set_aside`):\n", md(["File under `work/`", "Bytes", "MD5", "SHA-256"], rows, right=(1,))]
        # the ranges, put together, are the file: the sizes add up, and the MD5 of the file is in the status
        for name in sorted({k.split(".range.")[0] for k in names if ".range." in k and ".part." not in k}):
            total = sum(int(r["bytes"]) for k, r in names.items() if k.startswith(name + ".range.") and ".part." not in k)
            out_parts.append(f"The ranges of `{name}` together have {n(total)} bytes. {RAN}\n")
        write("aside", out_parts)
    else:
        write("aside", [f"`run-logs/set_aside.tsv` does not exist: the job that lists the files outside `fastq/` did not run. {RAN}\n"])


# ------------------------------------------------------------------- first lines and answers
def first_and_answers():
    failed = [run for run in RUNS if runs_out[run]["state"] == "technical_failure"]
    verified = [run for run in RUNS if status[run]["status"] == "verified"]
    fp_failed = [run for run in RUNS if fp_runs[run]["state"] == "technical_failure"]
    fp_other = [run for run in RUNS if fp_status[run]["status"] != "verified" and run not in fp_failed]
    ac_bad = [run for run in RUNS if ac_status[run]["status"] != "verified"]
    names = lambda runs: ", ".join(f"`{run}`" for run in runs)  # noqa: E731
    text = (work / "logs/summarize.txt").read_text().strip()
    failed_lines = [r["line"] for r in lines_out if r["state"] == "a_planned_run_failed"]
    if failed:
        first = (f"**This preflight is PARTIAL, also after a correction, after {len(REFETCHED)} files were fetched again from the first byte, and after one of them was put together from its two copies.** {len(failed)} of the twelve runs {'is' if len(failed) == 1 else 'are'} planned and not usable: {names(failed)}. "
                 f"What was tried for each is in sections 6 to 9. The preflight is not complete until the failure is corrected and the steps are run again for {'that run' if len(failed) == 1 else 'those runs'}. {RAN}")
    elif len(verified) == 12 and not text and not failed_lines:
        first = (f"**This preflight is complete. No run failed.** All twelve runs are `verified` and measured, `summarize` printed nothing on standard error, and no line of `preflight.lines.tsv` says `a_planned_run_failed`. "
                 f"**It was not complete after its first pass,** and it got there by four steps that the specification does not provide for, each decided by Rhyker on 11 December 2026 (section 4). {RAN}")
    else:
        first = (f"**No planned run is a failure now, but {12 - len(verified)} of the twelve runs {'is' if len(verified) == 11 else 'are'} not verified:** "
                 f"{names(run for run in RUNS if run not in verified)}. The first pass was partial. {RAN}")
    first += (f"\n\n**The first pass,** which the first commit of this pull request reported as partial (`61ad68f`): {len(fp_failed)} planned runs could not be fetched and were technical failures ({names(fp_failed)})"
              + (f". {names(fp_other)}, which is marked `if_the_preflight_passes`, could not be fetched either, so that by the specification the answer of step E was no" if fp_other else "")
              + f". Every failure was a connection, and no file had a checksum that differs (section 6). {RAN}")
    first += (f"\n\n**The correction.** The specification allows one second fetch and no more, so the correction waited for a decision. Rhyker decided that the {len(CORRECTED)} runs are fetched again, "
              "`SRR018591` among them, with a fetch that goes on from a part and tries again. The `archive`, `measure`, and `summarize` commands were run again for them (section 7). "
              f"After it {len(CORRECTED) - len(ac_bad)} of the {len(CORRECTED)} runs were `verified`, and {len(ac_bad)} had a file with the bytes of the archive's table and another MD5: {names(ac_bad)}. {RAN}")
    again = []
    for run in REFETCHED:
        for name, _md5, _size in files_of(run):
            then = as_status[run] if name not in REPAIRED else load(work / f"set-aside/{run}.status.checksum_differs.second.json")
            got = "`verified`" if then["status"] == "verified" else f"again `{then['status']}`: the new file had the bytes of the archive's table and a third MD5"
            if (work / f"logs/refetch/{name}.line").exists():
                again.append(f"`{name}` on one connection, after which `{run}` was {got}")
            elif (work / f"logs/refetch-ranges/{name}.ranges.tsv").exists():
                again.append(f"`{name}` in byte ranges at the same time, after which `{run}` was {got}")
    first += (f"\n\n**The files that were fetched again from the first byte.** Rhyker decided for each of the two files that it is fetched again whole, and nothing of the file with the other MD5 is used: "
              + "; ".join(again) + f". (section 8) {RAN}")
    message = work / "logs/compare-bytes"
    stretches = sum(1 for p in message.glob("*.message.tsv") for r in table(p) if r["holds_the_message"] == "yes") if message.exists() else 0
    first += (f"\n\n**The cause.** The copies of the two files differ in {stretches} stretches of about 200 bytes and nowhere else. In each, one copy holds an error message of the archive's own server "
              f"(`<Error><Code>ConnectionClosedException</Code>...`) in the place of the bytes of the file. The server wrote its message into the file that it was sending and went on, so the file has the right size and another MD5 (section 9). {RAN}")
    for name in REPAIRED:
        run = name.split("_")[0]
        patched = [r for r in table(work / f"logs/repair/{name}.patched.tsv") if not r["bytes_of_the_result_are_from"].startswith("kept")]
        got = status[run]["status"]
        first += (f"\n\n**`{name}` put together from its two copies.** Rhyker decided that the file is put together from the two copies on scratch, and that the run counts as a failed download if the MD5 does not match. "
                  f"The result is the copy that was fetched in ranges with {n(sum(int(r['bytes']) for r in patched))} bytes of the other copy, in the {len(patched)} stretches where the first holds the message. "
                  + (f"The `archive` command gives the archive's MD5 for it, and `{run}` is `verified`." if got == "verified" else f"The `archive` command gives another MD5 for it, and `{run}` stays `{got}`: a failed download.") + f" (section 9) {RAN}")
    first += f"\n\nNo copy with another MD5 is part of the result. They are kept on scratch under `set-aside/`. {RAN}"
    first += f"\n\nThe state after each of these steps is kept in this folder, under `first-pass/`, `after-correction/`, `after-first-refetch/`, and `after-second-refetch/` (section 10). {RAN}"
    write("first", [first])

    files = sum(1 for run in RUNS for name, md5, _size in files_of(run) if status[run].get("files", {}).get(name) == md5)
    listed_files = sum(len(files_of(run)) for run in RUNS)
    differ = [name for run in RUNS for name, md5, _size in files_of(run) if name in status[run].get("files", {}) and status[run]["files"][name] != md5]
    measured = [run for run in RUNS if mates[run] is not None and "error" not in mates[run]]
    in_step = [run for run in measured if mates[run]["in_step"]]
    one_length = [run for run in measured if len(mates[run]["lengths_1"]) == 1 and len(mates[run]["lengths_2"]) == 1]
    several = [run for run in measured if run not in one_length]
    as_list = [run for run in measured if runs_out[run]["records_as_in_the_list"] == "yes" and runs_out[run]["bases_as_in_the_list"] == "yes"]
    now = [run for run in RUNS if runs_out[run]["archive_now_as_in_the_list"] == "yes"]
    alone = [run for run in RUNS if runs_out[run]["reads_without_a_mate"] not in (".", "0")]
    parts = []
    parts.append(f"1. **Are the files those that the archive lists, by its checksums?** {len(verified)} of the twelve runs are `verified`: the archive lists {listed_files} files, and {files} of them have the archive's MD5 in the status of their run. "
                 + (f"{len(differ)} have another MD5: {names(differ)}. " if differ else "No file of `fastq/` has another MD5. ")
                 + f"Two files had another MD5 after the correction and were fetched again from the first byte (of {names(REFETCHED)}, section 8)"
                 + (f", and {names(REPAIRED)} had another MD5 again and was put together from its two copies (section 9). " if REPAIRED else ". ") + f"The archive lists a third file, of reads without a mate, for {len(alone) if alone else 'no'} run{'s' if len(alone) > 1 else ''}. "
                 f"The archive's table gives the reads and bases of `runs.tsv` for {len(now)} of the twelve runs. {RAN} (sections 5 to 9)")
    text = (f"2. **Are the mates of each run in step, and how long are they?** {len(measured)} runs were measured, and the mates are in step in {len(in_step)}: the two files have the same number of records, and the names agree in order. "
            f"The two files hold the reads and bases of `runs.tsv` in {len(as_list)} of the {len(measured)}. ")
    if one_length:
        text += "Every mate of a file has one length in " + ", ".join(f"`{run}` ({next(iter(mates[run]['lengths_1']))} and {next(iter(mates[run]['lengths_2']))} bases)" for run in one_length) + ". "
    if several:
        text += "The mates have several lengths in " + ", ".join(
            f"`{run}` ({', '.join(sorted(set(mates[run]['lengths_1']) | set(mates[run]['lengths_2']), key=int))} bases)" for run in several) + ". "
    parts.append(text + f"{RAN} (section 11)")
    parts.append("3. **What is the depth of each line in paired reads?** At 168 Mb, from the bases of the mates of the runs that are used: "
                 + ", ".join(f"line {r['line']} {r['depth_at_168_mb']}x" for r in lines_out)
                 + (". Every line has the state `ok`" if all(r["state"] == "ok" for r in lines_out) else ". Lines that are not `ok`: " + ", ".join(f"{r['line']} (`{r['state']}`)" for r in lines_out if r["state"] != "ok"))
                 + f". {RAN} (section 14)")
    r, m = runs_out["SRR018591"], mates["SRR018591"]
    if m is not None and "error" not in m:
        what = f"Its two files have {n(m['records_1'])} and {n(m['records_2'])} records, the names agree in order: {'yes' if m['names_agree'] else 'no'}. File 1: {lengths(m['lengths_1'])}. File 2: {lengths(m['lengths_2'])}."
    else:
        what = "It was not measured." if m is None else f"Its measurement holds an error: {m['error']}"
    parts.append(f"4. **Is run SRR018591 of line 380 usable?** `used` is `{r['used']}` and `state` is `{r['state']}`. Its status is `{status['SRR018591']['status']}`. {what} "
                 f"After the first pass the answer was no, since the run could not be fetched; the answer now rests on the correction, which is a deviation that Rhyker decided. {RAN} (section 13)")
    write("answers", parts)


# ------------------------------------------- where the files that were set aside differ, and step E
def damage():
    """Where the copies of a file differ, which copy holds the message of the server there, and how the file was put together."""
    C = work / "logs/compare-bytes"
    fp_left = {Path(r["path"]).name: r for r in table(FP / "logs/left_on_cluster.tsv")}

    def stretches(path):
        return [x.split("\t") for x in Path(path).read_text().splitlines() if x and not x.startswith(("#", "first"))]

    def pieces_of_the_correction(name):
        start = int(fp_left[name + ".part"]["bytes"]) if name + ".part" in fp_left else 0
        pieces = [("the part that the first pass left (one HTTPS transfer)", 1, start)] if start else []
        at = start
        for _n, attempt, scheme, exit_code, after, _when in (x.split("\t") for x in (work / f"logs/correction/{name}.attempts.tsv").read_text().splitlines()):
            if int(after) > at:
                pieces.append((f"attempt {attempt} of the correction ({scheme.upper()}, curl exit {exit_code})", at + 1, int(after)))
            at = int(after)
        return pieces

    def pieces_of_the_ranges(name):
        L = work / "logs/refetch-ranges"
        split = {}
        if (L / f"{name}.parts.tsv").exists():
            for r in table(L / f"{name}.parts.tsv"):
                split.setdefault(r["range"], []).append(r)
        first_job = table(L / f"{name}.attempts.tsv")
        rest = table(L / f"{name}.attempts.rest.tsv") if (L / f"{name}.attempts.rest.tsv").exists() else []
        pieces = []
        for r in table(L / f"{name}.ranges.tsv"):
            if r["range"] in split:
                for q in split[r["range"]]:
                    how = [x for x in rest if x["part"] == f"{q['range']}.{q['part']}" and int(x["bytes_added"]) > 0]
                    pieces.append((f"range {q['range']}, part {q['part']} ({', '.join(x['scheme'].upper() for x in how)}; {len(how)} transfer{'s' if len(how) != 1 else ''} with bytes)", int(q["first_byte"]) + 1, int(q["last_byte"]) + 1))
            else:
                how = [x for x in first_job if x["range"] == r["range"] and int(x["bytes_added"]) > 0]
                pieces.append((f"range {r['range']} ({', '.join(x['scheme'].upper() for x in how)}; {len(how)} transfer{'s' if len(how) != 1 else ''} with bytes)", int(r["first_byte"]) + 1, int(r["last_byte"]) + 1))
        return pieces

    def piece_at(pieces, byte):
        for what, a, b in pieces:
            if a <= byte <= b:
                return f"{what}, bytes {n(a)} to {n(b)}"
        return "."

    parts = ["`cmp` stops at the first byte that differs. A script of mine, `compare_bytes.py`, goes on and gives every stretch of bytes in which two copies of a file differ (job 41714859; `run-logs/compare-bytes/`). "
             "It compares the compressed files as bytes and decompresses nothing. The job ran before the file was put together, so in its logs and in `FILE.stretch_bytes.tsv` the path `fastq/SRR835228_2.fastq.gz` is the copy of the ranges, "
             "which is now `set-aside/SRR835228_2.fastq.gz.checksum_differs.second`. What it printed for the two files:\n"]
    parts.append(code("".join(f"{p.name}: {p.read_text()}" for p in sorted(C.glob("*.fastq.gz.txt")))))
    rows, messages = [], []
    for path in sorted(C.glob("*.message.tsv")):
        name = path.name[: -len(".message.tsv")]
        copies = {"the copy of the correction": pieces_of_the_correction(name)}
        if (work / f"logs/refetch-ranges/{name}.ranges.tsv").exists():
            copies["the copy fetched in ranges"] = pieces_of_the_ranges(name)
        found = table(path)
        size = {(x[0], x[1]): x for x in stretches(C / f"{name}.stretches.tsv")}
        for r in found:
            if r["holds_the_message"] != "yes":
                continue
            other = [x["copy"] for x in found if x["first_byte"] == r["first_byte"] and x["copy"] != r["copy"] and x["holds_the_message"] == "no"]
            s_ = size[(r["first_byte"], r["last_byte"])]
            rows.append([f"`{name}`", n(r["first_byte"]), n(r["last_byte"]), n(s_[3]), r["copy"], n(r["first_byte_of_the_message"]), r["bytes_of_the_message"], piece_at(copies.get(r["copy"], []), int(r["first_byte"])), ", ".join(other) or "."])
            messages.append(r["message"])
    parts.append("Every stretch in which the copies of a file differ, the copy that holds the message of the archive's server there, and the transfer that brought those bytes of that copy (`run-logs/compare-bytes/FILE.stretches.tsv` and `FILE.message.tsv`). "
                 "For `SRR835242_1.fastq.gz` the other copy is the file that has the archive's MD5:\n")
    parts.append(md(["File", "First byte that differs", "Last", "Bytes that differ", "The copy with the message", "First byte of the message", "Bytes of the message", "The transfer of that copy", "Without the message there"], rows, right=(1, 2, 3, 5, 6)))
    if messages:
        parts.append(f"In each of the {len(messages)} stretches one copy holds a line of text of the server in the place of the bytes of the file, and the other copy does not. The first of them, whole, and the numbers of the others (`run-logs/compare-bytes/FILE.message.tsv`):\n")
        parts.append(code(messages[0]))
        numbers = [re.search(r"expected: ([\d,]+); received: ([\d,]+)", m) for m in messages]
        parts.append(md(["File", "First byte of the message", "`expected`", "`received`"], [[row[0], row[5], m.group(1), m.group(2)] for row, m in zip(rows, numbers)], right=(1, 2, 3)))
    md5 = C / "SRR835228_2.fastq.gz.ranges.md5.tsv"
    if md5.exists():
        parts.append("The MD5 of each range of `SRR835228_2.fastq.gz` as it was fetched, of the same bytes of the copy of the ranges, which was then in `fastq/`, and of the same bytes of the copy of the correction (`run-logs/compare-bytes/SRR835228_2.fastq.gz.ranges.md5.tsv`):\n")
        got = table(md5)
        parts.append(md(["Range", "First byte (from 0)", "Bytes", "MD5 as fetched", "MD5 of these bytes of the copy of the ranges", "MD5 of these bytes of the copy of the correction", "The range and the copy of the ranges the same", "The two copies the same"],
                        [[r["range"], n(r["first_byte"]), n(r["bytes"]), f"`{r['md5_of_the_range_as_fetched']}`", f"`{r['md5_of_these_bytes_of_fastq']}`", f"`{r['md5_of_these_bytes_of_the_copy_set_aside']}`",
                          "yes" if r["md5_of_the_range_as_fetched"] == r["md5_of_these_bytes_of_fastq"] else "no", "yes" if r["md5_of_these_bytes_of_fastq"] == r["md5_of_these_bytes_of_the_copy_set_aside"] else "no"] for r in got], right=(0, 1, 2)))
    write("damage", parts)

    parts = []
    for name in REPAIRED:
        run = name.split("_")[0]
        patched = table(work / f"logs/repair/{name}.patched.tsv")
        parts.append(f"**`{name}` put together from its two copies** (job 41717680, `provenance/scripts/repair_from_copies.sbatch`). The job compared the two copies again before it changed anything (`run-logs/repair/{name}.compare.before.txt`):\n")
        parts.append(code((work / f"logs/repair/{name}.compare.before.txt").read_text()))
        parts.append(f"The result is the copy that was fetched in ranges, with the bytes of the copy of the correction in each stretch where the copy of the ranges holds the message (`run-logs/repair/{name}.patched.tsv`):\n")
        parts.append(md(["First byte", "Last byte", "Bytes", "The message of the server is in", "The bytes of the result are from"], [[n(r["first_byte"]), n(r["last_byte"]), n(r["bytes"]), r["the_message_of_the_server_is_in"], r["bytes_of_the_result_are_from"]] for r in patched], right=(0, 1, 2)))
        took = [r for r in patched if not r["bytes_of_the_result_are_from"].startswith("kept")]
        parts.append(f"{len(took)} stretches and {n(sum(int(r['bytes']) for r in took))} bytes were written from the copy of the correction, of {n(files_of(run)[1][2])} bytes. Every byte of the result was fetched from the location of the archive's table. {RAN}\n")
        parts.append(f"The result against each of the two copies, by the same script (`run-logs/repair/{name}.compare.after.txt`; the first line is against the copy of the correction, the second against the copy of the ranges):\n")
        parts.append(code((work / f"logs/repair/{name}.compare.after.txt").read_text()))
        parts.append(f"The same job as after a fetch then ran `cmp` on the result and the copy of the correction (`run-logs/refetch/{name}.cmp.txt`):\n")
        parts.append(code((work / f"logs/refetch/{name}.cmp.txt").read_text()))
        parts.append(f"What the `archive` command printed when it was run again for `{run}` after that (`run-logs/refetch/{run}.archive.txt`):\n")
        parts.append(code((work / f"logs/refetch/{run}.archive.txt").read_text()))
        got = status[run].get("files", {}).get(name)
        want = dict((x, m) for x, m, _s in files_of(run))[name]
        parts.append(f"The MD5 of the result is `{got}`, and the archive's table gives `{want}`: {'the same' if got == want else 'NOT the same'}. The status of `{run}` is `{status[run]['status']}`. {RAN}\n")
    if not REPAIRED:
        parts.append(f"No file was put together from copies. {RAN}\n")
    write("repair", parts)


def step_e_answer():
    run = "SRR018591"
    r, s, m = runs_out[run], status[run], mates[run]
    if r["used"] == "yes":
        text = (f"**The answer is yes.** The status of `{run}` is `{s['status']}`, and the four criteria of the mates hold, so `summarize` gives `used` `{r['used']}` and `state` `{r['state']}`. {RAN}\n\n"
                f"**After the first pass the answer was no,** by the first criterion alone: both fetches of both files were refused, and no byte of the run was fetched (section 6). The specification says that the answer is then no. "
                f"The answer of now rests on the correction, which fetched the two files and which the specification does not provide for (section 4, point 1). Both files have the archive's MD5 (section 7). {RAN}")
    else:
        text = f"**The answer is no.** `summarize` gives `used` `{r['used']}` and `state` `{r['state']}` for `{run}`, whose status is `{s['status']}`" + (f" ({s['note']})" if s.get("note") else "") + f". {RAN}"
    write("E_answer", [text])


first_and_answers()
damage()
step_e_answer()
step_a()
step_b()
correction()
step_c()
step_d()
step_e()
step_f()
step_g()
print("tables written to", out)
