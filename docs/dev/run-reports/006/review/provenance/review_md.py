#!/usr/bin/env python3
"""Run 006, the review agent's draw: write review.md from the files of work/review.

    review_md.py REVIEW_DIR TRACE_DIR FIRST_DIR JUNCTIONS.tsv SACCT_LINE CORRECTION_SACCT_LINE OUT.md ATTEMPT_DIR ATTEMPT_SACCT_LINE

Written by the HPC agent. Every number of the twelve readings comes from the tables that
review_trace.py wrote in the job (trace.genome_records.tsv, trace.read_bases.tsv,
trace.transcript_records.tsv, trace.evidence_rows.tsv). The sentences are made from those
numbers. Nothing is decided here: no result is changed, and nothing says whether a reading is a
copy.

Corrected on 10 December 2026, after the review of pull request 39:

- REVIEW_DIR holds the files of steps 1 and 2 (the draw, draw.records.txt, draw.transcript.sam,
  and the small files of the first job). TRACE_DIR holds the four trace tables of the corrected
  helper. FIRST_DIR holds the first version: its four trace tables and its review.md.
- The record of the line among the transcript records comes from ``review_rule.py``, the rule
  that ``review_trace.py`` uses too, and the script stops if the table of the helper marks
  another record than the rule finds here.
- A line of the evidence table is taken by record number, read, transcript, and junction.
- Sections 1 to 6 are made as before and compared, byte for byte, with the review.md of the
  first version. Section 7, the correction, is added after them. If sections 1 to 6 differ, the
  difference is written to OUT.md.sections-1-to-6.diff and section 7 says so.
- ATTEMPT_DIR holds the tables of the first run of the correction job, which stopped at this
  script: the first corrected version used the name ``first`` for FIRST_DIR and, further down,
  for a list of columns. Section 7 says whether the tables of the two runs are the same.
"""

from __future__ import annotations

import csv
import difflib
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from review_rule import ends, record_of_the_line  # noqa: E402

review, trace, first_dir = (Path(p) for p in sys.argv[1:4])
junctions_path, sacct_line, correction_line, out = sys.argv[4], sys.argv[5], sys.argv[6], Path(sys.argv[7])
attempt_dir, attempt_line = Path(sys.argv[8]), sys.argv[9]
RAN, READ = "**[ran]**", "**[read]**"


def table(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def md(header, rows, right=()):
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---:" if i in right else "---" for i in range(len(header))) + "|"]
    lines += ["| " + " | ".join(str(v).replace("|", "\\|") for v in row) + " |" for row in rows]
    return "\n".join(lines) + "\n"


def n(value):
    return f"{int(value):,}"


draw = table(review / "draw.tsv")
wanted = {(line["transcript_id"], line["junction_index"]) for line in draw}
introns = {(r["transcript_id"], r["junction_index"]): r for r in table(junctions_path) if (r["transcript_id"], r["junction_index"]) in wanted}
records = table(trace / "trace.genome_records.tsv")
bases = table(trace / "trace.read_bases.tsv")
transcripts = table(trace / "trace.transcript_records.tsv")
evidence = {(r["record_number"], r["read_name"], r["transcript_id"], r["junction_index"]): r for r in table(trace / "trace.evidence_rows.tsv")}
if len(evidence) != len(draw):
    raise SystemExit(f"{len(evidence)} lines of the evidence table for {len(draw)} readings")


def strand(sign):
    return "reverse" if sign == "-" else "forward"


def span_of(text):
    """The lowest and highest read base of ``a-b,c-d``."""
    numbers = [int(x) for x in re.findall(r"\d+", text)]
    return min(numbers), max(numbers)


def against(base, intron):
    start, end = int(intron["intron_start"]), int(intron["intron_end"])
    if base < start:
        return start - base, "before the first base"
    if base > end:
        return base - end, "after the last base"
    return base - start + 1, "in"


def describe(record):
    return (f"record {record['record']} ({record['kind']}, flag {record['flag']}, {strand(record['strand'])} strand, "
            f"`{record['contig']}:{record['first']}-{record['last']}`, read bases {n(record['read_first_aligned'])} to {n(record['read_last_aligned'])} "
            f"of {n(record['read_length_by_cigar'])})")


def with_intron(record, intron):
    """What a record has at the intron, as a clause."""
    length = int(intron["intron_length"])
    text = f"{n(record['intron_bases_aligned'])} of the {n(length)} bases of the intron aligned"
    low, high = span_of(record["read_bases_at_the_intron"])
    text += f", with read bases {n(low)} to {n(high)}"
    extra = []
    if int(record["intron_bases_deleted"]):
        extra.append(f"{n(record['intron_bases_deleted'])} deleted")
    if int(record["intron_bases_skipped"]):
        extra.append(f"{n(record['intron_bases_skipped'])} skipped")
    if extra:
        text += " (" + ", ".join(extra) + " in that record)"
    return text, low, high


def transcript_table(reading, line):
    row = evidence[(line["record_number"], line["read_name"], line["transcript_id"], line["junction_index"])]
    mine = [r for r in transcripts if r["reading"] == str(reading)]
    # the one rule, of review_rule.py, as review_trace.py applies it
    the_one, _how = record_of_the_line(reading, row, [(r.get("record_number"), r["flag"], r["position"], r["cigar"]) for r in mine])
    rows = []
    for index, r in enumerate(mine):
        end = ends(r["position"], r["cigar"])[0]
        same = index == the_one
        if (r["is_the_record_of_the_line"] == "yes") != same:
            raise SystemExit(f"reading {reading}: the table of the helper marks another record than the rule finds")
        rows.append([r["flag"], r["kind"], r["strand"], r["position"], end, r["mapq"], "yes" if same else "no", f"`{r['cigar']}`"])
    text = md(["Flag", "Kind", "Strand", "First base on the transcript", "Last base", "MAPQ", f"Record {line['record_number']} of the line", "CIGAR"], rows, right=(0, 3, 4, 5))
    return len(rows), text


summary, parts, facts, splits = [], [], [], []
for reading, line in enumerate(draw, 1):
    intron = introns[(line["transcript_id"], line["junction_index"])]
    mine = [r for r in records if r["reading"] == str(reading)]
    at = {(b["which"], b["record"]): b for b in bases if b["reading"] == str(reading)}
    by_number = {r["record"]: r for r in mine}
    before, after = by_number[line["record_before"]], by_number[line["record_after"]]
    holders = [r for r in mine if int(r["intron_bases_aligned"]) > 0]
    part = [f"### Reading {reading}: `{line['gene_id']}`, junction {line['junction_index']} of `{line['transcript_id']}`, read `{line['read_name']}`\n"]
    part.append(f"- The line of the draw: run 003 `{line['class_in_run_003']}`, the stage `{line['category']}`, `audit_stratum` `{line['audit_stratum']}`, `majority_in_run_003` `{line['majority_in_run_003']}`, "
                f"`records` {line['records']}, `record_before` {line['record_before']}, `record_after` {line['record_after']}, `extra` {line['extra']}, `intron_aligned` {line['intron_aligned']}, `intron_skipped` {line['intron_skipped']}. {READ}")
    part.append(f"- The intron of the junction: `{intron['contig']}:{intron['intron_start']}-{intron['intron_end']}`, {n(intron['intron_length'])} bases (`legacy.junctions.tsv`). {READ}")
    part.append(f"- The read has {len(mine)} genome record{'s' if len(mine) != 1 else ''} in `genome/supporting.sam`. {RAN}\n")
    rows = [[r["record"], r["flag"], r["kind"], strand(r["strand"]), f"`{r['contig']}:{r['first']}-{r['last']}`", f"{n(r['read_first_aligned'])} to {n(r['read_last_aligned'])}",
             n(r["intron_bases_aligned"]), r["read_bases_at_the_intron"], n(r["intron_bases_deleted"]),
             ", ".join(name for name, key in (("`record_before`", "is_record_before"), ("`record_after`", "is_record_after")) if r[key] == "yes") or "."] for r in mine]
    part.append(md(["Record", "Flag", "Kind", "Strand", "Genome", "Read bases aligned (first to last)", "Intron bases aligned", "Read bases aligned to the intron", "Intron bases deleted", "In the line of the draw"], rows, right=(0, 1, 6, 8)))

    rows = []
    for which, column in (("read_base_before", "record_before"), ("read_base_after", "record_after"), ("probe_before", "record_before"), ("probe_after", "record_after")):
        b = at[(which, line[column])]
        distance, side = against(int(b["genome_base"]), intron)
        rows.append([f"`{which}`", n(b["read_base"]), b["record"], f"`{b['operation']}`", b["operation_read_bases"], b["operation_reference"], f"`{b['contig']}:{b['genome_base']}`",
                     f"{n(distance)} {side} of the intron", b["genome_column_of_the_table"] if b["genome_column_of_the_table"] != "." else "", b["same_as_the_table"] if b["same_as_the_table"] != "." else ""])
        if b["same_as_the_table"] == "no":
            raise SystemExit(f"reading {reading}: {which} is not where the table says")
    part.append("The two central read bases and the two probes, each followed through the CIGAR of the record that the line names for it:\n")
    part.append(md(["Read base", "Number", "Record", "Operation that holds it", "Read bases of the operation", "Genome bases of the operation", "Genome base", "Against the intron", "`genome_before` or `genome_after` of the line", "The same"], rows, right=(1, 2)))

    central_before, central_after = at[("read_base_before", line["record_before"])], at[("read_base_after", line["record_after"])]
    g_before, g_after = int(central_before["genome_base"]), int(central_after["genome_base"])
    r_before, r_after = int(line["read_base_before"]), int(line["read_base_after"])
    d_before, side_before = against(g_before, intron)
    d_after, side_after = against(g_after, intron)
    said = []
    if line["record_before"] == line["record_after"]:
        record = before
        said.append(f"**One record holds all four read bases:** {describe(record)}.")
        between_read, between_genome = abs(r_before - r_after) - 1, abs(g_before - g_after) - 1
        if between_read == 0 and between_genome == 0 and central_before["operation"] == central_after["operation"]:
            together = f"They are next to each other in the genome, inside one `{central_before['operation']}` operation"
        elif (central_before["operation"], central_before["operation_reference"]) == (central_after["operation"], central_after["operation_reference"]):
            together = (f"Between them lie {between_read} read base{'s' if between_read != 1 else ''} in the read and {between_genome} genome base{'s' if between_genome != 1 else ''} in the genome, "
                        f"all inside one `{central_before['operation']}` operation")
        else:
            together = (f"Between them lie {between_read} read base{'s' if between_read != 1 else ''} in the read and {between_genome} genome base{'s' if between_genome != 1 else ''} in the genome: "
                        f"they are in two operations, `{central_before['operation']}` and `{central_after['operation']}`, with a deletion of {between_genome} genome bases between")
        if side_before != side_after:
            raise SystemExit(f"reading {reading}: the two central bases lie on two sides of the intron")
        said.append(f"The central read bases {n(r_before)} and {n(r_after)} lie at `{central_before['contig']}:{g_before}` and `{central_after['contig']}:{g_after}`. {together}, "
                    f"{n(d_before)} and {n(d_after)} bases {side_before} of the intron.")
        said.append("The two probes lie at the genome bases that the line gives as `genome_before` and `genome_after`.")
        (holder,) = holders
        clause, low, high = with_intron(holder, intron)
        away = min(abs(x - y) for x in (r_before, r_after) for y in (low, high))
        if holder["record"] == record["record"]:
            said.append(f"**The same record has the intron:** {clause}. Those read bases are {n(away)} read bases away from the central read bases. No other record of the read has a base of the intron aligned.")
        else:
            said.append(f"**Another record has the intron:** record {holder['record']} ({holder['kind']}, flag {holder['flag']}, read bases {n(holder['read_first_aligned'])} to {n(holder['read_last_aligned'])}) has {clause}. "
                        f"Those read bases are {n(away)} read bases away from the central read bases. Record {record['record']} has no base of the intron aligned, and no other record has one.")
        facts.append({"reading": reading, "genome": min(d_before, d_after), "away": away, "same": holder["record"] == record["record"], "records": len(mine),
                      "aligned": int(holder["intron_bases_aligned"]), "deleted": int(holder["intron_bases_deleted"]), "length": int(intron["intron_length"]), "gene": line["gene_id"]})
        summary.append([reading, f"`{line['gene_id']}`", f"`{line['audit_stratum']}`", f"`{line['majority_in_run_003']}`", f"`{line['category']}`", len(mine),
                        f"{record['record']} ({record['kind']})", f"{n(min(d_before, d_after))} {side_before}", f"{holder['record']} ({holder['kind']})",
                        f"{n(holder['intron_bases_aligned'])} of {n(intron['intron_length'])}", n(away)])
        part.append(" ".join(said) + f" {RAN}\n")
    else:
        said.append(f"**Two records hold the read bases.** `record_after`: {describe(after)}. It holds read base {n(r_after)} at `{central_after['contig']}:{g_after}`, {n(d_after)} {side_after} of the intron, and `probe_after`.")
        said.append(f"`record_before`: {describe(before)}. It holds read base {n(r_before)} at `{central_before['contig']}:{g_before}`, {n(d_before)} {side_before} of the intron, and `probe_before`.")
        a_low, a_high = int(after["read_first_aligned"]), int(after["read_last_aligned"])
        b_low, b_high = int(before["read_first_aligned"]), int(before["read_last_aligned"])
        if b_low <= a_high:
            in_read = f"the two records share {n(a_high - b_low + 1)} read base{'s' if a_high - b_low else ''} ({n(b_low)} to {n(a_high)} are aligned in both)"
        elif b_low == a_high + 1:
            in_read = f"the two records meet: one ends with read base {n(a_high)} and the other starts with read base {n(b_low)}, with no read base between them and none in both"
        else:
            in_read = f"{n(b_low - a_high - 1)} read bases lie between the two records"
        gap_first, gap_last = int(after["last"]) + 1, int(before["first"]) - 1
        said.append(f"**Between them.** In the read, {in_read}. In the genome, record {after['record']} ends at {after['last']} and record {before['record']} starts at {before['first']}: "
                    f"the {n(gap_last - gap_first + 1)} genome bases {gap_first} to {gap_last} lie between them, and neither record covers them. The intron is {intron['intron_start']} to {intron['intron_end']}. "
                    f"Both records are on the forward strand of the same contig." if (after["strand"], before["strand"]) == ("+", "+") else "STRANDS DIFFER")
        both = [r for r in holders if r["record"] in (after["record"], before["record"])]
        for r in both:
            low, high = span_of(r["read_bases_at_the_intron"])
            said.append(f"Record {r['record']} has {n(r['intron_bases_aligned'])} base of the intron aligned, its last one: read base {n(high)} on the first base of the intron.")
        if not both:
            said.append("Neither of the two records has a base of the intron aligned.")
        part.append(" ".join(said) + f" {RAN}\n")
        others = [r for r in holders if r["record"] not in (after["record"], before["record"])]
        big = max(others, key=lambda r: int(r["intron_bases_aligned"]))
        clause, low, high = with_intron(big, intron)
        away = min(abs(x - y) for x in (r_before, r_after) for y in (low, high))
        text = (f"**The record with the intron:** {describe(big)} has {clause}. Those read bases are {n(away)} read bases away from the central read bases. "
                f"The read bases after {n(big['read_last_aligned'])} are soft-clipped in that record.")
        rest = [r for r in others if r is not big]
        for r in rest:
            l2, h2 = span_of(r["read_bases_at_the_intron"])
            text += f" Record {r['record']} ({r['kind']}) has {n(r['intron_bases_aligned'])} base of the intron aligned, read base {n(h2)}."
        part.append(text + f" {RAN}\n")
        splits.append({"between": gap_last - gap_first + 1, "aligned": int(big["intron_bases_aligned"]), "length": int(intron["intron_length"]),
                       "shared": max(0, a_high - b_low + 1), "kinds": {after["kind"], before["kind"]}, "big": big["kind"]})
        elsewhere = [r for r in mine if r["record"] not in (after["record"], before["record"], big["record"])]
        part.append("The other records of the read cover these read bases and genome bases: " + "; ".join(
            f"record {r['record']} ({r['kind']}) read bases {n(r['read_first_aligned'])} to {n(r['read_last_aligned'])} at {r['first']}-{r['last']}" for r in elsewhere) + f". {RAN}\n")
        summary.append([reading, f"`{line['gene_id']}`", f"`{line['audit_stratum']}`", f"`{line['majority_in_run_003']}`", f"`{line['category']}`", len(mine),
                        f"{after['record']} and {before['record']} (both {before['kind']})", f"{n(d_after)} {side_after}, {n(d_before)} {side_before}", f"{big['record']} ({big['kind']})",
                        f"{n(big['intron_bases_aligned'])} of {n(intron['intron_length'])}", n(away)])
    count, text = transcript_table(reading, line)
    part.append(f"The {count} record{'s' if count != 1 else ''} of the read on this transcript in `draw.transcript.sam`. The record of the line is the one with the flag, first base, last base, and clips of record {line['record_number']} in the evidence table of run 006. {RAN}\n")
    part.append(text)
    parts.append("\n".join(part))

same = [f for f in facts if f["same"]]
(other,) = [f for f in facts if not f["same"]]
if not all(f["records"] == 1 and f["aligned"] == f["length"] for f in same) or len(splits) != 2 or splits[1]["shared"] != 0:
    raise SystemExit("the summary sentences do not fit the readings")
if any(s["kinds"] != {"supplementary"} or s["big"] != "primary" for s in splits):
    raise SystemExit("the summary sentences do not fit the two split readings")
sam = (review / "draw.transcript.sam").read_text().splitlines()
if not all(int(x.split("\t")[1]) & 256 and x.split("\t")[9] == "*" for x in sam):
    raise SystemExit("not every transcript record is secondary without a sequence")
blocks = sum(x.startswith("== ") for x in (review / "draw.records.txt").read_text().splitlines())
job, name, state, start, elapsed, cpus, mem, node, code = sacct_line.split("|")
head = f"""# Run 006, the review agent's draw: twelve more readings, record by record

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 10 December 2026
Asked for in: the notes of 10 December 2026, "the review agent's draw for run 006", after the review of pull request 32

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

The review agent drew twelve readings from `reads/probe50.opposed.tsv` of run 006. I chose none and changed none. This note shows the genome records and the transcript records of the twelve reads and says, for each, where the read bases lie. It changes no result of run 006, and it does not say whether a reading is a copy. Neither rule is truth. {READ} (the notes)

## 1. What the records show, in short

- {RAN} **The {len(facts)} readings that the stage calls `elsewhere`.** In each, one primary record holds the two central read bases and the two probes at one place of the genome, on the contig of the intron and away from it: {n(min(f["genome"] for f in facts))} to {n(max(f["genome"] for f in facts))} genome bases from the intron. The probes lie where the tables say.
- {RAN} **In {len(same)} of the {len(facts)}, that same record also has the whole intron aligned,** with other read bases, {n(min(f["away"] for f in same))} to {n(max(f["away"] for f in same))} read bases away from the central ones. It is the only genome record of the read. So the read bases that the transcript record puts at the junction are not the read bases that lie at the intron in the genome.
- {RAN} **In the other one (reading {other["reading"]}, `{other["gene"]}`), the read has {other["records"]} records.** The primary record holds the four read bases and has no base of the intron. A supplementary record has {other["aligned"]} of the {other["length"]} bases of the intron aligned and {other["deleted"]} deleted, {n(other["away"])} read bases away from the central ones.
- {RAN} **The two readings of `CG40196`.** Two supplementary records hold the read bases, one on each side of the intron. In the read they share {splits[0]["shared"]} read bases in one reading and meet without a gap in the other. In the genome, {n(splits[0]["between"])} and {n(splits[1]["between"])} bases lie between them that neither covers, at the place of the intron of {n(splits[0]["length"])} bases. The primary record of each read covers the first part of the read, has {n(splits[0]["aligned"])} and {n(splits[1]["aligned"])} bases of the intron aligned with other read bases, and has the rest of the read soft-clipped.
- {READ} The notes take the record that has bases of the intron aligned as the record from which run 003 said `intron_present`. I did not run the script of run 003 again to see which record it read.

The twelve readings side by side: {RAN}

"""
head += md(["Reading", "Gene", "`audit_stratum`", "`majority_in_run_003`", "The stage", "Genome records of the read", "Record that holds the central read bases", "Genome bases from the intron",
            "Record with the most intron bases aligned", "Intron bases aligned in it", "Read bases between those and the central read bases"], summary, right=(0, 5, 10))

check = (review / "draw.check.txt").read_text().rstrip()
times = []
for step in ("step1", "step2"):
    text = (review / f"{step}.time").read_text()
    wall = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (.*)", text).group(1)
    rss = int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", text).group(1))
    times.append((step, wall, rss))
head += f"""
## 2. Commands, job, and deviations

- {RAN} Commit `{(review / 'commit.txt').read_text().strip()}`, the checkout of run 006, with its environment and its variables `S`, `J`, and `TX_BAM`. `git status --porcelain` printed nothing before and after.
- {RAN} The draw is at `review/draw.tsv` in the run directory, a copy of the file that Rhyker gave me (`RetroDetector run 006 independent review draw 2026-12-10.tsv`), byte for byte (`cmp`). Its SHA-256 is `{(review / 'draw.sha256').read_text().split()[0]}`.
- {RAN} One Slurm job, `{job}` (`{name}`, `provenance/review.sbatch`): {cpus} cores, {mem} asked, started {start}, wall time {elapsed}, {state}, exit code {code}.

Step 1 of the notes, as it ran: {RAN}

```sh
python $S/show_records.py --around 80 review/draw.tsv $J genome/supporting.sam > review/draw.records.txt
```

Step 2 of the notes, as it ran: {RAN}

```sh
tail -n +2 review/draw.tsv | cut -f4 | sort -u > review/names.txt
samtools view -N review/names.txt $TX_BAM > review/draw.transcript.sam
```

- {RAN} `show_records.py` took the draw with its two extra columns, so no copy without them was made. It printed {blocks} blocks, one for each line. It took {times[0][1]} and {times[0][2] / 2**20:.2f} GiB (`/usr/bin/time -v`).
- {RAN} `draw.transcript.sam` has {len(sam)} records of the twelve reads, on all transcripts, without header lines. All {len(sam)} are secondary records with `*` for the sequence, which is why the file is small. The command took {times[1][1]}.

Deviations and additions: {RAN}

1. {RAN} **A check of the draw that the notes do not ask for.** Each of the twelve lines is a line of `reads/probe50.opposed.tsv` of run 006 in its first 20 columns. What the check printed is below.
2. {RAN} **A helper for step 3,** `provenance/review_trace.py`. It follows read bases through CIGAR strings with the function `operations` of `show_records.py`, which it imports from the checkout and does not change. So read bases are counted as that script counts them: in the read as it was sequenced, with hard clips counted. It wrote the three tables `provenance/trace.*.tsv`. The sentences of section 4 were made from those tables by `provenance/review_md.py`, and I read each of them against `draw.records.txt`.
3. {RAN} **The record of the line among the transcript records.** `samtools view -N` gives no record numbers. I took the twelve lines of the evidence table of run 006 with the record numbers of the draw (`provenance/trace.evidence_rows.tsv`) and marked the transcript record that has the same flag, first base, last base, and clips. Exactly one record matches for each reading.
4. {RAN} **A SAM file is committed.** The specification of run 006 says to commit no SAM file. The notes ask for `draw.transcript.sam` by name, so it is here: {(review / 'draw.transcript.sam').stat().st_size:,} bytes, no read sequence in it.
5. {RAN} `draw.sha256`, `names.txt`, the two `/usr/bin/time` files, and the output of the job are under `provenance/`.

```
{check}
```

## 3. The draw

`draw.tsv`, whole. The columns `gene_id` to `category` and the two columns that the review agent added first, then the other columns of the line: {RAN}

"""
first = ("gene_id", "transcript_id", "junction_index", "read_name", "class_in_run_003", "category", "audit_stratum", "majority_in_run_003")
rest = [k for k in draw[0] if k not in first]
head += md(["Reading", *(f"`{k}`" for k in first)], [[i, *(f"`{line[k]}`" for k in first)] for i, line in enumerate(draw, 1)], right=(0,))
head += "\n" + md(["Reading", *(f"`{k}`" for k in rest)], [[i, *(line[k] for k in rest)] for i, line in enumerate(draw, 1)], right=range(0, len(rest) + 1))
head += f"""
## 4. The twelve readings

How to read the tables: {READ}

- {READ} Read bases are counted in the read as it was sequenced, from 1, with hard-clipped bases counted, as `show_records.py` and the tables of the stage count them. A record of the reverse strand runs from high read bases to low ones.
- {READ} `read_base_before` and `read_base_after` are the two central read bases, on the two sides of the junction in the transcript record. `probe_before` and `probe_after` are 50 read bases out from them. `genome_before` and `genome_after` of the tables are the genome bases of the probes.
- {RAN} "Read bases aligned" of a record are its first and last read base in an `M` or `I` operation. "Intron bases aligned" are the genome bases of the intron that lie in an `M` operation of the record.
- {READ} "The record of the line" among the transcript records is the supporting record of the evidence table, the one that `record_number` names.

"""
tail = f"""
## 5. `draw.records.txt`, whole, as `show_records.py` wrote it

```
{(review / 'draw.records.txt').read_text().rstrip()}
```

## 6. Files

| Path in `docs/dev/run-reports/006/review/` | What it is |
|---|---|
| `review.md` | This note |
| `draw.tsv` | The draw of the review agent, unchanged |
| `draw.records.txt` | Step 1: the genome records of the twelve reads, from `show_records.py --around 80` |
| `draw.transcript.sam` | Step 2: the transcript records of the twelve reads |
| `provenance/trace.genome_records.tsv` | Every genome record of each reading: what it covers of the read and of the genome, and what it has at the intron |
| `provenance/trace.read_bases.tsv` | The four read bases of each reading in every genome record of the read |
| `provenance/trace.transcript_records.tsv` | The records of each read on the transcript of its line |
| `provenance/trace.evidence_rows.tsv` | The twelve lines of the evidence table of run 006 that the draw names |
| `provenance/review.sbatch`, `provenance/review_trace.py`, `provenance/review_md.py` | The job script and the two helpers |
| `provenance/rd006_review-{job}.out`, `.err` | The output of the job |
| `provenance/draw.sha256`, `draw.check.txt`, `names.txt`, `commit.txt`, `step1.time`, `step2.time` | Small files of the job |

`files.sha256` of `docs/dev/run-reports/006/` now lists these files too. Its 95 earlier lines are unchanged. {RAN}
"""
as_before = head + "\n".join(parts) + tail

# ---- section 7: the correction ----
first_text = (first_dir / "review.md").read_text()
sections_same = as_before == first_text
if not sections_same:
    Path(str(out) + ".sections-1-to-6.diff").write_text("".join(difflib.unified_diff(
        first_text.splitlines(True), as_before.splitlines(True), "review.md of the first version", "sections 1 to 6 as made now")))
old = table(first_dir / "trace.transcript_records.tsv")
if len(old) != len(transcripts) or any((a["reading"], a["flag"], a["position"], a["cigar"]) != (b["reading"], b["flag"], b["position"], b["cigar"]) for a, b in zip(old, transcripts)):
    raise SystemExit("the table of the first version and the corrected one do not list the same records in the same order")
old_yes = [i for i, r in enumerate(old) if r["is_the_record_of_the_line"] == "yes"]
new_yes = [i for i, r in enumerate(transcripts) if r["is_the_record_of_the_line"] == "yes"]
wrong = [i for i in old_yes if i not in new_yes]
if [i for i in new_yes if i not in old_yes]:
    raise SystemExit("a record that is now the record of the line was not marked in the first version")


def insertion(cigar):
    return max([int(length) for length in re.findall(r"(\d+)I", cigar)], default=0)


def about(r):
    return f"{n(r['position'])} to {n(r['last_base'])}", r["record_number"], n(insertion(r["cigar"]))


wrong_rows = []
for i in wrong:
    (right,) = [j for j in new_yes if transcripts[j]["reading"] == transcripts[i]["reading"]]
    bad, good = transcripts[i], transcripts[right]
    wrong_rows.append([bad["reading"], i + 2, *about(bad), right + 2, *about(good)])
same_file = {name: (first_dir / name).read_bytes() == (trace / name).read_bytes() for name in ("trace.genome_records.tsv", "trace.read_bases.tsv", "trace.evidence_rows.tsv")}
c_job, c_name, c_state, c_start, c_elapsed, c_cpus, c_mem, c_node, c_code = correction_line.split("|")
a_job, _a_name, a_state, a_start, a_elapsed, _a_cpus, _a_mem, _a_node, a_code = attempt_line.split("|")
attempt_files = ("trace.genome_records.tsv", "trace.read_bases.tsv", "trace.transcript_records.tsv", "trace.evidence_rows.tsv", "draw.transcript.record_numbers.tsv")
attempt_same = [name for name in attempt_files if (attempt_dir / name).read_bytes() == (trace / name).read_bytes()]
attempt_said = (f"All {len(attempt_files)} files that it wrote before that are byte for byte those of the second run" if len(attempt_same) == len(attempt_files)
                else f"Of the {len(attempt_files)} files that it wrote before that, {len(attempt_same)} are byte for byte those of the second run, and the others DIFFER")
numbers = table(trace / "draw.transcript.record_numbers.tsv")
by_rule = sum(r["flag_first_last_and_clips_of_the_evidence_line"] == "yes" for r in transcripts)
by_rule_and_line = sum(r["flag_first_last_and_clips_of_the_evidence_line"] == "yes" and r["is_the_record_of_the_line"] == "yes" for r in transcripts)
if len(new_yes) != len(draw) or by_rule_and_line != len(draw):
    raise SystemExit("not one record of the line for each reading")
word = lambda same: "byte for byte the table of the first version" if same else "NOT the table of the first version, byte for byte"  # noqa: E731
correction = f"""
## 7. Correction of 10 December 2026, after the review of pull request 39

Sections 1 to 6 are as they were. This section was added, and one table under `provenance/` was made again. {RAN}

- {READ} **What was wrong.** The review agent found that `provenance/trace.transcript_records.tsv` marked {len(old_yes)} records with `is_the_record_of_the_line` `yes` for {len(draw)} readings (the notes of 10 December 2026, "one correction for pull request 39"). The first `review_trace.py` matched a record by flag and first base. `review_md.py` also asked for the last base and the clips, and for exactly one record. So sections 1 to 6 named the right {len(draw)} records, and the table named {len(wrong)} more.
- {RAN} **The {len(wrong)} records that were wrongly marked,** by their line in the table (the header is line 1). The table has the same records in the same order in both versions:

"""
correction += md(["Reading", "Line wrongly `yes`", "Its transcript bases", "Its record number", "Longest insertion in its CIGAR", "Line rightly `yes`", "Its transcript bases", "Its record number", "Longest insertion in its CIGAR"],
                 wrong_rows, right=range(9))
correction += f"""
- {RAN} **One rule for both scripts,** in `provenance/review_rule.py`, which `review_trace.py` and `review_md.py` both import. The record of the line is the record with the `record_number` of the line, counted in the full transcript BAM as `retrodetector junction-evidence` counted it. That record must also have the flag, first base, last base, and clips of the line of the evidence table. Both scripts stop unless each reading has exactly one record, and `review_md.py` stops if the table marks another record than the rule finds.
- {RAN} **The record numbers.** `samtools view $TX_BAM` was read once more and the records of the twelve reads were written with their position among all records (`provenance/draw.transcript.record_numbers.tsv`, {len(numbers)} lines; the command is in `provenance/review_correction.sbatch`). Without the numbers they are the {len(numbers)} records of `draw.transcript.sam`, in the same order (`cmp`). Nothing was aligned, and steps 1 and 2 were not run again.
- {RAN} **The corrected table** marks {len(new_yes)} records, one for each reading. Its new column `flag_first_last_and_clips_of_the_evidence_line` is `yes` for {by_rule} records, and they are the same {by_rule_and_line}: the record number and the four values name the same record in every reading. Four more columns are new: `record_number`, `last_base`, `left_clip`, and `right_clip`.
- {RAN} **`trace.evidence_rows.tsv` is now written by `review_trace.py`,** which takes a line of the evidence table by record number, read, transcript, and junction together. The first version was made with an `awk` command on the login node, by the same four values, and that command was in no script of this folder. The new file is {word(same_file["trace.evidence_rows.tsv"])}.
- {RAN} **The other two tables.** `trace.genome_records.tsv` is {word(same_file["trace.genome_records.tsv"])}, and `trace.read_bases.tsv` is {word(same_file["trace.read_bases.tsv"])}.
- {RAN} **Sections 1 to 6** were made again by the corrected `review_md.py` from the corrected tables. {"They came out byte for byte as they were in the first version." if sections_same else "They did NOT come out as they were. The difference is in `provenance/review.md.sections-1-to-6.diff`, and the text above is the new one."}
- {RAN} **The job.** `{c_job}` (`{c_name}`, `provenance/review_correction.sbatch`): {c_cpus} cores, {c_mem} asked, started {c_start}. It is the second run of that script. The first run, `{a_job}` (started {a_start}, {a_state}, exit code {a_code}), wrote the tables and stopped at its last step, `review_md.py`, with a `TypeError`: my corrected script used the name `first` for two things. I changed that name and nothing else, and ran the job again into new directories. {attempt_said}. The output of both runs is under `provenance/`.
- {RAN} **Nothing else was changed:** not the draw, not `draw.records.txt`, not `draw.transcript.sam`, and no table of run 006 outside `review/`. This section does not say whether a reading is a copy.

The first version is kept under `provenance/first-version/`. Where sections 2 and 6 name one of these paths, the file of the first job is now there: {RAN}

| Path as sections 2 and 6 name it | Where the first version is now | What is at the old path now |
|---|---|---|
| `provenance/trace.transcript_records.tsv` | `provenance/first-version/trace.transcript_records.tsv` | The corrected table |
| `provenance/trace.evidence_rows.tsv` | `provenance/first-version/trace.evidence_rows.tsv` | The file that the corrected helper wrote |
| `provenance/trace.genome_records.tsv`, `provenance/trace.read_bases.tsv` | `provenance/first-version/`, same names | The tables that the corrected helper wrote |
| `provenance/review_trace.py`, `provenance/review_md.py` | `provenance/first-version/`, same names | The corrected helpers |
| `provenance/review.sbatch` | `provenance/first-version/review.sbatch` | Nothing. It is the script of the first job, which ran steps 1 and 2 and the first helper. The correction ran as `provenance/review_correction.sbatch` |
| `provenance/rd006_review-{job}.out`, `.err` | `provenance/first-version/`, same names | Nothing. The output of the correction is `provenance/rd006_review_correction-{a_job}.out`, `.err` (the first run) and `provenance/rd006_review_correction-{c_job}.out`, `.err` |

New files: `provenance/review_rule.py`, `provenance/review_correction.sbatch`, `provenance/draw.transcript.record_numbers.tsv`, `provenance/correction.check.txt`, and the output of the job. The small files of steps 1 and 2 (`draw.sha256`, `draw.check.txt`, `names.txt`, `commit.txt`, `step1.time`, `step2.time`) are where they were. `files.sha256` of `docs/dev/run-reports/006/` lists the files as they are now, and its 95 lines for the files outside `review/` are unchanged. {RAN}
"""
out.write_text(as_before + correction)
print(out, len((as_before + correction).splitlines()), "lines;", "sections 1 to 6 are byte for byte those of the first version" if sections_same else "SECTIONS 1 TO 6 DIFFER from the first version")
