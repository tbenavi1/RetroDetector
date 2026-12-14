#!/usr/bin/env python3
"""Run 019: the tables of the report, as Markdown fragments, from the files of the run.

    report_tables.py WORK CHECKOUT OUT

Written by the HPC agent. It reads the five files of ``score/``, and for every line the tables and
summaries that count and name no gene (``bam/<line>/reads_in.tsv``, the summary JSON of the two
stages, and ``junction/<line>/<line>.aligned.conditions.tsv``). It reads no table of a line that
has a row for a gene or an intron, no read name, and no sequence, and it looks no gene up: a gene
in a fragment is one that a file of ``score/`` names, which are the genes of the ten events.

Every number of a fragment is read from a file. Where the text says that counts are the same, or
that every event has one result at the three cutoffs, the script has compared them, and it stops
when the files do not say what the sentence would say.
"""

from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path

work, checkout, out = (Path(p) for p in sys.argv[1:4])
out.mkdir(parents=True, exist_ok=True)
RAN, READ = "**[ran]**", "**[read]**"
LINES = ("303", "306", "335", "380", "399", "427", "437", "714", "859")
CONDITIONS = ("as_now", "aligned_5_and_boundary_aligned", "gapless_5")
CUTOFFS = ("10", "5", "2")
SPEC = checkout / "docs/dev/run-specs/019-the-scored-run-on-the-lines-of-tan-2016.md"


def rows_of(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def number(text) -> str:
    text = str(text)
    return f"{int(text):,}" if re.fullmatch(r"-?\d+", text) else text


def code(text: str) -> str:
    return text if text in (".", "") else f"`{text}`"


def table(header: list[str], rows: list[list], right: set[int] = frozenset()) -> str:
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---:" if i in right else "---" for i in range(len(header))) + "|"]
    for row in rows:
        lines.append("| " + " | ".join(str(cell) for cell in row) + " |")
    return "\n".join(lines) + "\n"


def write(name: str, *parts: str) -> None:
    (out / f"{name}.md").write_text("\n\n".join(part.rstrip("\n") for part in parts if part.strip()) + "\n")


summary = json.loads((work / "score/tan-2016.summary.json").read_text())
events = rows_of(work / "score/tan-2016.events.tsv")
introns = rows_of(work / "score/tan-2016.introns.tsv")
shared = rows_of(work / "score/tan-2016.shared.tsv")
genes = rows_of(work / "score/tan-2016.genes.tsv")
PRIMARY = summary["primary_condition"]
CUTOFF = str(summary["primary_cutoff"])
assert PRIMARY == "aligned_5_and_boundary_aligned" and CUTOFF == "10", (PRIMARY, CUTOFF)
assert len(events) == summary["events"] == 10
by_event = {row["event"]: row for row in events}

# ---- 1. the primary result
results = summary["primary_results"]
found = results["found"]
assert found == summary["found"][PRIMARY][CUTOFF] == sum(row["primary_result"] == "found" for row in events)
assert all(row["primary_condition"] == PRIMARY for row in events)
counted = {key: sum(row["primary_result"] == key for row in events) for key in results}
assert counted == results, (counted, results)
assessable = summary["assessable"]
assert assessable == sum(row["eligibility"] == "eligible" for row in events)
head = (
    f"**Of the ten events, {found} are `found` under the primary condition (`{PRIMARY}`) at {CUTOFF} molecules: "
    f"{found} of {summary['events']}, and {found} of the {assessable} that are assessable.** "
    f"Of the other {summary['events'] - found}, {results['below_the_cutoff']} are `below_the_cutoff`, {results['zero']} "
    f"{'is' if results['zero'] == 1 else 'are'} `zero`, and {results['not_assessable']} are `not_assessable` "
    f"(`score/tan-2016.summary.json`, `primary_results`). {RAN}"
)
rows = []
for row in events:
    reason = "" if row["eligibility_reason"] == "." else f" (`{row['eligibility_reason']}`)"
    rows.append([row["event"], row["line"], ", ".join(code(g) for g in row["gene_ids"].split(";")), f"`{row['eligibility']}`{reason}",
                 row["depth_at_168_mb"], row["mate_lengths"].replace(";", ", "), row[f"most_{PRIMARY}"], f"`{row['primary_result']}`"])
write("primary", head, "",
      f"The result of each of the ten events, from `score/tan-2016.events.tsv` (`primary_result`). \"Most\" is the most molecules at one eligible intron under the primary condition; molecules of two introns are never added: {RAN}", "",
      table(["Event", "Line", "Gene", "Eligibility", "Depth at 168 Mb", "Mate lengths", f"Most, `{PRIMARY}`", "Primary result"], rows, {4, 6}))

# ---- 2. beside it
rows = []
for row in events:
    cells = [row["event"], row["line"]]
    for condition in CONDITIONS:
        cells.append(row[f"most_{condition}"])
        cells += [f"`{row[f'{condition}_at_{cutoff}']}`" for cutoff in CUTOFFS]
    rows.append(cells)
header = ["Event", "Line"]
for condition in CONDITIONS:
    header += [f"Most, `{condition}`", "At 10", "At 5", "At 2"]
count_rows = [[f"`{condition}`"] + [summary["found"][condition][cutoff] for cutoff in CUTOFFS] for condition in CONDITIONS]
for condition in CONDITIONS:
    for cutoff in CUTOFFS:
        assert summary["found"][condition][cutoff] == sum(row[f"{condition}_at_{cutoff}"] == "found" for row in events)
write("beside",
      f"The events that are `found`, of ten, under each condition and at each cutoff (`score/tan-2016.summary.json`, `found`). The primary result is the one number of the line of `{PRIMARY}` at 10; **the eight others stand beside it and are never added to it**: {RAN}", "",
      table(["Condition", "At 10", "At 5", "At 2"], count_rows, {1, 2, 3}), "",
      f"The ten events with `most_<condition>` and the nine results of each (`score/tan-2016.events.tsv`): {RAN}", "",
      table(header, rows, {2, 6, 10}))

# ---- 3. every candidate intron
rows = []
for row in introns:
    event = by_event[row["event"]]
    assert event["line"] == row["line"]
    rows.append([row["event"], row["line"], code(row["gene_id"]), code(row["intron"]), row["eligible"], row["junction_informative"], row["before"], row["supporting"],
                 row["resolved"], row[f"supporting_{PRIMARY}"], row["supporting_gapless_5"], event["depth_at_168_mb"], event["mate_lengths"].replace(";", ", ")])
write("introns",
      f"Every candidate intron, `score/tan-2016.introns.tsv` whole ({len(introns)} lines), with the depth and the lengths of the mates of its line joined from `score/tan-2016.events.tsv` by the event: {RAN}", "",
      table(["Event", "Line", "Gene", "Intron", "Eligible", "Junction informative", "`before`", "`supporting`", "`resolved`", f"`supporting_{PRIMARY}`", "`supporting_gapless_5`", "Depth at 168 Mb", "Mate lengths"], rows, {6, 7, 8, 9, 10, 11}))

# ---- 4. shared support
columns = list(shared[0])
assert {row["counts_are_of"] for row in shared} == {"as_now"}, {row["counts_are_of"] for row in shared}
rows = [[code(row[c]) if c in ("gene_id", "intron", "counts_are_of") else row[c] for c in columns] for row in shared]
write("shared",
      f"Shared support of the candidate introns, `score/tan-2016.shared.tsv` whole ({len(shared)} lines, {len(columns)} columns, under the names of the file). `other_genes_counted` is the last column: {RAN}", "",
      table([f"`{c}`" for c in columns], rows))

# ---- 5. the weaker table
columns = list(genes[0])
rows = [[code(row[c]) if c in ("gene_id", "that_intron") else row[c] for c in columns] for row in genes]
write("genes",
      f"The weaker table, `score/tan-2016.genes.tsv` whole ({len(genes)} lines, under the names of the file). It counts by gene, at any intron of the gene: {RAN}", "",
      table([f"`{c}`" for c in columns], rows))

# ---- 6. every line, as counts without a gene's name
reads_rows, total_secondary, runs_of = [], 0, {}
for line in LINES:
    for row in rows_of(work / f"bam/{line}/reads_in.tsv"):
        assert row["line"] == line
        if row["run"] != "all":
            runs_of.setdefault(line, [])
            if row["run"] not in runs_of[line]:
                runs_of[line].append(row["run"])
        total_secondary += int(row["secondary"]) if row["run"] == "all" else 0
        reads_rows.append([line, code(row["run"]) if row["run"] != "all" else "all", row["target"], number(row["reads_1"]), number(row["reads_2"]), number(row["records"]),
                           number(row["mapped_records"]), number(row["primary_mapped"]), number(row["secondary"]), number(row["supplementary"])])
runs = sum(len(v) for v in runs_of.values())
assert runs == 12, runs_of
second = "No file of a line has a secondary record, as the specification expected." if total_secondary == 0 else f"**The files of the lines have {total_secondary:,} secondary records, which the specification did not expect.**"
write("lines_reads",
      f"The reads and the mapped records of each run, and of the one file of each line (`all`), for both mappings (`bam/<line>/reads_in.tsv`, {runs} runs of {len(LINES)} lines). `reads_in.py` wrote a table for every line, so for every run `bwa mem` wrote exactly the first and the second mates that the preflight counted, and the file of each line has the mapped records of its runs, count for count. {second} {RAN}", "",
      table(["Line", "Run", "Target", "First mates", "Second mates", "Records that `bwa mem` wrote", "Mapped records", "Primary", "Secondary", "Supplementary"], reads_rows, {3, 4, 5, 6, 7, 8, 9}))

ORIGINS = sorted({o for line in LINES for o in json.loads((work / f"evidence/{line}/{line}.junction_evidence.summary.json").read_text())["supporting_records_by_origin"]})
CATEGORIES = ("elsewhere", "parent_with_intron", "parent_without_intron", "not_aligned", "unclear")
evidence_rows, genome_rows, group_rows, condition_rows = [], [], [], []
for line in LINES:
    e = json.loads((work / f"evidence/{line}/{line}.junction_evidence.summary.json").read_text())
    g = json.loads((work / f"genome/{line}/{line}.genome_evidence.summary.json").read_text())
    assert e["sample"] == g["sample"] == line and e["code_revision"] == g["code_revision"] == summary["genome_evidence_was_run_with"]["code_revision"]
    origin = e["supporting_records_by_origin"]
    assert set(origin) <= set(ORIGINS) and sum(origin.values()) == e["supporting_records"] <= e["evidence_rows"], (line, origin)
    evidence_rows.append([line, number(e["alignment_records"]), number(e["evidence_rows"]), number(e["supporting_records"]), *[number(origin.get(o, 0)) for o in ORIGINS], number(e["supporting_molecules"]),
                          number(e["junctions_with_support"]), number(e["junctions_meeting_min_support"]), number(e["genes_meeting_min_support"])])
    assert set(g["rows_by_category"]) == set(CATEGORIES) == set(g["molecule_junctions_by_category"])
    assert sum(g["rows_by_category"].values()) == g["evidence_rows"] == e["evidence_rows"]
    genome_rows.append([line, "rows", number(g["evidence_rows"])] + [number(g["rows_by_category"][c]) for c in CATEGORIES])
    genome_rows.append([line, "pairs of a molecule and a junction", number(sum(g["molecule_junctions_by_category"].values()))] + [number(g["molecule_junctions_by_category"][c]) for c in CATEGORIES])
    assert list(g["reads_by_read_group"]) == runs_of[line] or sorted(g["reads_by_read_group"]) == sorted(runs_of[line]), (line, list(g["reads_by_read_group"]))
    for run in runs_of[line]:
        r = g["reads_by_read_group"][run]
        group_rows.append([line, code(run), number(r["reads"]), number(r["with_a_genome_record_used"]), number(r["without_a_genome_record"]), number(r["with_unmapped_records_only"])])
    conditions = {row["condition"]: row for row in rows_of(work / f"junction/{line}/{line}.aligned.conditions.tsv")}
    for condition in CONDITIONS:
        c = conditions[condition]
        condition_rows.append([line, f"`{condition}`", number(c["rows_left"]), number(c["molecule_introns_left"]), number(c["introns_called_left"]), number(c["genes_called_left"])])
    assert conditions["as_now"]["introns_called_left"] == str(g["introns_meeting_min_support"]), line
write("lines_stages",
      f"The evidence at the junctions, step E (`evidence/<line>/<line>.junction_evidence.summary.json`). A row is a record at one junction that it crosses, so a record that crosses two junctions has two rows; a molecule is a line, a read group, and a read name: {RAN}", "",
      table(["Line", "Records read", "Rows", "Records that cross a junction", *[f"Of them `{o}`" for o in ORIGINS], "Molecules", "Junctions with a molecule", "Junctions with 10 or more", "Genes with such a junction"], evidence_rows, set(range(1, 8 + len(ORIGINS)))), "",
      f"The genome stage, step F (`genome/<line>/<line>.genome_evidence.summary.json`), by category, as rows and as pairs of a molecule and a junction: {RAN}", "",
      table(["Line", "Counted as", "All"] + [f"`{c}`" for c in CATEGORIES], genome_rows, set(range(2, 8))), "",
      f"The reads of each run in the evidence (`reads_by_read_group` of the same summaries). Every run of every line has reads there: {RAN}", "",
      table(["Line", "Run", "Reads in the evidence", "With a genome record used", "Without a genome record", "With unmapped records only"], group_rows, {2, 3, 4, 5}))
assert all(int(row[2].replace(",", "")) > 0 for row in group_rows)
write("lines_conditions",
      f"The introns and the genes that reach ten molecules under each of the three conditions, step G (`junction/<line>/<line>.aligned.conditions.tsv`: `rows_left`, `molecule_introns_left`, `introns_called_left`, and `genes_called_left`). **These are counts of all genes of a line, and no gene of them is named here or anywhere in this folder:** {RAN}", "",
      table(["Line", "Condition", "Rows left", "Molecules at an intron left", "Introns with 10 or more", "Genes with such an intron"], condition_rows, {2, 3, 4, 5}))

# ---- 7. the rehearsal
check = json.loads((work / "rehearsal/check.json").read_text())
assert check["the_scoring_script_reads_the_line"] is True and check["line"] == "rehearsal"
rehearsal_rows = [[code(row["run"]) if row["run"] != "all" else "all", row["target"], number(row["reads_1"]), number(row["reads_2"]), number(row["records"]), number(row["mapped_records"]),
                   number(row["primary_mapped"]), number(row["secondary"]), number(row["supplementary"])] for row in rows_of(work / "bam/rehearsal/reads_in.tsv")]
reach = check["introns_reaching"]
write("rehearsal",
      f"`rehearsal/check.json`: `the_scoring_script_reads_the_line` is `true`, for the line `rehearsal` with the runs {' and '.join(code(r) for r in check['runs'])}, rule version {check['rule_version']}, "
      f"primary condition `{check['primary_condition']}`, and code revision `{check['code_revision']}`. The script ended without an error, so both runs of the rehearsal have reads in the evidence. {RAN}", "",
      f"The counts of the check, **which are a sign that the path ran and no result** (two million pairs of ISO1, which is development data): {check['introns_in_the_table']} introns in the table, {check['introns_with_a_molecule_at_another_gene']} with a molecule at another gene, and introns reaching 10, 5, and 2 molecules: "
      + "; ".join(f"`{c}` {reach[c]['10']}, {reach[c]['5']}, {reach[c]['2']}" for c in CONDITIONS) + f". {RAN}", "",
      f"`bam/rehearsal/reads_in.tsv`: {RAN}", "",
      table(["Run", "Target", "First mates", "Second mates", "Records that `bwa mem` wrote", "Mapped records", "Primary", "Secondary", "Supplementary"], rehearsal_rows, set(range(2, 9))))

# ---- what the specification expected, beside what was counted
expected = {}
for line in SPEC.read_text().splitlines():
    match = re.match(r"\| (T\d\d) \| (\d+) \| ([^|]+) \| ([0-9.]+) \| ([^|]*)\|", line)
    if match:
        expected[match[1]] = (match[2], match[3].strip(), match[4], match[5].strip())
assert sorted(expected) == sorted(by_event), sorted(expected)
rows, far = [], []
for row in introns:
    line, eligible, mean, chance = expected[row["event"]]
    assert line == row["line"]
    rows.append([row["event"], row["line"], code(row["intron"]), row["eligible"], mean, chance or ".", row["before"], row[f"supporting_{PRIMARY}"]])
    if row["eligible"] == "yes" and (int(row["before"]) > 2 * float(mean) or int(row["before"]) < float(mean) / 2):
        far.append(f"{row['event']} ({row['before']}, where the mean was {mean})")
write("expected",
      f"What the specification expected before the run (**[read]**, its section \"What I expect\": the mean number of mates over one junction, from the preflight alone, and the chance of ten or more if that number is Poisson), beside the molecules that the tables count at each candidate intron (`before`, and under the primary condition). The specification gives its number for mates and the tables count molecules, so the two are not the same quantity: {RAN}", "",
      table(["Event", "Line", "Intron", "Eligible", "Expected mean mates over one junction", "Expected chance of ten or more", "`before`", f"`supporting_{PRIMARY}`"], rows, {4, 5, 6, 7}))

# ---- anything surprising
parts = []
same = all(row["before"] == row["supporting"] == row[f"supporting_{PRIMARY}"] == row["supporting_gapless_5"] for row in introns)
if same:
    parts.append(f"1. **The three conditions give one count at every candidate intron.** At each of the {len(introns)} lines of `score/tan-2016.introns.tsv`, `before`, `supporting`, `supporting_{PRIMARY}`, and `supporting_gapless_5` are one number. So no condition took a molecule from a candidate intron, and the two counts beside the primary one say what it says. {RAN}")
else:
    differ = [row["event"] for row in introns if not (row["supporting"] == row[f"supporting_{PRIMARY}"] == row["supporting_gapless_5"])]
    parts.append(f"1. The three conditions differ at the candidate introns of {', '.join(sorted(set(differ)))} (section 3). {RAN}")
one_result = all(len({row[f"{c}_at_{k}"] for c in CONDITIONS for k in CUTOFFS}) == 1 for row in events)
if one_result:
    parts.append(f"2. **Every event has one result at the cutoffs of 10, 5, and 2, under all three conditions.** The counts at 5 and at 2 change the result of no event: the lowest count of an event that is `found` is {min(int(row[f'most_{PRIMARY}']) for row in events if row['primary_result'] == 'found')} molecules, and no event is between 1 and 9. {RAN}")
    assert not any(0 < int(row[f"most_{c}"]) < 10 for row in events for c in CONDITIONS if row[f"most_{c}"] != ".")
else:
    parts.append(f"2. The results differ by cutoff or by condition for some events (section 2). {RAN}")
number_of = 2
for row in events:
    if row["eligibility"] == "eligible" and row["primary_result"] != "found":
        number_of += 1
        mine = [r for r in introns if r["event"] == row["event"]]
        there = [r for r in shared if r["event"] == row["event"]]
        weak = [r for r in genes if r["event"] == row["event"]]
        text = (f"{number_of}. **{row['event']} (line {row['line']}, {code(row['gene_ids'])}) is `{row['primary_result']}`.** Its eligible intron"
                f"{'s have' if len(mine) > 1 else ' has'} " + " and ".join(f"`before` {r['before']} and `supporting` {r['supporting']} ({code(r['intron'])})" for r in mine)
                + f", and `in_the_table` of `score/tan-2016.shared.tsv` is `{'`, `'.join(r['in_the_table'] for r in there)}` for it. ")
        for r in weak:
            text += (f"The weaker table, which is never added to the result, has for the same gene `introns_with_support` {r['introns_with_support']} and "
                     f"`most_supporting_at_an_intron` {r['most_supporting_at_an_intron']}, at {code(r['that_intron'])}, which is not the intron of the event. ")
        parts.append(text + f"The run does not say why, and neither do I. {RAN}")
if far:
    number_of += 1
    parts.append(f"{number_of}. **At some eligible introns the count is far from the mean that the specification expected from the depth alone** (over twice it, or under half): {'; '.join(far)}. The specification's number is of mates and the count is of molecules. The table is in section 8. The run does not say why. {RAN}")
number_of += 1
parts.append(f"{number_of}. {second} {RAN}")
write("surprising", *parts)
print(f"{len(list(out.glob('*.md')))} fragments in {out}")
