#!/usr/bin/env python3
"""Run 020: the tables of the report, as Markdown fragments, from the files of the run.

    report_tables.py WORK CHECKOUT OUT

Written by the HPC agent. It reads the files of ``out/`` (counts of the one gene, and no read
name), the two summaries of ``records/``, and ``bam/335/reads_in.tsv`` of run report 019 in the
checkout. It does not read the two tables of records, which have read names, and it does not read
the table of introns of run 019. It looks no gene up.

Every number of a fragment is read from a file, and the script stops when the files do not say
what a sentence of a fragment would say.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

work, checkout, out = (Path(p) for p in sys.argv[1:4])
out.mkdir(parents=True, exist_ok=True)
RAN, READ = "**[ran]**", "**[read]**"
RUNS = ("SRR018521", "SRR018522", "all")
READINGS = ("spliced_and_with_intron", "spliced", "with_intron", "cannot_tell", "neither", "no_anchor_in_an_exon", "does_not_reach", "no_sequence")
SCREEN = ("a_record_passes", "left_short", "right_short", "both_short", "too_many_inserted", "mixed", "no_such_record_reads_as_spliced", "no_nearby_record_on_a_transcript_with_this_junction")


def rows_of(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def table(header: list[str], rows: list[list], right: set[int] = frozenset()) -> str:
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---:" if i in right else "---" for i in range(len(header))) + "|"]
    lines += ["| " + " | ".join(str(cell) for cell in row) + " |" for row in rows]
    return "\n".join(lines) + "\n"


def write(name: str, *parts: str) -> None:
    (out / f"{name}.md").write_text("\n\n".join(part.rstrip("\n") for part in parts if part.strip()) + "\n")


summary = json.loads((work / "out/t09.summary.json").read_text())
reading = rows_of(work / "out/t09.reading.tsv")
points = rows_of(work / "out/t09.points.tsv")
screen = rows_of(work / "out/t09.screen.tsv")
of_19 = rows_of(work / "out/t09.run019_introns.tsv")
assert (len(reading), len(points), len(screen)) == (2160, 2700, 288), (len(reading), len(points), len(screen))
assert summary["the_result_of_run_019_is_unchanged"] is True
GENE = summary["gene_id"]
place_of = {row["intron"]: row["place"] for row in reading}
INTRONS = sorted(place_of, key=lambda i: tuple(int(x) for x in i.split(":")[1].split("-")))
TARGET = next(i for i in INTRONS if place_of[i] == "target")
COMPARATOR = next(i for i in INTRONS if place_of[i] == "comparator")
OTHERS = [i for i in INTRONS if place_of[i] == "other"]
assert len(INTRONS) == 6 and len(OTHERS) == 4
name_of = {"target": "the intron of the assay", "comparator": "the comparator"}

# ---- 1. the outcome
either = summary["molecules_in_either_mapping"]
S, W, B = (either["target"]["all"][k] for k in ("spliced_alone", "with_intron_alone", "spliced_and_with_intron"))
C = either["comparator"]["all"]["spliced_alone"]
outcome = summary["outcome"]
few = summary["enough_molecules"]
expected = ("unresolved_few_spliced_at_the_comparator" if C < few else "unresolved_few_with_the_intron_at_the_assay_junction" if W < few
            else "molecules_met_the_spliced_criterion" if S >= few else "unresolved_few_or_conflicting_spliced_readings" if S or B else "no_record_met_the_spliced_criterion")
assert outcome == expected, (outcome, expected)
plural = lambda n, word: f"{n} {word}{'' if n == 1 else 's'}"
two_numbers = f"\"{plural(S, 'molecule')} had a spliced record and no with-intron record at the assay junction. {plural(B, 'additional molecule')} had both.\""
sentence = {
    "unresolved_few_spliced_at_the_comparator": "\"Fewer than five molecules met only the spliced criterion at the comparator.\" The counts at the junction of the assay are shown and not interpreted.",
    "unresolved_few_with_the_intron_at_the_assay_junction": "\"Fewer than five molecules met only the with-intron criterion at the assay junction.\" This says nothing of how deeply a copy elsewhere would be covered.",
    "molecules_met_the_spliced_criterion": two_numbers + " The table of how they fared in the screen of run 019 is in section 4.",
    "unresolved_few_or_conflicting_spliced_readings": two_numbers + " **There is no conclusion.**",
    "no_record_met_the_spliced_criterion": "\"No record in the inspected mappings met the prespecified spliced criterion at the assay junction.\"",
}[outcome]
rows = []
for place in ("target", "comparator"):
    for run in RUNS:
        e = either[place][run]
        assert e["spliced_with_those_that_read_both_ways"] == e["spliced_alone"] + e["spliced_and_with_intron"]
        assert e["with_intron_with_those_that_read_both_ways"] == e["with_intron_alone"] + e["spliced_and_with_intron"]
        rows.append([name_of[place], f"`{run}`" if run != "all" else "both runs together", e["spliced_alone"], e["with_intron_alone"], e["spliced_and_with_intron"]])
write("outcome",
      f"**The outcome is `{outcome}`** (`out/t09.summary.json`, and the one line that step D printed). {RAN}",
      f"The sentence of the specification for it, with the numbers of this run: {sentence} {RAN}",
      f"From the molecules of both runs together, in either mapping, with one reading only: `S` = {S} (`spliced` alone at the intron of the assay), `W` = {W} (`with_intron` alone there), `C` = {C} (`spliced` alone at the comparator), "
      f"and `B` = {B} (both ways at the intron of the assay). The cutoff of the specification is {few}: `C` and `W` are {few} or more, and `S` is {'between 1 and 4' if 0 < S < few else S}. {RAN}",
      f"The molecules in either mapping, for the two runs apart and together (`molecules_in_either_mapping` of `out/t09.summary.json`): {RAN}",
      table(["Intron", "Run", "`spliced` alone", "`with_intron` alone", "Both ways (`spliced_and_with_intron`)"], rows, {2, 3, 4}),
      f"**The result of run 019 for T09 is zero and is not changed** (`the_result_of_run_019_is_unchanged` is `true`). {RAN}")

# ---- 2. the screen of run 019 at the junction of the assay
passing = summary["at_the_assay_junction_passing_the_screen_of_run_019"]
agrees = summary["agrees_with_the_zero_of_run_019"]
assert agrees == (passing["records"] == 0 and passing["molecules"] == 0)
if agrees:
    write("agrees", f"`agrees_with_the_zero_of_run_019` is `true`: {passing['records']} records on a transcript and {passing['molecules']} molecules pass the screen of run 019 at the junction of the assay (`at_the_assay_junction_passing_the_screen_of_run_019` of `out/t09.summary.json`). Run 019 counted no molecule there. {RAN}")
    write("flag", "")
else:
    text = (f"**FOR REVIEW: a disagreement with the frozen zero of run 019.** `agrees_with_the_zero_of_run_019` is `false` in `out/t09.summary.json`: {passing['records']} records on a transcript, of {passing['molecules']} molecules, "
            f"pass the screen of run 019 at the junction of the assay, where run 019 counted 0 molecules. I do not explain it. {RAN}")
    write("agrees", text)
    write("flag", text)

# ---- 3. the reading at the intron of the assay and at the comparator
index = {(r["space"], r["intron"], r["run"], r["reading"], r["mapping_quality"]): r for r in reading}
def reading_table(introns: list[str], spaces=("transcripts", "genome", "either"), runs=RUNS) -> str:
    rows = []
    for intron in introns:
        for space in spaces:
            for name in READINGS:
                cells = [f"`{intron}`", space, f"`{name}`"]
                for run in runs:
                    r = index[(space, intron, run, name, "all")]
                    cells += [r["molecules"], r["molecules_from_primary_records_alone"]]
                cells.append(index[(space, intron, "all", name, "all")]["records"])
                rows.append(cells)
    header = ["Intron", "Mapping", "Reading"]
    for run in runs:
        label = f"`{run}`" if run != "all" else "Both runs"
        header += [f"{label}: molecules", f"{label}: from primary records alone"]
    return table(header + ["Both runs: records"], rows, set(range(3, 4 + 2 * len(runs))))
for place, intron in (("target", TARGET), ("comparator", COMPARATOR)):
    for run in RUNS:
        e = either[place][run]
        assert int(index[("either", intron, run, "spliced", "all")]["molecules"]) == e["spliced_alone"]
        assert int(index[("either", intron, run, "with_intron", "all")]["molecules"]) == e["with_intron_alone"]
        assert int(index[("either", intron, run, "spliced_and_with_intron", "all")]["molecules"]) == e["spliced_and_with_intron"]
same_primary = all(r["molecules"] == r["molecules_from_primary_records_alone"] for r in reading if r["intron"] in (TARGET, COMPARATOR))
write("reading",
      f"Every reading at the intron of the assay (`{TARGET}`) and at the comparator (`{COMPARATOR}`), for the records on the transcripts, on the genome, and for both together (`either`), for each run and for both, over all mapping qualities (`out/t09.reading.tsv`, the rows with `mapping_quality` `all`). A molecule has one reading, and a molecule that reads both ways is in the line `spliced_and_with_intron` and in no other: {RAN}",
      reading_table([TARGET, COMPARATOR]),
      (f"In these rows the count from the primary records alone is the count from all records, in every line. " if same_primary else "The counts from the primary records alone differ from those from all records in some lines of the table. ")
      + f"The same counts by mapping quality (0, 1 to 19, 20 to 59, and 60 or more) are in the file. {RAN}")

# ---- 4. the molecules that read as spliced, set against the screen of run 019
sindex = {(r["intron"], r["run"], r["reading"], r["in_the_screen_of_run_019"]): int(r["molecules"]) for r in screen}
rows = []
for place, intron in (("target", TARGET), ("comparator", COMPARATOR)):
    for name in ("spliced", "spliced_and_with_intron"):
        for run in RUNS:
            assert sum(sindex[(intron, run, name, s)] for s in SCREEN) == int(index[("either", intron, run, name, "all")]["molecules"]), (intron, run, name)
        for s in SCREEN:
            rows.append([name_of[place], f"`{name}`", f"`{s}`"] + [sindex[(intron, run, name, s)] for run in RUNS])
def fared(intron: str) -> str:
    there = [(s, sindex[(intron, "all", "spliced", s)]) for s in SCREEN if sindex[(intron, "all", "spliced", s)]]
    return ", ".join(f"{n} `{s}`" for s, n in there) if there else "none"
write("screen",
      f"The molecules that read `spliced`, and apart from them those that read `spliced_and_with_intron`, each in exactly one line of the screen of run 019, at the intron of the assay and at the comparator (`out/t09.screen.tsv`, whole for these two introns). The lines of a reading add up to the molecules of that reading in section 3: {RAN}",
      table(["Intron", "Reading", "In the screen of run 019", "`SRR018521`", "`SRR018522`", "Both runs"], rows, {3, 4, 5}),
      f"So, of the {S} molecule{'' if S == 1 else 's'} that read `spliced` at the intron of the assay: {fared(TARGET)}. Of the {C} at the comparator: {fared(COMPARATOR)}. {RAN}")

# ---- 5. this run beside run 019, intron by intron
pindex = {(r["space"], r["intron"], r["point"], r["run"], r["measure"], r["bin"]): r for r in points}
in_19 = {f"{r['contig']}:{r['intron_start']}-{r['intron_end']}": r for r in of_19}
assert all(r["gene_id"] == GENE for r in of_19) and set(in_19) <= set(INTRONS)
rows, unequal = [], []
for intron in INTRONS:
    passes = [pindex[("transcripts", intron, "junction", run, "screen_of_run_019", "passes")]["molecules"] for run in RUNS]
    r19 = in_19.get(intron)
    there = r19["molecules"] if r19 else "no row"
    equal = int(passes[2]) == (int(r19["molecules"]) if r19 else 0)
    if not equal:
        unequal.append(intron)
    rows.append([f"`{intron}`", place_of[intron], *passes, there, r19["supporting"] if r19 else "no row", "yes" if equal else "**no**"])
write("beside",
      f"For the records on the transcripts, the molecules with a record that `passes` the screen (`screen_of_run_019` in `out/t09.points.tsv`), beside `molecules` of `out/t09.run019_introns.tsv`, which is what the screen of run 019 counted at an intron before the genome stage. Step E wrote {len(of_19)} rows of the gene from the table of run 019, and an intron without a row there had no molecule in that table. `supporting` is the count after the genome stage and is another thing: {RAN}",
      table(["Intron", "Place", "This run, `SRR018521`", "This run, `SRR018522`", "This run, both runs", "Run 019, `molecules`", "Run 019, `supporting`", "This run and `molecules` of run 019 are equal"], rows, {2, 3, 4, 5, 6}),
      (f"**The two are equal at every one of the six introns,** where an intron without a row in the table of run 019 is taken as no molecule there. {RAN}" if not unequal else f"**The two are not equal at {', '.join('`' + i + '`' for i in unequal)}.** {RAN}"))

# ---- 6. the points table
def points_table(intron: str) -> str:
    keys = []
    for r in points:
        key = (r["point"], r["measure"], r["bin"])
        if r["intron"] == intron and r["measure"] != "screen_of_run_019" and key not in keys:
            keys.append(key)
    rows = []
    for point, measure, bin_ in keys:
        rows.append([f"`{point}`", f"`{measure}`", bin_] + [pindex[(space, intron, point, run, measure, bin_)]["molecules"] for space in ("transcripts", "genome") for run in RUNS])
    return table(["Point", "Measure", "Bin", "Transcripts, `SRR018521`", "Transcripts, `SRR018522`", "Transcripts, both", "Genome, `SRR018521`", "Genome, `SRR018522`", "Genome, both"], rows, set(range(3, 9)))
write("points",
      f"The points table for the intron of the assay (`{TARGET}`), as molecules, for each run and both, in both mappings (`out/t09.points.tsv`; the counts of records are in the file). `left_end` is the last base of the exon before the intron and `right_end` the first base of the exon after it, with the bases clipped there as the bin. `aligned_over` at an end is from the exon into the intron, by the shorter side. `left_135`, `left_90`, `right_90`, and `right_135` are the four places for comparison inside the exons. **No ratio is formed from these counts.** The lines of `screen_of_run_019` are in section 5: {RAN}",
      points_table(TARGET),
      f"The same for the comparator (`{COMPARATOR}`): {RAN}",
      points_table(COMPARATOR))

# ---- 7. the other four introns
rows = []
for intron in OTHERS:
    for name in READINGS:
        rows.append([f"`{intron}`", f"`{name}`"] + [index[(space, intron, "all", name, "all")]["molecules"] for space in ("transcripts", "genome", "either")])
write("others",
      f"The readings at the other four introns of the gene, as molecules of both runs together over all mapping qualities (`out/t09.reading.tsv`). **They decide nothing.** The first two end at the same base and differ in where they begin, so a read can be counted at both: {RAN}",
      table(["Intron", "Reading", "Transcripts", "Genome", "Either"], rows, {2, 3, 4}))

# ---- 8. the share of mapped reads of each run
reads_in = rows_of(checkout / "docs/dev/run-reports/019/bam/335/reads_in.tsv")
rows, total = [], {}
for r in reads_in:
    if r["run"] == "all":
        continue
    reads, primary = int(r["reads_1"]) + int(r["reads_2"]), int(r["primary_mapped"])
    t = total.setdefault(r["target"], [0, 0]); t[0] += reads; t[1] += primary
    rows.append([f"`{r['run']}`", r["target"], f"{reads:,}", f"{primary:,}", f"{100 * primary / reads:.1f}%"])
for target, (reads, primary) in total.items():
    rows.append(["both runs", target, f"{reads:,}", f"{primary:,}", f"{100 * primary / reads:.1f}%"])
near = lambda space, run: pindex[(space, TARGET, "intron", run, "near", "all")]["molecules"]
counts = [[f"`{run}`" if run != "all" else "both runs", near("transcripts", run), near("genome", run), either["target"][run]["spliced_alone"], either["target"][run]["with_intron_alone"],
           either["target"][run]["spliced_and_with_intron"], either["comparator"][run]["spliced_alone"]] for run in RUNS]
write("share",
      f"The reads of each run and their primary mapped records, from `bam/335/reads_in.tsv` of run report 019 (**[read]**, in the checkout). A read is a mate, and the share is the primary mapped records over the first and second mates: {RAN}",
      table(["Run", "Mapping", "Reads", "Primary mapped records", "Share"], rows, {2, 3, 4}),
      f"Beside it, the counts of each run in this run: the molecules with an aligned base within 45 bases of the intron of the assay (`near` in `out/t09.points.tsv`), and the molecules of section 1: {RAN}",
      table(["Run", "Near the intron of the assay, transcripts", "Near it, genome", "`spliced` alone at the intron of the assay", "`with_intron` alone there", "Both ways there", "`spliced` alone at the comparator"], counts, set(range(1, 7))))

# ---- 9. the records that were read
t = json.loads((work / "records/transcripts.records.tsv.summary.json").read_text())
g = json.loads((work / "records/genome.records.tsv.summary.json").read_text())
assert summary["records_tables_sha256"] == {"records/transcripts.records.tsv": t["records_table_sha256"], "records/genome.records.tsv": g["records_table_sha256"]}
assert len({summary["code_revision"], t["code_revision"], g["code_revision"]}) == 1
write("records",
      f"Step C read {t['records_read']:,} records of the three transcripts and wrote {t['rows_written']:,} rows, and read {g['records_read']:,} records of the place on the genome and wrote {g['rows_written']:,} rows (the two summaries of `records/`). A row is a record at an intron. Every summary of the run names `{summary['code_revision']}` as its code revision. {RAN}")
print(f"{len(list(out.glob('*.md')))} fragments in {out}; outcome {outcome}; S={S} W={W} C={C} B={B}")
