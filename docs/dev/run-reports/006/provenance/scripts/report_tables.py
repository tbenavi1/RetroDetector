#!/usr/bin/env python3
"""Run 006: make the tables of the report from the files of the run.

    report_tables.py WORK_DIR CHECKOUT OUT_DIR

Writes one Markdown fragment per part of the report into OUT_DIR. Every number comes from a file
of the run directory or of the checkout, and each fragment names the file. Nothing is decided here.
"""

from __future__ import annotations

import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path

work, checkout, out_dir = (Path(p) for p in sys.argv[1:4])
out_dir.mkdir(parents=True, exist_ok=True)
REP3 = checkout / "docs/dev/run-reports/003"
PROBES = (50, 25, 100)
CATEGORIES = ("elsewhere", "parent_without_intron", "unclear", "not_aligned", "parent_with_intron")
CLASSES = ("intron_present", "intron_deleted", "conflicting", "unclear", "mapped_elsewhere", "no_genome_alignment")


def table(path):
    with open(path, newline="") as handle:
        lines = [line for line in handle if not line.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE))


def n(value):
    return f"{int(value):,}"


def md(header, rows, right=()):
    lines = ["| " + " | ".join(str(h) for h in header) + " |"]
    lines.append("|" + "|".join("---:" if i in right else "---" for i in range(len(header))) + "|")
    for row in rows:
        lines.append("| " + " | ".join(str(v) for v in row) + " |")
    return "\n".join(lines) + "\n"


def tsv_md(path, numeric_from=None):
    with open(path, newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
    header = [f"`{h}`" for h in rows[0]]
    right = range(numeric_from, len(header)) if numeric_from is not None else ()
    return md(header, [[f"`{v}`" if i < (numeric_from or 0) else v for i, v in enumerate(r)] for r in rows[1:]], right=right)


def code(text):
    return "```\n" + str(text).rstrip() + "\n```\n"


def write(name, parts):
    (out_dir / f"{name}.md").write_text("\n".join(parts).rstrip() + "\n")


def summary(probe):
    return json.loads((work / f"genome/ont_run001.probe{probe}/ont_run001.probe{probe}.genome_evidence.summary.json").read_text())


# ---------------------------------------------------------------- time and memory
def times():
    rows = []
    names = {
        "A.samtools_view": ("A", "`samtools view -h $TX_BAM`, the first half of the pipe"),
        "A.junction_evidence": ("A", "`retrodetector junction-evidence`, the second half of the pipe"),
        "B.samtools_view": ("B", "`samtools view -N genome/read_names.txt -o genome/supporting.sam $GENOME_BAM`"),
        "C.genome_evidence.probe50": ("C", "`retrodetector genome-evidence --probe 50`"),
        "C.genome_evidence.probe25": ("C", "`retrodetector genome-evidence --probe 25`"),
        "C.genome_evidence.probe100": ("C", "`retrodetector genome-evidence --probe 100`"),
        "D.by_class.probe50": ("D", "`by_class_of_run_003.py`, probe 50"),
        "D.by_class.probe25": ("D", "`by_class_of_run_003.py`, probe 25"),
        "D.by_class.probe100": ("D", "`by_class_of_run_003.py`, probe 100"),
        "E.read_by_read.probe50": ("E", "`read_by_read.py`, probe 50"),
        "E.read_by_read.probe25": ("E", "`read_by_read.py`, probe 25"),
        "E.read_by_read.probe100": ("E", "`read_by_read.py`, probe 100"),
        "F.show_records": ("F", "`show_records.py`"),
        "G.reach_rules": ("G", "`junction_reach_rules.py`"),
    }
    for key, (step, what) in names.items():
        text = (work / f"logs/{key}.time").read_text()
        wall = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", text)[1]
        rss = int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", text)[1])
        user = re.search(r"User time \(seconds\): (\S+)", text)[1]
        system = re.search(r"System time \(seconds\): (\S+)", text)[1]
        status = re.search(r"Exit status: (\d+)", text)[1]
        rows.append([step, what, wall, user, system, n(rss), f"{rss / 1048576:.2f}", status, f"`provenance/time/{key}.time`"])
    parts = [md(["Step", "Command", "Wall time", "User seconds", "System seconds", "Maximum resident set size, kB", "GiB", "Exit status", "File"], rows, right=(2, 3, 4, 5, 6, 7))]
    seconds = sorted(work.glob("logs/main.seconds.*.txt"))
    parts.append("Seconds per step, as the job script counted them (`provenance/run-logs/" + seconds[0].name + "`):\n")
    parts.append(code(seconds[0].read_text()))
    write("times", parts)


# ---------------------------------------------------------------- step A
def step_a():
    parts = ["What the job printed for the comparison with the table of run 003 (`provenance/run-logs/A.comparison.txt`):\n",
             code((work / "logs/A.comparison.txt").read_text()),
             "The counts of the new table (`provenance/run-logs/A.counts.txt`):\n",
             code((work / "logs/A.counts.txt").read_text()),
             "The summary of the stage, whole (`evidence/ont_run001.junction_evidence.summary.json`):\n",
             code((work / "evidence/ont_run001/ont_run001.junction_evidence.summary.json").read_text())]
    old = json.loads((REP3 / "summaries/ont_run001.junction_evidence.summary.json").read_text())
    new = json.loads((work / "evidence/ont_run001/ont_run001.junction_evidence.summary.json").read_text())
    differ = [[f"`{k}`", old.get(k, "not there"), new.get(k, "not there")] for k in dict.fromkeys([*old, *new]) if old.get(k) != new.get(k)]
    parts.append("Not asked for: the fields in which this summary differs from that of run 003 (`summaries/ont_run001.junction_evidence.summary.json` of run report 003). All other fields are equal.\n")
    parts.append(md(["Field", "Run 003", "This run"], differ))
    write("A", parts)


# ---------------------------------------------------------------- step B
def step_b():
    parts = ["The counts of `genome/supporting.sam` and `genome/read_names.txt` (`provenance/run-logs/B.counts.txt`):\n",
             code((work / "logs/B.counts.txt").read_text()),
             "The `@PG` lines of `GENOME_BAM` (`provenance/run-logs/B.pg_lines.txt`). The last one is the `samtools view -H` of this step itself:\n",
             code((work / "logs/B.pg_lines.txt").read_text()),
             "The read groups of the evidence table, `cut -f2` of it without the header, counted (`provenance/run-logs/B.read_groups.txt`). The one value is the empty string:\n",
             code((work / "logs/B.read_groups.txt").read_text())]
    write("B", parts)


# ---------------------------------------------------------------- step C
def step_c():
    found = {p: summary(p) for p in PROBES}
    rows = []

    def add(label, getter):
        rows.append([label, *(n(getter(found[p])) for p in PROBES)])

    add("`genome_records` (read)", lambda s: s["genome_records"])
    add("`genome_records_used`", lambda s: s["genome_records_used"])
    add("`genome_records_secondary`", lambda s: s["genome_records_secondary"])
    add("`genome_records_of_other_reads`", lambda s: s["genome_records_of_other_reads"])
    add("**`genome_records_of_another_length`**", lambda s: s["genome_records_of_another_length"])
    add("`genome_records_unmapped`", lambda s: s["genome_records_unmapped"])
    add("`molecules`", lambda s: s["molecules"])
    add("`molecules_with_a_genome_record`", lambda s: s["molecules_with_a_genome_record"])
    add("`evidence_rows`", lambda s: s["evidence_rows"])
    for c in CATEGORIES:
        add(f"rows, `{c}`", lambda s, c=c: s["rows_by_category"][c])
    for c in CATEGORIES:
        add(f"molecule-junction pairs, `{c}`", lambda s, c=c: s["molecule_junctions_by_category"][c])
    add("molecule-junction pairs, all five", lambda s: sum(s["molecule_junctions_by_category"].values()))
    add("`rows_explained_by_one_record`", lambda s: s["rows_explained_by_one_record"])
    add("`rows_explained_by_two_records`", lambda s: s["rows_explained_by_two_records"])
    add("`rows_with_two_records_that_do_not_fit`", lambda s: s["rows_with_two_records_that_do_not_fit"])
    add("`rows_with_explanations_that_disagree`", lambda s: s["rows_with_explanations_that_disagree"])
    add("`rows_with_too_many_records`", lambda s: s["rows_with_too_many_records"])
    add("`junctions_with_support_before`", lambda s: s["junctions_with_support_before"])
    add("`junctions_meeting_min_support_before`", lambda s: s["junctions_meeting_min_support_before"])
    add("`junctions_meeting_min_support`", lambda s: s["junctions_meeting_min_support"])
    add("`junctions_no_longer_meeting_min_support`", lambda s: s["junctions_no_longer_meeting_min_support"])
    add("`junctions_meeting_min_support_on_resolved_molecules`", lambda s: s["junctions_meeting_min_support_on_resolved_molecules"])
    add("`genes_meeting_min_support_before`", lambda s: s["genes_meeting_min_support_before"])
    add("`genes_meeting_min_support`", lambda s: s["genes_meeting_min_support"])
    parts = ["From the three summary files `genome/ont_run001.probeN.genome_evidence.summary.json`:\n",
             md(["Field", "Probe 50", "Probe 25", "Probe 100"], rows, right=(1, 2, 3)),
             "The check of the two numbers of run 003, as the job printed it (`provenance/run-logs/C.check.txt`):\n",
             code((work / "logs/C.check.txt").read_text()),
             "The summary for probe 50, whole:\n",
             code((work / "genome/ont_run001.probe50/ont_run001.probe50.genome_evidence.summary.json").read_text())]
    # not asked for: the junctions that meet the minimum at each probe distance, set against each other
    called = {}
    for p in PROBES:
        rows_p = table(work / f"genome/ont_run001.probe{p}/ont_run001.probe{p}.genome_support.tsv")
        called[p] = {(r["transcript_id"], r["junction_index"]) for r in rows_p if r["meets_min_support"] == "yes"}
        before = {(r["transcript_id"], r["junction_index"]) for r in rows_p if r["met_min_support_before"] == "yes"}
        if len(before) != 1501 or not called[p] <= before:
            raise SystemExit("the support table does not hold 1,501 junctions that met the minimum before")
    parts.append("Not asked for: the junctions that meet the minimum at the three probe distances, set against each other, from the three `genome_support.tsv` files.\n")
    patterns = Counter(tuple(key in called[p] for p in PROBES) for key in set().union(*called.values()))
    parts.append(md(["Meets the minimum at 50", "at 25", "at 100", "Junctions"],
                    [["yes" if a else "no", "yes" if b else "no", "yes" if c else "no", n(count)] for (a, b, c), count in sorted(patterns.items(), key=lambda i: -i[1])], right=(3,)))
    write("C", parts)


# ---------------------------------------------------------------- step D
def step_d():
    parts = ["`compare/probe50.by_class.tsv`, whole:\n", tsv_md(work / "compare/probe50.by_class.tsv", numeric_from=2)]
    for p in (25, 100):
        rows = [r for r in table(work / f"compare/probe{p}.by_class.tsv") if r["group"] == "all"]
        parts.append(f"The `all` lines of `compare/probe{p}.by_class.tsv`:\n")
        parts.append(md([f"`{k}`" for k in rows[0]], [[f"`{r['majority_in_run_003']}`", f"`{r['group']}`", *list(r.values())[2:]] for r in rows], right=range(2, len(rows[0]))))
    header = ["Junctions of run 003", "Junctions", "Probe", "`still_called`", "`still_called_on_resolved`", "`still_called_only_with_unresolved`", "No longer called"]
    rows = []
    per = {p: table(work / f"compare/probe{p}.junctions.tsv") for p in PROBES}
    for label, test in (("majority `intron_present`", lambda r: r["majority_in_run_003"] == "intron_present"),
                        ("majority `mapped_elsewhere`", lambda r: r["majority_in_run_003"] == "mapped_elsewhere"),
                        ("majority `intron_deleted`", lambda r: r["majority_in_run_003"] == "intron_deleted"),
                        ("group `parent_only`", lambda r: r["group"] == "parent_only"),
                        ("group `distant`", lambda r: r["group"] == "distant"),
                        ("group `none`", lambda r: r["group"] == "none"),
                        ("all called junctions", lambda r: True)):
        for p in PROBES:
            chosen = [r for r in per[p] if test(r)]
            still = sum(r["still_called"] == "yes" for r in chosen)
            rows.append([label, n(len(chosen)), p, n(still), n(sum(r["still_called_on_resolved"] == "yes" for r in chosen)),
                         n(sum(r["still_called_only_with_unresolved"] == "yes" for r in chosen)), n(len(chosen) - still)])
    parts.append("The same for the three majorities and the groups that the specification names, counted from `compare/probeN.junctions.tsv`. The lines for the group `none` and for all called junctions are not asked for.\n")
    parts.append(md(header, rows, right=(1, 2, 3, 4, 5, 6)))
    # not asked for: the 82 junctions that the specification names
    old = {(r["transcript_id"], r["junction_index"]): r for r in table(REP3 / "introns/ont_run001.junctions.tsv")}
    named = {key for key, r in old.items() if r["majority"] == "intron_present" and r["supporting_reads"] == r["reads_examined"]
             and int(r["mapped_elsewhere"]) + int(r["intron_deleted"]) >= 10}
    parts.append(f"Not asked for: the junctions with the majority `intron_present` that still meet the minimum, set against what the table of run 003 itself holds for them (`introns/ont_run001.junctions.tsv` of run report 003). The specification names the junctions with that majority, all of whose reads were examined, that have ten or more reads `mapped_elsewhere` or `intron_deleted` in that table. Counted here, they are {len(named)}.\n")
    rows = []
    for p in PROBES:
        present = [r for r in per[p] if r["majority_in_run_003"] == "intron_present"]
        for label, test in (("all reads examined, ten or more `mapped_elsewhere` or `intron_deleted` in run 003", lambda k: k in named),
                            ("all reads examined, fewer than ten", lambda k: k not in named and old[k]["supporting_reads"] == old[k]["reads_examined"]),
                            ("stopped at 200 reads", lambda k: old[k]["supporting_reads"] != old[k]["reads_examined"])):
            chosen = [r for r in present if test((r["transcript_id"], r["junction_index"]))]
            rows.append([p, label, n(len(chosen)), n(sum(r["still_called"] == "yes" for r in chosen)), n(sum(r["still_called_on_resolved"] == "yes" for r in chosen)),
                         n(sum(r["still_called"] == "no" for r in chosen))])
    parts.append(md(["Probe", "Junctions with the majority `intron_present`", "Junctions", "`still_called`", "`still_called_on_resolved`", "No longer called"], rows, right=(0, 2, 3, 4, 5)))
    write("D", parts)


# ---------------------------------------------------------------- step E
def step_e():
    parts = ["`reads/probe50.cross.tsv`, whole:\n", tsv_md(work / "reads/probe50.cross.tsv", numeric_from=2),
             "`reads/probe50.summary.json`, whole:\n", code((work / "reads/probe50.summary.json").read_text())]
    for p in (25, 100):
        parts.append(f"`reads/probe{p}.summary.json`, whole:\n")
        parts.append(code((work / f"reads/probe{p}.summary.json").read_text()))
    sums = {p: json.loads((work / f"reads/probe{p}.summary.json").read_text()) for p in PROBES}
    cross = {p: {(r["junctions"], r["class_in_run_003"]): r for r in table(work / f"reads/probe{p}.cross.tsv")} for p in PROBES}
    rows = []
    for p in PROBES:
        for group, label in (("all_examined", "every read examined"), ("capped", "stopped at 200 reads")):
            kinds = sums[p]["readings_by_kind"][group]
            total = sum(kinds.values())
            rows.append([p, label, n(sums[p][f"junctions_{group}"]), n(total), n(kinds["same"]), n(kinds["opposed"]), n(kinds["other"]),
                         f"{100 * kinds['opposed'] / total:.2f}%"])
        both = Counter()
        for group in ("all_examined", "capped"):
            both.update(sums[p]["readings_by_kind"][group])
        total = sum(both.values())
        rows.append([p, "both", n(sums[p]["junctions"]), n(total), n(both["same"]), n(both["opposed"]), n(both["other"]), f"{100 * both['opposed'] / total:.2f}%"])
    parts.append("The readings that are the same, opposed, and other, for the two groups of junctions, from the three summaries. The share is that of the opposed readings among the readings of the line.\n")
    parts.append(md(["Probe", "Junctions of run 003", "Junctions", "Readings", "`same`", "`opposed`", "`other`", "Opposed, share"], rows, right=range(0, 8)))
    rows = []
    for p in PROBES:
        for group in ("all_examined", "capped", "both"):
            r = cross[p][(group, "intron_present")]
            rows.append([p, f"`{group}`", n(r["reads"]), *(n(r[c]) for c in CATEGORIES), f"{100 * int(r['parent_with_intron']) / int(r['reads']):.2f}%"])
    parts.append("Of the reads that run 003 called `intron_present`, the category of the new stage, from the three cross tables. The share is that of `parent_with_intron`.\n")
    parts.append(md(["Probe", "Junctions", "Reads", *(f"`{c}`" for c in CATEGORIES), "`parent_with_intron`, share"], rows, right=range(0, 9)))
    rows = []
    for p in PROBES:
        for group in ("all_examined", "capped", "both"):
            counts = {c: int(cross[p][(group, c)]["parent_with_intron"]) for c in CLASSES}
            total = sum(counts.values())
            rows.append([p, f"`{group}`", n(total), *(n(counts[c]) for c in CLASSES), n(total - counts["intron_present"])])
    parts.append("Of the reads that the new stage puts in `parent_with_intron`, the class of run 003, from the same tables.\n")
    parts.append(md(["Probe", "Junctions", "Reads in `parent_with_intron`", *(f"`{c}`" for c in CLASSES), "Called something else"], rows, right=range(0, 10)))
    for p in (25, 100):
        parts.append(f"Not asked for: `reads/probe{p}.cross.tsv`, whole:\n")
        parts.append(tsv_md(work / f"reads/probe{p}.cross.tsv", numeric_from=2))
    write("E", parts)

    # not asked for: where the opposed readings of probe 50 lie
    parts = []
    junctions = {}
    with open(Path("/scratch/rranallo-benavidez/retrodetector-work/run003/work/legacy.junctions.tsv"), newline="") as handle:
        for r in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
            junctions[(r["transcript_id"], r["junction_index"])] = (r["contig"], int(r["intron_start"]), int(r["intron_end"]))
    opposed = table(work / "reads/probe50.opposed.tsv")
    pairs = Counter((r["class_in_run_003"], r["category"]) for r in opposed)
    parts.append("The opposed readings of probe 50 by the two readings, counted from `reads/probe50.opposed.tsv`:\n")
    parts.append(md(["Class in run 003", "Category in the new stage", "Readings"], [[f"`{a}`", f"`{b}`", n(c)] for (a, b), c in sorted(pairs.items(), key=lambda i: -i[1])], right=(2,)))

    def distance(r):
        contig, start, end = junctions[(r["transcript_id"], r["junction_index"])]
        places = []
        for column in ("genome_before", "genome_after"):
            if r[column] in ("", "."):
                return "a read base without a genome position"
            where, position = r[column].rsplit(":", 1)
            if where != contig:
                return "on another contig than the intron"
            position = int(position)
            places.append(0 if start <= position <= end else min(abs(position - start), abs(position - end)))
        nearest = min(places)
        if nearest == 0:
            return "a read base inside the intron"
        for limit, label in ((200, "1 to 200 bases from the intron"), (1000, "201 to 1,000 bases"), (10000, "1,001 to 10,000 bases"),
                             (100000, "10,001 to 100,000 bases")):
            if nearest <= limit:
                return label
        return "more than 100,000 bases, same contig"

    order = ["a read base inside the intron", "1 to 200 bases from the intron", "201 to 1,000 bases", "1,001 to 10,000 bases", "10,001 to 100,000 bases",
             "more than 100,000 bases, same contig", "on another contig than the intron", "a read base without a genome position"]
    where = Counter((distance(r), r["category"]) for r in opposed)
    records = Counter((distance(r), "one record" if r["record_before"] == r["record_after"] else "two records") for r in opposed)
    parts.append("Where the two read bases lie in the genome, for the opposed readings of probe 50: the distance of the nearer of `genome_before` and `genome_after` from the intron of the junction, whose place is taken from the junction table `J`. The last two columns say whether `record_before` and `record_after` name the same genome record.\n")
    parts.append(md(["Nearer read base", "Readings", "`elsewhere`", "`parent_without_intron`", "Same record for both read bases", "Two records"],
                    [[label, n(where[(label, "elsewhere")] + where[(label, "parent_without_intron")]), n(where[(label, "elsewhere")]), n(where[(label, "parent_without_intron")]),
                      n(records[(label, "one record")]), n(records[(label, "two records")])] for label in order if where[(label, "elsewhere")] + where[(label, "parent_without_intron")]]
                    + [["all", n(len(opposed)), n(sum(r["category"] == "elsewhere" for r in opposed)), n(sum(r["category"] == "parent_without_intron" for r in opposed)),
                        n(sum(r["record_before"] == r["record_after"] for r in opposed)), n(sum(r["record_before"] != r["record_after"] for r in opposed))]], right=range(1, 6)))
    per_junction = table(work / "reads/probe50.junctions.tsv")
    with_opposed = [r for r in per_junction if int(r["opposed"]) > 0]
    by_majority = Counter(r["majority_in_run_003"] for r in with_opposed)
    readings_by_majority = Counter()
    for r in with_opposed:
        readings_by_majority[r["majority_in_run_003"]] += int(r["opposed"])
    parts.append(f"The junctions that hold the opposed readings of probe 50, from `reads/probe50.junctions.tsv`: {n(len(with_opposed))} of {n(len(per_junction))} junctions have at least one, and {n(sum(int(r['opposed']) >= 10 for r in per_junction))} have ten or more.\n")
    parts.append(md(["Majority in run 003", "Junctions with an opposed reading", "With ten or more", "Opposed readings"],
                    [[f"`{k}`", n(v), n(sum(r["majority_in_run_003"] == k and int(r["opposed"]) >= 10 for r in per_junction)), n(readings_by_majority[k])] for k, v in sorted(by_majority.items(), key=lambda i: -i[1])], right=(1, 2, 3)))
    genes = Counter()
    gene_junctions = Counter()
    for r in with_opposed:
        genes[r["gene_id"]] += int(r["opposed"])
        gene_junctions[r["gene_id"]] += 1
    top = genes.most_common(15)
    parts.append(f"The opposed readings of probe 50 by gene: {n(len(genes))} genes have at least one. The fifteen genes with the most hold {n(sum(c for _, c in top))} of the {n(len(opposed))}.\n")
    parts.append(md(["Gene", "Junctions with an opposed reading", "Opposed readings"], [[f"`{g}`", n(gene_junctions[g]), n(c)] for g, c in top], right=(1, 2)))
    # the still-called junctions of majority intron_present against their opposed readings
    compare = {(r["transcript_id"], r["junction_index"]): r for r in table(work / "compare/probe50.junctions.tsv")}
    cells = Counter()
    for r in per_junction:
        if r["majority_in_run_003"] != "intron_present":
            continue
        key = (r["transcript_id"], r["junction_index"])
        cells[(compare[key]["still_called"], r["examined"], "ten or more" if int(r["opposed"]) >= 10 else ("one to nine" if int(r["opposed"]) else "none"))] += 1
    parts.append("The 867 junctions with the majority `intron_present`, probe 50: whether they still meet the minimum (`compare/probe50.junctions.tsv`) against the number of their examined reads with an opposed reading (`reads/probe50.junctions.tsv`). For a junction where run 003 stopped at 200 reads, the opposed readings are counted among those 200 and the call rests on all molecules.\n")
    rows = []
    for still in ("yes", "no"):
        for examined in ("all_examined", "capped"):
            rows.append([f"`{still}`", f"`{examined}`", *(n(cells[(still, examined, k)]) for k in ("none", "one to nine", "ten or more")),
                         n(sum(cells[(still, examined, k)] for k in ("none", "one to nine", "ten or more")))])
    parts.append(md(["`still_called`", "Reads examined in run 003", "No opposed reading", "One to nine", "Ten or more", "Junctions"], rows, right=(2, 3, 4, 5)))
    write("E_extra", parts)


# ---------------------------------------------------------------- step F
def step_f():
    parts = ["`reads/probe50.for_review.tsv`, whole. The columns `gene_id` to `category` first, then the columns of the row of the new stage:\n"]
    rows = table(work / "reads/probe50.for_review.tsv")
    first = ("gene_id", "transcript_id", "junction_index", "read_name", "class_in_run_003", "category")
    parts.append(md(["Reading", *(f"`{k}`" for k in first)], [[i, *(f"`{r[k]}`" for k in first)] for i, r in enumerate(rows, 1)], right=(0,)))
    rest = [k for k in rows[0] if k not in first]
    parts.append(md(["Reading", *(f"`{k}`" for k in rest)], [[i, *(r[k] for k in rest)] for i, r in enumerate(rows, 1)], right=range(0, len(rest) + 1)))
    parts.append("`reads/probe50.for_review.records.txt`, whole, as `show_records.py` wrote it:\n")
    parts.append(code((work / "reads/probe50.for_review.records.txt").read_text()))
    write("F", parts)


# ---------------------------------------------------------------- step G
def step_g():
    parts = ["`reach/run003_reach_rules.tsv`, whole:\n", code((work / "reach/run003_reach_rules.tsv").read_text())]
    write("G", parts)


times()
step_a()
step_b()
step_c()
step_d()
step_e()
step_f()
step_g()
print(f"tables written to {out_dir}")
