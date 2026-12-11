#!/usr/bin/env python3
"""Run 010: make the tables of the report from the files of the run.

    report_tables.py WORK_DIR CHECKOUT SLURM_DIR OUT_DIR

Writes one Markdown fragment per part of the report into OUT_DIR. Every number comes from a
summary, a small table, or a log of the run directory, and each fragment names the file. Nothing is
decided here. It opens no alignment and no table of evidence rows.
"""

from __future__ import annotations

import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path

work, checkout, slurm, out_dir = (Path(p) for p in sys.argv[1:5])
out_dir.mkdir(parents=True, exist_ok=True)
RAN = "**[ran]**"
MAIN = "41708237"


def n(value):
    return f"{int(value):,}"


def pct(part, whole):
    return f"{100 * int(part) / int(whole):.1f}%" if int(whole) else "."


def md(header, rows, right=()):
    lines = ["| " + " | ".join(str(h) for h in header) + " |"]
    lines.append("|" + "|".join("---:" if i in right else "---" for i in range(len(header))) + "|")
    for row in rows:
        lines.append("| " + " | ".join(str(v) for v in row) + " |")
    return "\n".join(lines) + "\n"


def code(text):
    return "```\n" + str(text).rstrip() + "\n```\n"


def write(name, parts):
    # a caption of a table or of a file's text is a statement about a file of this run too
    labelled = [part.rstrip() + f" {RAN}\n" if part.rstrip().endswith(":") and "**[" not in part and "\n|" not in part and "```" not in part else part for part in parts]
    (out_dir / f"{name}.md").write_text("\n".join(labelled).rstrip() + "\n")


def load(path):
    return json.loads(Path(path).read_text())


def table(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def text(path):
    return (work / path).read_text()


err = (slurm / f"rd010_main-{MAIN}.err").read_text().splitlines()


def printed(pattern):
    found = [line for line in err if re.match(pattern, line)]
    assert found, pattern
    return "\n".join(found)


new = load(work / "tags/new.summary.json")
old = load(work / "tags/archive.summary.json")
evidence = load(work / "evidence/iso1/iso1.junction_evidence.summary.json")
genome = load(work / "genome/iso1/iso1.genome_evidence.summary.json")
between = load(work / "compare/between_genes.summary.json")


# ---------------------------------------------------------------------------------- the checks
def checks():
    parts = []
    for name, what in (("check.reads.txt", "The two files of reads, against `downloads.sha256` of run report 001"),
                       ("check.run005_work.txt", "`TX` and `J`, against `left-on-cluster.tsv` of run report 005 (the digests asked for are in `run005.expected.sha256`)"),
                       ("check.specification.txt", "The same two digests against those that the specification gives"),
                       ("check.run004_work.txt", "`GENOME`, against `left-on-cluster.tsv` of run report 004 (`run004.expected.sha256`)"),
                       ("check.old_tx_bam.txt", "`OLD_TX_BAM`, against `merged_bams.sha256` of run report 001"),
                       ("check.legacy.txt", "The three legacy lists, against `result-files.sha256` of run report 001")):
        parts.append(f"{what} (`provenance/run-logs/{name}`):\n")
        parts.append(code(text(f"logs/{name}")))
    held = sum(text(f"logs/{name}").count(": OK\n") for name in ("check.reads.txt", "check.run005_work.txt", "check.run004_work.txt", "check.old_tx_bam.txt", "check.legacy.txt"))
    parts.append(f"{held} of 9 files hold. The inputs as `ls -l` gave them are in `provenance/run-logs/inputs.ls.txt`. {RAN}\n")
    assert held == 9
    write("checks", parts)


# ---------------------------------------------------------------------------------- step B
def flagstat(path):
    found = {}
    for line in text(path).splitlines():
        m = re.match(r"(\d+) \+ (\d+) (.+?)( \(|$)", line)
        found.setdefault(m[3], int(m[1]))
    return found


def step_b():
    tx, ge = flagstat("bam/transcripts.flagstat.txt"), flagstat("bam/genome.flagstat.txt")
    rows = [[name, n(tx[key]), n(ge[key])] for name, key in (("Records", "in total"), ("Primary", "primary"), ("Secondary", "secondary"), ("Supplementary", "supplementary"), ("Paired in sequencing", "paired in sequencing"),
                                                              ("Properly paired", "properly paired"), ("With mate mapped to a different reference", "with mate mapped to a different chr"))]
    parts = ["The records of the two files, from `samtools flagstat`. Both files hold mapped records only (`samtools view -F 4`):\n", md(["", "`bam/transcripts.bam`", "`bam/genome.bam`"], rows, right=(1, 2))]
    parts.append(f"**No secondary record in either file,** as the specification expects. In the alignment to the transcripts, {n(tx['supplementary'])} of {n(tx['in total'])} records ({pct(tx['supplementary'], tx['in total'])}) are supplementary. "
                 f"{RAN} `between_genes.py` says of this: with the workflow's options `bwa mem` writes every place of a read as a record. **[read]**\n")
    assert tx["secondary"] == ge["secondary"] == 0
    parts.append("`bam/transcripts.flagstat.txt`, whole:\n")
    parts.append(code(text("bam/transcripts.flagstat.txt")))
    parts.append("`bam/genome.flagstat.txt`, whole:\n")
    parts.append(code(text("bam/genome.flagstat.txt")))
    for name in ("transcripts", "genome"):
        tail = [line for line in text(f"logs/B.bwa_mem.{name}.stderr.txt").splitlines() if line.startswith("[main]")]
        parts.append(f"The last lines of the standard error of `bwa mem` for the {name} (`provenance/run-logs/B.bwa_mem.{name}.stderr.txt` has all of it):\n")
        parts.append(code("\n".join(tail)))
    write("B", parts)
    return tx, ge


# ---------------------------------------------------------------------------------- step C
def step_c():
    audit = list(csv.reader(open(work / "tags/audit.tsv"), delimiter="\t"))
    parts = ["`tags/audit.tsv`, whole, with its columns as lines:\n"]
    parts.append(md(["", *(f"`{row[0]}`" for row in audit[1:])], [[f"`{name}`", *(n(row[i]) if row[i].isdigit() else row[i] for row in audit[1:])] for i, name in enumerate(audit[0]) if i], right=(1, 2)))
    parts.append("The direct counts of `samtools view -c -d XA` and `-d SA`, as the job script recorded them (`provenance/run-logs/C.direct_counts.tsv`):\n")
    parts.append(code(text("logs/C.direct_counts.tsv")))
    parts.append("`tags/archive.summary.json`, whole:\n")
    parts.append(code(text("tags/archive.summary.json")))
    parts.append("`tags/new.summary.json`, whole:\n")
    parts.append(code(text("tags/new.summary.json")))
    ok = all(s[k] == 0 for s in (old, new) for k in ("records_with_XA", "XA_places_added", "SA_places_without_a_record"))
    assert ok
    made = {name: len(text(f"tags/{name}.made.tsv").splitlines()) for name in ("archive", "new")}
    parts.append(f"**The expectation holds in both alignments:** no record with an `XA` tag, `XA_places_added` of 0, and `SA_places_without_a_record` of 0. Every audited `SA` entry had a corresponding alignment record, in the archived alignment and in the new one, and the two do not differ in any of this. "
                 f"`tag_audit.py` says `same` `yes` for both: the summaries' counts of tagged records are the direct counts. `tags/archive.made.tsv` and `tags/new.made.tsv` have {made['archive']} line each, the header. {RAN}\n")
    assert made == {"archive": 1, "new": 1}
    parts.append(f"The two alignments differ in size: the archived one has {n(old['records'])} records of {n(old['reads'])} read names, and the new one {n(new['records'])} records of {n(new['reads'])} read names. {RAN} "
                 "The specification names two differences of the command (`-R` and `-K 100000000`), and the transcripts are of another file of the same annotation. I did not look for which of these makes the difference. **[read]**\n")
    parts.append(f"**Step G was not run:** `XA_places_added` of `tags/new.summary.json` is {new['XA_places_added']} (`provenance/run-logs/G.skipped.txt`). {RAN}\n")
    write("C", parts)


# ---------------------------------------------------------------------------------- step D
def step_d():
    parts = ["The line that the command printed (standard error of the job, `provenance/slurm/rd010_main-41708237.err`):\n", code(printed(r"Read \d+ alignment records"))]
    parts.append("`evidence/iso1/iso1.junction_evidence.summary.json`, whole:\n")
    parts.append(code(text("evidence/iso1/iso1.junction_evidence.summary.json")))
    by = evidence["supporting_records_by_origin"]
    parts.append(f"{n(evidence['supporting_records'])} of {n(evidence['alignment_records'])} records cross a junction, in {n(evidence['evidence_rows'])} rows of {n(evidence['supporting_molecules'])} molecules. "
                 f"{n(by['supplementary'])} of the supporting records are supplementary and {n(by['primary'])} primary. {n(evidence['junctions_with_support'])} junctions have support, and {n(evidence['junctions_meeting_min_support'])} have ten molecules, "
                 f"in {n(evidence['transcripts_meeting_min_support'])} transcripts of {n(evidence['genes_meeting_min_support'])} genes. {RAN}\n")
    write("D", parts)


# ---------------------------------------------------------------------------------- step E
def step_e():
    g = genome
    parts = ["The lines that the command printed:\n", code(printed(r"(Looked up \d+ evidence rows|Warning: \d+ of \d+ molecules)"))]
    parts.append("`genome/iso1/iso1.genome_evidence.summary.json`, whole:\n")
    parts.append(code(text("genome/iso1/iso1.genome_evidence.summary.json")))
    parts.append("The genome records:\n")
    parts.append(md(["Genome records", "Count"], [["Read (`genome/supporting.sam`)", n(g["genome_records"])], ["Used", n(g["genome_records_used"])], ["Secondary", n(g["genome_records_secondary"])],
                                                    ["Of other reads", n(g["genome_records_of_other_reads"])], ["**Of another length**", f"**{n(g['genome_records_of_another_length'])}**"], ["Unmapped", n(g["genome_records_unmapped"])]], right=(1,)))
    assert g["genome_records_of_another_length"] == 0
    parts.append(f"**No genome record is of another length,** so there are no ten records to report. `samtools view -N` chooses by read name, and a read name is that of both mates, so the file holds {n(g['genome_records_of_other_reads'])} records of mates that the evidence table does not name. "
                 f"{RAN} That those are the other mates is **[inferred]** from the count's name and the way the file was made.\n")
    parts.append(f"Molecules: {n(g['molecules'])}. Molecules with a genome record: {n(g['molecules_with_a_genome_record'])}, so {n(g['molecules'] - g['molecules_with_a_genome_record'])} have none. {RAN}\n")
    cats = ("parent_with_intron", "parent_without_intron", "elsewhere", "unclear", "not_aligned")
    rows = [[f"`{c}`", n(g["rows_by_category"][c]), pct(g["rows_by_category"][c], g["evidence_rows"]), n(g["molecule_junctions_by_category"][c]), pct(g["molecule_junctions_by_category"][c], sum(g["molecule_junctions_by_category"].values()))] for c in cats]
    rows.append(["All", n(sum(g["rows_by_category"].values())), "", n(sum(g["molecule_junctions_by_category"].values())), ""])
    assert sum(g["rows_by_category"].values()) == g["evidence_rows"]
    parts.append("The rows and the pairs of a molecule and a junction, by category:\n")
    parts.append(md(["Category", "Rows", "Share", "Pairs of a molecule and a junction", "Share"], rows, right=(1, 2, 3, 4)))
    introns = table(work / "genome/iso1/iso1.genome_intron_support.tsv")
    genes_before = len({r["gene_id"] for r in introns if r["met_min_support_before"] == "yes"})
    genes_resolved = len({r["gene_id"] for r in introns if r["resolved_meets_min_support"] == "yes"})
    assert len(introns) == g["introns_with_support_before"]
    assert sum(r["meets_min_support"] == "yes" for r in introns) == g["introns_meeting_min_support"]
    assert len({r["gene_id"] for r in introns if r["meets_min_support"] == "yes"}) == g["genes_meeting_min_support_by_an_intron"]
    support = table(work / "genome/iso1/iso1.genome_support.tsv")
    rows = [["Junctions", n(g["junctions_with_support_before"]), n(g["junctions_meeting_min_support_before"]), n(g["junctions_meeting_min_support"]), n(g["junctions_meeting_min_support_on_resolved_molecules"])],
            ["Introns", n(g["introns_with_support_before"]), n(g["introns_meeting_min_support_before"]), n(g["introns_meeting_min_support"]), n(g["introns_meeting_min_support_on_resolved_molecules"])],
            ["Genes, by a junction", ".", n(g["genes_meeting_min_support_before"]), n(g["genes_meeting_min_support"]), "not in the summary"],
            ["Genes, by an intron", ".", f"{n(genes_before)} (counted from the table of introns)", n(g["genes_meeting_min_support_by_an_intron"]), f"{n(genes_resolved)} (counted from the table of introns)"]]
    parts.append("What meets the minimum of ten molecules, before the genome stage, after it, and on resolved molecules alone. The summary counts genes by a junction before and after, and by an intron after. "
                 "The two counts of genes that it does not have are counted here from `genome/iso1/iso1.genome_intron_support.tsv` (`met_min_support_before` and `resolved_meets_min_support`):\n")
    parts.append(md(["", "With support", "Meet the minimum before", "Meet it after", "Meet it on resolved molecules alone"], rows, right=(1, 2, 3, 4)))
    parts.append(f"{n(g['junctions_no_longer_meeting_min_support'])} junctions no longer meet the minimum. The support table has {n(len(support))} junctions. {RAN}\n")
    parts.append(md(["Count of the summary", "Introns"], [["`introns_of_several_transcripts`", n(g["introns_of_several_transcripts"])],
                                                          ["`introns_meeting_min_support_with_no_junction_that_does`", n(g["introns_meeting_min_support_with_no_junction_that_does"])],
                                                          ["`introns_not_meeting_min_support_with_a_junction_that_does`", n(g["introns_not_meeting_min_support_with_a_junction_that_does"])]], right=(1,)))
    by = Counter((r["junction_informative"], r["meets_min_support"]) for r in introns)
    values = sorted({k[0] for k in by}, key=lambda v: ("yes", "no", "unknown").index(v) if v in ("yes", "no", "unknown") else 9)
    rows = [[f"`{v}`", n(by[(v, "yes")] + by[(v, "no")]), n(by[(v, "yes")])] for v in ("yes", "no", "unknown")]
    assert set(values) <= {"yes", "no", "unknown"}
    parts.append("From `genome/iso1/iso1.genome_intron_support.tsv`, the introns by `junction_informative`:\n")
    parts.append(md(["`junction_informative`", "Introns with support", "Introns that meet the minimum"], rows, right=(1, 2)))
    resolved = sum(int(r["resolved_molecules"]) for r in introns)
    unresolved = sum(int(r["unresolved_molecules"]) for r in introns)
    parts.append(f"Summed over the introns, {n(resolved)} supporting molecules are resolved and {n(unresolved)} are not (columns `resolved_molecules` and `unresolved_molecules`; a molecule at two introns is counted at both). {RAN}\n")
    write("E", parts)
    return genes_before


# ---------------------------------------------------------------------------------- step F
def step_f(genes_before):
    b = between
    parts = ["The lines that the two commands printed:\n", code(printed(r"(\d+ records of evidence/|\d+ introns called in)"))]
    parts.append("`compare/between_genes.summary.json`, whole:\n")
    parts.append(code(text("compare/between_genes.summary.json")))
    parts.append("`compare/between_genes.legacy.tsv`, whole:\n")
    legacy = list(csv.reader(open(work / "compare/between_genes.legacy.tsv"), delimiter="\t"))
    parts.append(md([f"`{h}`" for h in legacy[0]], [[f"`{r[0]}`", *(n(v) for v in r[1:])] for r in legacy[1:]], right=range(1, len(legacy[0]))))
    rows = [["Molecules of the evidence table", n(b["molecules"])],
            ["Molecules with a row at two or more genes", n(b["molecules_at_two_or_more_genes"])],
            ["Molecules that count for two or more genes", n(b["molecules_counting_for_two_or_more_genes"])],
            ["**Shared molecules:** supporting molecules with a row at another gene, by either mate", n(b["supporting_molecules_at_another_gene"])],
            ["Called introns that have one", f"{n(b['introns_called_with_a_molecule_at_another_gene'])} of {n(b['introns_called'])}"],
            ["Called genes that have one", f"{n(b['genes_called_with_a_molecule_at_another_gene'])} of {n(b['genes_called'])}"],
            ["**Competition within a mate:** supporting molecules of which one mate has a row at an intron and at another gene", n(b["supporting_molecules_compared_within_a_mate"])],
            ["Called introns that have one", f"{n(b['introns_called_with_a_molecule_compared_within_a_mate'])} of {n(b['introns_called'])}"],
            ["Called genes that have one", f"{n(b['genes_called_with_a_molecule_compared_within_a_mate'])} of {n(b['genes_called'])}"]]
    parts.append("What the specification asks to state, from the summary:\n")
    parts.append(md(["", "Count"], rows, right=(1,)))
    rows = [["Introns called", n(b["introns_called"]), n(b["introns_called_that_meet_without_elsewhere_better_by_edit"]), n(b["introns_called_that_meet_on_here_best_by_edit"]),
             n(b["introns_called_that_meet_without_elsewhere_better_by_edit_and_clips"]), n(b["introns_called_that_meet_on_here_best_by_edit_and_clips"])],
            ["Genes called", n(b["genes_called"]), n(b["genes_called_that_keep_an_intron_without_elsewhere_better_by_edit"]), n(b["genes_called_that_keep_an_intron_on_here_best_by_edit"]),
             n(b["genes_called_that_keep_an_intron_without_elsewhere_better_by_edit_and_clips"]), n(b["genes_called_that_keep_an_intron_on_here_best_by_edit_and_clips"])]]
    parts.append("The two rules of the script, neither of them the package's. \"Without elsewhere better\" leaves out the molecules that fit another gene better. "
                 "\"On here best\" is the stricter rule: count a molecule if no mate supporting this intron also has a competing junction record at another gene, or if the within-mate comparison favors this gene. "
                 "A molecule is `only_here` when no same-mate comparison is possible, and its other mate can still have a row at another gene. **[read]** (`docs/dev/benchmarks/between_genes.py`)\n")
    parts.append("The called introns and genes that would still meet the minimum under each rule, by the two measures:\n")
    parts.append(md(["", "Called", "Still meet: without elsewhere better, by edit", "On here best, by edit", "Without elsewhere better, by edit and clips", "On here best, by edit and clips"], rows, right=range(1, 6)))
    parts.append(f"Pairs of genes with a molecule at both: {n(b['gene_pairs'])}; with both genes called: {n(b['gene_pairs_with_both_called'])}; with the minimum support at both: {n(b['gene_pairs_with_min_support_at_both'])}. "
                 f"`genes_called_before_the_genome_stage` is {n(b['genes_called_before_the_genome_stage'])}, which is the count of genes by an intron that section 10 takes from the table of introns ({n(genes_before)}). {RAN}\n")
    assert b["genes_called_before_the_genome_stage"] == genes_before
    pairs = table(work / "compare/between_genes.gene_pairs.tsv")
    assert len(pairs) == b["gene_pairs"]
    top = sorted(pairs, key=lambda r: -int(r["molecules_at_both"]))[:10]
    header = list(pairs[0])
    at_tenth = sum(int(r["molecules_at_both"]) == int(top[-1]["molecules_at_both"]) for r in pairs)
    in_top = sum(int(r["molecules_at_both"]) == int(top[-1]["molecules_at_both"]) for r in top)
    parts.append(f"The ten pairs of genes with the most molecules at both, as rows of `compare/between_genes.gene_pairs.tsv` (all {n(len(pairs))} pairs are in the folder). They are in the order of `molecules_at_both`, and pairs with the same number stay in the order of the file"
                 + (f"; {at_tenth} pairs have the number of the tenth, of which {in_top} are shown" if at_tenth != in_top else "") + ":\n")
    parts.append(md([f"`{h}`" for h in header], [[f"`{r[h]}`" if h.startswith("gene_") else r[h] for h in header] for r in top], right=range(2, len(header))))
    total = sum(int(r["molecules_at_both"]) for r in pairs)
    parts.append(f"The ten pairs hold {n(sum(int(r['molecules_at_both']) for r in top))} of the {n(total)} molecules at both genes of a pair, summed over the {n(len(pairs))} pairs. {RAN}\n")
    introns = table(work / "compare/between_genes.introns.tsv")
    called = [r for r in introns if r["called"] == "yes"]
    assert len(called) == b["introns_called"]
    rows = []
    for name, cols in (("By edit", ("only_here", "here_better_by_edit", "alike_by_edit", "elsewhere_better_by_edit", "mates_disagree_by_edit")),
                       ("By edit and clips", ("only_here", "here_better_by_edit_and_clips", "alike_by_edit_and_clips", "elsewhere_better_by_edit_and_clips", "mates_disagree_by_edit_and_clips"))):
        rows.append([name, n(sum(int(r["supporting"]) for r in called)), *(n(sum(int(r[c]) for r in called)) for c in cols)])
    parts.append(f"The supporting molecules of the {n(len(called))} called introns, summed over the introns, by how they fit (`compare/between_genes.introns.tsv`; a molecule at two introns is counted at both). \"Only here\" is `only_here`, as described above:\n")
    parts.append(md(["Measure", "Supporting", "Only here", "Here better", "Alike", "Elsewhere better", "Mates disagree"], rows, right=range(1, 7)))
    write("F", parts)


# ---------------------------------------------------------------------------------- step H
def step_h():
    rows = []
    for length in (150, 76, 45):
        mine, theirs = text(f"logs/H.second_lines.{length}.txt").splitlines()
        rows.append([f"`benchmark/calls_{length}.tsv`", f"`{mine}`", f"`{theirs}`", "yes" if mine == theirs else "no", text(f"logs/H.comparison.{length}.txt").strip()])
        assert not (work / f"benchmark/difference_{length}.txt").exists()
    parts = ["The second line of each new table beside that of the committed one, and what the comparison from the third line on gave (`provenance/run-logs/H.second_lines.*.txt`, `H.comparison.*.txt`):\n"]
    parts.append(md(["Table", "Second line, this run", "Second line, committed", "Second lines the same", "From the third line on"], rows))
    parts.append(f"**The three tables equal the committed ones** from the third line on, and there is no difference file. The second lines differ in one word: this run's `samtools` 1.16.1 uses htslib 1.21, and the committed tables name htslib 1.16. {RAN}\n")
    write("H", parts)


# ---------------------------------------------------------------------------------- times
def times():
    what = {"A.bwa_index.transcripts": "`bwa index`, transcripts", "A.bwa_index.genome": "`bwa index`, genome",
            "B.bwa_mem.transcripts": "`bwa mem`, transcripts, 32 threads", "B.samtools_view.transcripts": "`samtools view -F 4 -b`, in the same pipe",
            "B.bwa_mem.genome": "`bwa mem`, genome, 32 threads", "B.samtools_view.genome": "`samtools view -F 4 -b`, in the same pipe",
            "B.flagstat.transcripts": "`samtools flagstat`, transcripts", "B.flagstat.genome": "`samtools flagstat`, genome",
            "C.count.old_xa": "`samtools view -c -d XA`, archived", "C.count.old_sa": "`samtools view -c -d SA`, archived",
            "C.count.new_xa": "`samtools view -c -d XA`, new", "C.count.new_sa": "`samtools view -c -d SA`, new",
            "C.collate.archive": "`samtools collate -O -u`, archived", "C.samtools_view.archive": "`samtools view -h`, in the same pipe", "C.tag_places.archive": "`tag_places.py`, archived, in the same pipe",
            "C.samtools_view.new": "`samtools view -h`, new", "C.tag_places.new": "`tag_places.py`, new, in the same pipe", "C.tag_audit": "`tag_audit.py`",
            "D.samtools_view": "`samtools view -h`", "D.junction_evidence": "`retrodetector junction-evidence`, in the same pipe",
            "E.samtools_view": "`samtools view -N`", "E.genome_evidence": "`retrodetector genome-evidence --probe 10`",
            "F.samtools_view": "`samtools view`", "F.distances": "`between_genes.py distances`, in the same pipe", "F.compare": "`between_genes.py compare`",
            "H.paralog_places.150": "`paralog_places.py`, read length 150, one core", "H.paralog_places.76": "`paralog_places.py`, read length 76, one core", "H.paralog_places.45": "`paralog_places.py`, read length 45, one core"}
    rows = []
    for key, words in what.items():
        t = text(f"logs/{key}.time")
        wall = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", t)[1]
        rss = int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", t)[1])
        status = re.search(r"Exit status: (\d+)", t)[1]
        rows.append([key[0], words, f"`{key}.time`", wall, n(rss), f"{rss / 1048576:.2f}", status])
    assert sorted(p.name[:-5] for p in (work / "logs").glob("*.time")) == sorted(what)
    parts = ["Every `bwa`, `samtools`, `retrodetector`, and `python` command, from the records of `/usr/bin/time -v` (`provenance/time/`). Two commands of one pipe run at the same time, so their wall times are not to be added:\n"]
    parts.append(md(["Step", "Command", "Record", "Wall time (h:mm:ss or m:ss)", "Maximum resident set size, kB", "GB", "Exit status"], rows, right=(3, 4, 5, 6)))
    parts.append(f"The seconds of each step of the main job (`provenance/run-logs/main.seconds.{MAIN}.txt`). Step H ran beside it in three tasks of one core each:\n")
    parts.append(code(text(f"logs/main.seconds.{MAIN}.txt")))
    parts.append("Bytes on scratch by folder of the run directory, from `du -sb` (`provenance/run-logs/bytes_on_scratch.txt`):\n")
    parts.append(code(text("logs/bytes_on_scratch.txt")))
    write("times", parts)


# ---------------------------------------------------------------------------------- in short
def answers(tx, ge, genes_before):
    g, b = genome, between
    parts = []
    parts.append(f"1. **Step B.** {n(tx['in total'])} mapped records to the transcripts ({n(tx['primary'])} primary, {n(tx['supplementary'])} supplementary) and {n(ge['in total'])} to the genome ({n(ge['primary'])} primary, {n(ge['supplementary'])} supplementary). No secondary record in either. {RAN}\n")
    parts.append(f"2. **Step C.** In both alignments no record has an `XA` tag, `XA_places_added` is 0, and `SA_places_without_a_record` is 0: every audited `SA` entry had a corresponding alignment record ({n(old['SA_places'])} entries in the archived alignment and {n(new['SA_places'])} in the new one). So step G was not run. {RAN}\n")
    parts.append(f"3. **Step D.** {n(evidence['supporting_records'])} records of {n(evidence['supporting_molecules'])} molecules cross a junction. {n(evidence['junctions_meeting_min_support'])} junctions have ten molecules, in {n(evidence['genes_meeting_min_support'])} genes. {RAN}\n")
    mj = g["molecule_junctions_by_category"]
    parts.append(f"4. **Step E.** No genome record is of another length. Of the {n(sum(mj.values()))} pairs of a molecule and a junction, {n(mj['elsewhere'])} are `elsewhere` ({pct(mj['elsewhere'], sum(mj.values()))}), {n(mj['parent_with_intron'])} hold the intron at the gene and do not count, "
                 f"{n(mj['parent_without_intron'])} lack it there, {n(mj['unclear'])} are unclear, and {n(mj['not_aligned'])} are `not_aligned`. After the stage {n(g['junctions_meeting_min_support'])} of {n(g['junctions_meeting_min_support_before'])} junctions meet the minimum, "
                 f"{n(g['introns_meeting_min_support'])} of {n(g['introns_meeting_min_support_before'])} introns, and {n(g['genes_meeting_min_support_by_an_intron'])} of {n(genes_before)} genes by an intron. "
                 f"On resolved molecules alone: {n(g['junctions_meeting_min_support_on_resolved_molecules'])} junctions and {n(g['introns_meeting_min_support_on_resolved_molecules'])} introns. {RAN}\n")
    parts.append(f"5. **Step F.** {n(b['molecules_at_two_or_more_genes'])} of {n(b['molecules'])} molecules have a row at two or more genes, and {n(b['molecules_counting_for_two_or_more_genes'])} count for two or more. "
                 f"{n(b['introns_called_with_a_molecule_at_another_gene'])} of the {n(b['introns_called'])} called introns, in {n(b['genes_called_with_a_molecule_at_another_gene'])} of the {n(b['genes_called'])} called genes, have a supporting molecule with a row at another gene. "
                 f"Without the molecules that fit another gene better, {n(b['introns_called_that_meet_without_elsewhere_better_by_edit'])} introns (by edit) and {n(b['introns_called_that_meet_without_elsewhere_better_by_edit_and_clips'])} (by edit and clips) would still meet the minimum. "
                 f"Under the stricter rule, which counts a molecule if no mate supporting this intron also has a competing junction record at another gene, or if the within-mate comparison favors this gene: "
                 f"{n(b['introns_called_that_meet_on_here_best_by_edit'])} and {n(b['introns_called_that_meet_on_here_best_by_edit_and_clips'])}. This describes, and it is no rule. {RAN}\n")
    parts.append(f"6. **Step H.** The three tables of the paralog benchmark equal the committed ones from the third line on. {RAN}\n")
    write("answers", parts)


checks()
tx, ge = step_b()
step_c()
step_d()
genes_before = step_e()
step_f(genes_before)
step_h()
times()
answers(tx, ge, genes_before)
print("fragments:", ", ".join(sorted(p.stem for p in out_dir.glob("*.md"))))
