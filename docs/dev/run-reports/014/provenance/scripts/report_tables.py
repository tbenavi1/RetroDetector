#!/usr/bin/env python3
"""Run 014: the tables and counted statements of the report, as Markdown fragments.

    report_tables.py WORK_DIR CHECKOUT OUT_DIR

Written by the HPC agent. It reads the tables that the jobs wrote under WORK_DIR, the draw and the
reports of runs 012 and 013 from the checkout, and nothing else. It looks no gene up: a gene is the
name that the draw gives it. It writes no base of a read, and no read name but those of the
examples, which it takes from the three tables of examples that go into the folder whole.
Every number of the report comes from here. A caption that ends in a colon is labelled [ran].

The numbers that the specification says are known beforehand are written here as the specification
gives them (KNOWN_L, KNOWN_S, and the constants beside them), to be set beside what the run found.
"""

from __future__ import annotations

import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

work, checkout, out = (Path(p) for p in sys.argv[1:4])
out.mkdir(parents=True, exist_ok=True)
REP = checkout / "docs/dev/run-reports"
SPEC = checkout / "docs/dev/run-specs/014"
RAN = "**[ran]**"
CLASSES = ("direct", "possible_shift", "crossed", "other", "left_out")
PATTERN = ("boundary_base_missing", "crossed_by", "gap_length", "inserted_at_junction", "smaller_flank")
MOST_ROWS = 60  # the rows of the examples of an intron are shown one by one up to this many, and grouped above it
NEARLY = 0.9  # "nearly every molecule": nine in ten or more. A choice of wording of this report, and no setting of the run.

# line: (gene, stratum, molecules, count, direct, possible_shift), as the specification gives them for part L
KNOWN_L = {
    "732": ("CG33236", "cross", 15, 15, 1, 6), "184": ("CG12819", "cross", 155, 155, 0, 0), "1345": ("CG8799", "cross", 58, 58, 0, 0),
    "842": ("CG40196", "boundary", 376, 376, 0, 374), "848": ("CG4021", "boundary", 107, 107, 0, 107), "603": ("CG31668", "boundary", 148, 148, 1, 147),
    "648": ("CG32506", "flank", 190, 190, 0, 0), "693": ("CG32744", "flank", 184, 173, 0, 0), "159": ("CG12359", "flank", 179, 179, 0, 0),
    "661": ("CG32580", "underhalf", 616, 616, 265, 0), "335": ("CG1651", "underhalf", 492, 492, 224, 0), "148": ("CG12101", "underhalf", 335, 335, 139, 196),
    "669": ("CG32602", "joint", 162, 162, 4, 1), "480": ("CG2033", "boundary", 166, 166, 1, 164), "533": ("CG3019", "boundary", 142, 142, 0, 142),
}
# line: (count, direct, possible_shift), as the specification gives them for step C
KNOWN_S = {"842": (120, 0, 120), "480": (58, 1, 57), "533": (46, 0, 46)}


def table(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def md(header, rows, right=()):
    right = set(right)
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---:" if i in right else "---" for i in range(len(header))) + "|"]
    lines += ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]
    return "\n".join(lines) + "\n"


def code(text, lang=""):
    return f"```{lang}\n{str(text).rstrip()}\n```\n"


def n(value):
    return f"{int(value):,}"


def pct(a, b):
    return f"{100 * int(a) / int(b):.1f}%" if int(b) else "."


def load(path):
    return json.loads(Path(path).read_text())


def text(path):
    return Path(path).read_text()


def write(name, parts):
    fixed = [p.rstrip("\n") + (f" {RAN}\n" if p.rstrip().endswith(":") and "**[" not in p.rsplit("\n", 2)[-1] else "\n") if not p.startswith(("|", "```")) else p for p in parts]
    (out / f"{name}.md").write_text("\n".join(fixed))


def holds(found, known):
    return "holds" if found == known else "**does not hold**"


def plural(count, word, many=None):
    return f"{n(count)} {word if int(count) == 1 else (many or word + 's')}"


DRAW = table(SPEC / "draw.tsv")
BY_LINE = {r["long_table_line"]: r for r in DRAW}


class Part:
    """The tables of one run of the script: long/inspect, short/inspect, or short/joint."""

    def __init__(self, name, sample):
        self.name, self.sample = name, sample
        prefix = work / name
        for end in ("sites", "candidates", "patterns", "kinds", "placement", "row_pairs", "examples", "transcript_records", "genome_records"):
            setattr(self, end, table(f"{prefix}.{end}.tsv"))
        self.summary = load(f"{prefix}.summary.json")
        self.by_line = {str(e["long_table_line"]): e for e in self.summary["by_drawn_intron"]}
        changed = Path(f"{prefix}.changed_rows.tsv")
        self.changed = table(changed) if changed.exists() else None
        self.lines = [str(e["long_table_line"]) for e in self.summary["by_drawn_intron"]]

    def of(self, rows, line):
        return [r for r in rows if r["long_table_line"] == line]

    def drawn(self, line):
        found = [r for r in self.of(self.sites, line) if r["relation"] == "drawn"]
        assert len(found) == 1
        return found[0]

    def top_pattern(self, line):
        """The pattern with the most molecules at a drawn intron: (class, the five fields), its molecules, and all molecules."""
        rows = self.of(self.patterns, line)
        total = sum(int(r["molecules"]) for r in rows)
        assert total == int(self.drawn(line)["molecules"])
        best = max(rows, key=lambda r: (int(r["molecules"]), r["boundary_base_missing"] != "mixed"))
        ties = [r for r in rows if r["molecules"] == best["molecules"]]
        return (best["class"], *(best[k] for k in PATTERN)), int(best["molecules"]), total, len(ties) > 1


def pattern_words(key):
    kind, missing, crossed, gap, inserted, flank = key
    if missing == "mixed":
        return f"`{kind}` molecules whose rows of that class have more than one pattern (`mixed`)"
    lacks = {"none": "neither base lacks a read base", "before": "the base before the junction lacks a read base", "after": "the base after the junction lacks a read base",
             "both": "both bases lack a read base"}[missing]
    return (f"class `{kind}`: {lacks}, " + ("not crossed" if crossed == "." else f"crossed by `{crossed}`") + f", gap {gap}, {plural(inserted, 'read base')} inserted between the two bases, "
            f"smaller flank {flank}")


def intron_block(part, line, examples=True):
    """Everything that the specification asks for one drawn intron, from the tables of one part."""
    entry, parts = BY_LINE[line], []
    d = part.drawn(line)
    s = part.by_line[line]
    name = part.name
    count = int(d["molecules"]) - int(d["left_out"])
    assert count == s["molecules_that_count"]
    parts.append(f"#### Line {line}: `{entry['gene_id']}`, `{entry['contig']}`, {n(entry['intron_start'])} to {n(entry['intron_end'])} (`{entry['selection']}`, `{entry['stratum']}`), {part.sample}\n")
    # the classes
    parts.append(f"**The molecules by class** (`{name}.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count:\n")
    parts.append(md(["Molecules", "That count", "`direct`", "Direct without an inserted base", "`possible_shift`", "`crossed`", "`other`", "`left_out` (do not count)"],
                    [[n(d["molecules"]), n(count), n(d["direct"]), n(d["direct_without_insertion"]), n(d["possible_shift"]), n(d["crossed"]), n(d["other"]), n(d["left_out"])]], right=range(8)))
    # the patterns by molecule
    rows = sorted(part.of(part.patterns, line), key=lambda r: (-int(r["molecules"]), CLASSES.index(r["class"]), *(r[k] for k in PATTERN)))
    total = int(d["molecules"])
    parts.append(f"**What the records do at the junction, by molecule** (`{name}.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the {n(total)} molecules of the intron:\n")
    parts.append(md(["Class", "Base that lacks a read base", "Crossed by", "Gap", "Inserted", "Smaller flank", "Molecules", "Share"],
                    [[f"`{r['class']}`", *(r[k] for k in PATTERN), n(r["molecules"]), pct(r["molecules"], total)] for r in rows], right=(3, 4, 6, 7)))
    key, most, total_again, tie = part.top_pattern(line)
    mixed = sum(int(r["molecules"]) for r in rows if r["boundary_base_missing"] == "mixed")
    said = f"The pattern with the most molecules: {pattern_words(key)}. It has {n(most)} of the {n(total)} molecules ({pct(most, total)})"
    if key[1] == "mixed":
        said += ", and it is no one pattern"
    elif 2 * most > total:
        said += ", so **one pattern holds most molecules of the intron**"
    else:
        said += ", so **no one pattern holds most molecules of the intron**"
    said += (". Another pattern has as many" if tie else "") + f". {plural(mixed, 'molecule is', 'molecules are')} `mixed`. {RAN}"
    if key[0] == "possible_shift" and key[1] != "mixed" and most >= NEARLY * total:
        said += (" Nearly every molecule has this one pattern of the class `possible_shift`: it is a recurring alignment pattern that is consistent with a possible shift. It names no junction, and neither does this report. "
                 "**[inferred]** (the words are those that the specification gives for this case)")
    elif key[0] in ("crossed", "direct", "other") and key[1] != "mixed" and 2 * most > total:
        said += f" A common pattern of the class `{key[0]}` is no sign of a shift. **[read]** (the specification)"
    parts.append(said + "\n")
    # the rows
    kinds = sorted(part.of(part.kinds, line), key=lambda r: (-int(r["rows"]), CLASSES.index(r["class"]), *(r[k] for k in PATTERN), r["category"]))
    all_rows = sum(int(r["rows"]) for r in kinds)
    parts.append(f"**The same by row** (`{name}.kinds.tsv`), with what the genome stage says of each kind of row. The intron has {n(all_rows)} rows:\n")
    parts.append(md(["Class of the row", "Base that lacks a read base", "Crossed by", "Gap", "Inserted", "Smaller flank", "Category of the genome stage", "Rows"],
                    [[f"`{r['class']}`", *(r[k] for k in PATTERN), f"`{r['category']}`", n(r["rows"])] for r in kinds], right=(3, 4, 7)))
    # the placement
    places = sorted(part.of(part.placement, line), key=lambda r: (CLASSES.index(r["class"]), -int(r["molecules"])))
    parts.append(f"**Where the two read bases lie, by molecule** (`{name}.placement.tsv`), from every row of the molecule's class:\n")
    parts.append(md(["Class", "Placement", "Molecules"], [[f"`{r['class']}`", f"`{r['placement']}`", n(r["molecules"])] for r in places], right=(2,)))
    # the other sites
    others = [r for r in part.of(part.sites, line) if r["relation"] != "drawn"]
    c = part.of(part.candidates, line)
    assert len(c) == 1
    c = c[0]
    if not others:
        assert c["candidates"] == "0" and c["context_sites"] == "0"
        parts.append(f"**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. {RAN}\n")
    else:
        parts.append(f"**Each other site, by its relation** (`{name}.sites.tsv`). The offsets are the start and the end of the site less those of the drawn intron:\n")
        parts.append(md(["Relation", "Site start", "Site end", "Start offset", "End offset", "Molecules", "`direct`", "Direct without an inserted base", "`possible_shift`", "`crossed`", "`other`", "`left_out`",
                         "`shared_with_drawn`", "`direct_at_both`", "`direct_here_and_not_at_drawn`", "Of those, without an inserted base", "Of those, by a mate with a row at the drawn intron"],
                        [[f"`{r['relation']}`", n(r["site_start"]), n(r["site_end"]), r["start_offset"], r["end_offset"], n(r["molecules"]), n(r["direct"]), n(r["direct_without_insertion"]), n(r["possible_shift"]),
                          n(r["crossed"]), n(r["other"]), n(r["left_out"]), n(r["shared_with_drawn"]), n(r["direct_at_both"]), n(r["direct_here_and_not_at_drawn"]),
                          n(r["direct_here_and_not_at_drawn_without_insertion"]), n(r["direct_here_and_not_at_drawn_by_a_mate_with_a_row_at_drawn"])] for r in others], right=range(1, 17)))
        for r in others:
            if r["relation"] == "context":
                gap_before = int(r["start_offset"]) if int(r["site_start"]) > int(d["drawn_end"]) else None
                where = (f"It ends before the drawn intron begins, with {n(int(d['drawn_start']) - int(r['site_end']) - 1)} bases between the two" if int(r["site_end"]) < int(d["drawn_start"])
                         else f"It begins after the drawn intron ends, with {n(int(r['site_start']) - int(d['drawn_end']) - 1)} bases between the two" if gap_before is not None
                         else "It overlaps the drawn intron")
                parts.append(f"The site at {n(r['site_start'])} to {n(r['site_end'])} is **context**: a neighbor, and no other boundary for the drawn intron. {where}. "
                             f"A molecule that the two share says nothing about the drawn boundary. {RAN}\n")
        parts.append(f"**The distinct molecules** (`{name}.candidates.tsv`): of the {n(c['molecules'])} molecules of the drawn intron, {n(c['not_direct_at_drawn'])} are not direct there. Of those, "
                     f"{n(c['of_those_direct_at_a_candidate'])} also meet the direct criterion at a candidate, {n(c['of_those_direct_without_insertion_at_a_candidate'])} at a candidate without an inserted base, "
                     f"{n(c['of_those_direct_at_more_than_one_candidate'])} at more than one candidate, and {n(c['of_those_direct_at_a_context_site_and_no_candidate'])} at a context site and no candidate. {RAN}\n")
        ties = int(c["of_those_direct_at_more_than_one_candidate"])
        if ties:
            parts.append(f"**{plural(ties, 'molecule is', 'molecules are')} direct at two candidates: a tie.** The script does not break it, and neither does this report. No site is chosen for them. {RAN}\n")
        else:
            parts.append(f"No molecule that is not direct at the drawn intron is direct at more than one candidate: there is no tie. {RAN}\n")
    a, b, c2 = joint_numbers(part, line)
    parts.append(f"**The two halves of the condition** (`{name}.summary.json`): of the {n(d['molecules'])} molecules, {n(a)} have five aligned bases on each side on a row that counts, {n(b)} have both boundary bases on a row that counts, "
                 f"and {n(c2)} have each on another row and both on none. {RAN}\n")
    row_pairs(part, line, parts)
    if examples:
        parts += example_block(part, line)
    return parts


def span(a, b):
    return f"{n(a)} to {n(b)}"


def example_block(part, line):
    name, parts = part.name, []
    ex = part.of(part.examples, line)
    tx = part.of(part.transcript_records, line)
    gx = part.of(part.genome_records, line)
    molecules = []
    for r in ex:
        m = (r["read_group"], r["read_name"])
        if m not in molecules:
            molecules.append(m)
    assert len(molecules) == part.by_line[line]["examples"] and len(tx) == len(ex)
    kind_of = {(r["read_group"], r["read_name"]): r["class_at_the_drawn_intron"] for r in ex}
    by_class = Counter(kind_of.values())
    parts.append(f"**The examples** (`{name}.examples.tsv`): {plural(len(molecules), 'molecule')}, chosen by the script: " + ", ".join(f"{v} `{k}`" for k, v in sorted(by_class.items(), key=lambda kv: CLASSES.index(kv[0])))
                 + f". They are for looking, and no sample of a size that carries a number. {RAN}\n")
    if len(tx) <= MOST_ROWS:
        parts.append(f"The rows of the examples and their transcript records (`{name}.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced:\n")
        parts.append(md(["Read", "Class at the drawn intron", "Site", "Record", "Mate", "Transcript", "Junction", "Class of the row", "Strand", "Bases of the transcript", "Read bases aligned", "Read length", "Clipped", "`at_the_junction`"],
                        [[f"`{r['read_name']}`", f"`{r['class_at_the_drawn_intron']}`", f"{r['relation']}, {span(r['site_start'], r['site_end'])}", r["record_number"], r["mate"], f"`{r['transcript_id']}`", r["junction_index"],
                          f"`{r['class_of_the_row']}`", r["strand"], span(r["first_base"], r["last_base"]), span(r["first_read_base"], r["last_read_base"]), n(r["read_length"]), f"{r['clipped_left']}, {r['clipped_right']}",
                          f"`{r['at_the_junction']}`"] for r in tx], right=(3, 4, 6, 11)))
    else:
        grouped = defaultdict(list)
        for r in tx:
            grouped[(r["read_name"], r["class_at_the_drawn_intron"], f"{r['relation']}, {span(r['site_start'], r['site_end'])}", r["mate"], r["transcript_id"], r["junction_index"], r["class_of_the_row"], r["strand"],
                     r["read_length"], r["at_the_junction"])].append(r)
        per_molecule = Counter((r["read_group"], r["read_name"]) for r in tx)
        assert len({r["record_number"] for r in tx}) == len(tx)
        parts.append(f"**The {plural(len(molecules), 'example')} of this intron have {n(len(tx))} rows, each of a transcript record of its own:** " + ", ".join(f"`{m[1]}` {n(per_molecule[m])}" for m in molecules)
                     + f". All of them are in `{name}.transcript_records.tsv`, one line each, with the whole CIGAR. Here the rows that agree in every column shown are one line, with the number of records, "
                     "the lowest first base and the highest last base of those records on the transcript, and the lowest first and the highest last read base that they align. Read bases are counted in the read as it was sequenced:\n")
        body = []
        for key, found in grouped.items():
            read, kind, site, mate, transcript, junction, row_kind, strand, length, at = key
            body.append([f"`{read}`", f"`{kind}`", site, mate, f"`{transcript}`", junction, f"`{row_kind}`", strand, n(len(found)), span(min(int(r["first_base"]) for r in found), max(int(r["last_base"]) for r in found)),
                         span(min(int(r["first_read_base"]) for r in found), max(int(r["last_read_base"]) for r in found)), n(length), f"`{at}`"])
        parts.append(md(["Read", "Class at the drawn intron", "Site", "Mate", "Transcript", "Junction", "Class of the row", "Strand", "Records", "Bases of the transcript, over the records", "Read bases aligned, over the records", "Read length", "`at_the_junction`"],
                        body, right=(3, 5, 8, 11)))
    here = [r for r in tx if r["relation"] == "drawn"]
    by_kind = defaultdict(Counter)
    for r in here:
        by_kind[r["class_of_the_row"]][r["at_the_junction"]] += 1
    parts.append("**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: "
                 + "; ".join(f"`{k}`: " + ", ".join(f"`{a}` ({plural(v, 'row')})" for a, v in sorted(by_kind[k].items(), key=lambda kv: (-kv[1], kv[0]))) for k in CLASSES if k in by_kind) + f". {RAN}\n")
    parts.append(f"Every genome record of the examples (`{name}.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name:\n")
    parts.append(md(["Read", "Mate", "Record", "Contig", "Bases of the contig", "Strand", "Read bases aligned", "Read length", "Mapping quality", "Kind"],
                    [[f"`{r['read_name']}`", r["mate"], r["record_number"], f"`{r['contig']}`", span(r["first_base"], r["last_base"]) if r["first_base"] != "." else ".", r["strand"],
                      span(r["first_read_base"], r["last_read_base"]) if r["first_read_base"] != "." else ".", n(r["read_length"]) if r["read_length"] != "." else ".", r["mapping_quality"], r["kind"]] for r in gx], right=(1, 2, 7, 8)))
    # in the genome: records by mate, contigs, strands
    of_molecule = defaultdict(list)
    for r in gx:
        of_molecule[(r["read_group"], r["read_name"])].append(r)
    lines, shape = [], {}
    for m in molecules:
        found = of_molecule.get(m, [])
        by_mate = defaultdict(list)
        for r in found:
            by_mate[r["mate"]].append(r)
        said = []
        for mate in sorted(by_mate):
            recs = by_mate[mate]
            mapped = [r for r in recs if r["kind"] != "unmapped"]
            where = sorted({f"`{r['contig']}` {r['strand']}" for r in mapped})
            bases = ", ".join(span(r["first_read_base"], r["last_read_base"]) for r in mapped)
            said.append((f"mate {mate}: " if mate != "0" else "") + f"{plural(len(recs), 'record')}" + (f" on {' and '.join(where)}, read bases {bases}" if mapped else ", unmapped"))
        shape[m] = (tuple(sorted((mate, len(recs)) for mate, recs in by_mate.items())), tuple(sorted({r["contig"] for r in found})), tuple(sorted({r["strand"] for r in found})))
        lines.append(f"- `{m[1]}` (`{kind_of[m]}`): " + ("; ".join(said) if said else "no genome record") + f". {RAN}")
    parts.append("**In the genome,** the records of each example, mate by mate where the reads are pairs:\n\n" + "\n".join(lines) + "\n")
    # whether the direct examples and the others differ
    direct = [m for m in molecules if kind_of[m] == "direct"]
    rest = [m for m in molecules if kind_of[m] != "direct"]
    if not direct or not rest:
        parts.append(f"**Direct and not direct:** the examples of this intron are {'all direct' if direct else 'none of them direct'}, so there is nothing to set beside each other. {RAN}\n")
    else:
        junction = {True: Counter(), False: Counter()}
        for r in here:
            junction[kind_of[(r["read_group"], r["read_name"])] == "direct"][r["at_the_junction"]] += 1
        same_junction = set(junction[True]) & set(junction[False])
        said = [f"at the junction, the rows of the {plural(len(direct), 'direct example')} have " + ", ".join(f"`{a}`" for a in sorted(junction[True])) + f", and those of the {plural(len(rest), 'other')} have "
                + ", ".join(f"`{a}`" for a in sorted(junction[False])) + (f" ({plural(len(same_junction), 'of these is', 'of these are')} in both)" if same_junction else " (none in both)")]
        for label, index in (("the number of genome records by mate", 0), ("the contigs of the genome records", 1), ("the strands of the genome records", 2)):
            a, b = {shape[m][index] for m in direct}, {shape[m][index] for m in rest}
            said.append(f"{label}: " + ("the same sets of values in both groups" if a == b else "not the same in the two groups"))
        parts.append("**Direct and not direct,** in these examples: " + "; ".join(said) + f". {RAN} Five molecules are five molecules, and this says nothing of the others. **[read]** (the specification)\n")
    return parts


# ------------------------------------------------------------------------------------ the checks
def checks():
    logs = work / "logs"
    parts = ["The reports in the checkout that this run reads, each against its own `files.sha256` (`provenance/run-logs/check.reports.txt`):\n", code(text(logs / "check.reports.txt"))]
    parts.append("Among them, the manifests and tables that this run reads (`check.tables_read.txt`):\n")
    parts.append(code(text(logs / "check.tables_read.txt")))
    parts.append("The report of run 001 has no `files.sha256`. Its `provenance/counts/merged_bams.sha256` is a tracked file of a clean checkout: `git status --porcelain` of that folder printed nothing, and `git ls-files` names the file (`check.report001.txt`):\n")
    parts.append(code(text(logs / "check.report001.txt")))
    parts.append("The draw (`draw.expected.sha256`, `check.draw.txt`, and `check.draw.lines.txt`): the SHA-256 of the specification, and 16 lines:\n")
    parts.append(code(text(logs / "check.draw.txt") + text(logs / "check.draw.lines.txt")))
    assert text(logs / "check.draw.lines.txt").strip() == "16" and text(logs / "check.draw.txt").strip().endswith(": OK")
    parts.append("The four files of part L against their manifests (`inputs_L.expected.sha256` and `check.inputs_L.txt`): `RECORDS_L` by `left-on-cluster.tsv` of run report 012, `ROWS_L` by that of run report 009, "
                 "`TX_BAM` by `provenance/counts/merged_bams.sha256` of run report 001, and `GENOME_L` by `left-on-cluster.tsv` of run report 006:\n")
    parts.append(code(text(logs / "check.inputs_L.txt")))
    parts.append("The digest that the manifest of run report 012 gives for `RECORDS_L` is the one that the specification gives: the job compared the two before it took a checksum. "
                 f"The line counts of part L (`check.lines_L.tsv`: the file, its lines, the lines of its manifest, and the lines of the specification):\n")
    parts.append(code(text(logs / "check.lines_L.tsv")))
    parts.append("The four files of part S against their manifests (`inputs_S.expected.sha256` and `check.inputs_S.txt`): `RECORDS_S` by `left-on-cluster.tsv` of run report 012, with the digest of the specification, "
                 "and the three files of `W10` by `left-on-cluster.tsv` of run report 010:\n")
    parts.append(code(text(logs / "check.inputs_S.txt")))
    parts.append("The line counts of part S (`check.lines_S.tsv`):\n")
    parts.append(code(text(logs / "check.lines_S.tsv")))
    result = text(logs / "part_S.inputs.txt").strip()
    parts.append(f"The result that the job of the checks wrote for part S (`part_S.inputs.txt`) is `{result}`" + (", so steps C and D ran." if result == "ok" else ", so part S was left out.") + f" {RAN}\n")
    parts.append(f"The table of the rows that run 013 changed (`check.changed_rows.txt`): `{text(logs / 'check.changed_rows.txt').strip()}`. {RAN}\n")
    write("checks", parts)


# ------------------------------------------------------------------------------------ step A and B: part L
def printed(parts, files, what):
    parts.append(f"{what}:\n")
    parts.append(code("".join(text(work / "logs" / f) for f in files)))


def known_l(L):
    parts = []
    s = L.summary
    parts.append("**The sites.** The specification gives 19 sites in all, 2 drawn introns with a candidate, and 1 with a context site. The run found "
                 f"{s['sites']}, {s['drawn_introns_with_a_candidate']}, and {s['drawn_introns_with_a_context_site']}: this {holds((s['sites'], s['drawn_introns_with_a_candidate'], s['drawn_introns_with_a_context_site']), (19, 2, 1))}. {RAN}\n")
    with_candidate = sorted(line for line in L.lines if L.by_line[line]["candidates"])
    parts.append("**The two with a candidate are the targeted ones:** the drawn introns with a candidate are those of " + ", ".join(f"line {line} (`{BY_LINE[line]['gene_id']}`, `{BY_LINE[line]['selection']}`)" for line in with_candidate)
                 + f". This {holds(sorted(with_candidate), ['480', '533'])}. {RAN}\n")
    # CG2033
    sites = {(int(r["start_offset"]), int(r["end_offset"])): r for r in L.of(L.sites, "480") if r["relation"] == "candidate"}
    context = [r for r in L.of(L.sites, "480") if r["relation"] == "context"]
    d = L.drawn("480")
    rows = []
    rows.append(["`CG2033` has two candidates, with the same start as the drawn intron and their ends 4 and 8 bases on", "candidates at the offsets " + ", ".join(f"({a}, {b})" for a, b in sorted(sites)), holds(sorted(sites), [(0, 4), (0, 8)])])
    if sorted(sites) == [(0, 4), (0, 8)]:
        four, eight = sites[(0, 4)], sites[(0, 8)]
        rows.append(["Each has 166 molecules, all of them direct", f"{four['molecules']} molecules and {four['direct']} direct; {eight['molecules']} and {eight['direct']}",
                     holds((four["molecules"], four["direct"], eight["molecules"], eight["direct"]), ("166",) * 4)])
        rows.append(["At the one 4 bases on, all 166 are direct without an inserted base", f"{four['direct_without_insertion']}", holds(four["direct_without_insertion"], "166")])
        rows.append(["At the one 8 bases on, 1 is, and the other 165 are direct only by a record with read bases inserted between the two bases", f"{eight['direct_without_insertion']} without an inserted base, of {eight['direct']} direct",
                     holds((eight["direct_without_insertion"], eight["direct"]), ("1", "166"))])
    rows.append(["The drawn intron has 166 molecules too", d["molecules"], holds(d["molecules"], "166")])
    between = [int(d["drawn_start"]) - int(r["site_end"]) - 1 for r in context]
    rows.append(["One context site: an intron of the gene that ends before the drawn one begins, with 35 bases between the two", f"{len(context)} context site" + (f", with {between[0]} bases between its end and the drawn start" if len(context) == 1 else "s"),
                 holds(between, [35])])
    # CG3019
    sites3 = [r for r in L.of(L.sites, "533") if r["relation"] != "drawn"]
    d3 = L.drawn("533")
    rows.append(["`CG3019` has one candidate, 6 and 5 bases before at its two ends", "; ".join(f"{r['relation']} at the offsets ({r['start_offset']}, {r['end_offset']})" for r in sites3),
                 holds([(r["relation"], r["start_offset"], r["end_offset"]) for r in sites3], [("candidate", "-6", "-5")])])
    if len(sites3) == 1:
        r = sites3[0]
        rows.append(["with 77 molecules, all direct, and all without an inserted base", f"{r['molecules']} molecules, {r['direct']} direct, {r['direct_without_insertion']} without an inserted base",
                     holds((r["molecules"], r["direct"], r["direct_without_insertion"]), ("77",) * 3)])
    rows.append(["The drawn intron has 142", d3["molecules"], holds(d3["molecules"], "142")])
    others = [line for line in L.lines if line not in ("480", "533")]
    with_site = [line for line in others if L.by_line[line]["candidates"] or L.by_line[line]["context_sites"]]
    rows.append(["None of the twelve drawn introns and not the joint one has another site", f"{len(others) - len(with_site)} of the {len(others)} have no other site", holds(with_site, [])])
    parts.append("The two targeted introns and the other thirteen, statement by statement:\n")
    parts.append(md(["The specification says", "The run found", ""], rows))
    # the table of counts
    body = []
    for line in L.lines:
        gene, stratum, molecules, count, direct, shift = KNOWN_L[line]
        e = L.by_line[line]
        found = (e["molecules"], e["molecules_that_count"], e["direct"], e["possible_shift"])
        assert e["gene_id"] == gene and e["stratum"] == stratum
        in_table = e["aligned_5_and_not_crossed_in_the_table"]
        body.append([line, f"`{gene}`", f"{stratum}" + (", targeted" if e["selection"] == "targeted" else ""), *(f"{n(f)} ({n(k)})" for f, k in zip(found, (molecules, count, direct, shift))), holds(found, (molecules, count, direct, shift)),
                     n(in_table), "the same" if in_table == e["direct"] + e["possible_shift"] else f"**differs by {in_table - e['direct'] - e['possible_shift']}**"])
    parts.append("**The molecules at each drawn intron,** as the run found them, with the number of the specification in brackets. The last two columns set `aligned_5_and_not_crossed_in_the_table` of the summary beside the direct and the shifted molecules together:\n")
    parts.append(md(["Line", "Gene", "Stratum", "Molecules", "That count", "`direct`", "`possible_shift`", "", "`aligned_5_and_not_crossed_in_the_table`", "Beside `direct` and `possible_shift` together"], body, right=(0, 3, 4, 5, 6, 8)))
    e = L.by_line["693"]
    parts.append(f"**A molecule that does not count is `left_out`, and is apart from the support:** line 693 has {n(e['molecules'])} molecules, of which {n(e['molecules_that_count'])} count and {n(e['left_out'])} are left out. {RAN}\n")
    write("L_known", parts)
    return all("does not hold" not in str(c) for r in rows + body for c in r)


def joint_numbers(part, line="669"):
    e = part.by_line[line]
    return e["molecules_with_five_aligned_bases_on_each_side_on_a_row"], e["molecules_with_both_boundary_bases_on_a_row"], e["molecules_with_each_on_another_row_and_both_on_none"]


def row_pairs(part, line, parts):
    name = part.name
    rows = part.of(part.row_pairs, line)
    assert sum(int(r["molecules"]) for r in rows) == joint_numbers(part, line)[2]
    if not rows:
        parts.append(f"`{name}.row_pairs.tsv` has no line for this intron. {RAN}\n")
        return
    parts.append(f"`{name}.row_pairs.tsv` for this intron: the pattern of the row with five aligned bases on each side beside the pattern of the row with both boundary bases, by molecule:\n")
    flank, boundary = [f"flank_row_{k}" for k in PATTERN], [f"boundary_row_{k}" for k in PATTERN]
    parts.append(md(["Flank row: base that lacks a read base", "Crossed by", "Gap", "Inserted", "Smaller flank", "Boundary row: base that lacks a read base", "Crossed by", "Gap", "Inserted", "Smaller flank", "Molecules"],
                    [[*(r[k] for k in flank), *(r[k] for k in boundary), n(r["molecules"])] for r in rows], right=(2, 3, 7, 8, 10)))


def part_l(L):
    logs = work / "logs"
    parts = []
    printed(parts, ["A.molecules.txt"], "Step A printed (`provenance/run-logs/A.molecules.txt`)")
    printed(parts, ["B.records.txt"], "Step B printed (`provenance/run-logs/B.records.txt`)")
    parts.append(f"Neither step stopped. So the draw is the file of the checksum, every row of the genome stage has its record, every intron of the draw has rows, and the script's own counts at each of the {L.summary['sites']} sites are those of run 012: "
                 f"the molecules that count, the direct ones, and the direct ones without an inserted base. In step B every record was the one that the examples name. {RAN}\n")
    write("L_printed", parts)
    for group, selection in (("L_draw", "draw"), ("L_joint", "singleton"), ("L_targeted", "targeted")):
        parts = []
        lines = [line for line in L.lines if BY_LINE[line]["selection"] == selection]
        stratum = None
        for line in lines:
            if selection == "draw" and BY_LINE[line]["stratum"] != stratum:
                stratum = BY_LINE[line]["stratum"]
                parts.append(f"### The stratum `{stratum}`\n")
            parts += intron_block(L, line)
            if selection == "singleton":
                a, b, c = joint_numbers(L, line)
                d = L.drawn(line)
                parts.append(f"**The joint failure, beside what the specification gives.** The specification gives, from run 012, 21 molecules that keep the call under `aligned_5`, 157 under `boundary_aligned`, and 4 direct ones. "
                             f"The summary of this run has {n(a)} with five aligned bases on each side on a row, {n(b)} with both boundary bases on a row, {n(c)} with each on another row and both on none, and {n(d['direct'])} direct: "
                             f"the first two numbers {holds((a, b), (21, 157))}, and the number of direct ones {holds(d['direct'], '4')}. {RAN}\n")
        write(group, parts)


# ------------------------------------------------------------------------------------ step C
def changed_block(part, parts, letter):
    name = part.name
    said = text(work / f"logs/{letter}.changed.is_there.txt").strip()
    if part.changed is None:
        parts.append(f"**What run 013 changed:** the job wrote \"{said}\". The comparison is pending, and no number is taken in its place. {RAN}\n")
        return None
    parts.append(f"**What run 013 changed** (`{name}.changed_rows.tsv`, from `docs/dev/run-reports/013/compare/rule.changed_rows.tsv` of this checkout; the job wrote \"{said}\"). The script printed (`provenance/run-logs/{letter}.changed.txt`):\n")
    parts.append(code(text(work / f"logs/{letter}.changed.txt")))
    parts.append(f"`{name}.changed_rows.tsv`, whole:\n")
    parts.append(md(["Selection", "Stratum", "Line", "Gene", "Contig", "Drawn start", "Drawn end", "Changed rows", "Their molecules", "Rows by the category before and after"],
                    [[r["selection"], r["stratum"], r["long_table_line"], f"`{r['gene_id']}`", f"`{r['contig']}`", n(r["drawn_start"]), n(r["drawn_end"]), n(r["changed_rows"]), n(r["changed_molecules"]),
                      f"`{r['rows_by_category_before_and_after']}`"] for r in part.changed], right=(2, 5, 6, 7, 8)))
    return sum(int(r["changed_rows"]) for r in part.changed)


def beside(a, b, line):
    """One intron in two parts: the pattern with the most molecules in each."""
    ka, ma, ta, _ = a.top_pattern(line)
    kb, mb, tb, _ = b.top_pattern(line)
    return ka, ma, ta, kb, mb, tb


def step_c(L, S):
    parts = []
    printed(parts, ["C.molecules.txt", "C.records.txt"], "Step C printed (`provenance/run-logs/C.molecules.txt` and `C.records.txt`)")
    s = S.summary
    parts.append(f"Neither command stopped: the script's own counts at each of the {s['sites']} sites of the pairs are those of run 012, and every record of the examples was the one that they name. "
                 f"`--shared-only` took {s['drawn_introns']} lines of the draw: " + ", ".join(f"line {line} (`{BY_LINE[line]['gene_id']}`, `{BY_LINE[line]['selection']}`)" for line in S.lines) + f". {RAN}\n")
    # known beforehand
    rows = [["7 sites in all, 2 drawn introns with a candidate, and 1 with a context site", f"{s['sites']}, {s['drawn_introns_with_a_candidate']}, and {s['drawn_introns_with_a_context_site']}",
             holds((s["sites"], s["drawn_introns_with_a_candidate"], s["drawn_introns_with_a_context_site"]), (7, 2, 1))]]
    for line in S.lines:
        e = S.by_line[line]
        found = (e["molecules_that_count"], e["direct"], e["possible_shift"])
        rows.append([f"`{e['gene_id']}`: {', '.join(str(x) for x in KNOWN_S[line][:2])}, and {KNOWN_S[line][2]} molecules that count, direct ones, and shifted ones", ", ".join(str(x) for x in found[:2]) + f", and {found[2]}", holds(found, KNOWN_S[line])])
    c2 = {(int(r["start_offset"]), int(r["end_offset"])): r for r in S.of(S.sites, "480") if r["relation"] == "candidate"}
    x2 = [r for r in S.of(S.sites, "480") if r["relation"] == "context"]
    counting = lambda r: int(r["molecules"]) - int(r["left_out"])
    if sorted(c2) == [(0, 4), (0, 8)] and len(x2) == 1:
        four, eight, ctx = c2[(0, 4)], c2[(0, 8)], x2[0]
        rows.append(["The two candidates of `CG2033` have 59 and 38 molecules that count and its context site has 56, all of them direct",
                     f"{counting(four)} ({four['direct']} direct), {counting(eight)} ({eight['direct']} direct), and {counting(ctx)} ({ctx['direct']} direct)",
                     holds((counting(four), int(four["direct"]), counting(eight), int(eight["direct"]), counting(ctx), int(ctx["direct"])), (59, 59, 38, 38, 56, 56))])
        rows.append(["Without an inserted base, the direct molecules are 59 of the 59 at the candidate 4 bases on and 1 of the 38 at the one 8 bases on", f"{four['direct_without_insertion']} of {four['direct']}, and {eight['direct_without_insertion']} of {eight['direct']}",
                     holds((four["direct_without_insertion"], four["direct"], eight["direct_without_insertion"], eight["direct"]), ("59", "59", "1", "38"))])
    else:
        rows.append(["The two candidates of `CG2033` and its context site", "other sites than the specification names: " + ", ".join(f"{r['relation']} ({r['start_offset']}, {r['end_offset']})" for r in S.of(S.sites, "480") if r["relation"] != "drawn"), "**does not hold**"])
    c3 = [r for r in S.of(S.sites, "533") if r["relation"] != "drawn"]
    rows.append(["The candidate of `CG3019` has 46, all direct", "; ".join(f"{r['relation']}: {counting(r)} that count, {r['direct']} direct" for r in c3), holds([(r["relation"], counting(r), int(r["direct"])) for r in c3], [("candidate", 46, 46)])])
    parts.append("**What is known beforehand, from the committed tables,** statement by statement:\n")
    parts.append(md(["The specification says", "The run found", ""], rows))
    known_holds = all("does not hold" not in r[2] for r in rows)
    write("C_known", parts)
    # the three introns
    parts = []
    for line in S.lines:
        parts += intron_block(S, line)
        # beside itself in part L
        ka, ma, ta, kb, mb, tb = beside(L, S, line)
        parts.append(f"**Beside itself in part L,** line {line}. On the long reads the pattern with the most molecules is {pattern_words(ka)}, with {n(ma)} of {n(ta)} molecules ({pct(ma, ta)}). "
                     f"On the pairs of ISO1 it is {pattern_words(kb)}, with {n(mb)} of {n(tb)} molecules ({pct(mb, tb)}). **" + ("The same pattern in both samples." if ka == kb else "Not the same pattern.") + f"** {RAN} "
                     "The two samples have no molecule in common, and no molecule of one is set beside a molecule of the other. **[read]** (the specification)\n")
        if BY_LINE[line]["selection"] == "targeted":
            sites_l = sorted((r["relation"], int(r["site_start"]), int(r["site_end"])) for r in L.of(L.sites, line) if r["relation"] != "drawn")
            sites_s = sorted((r["relation"], int(r["site_start"]), int(r["site_end"])) for r in S.of(S.sites, line) if r["relation"] != "drawn")
            show = lambda found: ", ".join(f"{rel} at {n(a)} to {n(b)}" for rel, a, b in found) or "none"
            parts.append(f"**The other sites in the two samples:** on the long reads, {show(sites_l)}. On the pairs, {show(sites_s)}. **" + ("The same candidates and context sites." if sites_l == sites_s else
                         "The same candidates, and not the same context sites." if [x for x in sites_l if x[0] == "candidate"] == [x for x in sites_s if x[0] == "candidate"] else "Not the same candidates.") + f"** {RAN}\n")
            rows = []
            for rel, a, b in sorted(set(sites_l) | set(sites_s), key=lambda x: (x[1], x[2])):
                cells = [f"`{rel}`", span(a, b)]
                for part in (L, S):
                    r = [r for r in part.of(part.sites, line) if int(r["site_start"]) == a and int(r["site_end"]) == b]
                    cells += [n(r[0]["molecules"]), n(r[0]["direct"]), n(r[0]["direct_without_insertion"]), n(r[0]["direct_here_and_not_at_drawn"])] if r else [".", ".", ".", "."]
                rows.append(cells)
            parts.append("The same sites, each within its sample:\n")
            parts.append(md(["Relation", "Site", "Long reads: molecules", "`direct`", "Without an inserted base", "`direct_here_and_not_at_drawn`", "Pairs: molecules", "`direct`", "Without an inserted base", "`direct_here_and_not_at_drawn`"], rows, right=range(2, 10)))
            mates = [r for r in S.of(S.sites, line) if r["relation"] != "drawn"]
            parts.append("**Direct at another site by which mate** (`short/inspect.sites.tsv`): " + "; ".join(
                f"at the {r['relation']} {span(r['site_start'], r['site_end'])}, {n(r['direct_here_and_not_at_drawn'])} pairs are direct there and not at the drawn intron, {n(r['direct_here_and_not_at_drawn_by_a_mate_with_a_row_at_drawn'])} of them by a mate "
                f"that also has a row at the drawn intron and {n(int(r['direct_here_and_not_at_drawn']) - int(r['direct_here_and_not_at_drawn_by_a_mate_with_a_row_at_drawn']))} by the other mate only" for r in mates) + f". {RAN}\n")
    write("C_introns", parts)
    parts = []
    total = changed_block(S, parts, "C")
    if total is not None:
        parts.append(f"**{'None' if total == 0 else n(total)} of the rows that run 013 changed {'is' if total <= 1 else 'are'} at one of the three introns of this step.** "
                     f"The specification says that in the report of run 013 as it was proposed none of the 37 is: the table of this checkout gives {n(total)}. {RAN}\n")
    write("C_changed", parts)
    return known_holds, total


# ------------------------------------------------------------------------------------ step D
def step_d(L, D):
    parts = []
    line = "669"
    printed(parts, ["D.molecules.txt", "D.records.txt"], "Step D printed (`provenance/run-logs/D.molecules.txt` and `D.records.txt`)")
    parts.append(f"Neither command stopped. `--lines 669` took the one line. {RAN}\n")
    e, d = D.by_line[line], D.drawn(line)
    short_table = table(REP / "012/short/aligned.introns.tsv")
    entry = BY_LINE[line]
    at = [(i + 2, r) for i, r in enumerate(short_table) if (r["gene_id"], r["contig"], r["intron_start"], r["intron_end"]) in ((entry["gene_id"], entry["contig"], entry["intron_start"], entry["intron_end"]),
                                                                                                                              ("Dmel_" + entry["gene_id"], entry["contig"], entry["intron_start"], entry["intron_end"]))]
    assert len(at) == 1
    number, r12 = at[0]
    rows = [["The intron is line 439 of the short table", f"line {number} of `docs/dev/run-reports/012/short/aligned.introns.tsv`, with the header as line 1", holds(number, 439)],
            ["On the pairs the intron has 599 molecules, of which 585 count", f"{n(e['molecules'])} molecules, {n(e['molecules_that_count'])} that count", holds((e["molecules"], e["molecules_that_count"]), (599, 585))],
            ["None is direct", f"{e['direct']} direct", holds(e["direct"], 0)],
            ["`aligned_5` leaves 0, `boundary_aligned` 161, and `not_crossed` 208 (the table of run 012)", f"{r12['supporting_aligned_5']}, {r12['supporting_boundary_aligned']}, and {r12['supporting_not_crossed']} in that table",
             holds((r12["supporting_aligned_5"], r12["supporting_boundary_aligned"], r12["supporting_not_crossed"]), ("0", "161", "208"))],
            ["No molecule can be of the class `possible_shift`", f"{e['possible_shift']} of that class", holds(e["possible_shift"], 0)],
            ["There is no other site", f"{e['candidates']} candidates and {e['context_sites']} context sites", holds((e["candidates"], e["context_sites"]), (0, 0))],
            ["On the long reads the same intron has 162 molecules that count and 4 direct ones (step A)", f"{L.by_line[line]['molecules_that_count']} and {L.by_line[line]['direct']}", holds((L.by_line[line]["molecules_that_count"], L.by_line[line]["direct"]), (162, 4))]]
    parts.append("**What is known beforehand, from the committed table of run 012,** statement by statement:\n")
    parts.append(md(["The specification says", "The run found", ""], rows))
    known_holds = all("does not hold" not in r[2] for r in rows)
    write("D_known", parts)
    parts = intron_block(D, line)
    a, b, c = joint_numbers(D, line)
    write("D_intron", parts)
    # beside part L, within each sample
    parts = []
    for part, label in ((L, "the long reads (part L, step A)"), (D, "the pairs of ISO1 (this step)")):
        rows = sorted(part.of(part.patterns, line), key=lambda r: (-int(r["molecules"]), CLASSES.index(r["class"]), *(r[k] for k in PATTERN)))
        total = sum(int(r["molecules"]) for r in rows)
        parts.append(f"The patterns of line {line} by molecule on {label}, {n(total)} molecules:\n")
        parts.append(md(["Class", "Base that lacks a read base", "Crossed by", "Gap", "Inserted", "Smaller flank", "Molecules", "Share"],
                        [[f"`{r['class']}`", *(r[k] for k in PATTERN), n(r["molecules"]), pct(r["molecules"], total)] for r in rows], right=(3, 4, 6, 7)))
    ka, ma, ta, kb, mb, tb = beside(L, D, line)
    keys_l = {(r["class"], *(r[k] for k in PATTERN)) for r in L.of(L.patterns, line)}
    keys_d = {(r["class"], *(r[k] for k in PATTERN)) for r in D.of(D.patterns, line)}
    parts.append(f"On the long reads the pattern with the most molecules is {pattern_words(ka)}, with {n(ma)} of {n(ta)} molecules ({pct(ma, ta)}). On the pairs it is {pattern_words(kb)}, with {n(mb)} of {n(tb)} ({pct(mb, tb)}). **"
                 + ("The same pattern in both samples." if ka == kb else "Not the same pattern.") + f"** Of the {len(keys_l)} patterns of the long reads and the {len(keys_d)} of the pairs, {len(keys_l & keys_d)} are in both tables. {RAN} "
                 "The two tables are each of one sample. No molecule of one sample is paired with a molecule of the other. **[read]** (the specification)\n")
    al, bl, cl = joint_numbers(L, line)
    parts.append("The three numbers of the joint failure, each within its sample:\n")
    parts.append(md(["", "Long reads", "Pairs of ISO1"], [["Molecules", n(L.drawn(line)["molecules"]), n(d["molecules"])], ["That count", n(L.by_line[line]["molecules_that_count"]), n(e["molecules_that_count"])],
                                                           ["`direct`", n(L.by_line[line]["direct"]), n(e["direct"])], ["With five aligned bases on each side on a row", n(al), n(a)], ["With both boundary bases on a row", n(bl), n(b)],
                                                           ["With each on another row and both on none", n(cl), n(c)]], right=(1, 2)))
    write("D_beside", parts)
    parts = []
    total = changed_block(D, parts, "D")
    if total is not None:
        r = D.changed[0]
        rule = [x for x in table(REP / "013/compare/rule.introns.tsv") if (x["contig"], x["intron_start"], x["intron_end"]) == (entry["contig"], entry["intron_start"], entry["intron_end"])]
        parts.append(f"**{n(r['changed_rows'])} changed rows of {n(r['changed_molecules'])} molecules are at this intron,** `{r['rows_by_category_before_and_after']}`. The specification gives 13 rows of 13 molecules, all from `parent_with_intron` to `unclear`, "
                     f"from the report of run 013 as it was proposed: this {holds((r['changed_rows'], r['changed_molecules'], r['rows_by_category_before_and_after']), ('13', '13', 'parent_with_intron>unclear:13'))}. {RAN}\n")
        if len(rule) == 1:
            parts.append(f"The tables of this step are of the rows of run 010, before that change. The report of run 013 gives the support of this intron as {n(rule[0]['supporting_molecules_before'])} before the change and {n(rule[0]['supporting_molecules_after'])} after it "
                         "(`docs/dev/run-reports/013/compare/rule.introns.tsv`). This run did not count the support of run 013 again. **[read]**\n")
    write("D_changed", parts)
    return known_holds, total


# ------------------------------------------------------------------------------------ step E
def timing(path):
    found = {}
    for line in text(path).splitlines():
        line = line.strip()
        if line.startswith("Elapsed (wall clock) time"):
            clock = line.rsplit(" ", 1)[1].split(":")
            found["wall"] = sum(float(x) * 60 ** i for i, x in enumerate(reversed(clock)))
        elif line.startswith("Maximum resident set size"):
            found["rss"] = int(line.rsplit(" ", 1)[1])
        elif line.startswith("Exit status"):
            found["exit"] = line.rsplit(" ", 1)[1]
    return found


def times():
    logs = work / "logs"
    order = [("A", "A.molecules", "`inspect_draw.py molecules`, part L"), ("B", "B.samtools_view", "`samtools view` of `TX_BAM`"), ("B", "B.records", "`inspect_draw.py records`, part L"),
             ("C", "C.molecules", "`inspect_draw.py molecules --shared-only`"), ("C", "C.samtools_view", "`samtools view` of `bam/transcripts.bam` of run 010"), ("C", "C.records", "`inspect_draw.py records`"),
             ("C", "C.changed", "`inspect_draw.py changed --shared-only`"), ("D", "D.molecules", "`inspect_draw.py molecules --lines 669`"), ("D", "D.samtools_view", "`samtools view` of `bam/transcripts.bam` of run 010"),
             ("D", "D.records", "`inspect_draw.py records`"), ("D", "D.changed", "`inspect_draw.py changed --lines 669`")]
    there = sorted(p.name[:-5] for p in logs.glob("*.time"))
    assert there == sorted(name for _, name, _ in order if (logs / f"{name}.time").exists()), there
    rows = []
    for step, name, what in order:
        if not (logs / f"{name}.time").exists():
            continue
        t = timing(logs / f"{name}.time")
        rows.append([step, what, f"{t['wall']:.2f}", n(t["rss"]), f"{t['rss'] / 1024 / 1024:.2f}", t["exit"], f"`provenance/time/{name}.time`"])
    parts = ["Wall time and maximum resident set size of every `samtools` and `python` command, each under `/usr/bin/time -v`:\n",
             md(["Step", "Command", "Wall time, seconds", "Maximum resident set size, kB", "The same in GiB", "Exit status", "Record"], rows, right=(2, 3, 4, 5))]
    seconds = []
    for path in sorted(logs.glob("*.seconds.*.txt")):
        job = path.name.split(".")[-2]
        for line in text(path).splitlines():
            step, rest = line.split(": ")
            seconds.append([job, path.name.split(".")[0], step, rest.split()[0]])
    parts.append("The seconds of each step as the job scripts counted them (`provenance/run-logs/*.seconds.JOB.txt`):\n")
    parts.append(md(["Job", "Script", "Step", "Seconds"], seconds, right=(3,)))
    written = []
    for letter, what in (("L", "Steps A and B: `long/inspect.*`"), ("C", "Step C: `short/inspect.*`"), ("D", "Step D: `short/joint.*`")):
        rows_ = table(logs / f"sizes_and_lines.{letter}.tsv")
        written.append([what, len(rows_), n(sum(int(r["bytes"]) for r in rows_)), ", ".join(f"`{Path(r['path']).name}` {n(r['bytes'])}" for r in sorted(rows_, key=lambda r: -int(r["bytes"]))[:3])])
    parts.append("**The bytes written,** from the sizes that each job took of its files at its end (`provenance/run-logs/sizes_and_lines.L.tsv`, `.C.tsv`, and `.D.tsv`). The logs of the run are not counted here:\n")
    parts.append(md(["", "Files", "Bytes", "The three largest"], written, right=(1, 2)))
    write("times", parts)


# ------------------------------------------------------------------------------------ in short
def short(L, S, D, known):
    parts = []
    all_hold = all(known.values())
    parts.append(("**Nothing surprising.** Every statement that the specification says is known beforehand holds, in all three steps that have such statements. No step stopped." if all_hold else
                  "**Some of the things that the specification says are known beforehand do not hold:** " + ", ".join(k for k, v in known.items() if not v) + ". The sections of those steps say which.") + f" {RAN}\n")
    # not named beforehand by the specification: the rows of a molecule, and the ties
    rows_of = Counter()
    for r in L.kinds:
        rows_of[r["long_table_line"]] += int(r["rows"])
    many = sorted((line for line in L.lines if rows_of[line] >= 10 * int(L.drawn(line)["molecules"])), key=lambda line: -rows_of[line])
    if many:
        said = []
        for line in many:
            mixed = sum(int(r["molecules"]) for r in L.of(L.patterns, line) if r["boundary_base_missing"] == "mixed")
            per = Counter((r["read_group"], r["read_name"]) for r in L.of(L.transcript_records, line) if r["relation"] == "drawn")
            assert len({r["record_number"] for r in L.of(L.transcript_records, line)}) == len(L.of(L.transcript_records, line))
            said.append(f"line {line} (`{BY_LINE[line]['gene_id']}`, `{BY_LINE[line]['selection']}`, `{BY_LINE[line]['stratum']}`) has {n(rows_of[line])} rows of {n(L.drawn(line)['molecules'])} molecules, "
                        f"{n(mixed)} of its molecules are `mixed`, and its {len(per)} examples have between {min(per.values())} and {max(per.values())} rows at the drawn intron each")
        parts.append("**Two things that the specification does not name beforehand, for whoever reads the tables.** First, on the long reads, some molecules have very many rows at one junction: "
                     + "; ".join(said) + f". In the examples of these introns every row is of a transcript record of its own. At the other {len(L.lines) - len(many)} introns a molecule has under ten rows on average. So at these introns \"by molecule\" and \"by row\" are far apart, and the pattern of a molecule is mostly `mixed`. {RAN}\n")
    ties = []
    for part, label in ((L, "on the long reads"), (S, "on the pairs of ISO1")):
        for line in part.lines:
            c = part.of(part.candidates, line)[0]
            if int(c["of_those_direct_at_more_than_one_candidate"]):
                ties.append(f"{label}, {n(c['of_those_direct_at_more_than_one_candidate'])} of the {n(c['not_direct_at_drawn'])} molecules of `{BY_LINE[line]['gene_id']}` (targeted) that are not direct at the drawn intron are direct at both candidates")
    if ties:
        parts.append("Second, the ties: " + "; ".join(ties) + f". The script does not break a tie, and neither does this report. {RAN}\n")
    parts.append("The three things of the draw stay apart below: the twelve of the draw, the one joint failure, and the two targeted introns. The targeted two were chosen for what was already seen of them, and say nothing about how often anything happens. **[read]** (the specification)\n")

    def most(part, lines):
        rows = []
        for line in lines:
            key, m, t, _ = part.top_pattern(line)
            e = part.by_line[line]
            rows.append([line, f"`{e['gene_id']}`", e["stratum"], n(e["molecules"]), n(e["molecules_that_count"]), n(e["direct"]), n(e["possible_shift"]), n(e["crossed"]), n(e["other"]), n(e["left_out"]),
                         ("`mixed`" if key[1] == "mixed" else f"`{key[0]}`: lacks `{key[1]}`, crossed by `{key[2]}`, gap {key[3]}, inserted {key[4]}, flank {key[5]}"), f"{n(m)} ({pct(m, t)})"])
        return md(["Line", "Gene", "Stratum", "Molecules", "That count", "`direct`", "`possible_shift`", "`crossed`", "`other`", "`left_out`", "The pattern with the most molecules", "Its molecules"], rows, right=(0, 3, 4, 5, 6, 7, 8, 9, 11))

    for label, selection in (("**1. The twelve of the draw, part L.**", "draw"), ("**2. The one joint failure, part L.**", "singleton"), ("**3. The two targeted introns, part L.**", "targeted")):
        lines = [line for line in L.lines if BY_LINE[line]["selection"] == selection]
        parts.append(f"{label} The molecules by class and the pattern with the most molecules (sections 7 to 9 have every pattern, the rows, the placement, and the examples):\n")
        parts.append(most(L, lines))
        if selection == "draw":
            none = [line for line in lines if not L.by_line[line]["candidates"] and not L.by_line[line]["context_sites"]]
            parts.append((f"None of the twelve has another qualifying site with rows in these tables, so question 2 has no answer for them." if len(none) == len(lines) else
                          f"{len(none)} of the twelve have no other qualifying site with rows in these tables.") + f" {RAN}\n")
        if selection == "singleton":
            a, b, c = joint_numbers(L)
            parts.append(f"Of its {n(L.drawn('669')['molecules'])} molecules, {n(a)} have five aligned bases on each side on a row, {n(b)} both boundary bases on a row, and {n(c)} each on another row and both on none. It has no other site. {RAN}\n")
        if selection == "targeted":
            for line in lines:
                c = L.of(L.candidates, line)[0]
                parts.append(f"`{BY_LINE[line]['gene_id']}`: of the {n(c['not_direct_at_drawn'])} molecules that are not direct at the drawn intron, {n(c['of_those_direct_at_a_candidate'])} also meet the direct criterion at a candidate, "
                             f"{n(c['of_those_direct_without_insertion_at_a_candidate'])} at a candidate without an inserted base, and {n(c['of_those_direct_at_more_than_one_candidate'])} at more than one candidate"
                             + (" (a tie, which is not broken)" if int(c["of_those_direct_at_more_than_one_candidate"]) else "") + f". {RAN}\n")
    parts.append("**4. Step C, the three introns that are also lost on the pairs of ISO1** (one of the draw and the two targeted ones; the rows of run 010):\n")
    parts.append(most(S, S.lines))
    same = [line for line in S.lines if L.top_pattern(line)[0] == S.top_pattern(line)[0]]
    parts.append(("All three have" if len(same) == 3 else f"{len(same)} of the three have") + " the same pattern with the most molecules on the pairs as on the long reads, each within its sample"
                 + (": " + ", ".join(f"`{BY_LINE[line]['gene_id']}`" for line in same) if same and len(same) < 3 else "") + f". {RAN}\n")
    for line in S.lines:
        if BY_LINE[line]["selection"] == "targeted":
            c = S.of(S.candidates, line)[0]
            parts.append(f"`{BY_LINE[line]['gene_id']}` on the pairs: of the {n(c['not_direct_at_drawn'])} pairs that are not direct at the drawn intron, {n(c['of_those_direct_at_a_candidate'])} also meet the direct criterion at a candidate, "
                         f"{n(c['of_those_direct_without_insertion_at_a_candidate'])} at a candidate without an inserted base, and {n(c['of_those_direct_at_more_than_one_candidate'])} at more than one candidate"
                         + (" (a tie, which is not broken)" if int(c["of_those_direct_at_more_than_one_candidate"]) else "") + f". {RAN}\n")
    if S.changed is not None:
        parts.append(f"Of the rows that run 013 changed, {n(sum(int(r['changed_rows']) for r in S.changed))} are at one of these three introns. {RAN}\n")
    parts.append("**5. Step D, apart from all three: the joint intron on the pairs of ISO1** (the rows of run 010):\n")
    parts.append(most(D, D.lines))
    a, b, c = joint_numbers(D)
    parts.append(f"Of its {n(D.drawn('669')['molecules'])} pairs, {n(a)} have five aligned bases on each side on a row, {n(b)} both boundary bases on a row, and {n(c)} each on another row and both on none." +
                 (f" {n(D.changed[0]['changed_rows'])} of the rows that run 013 changed are at it, of {n(D.changed[0]['changed_molecules'])} molecules." if D.changed is not None else "") + f" {RAN}\n")
    parts.append("This run measures no accuracy and decides nothing. A molecule that also meets the direct criterion at a candidate has a record that meets it at that other annotated junction, and that says nothing about where the molecule came from. **[read]** (the specification)\n")
    write("short", parts)


L = Part("long/inspect", "the long reads of `A4xISO1_F1`")
S = Part("short/inspect", "the pairs of ISO1")
D = Part("short/joint", "the pairs of ISO1")
assert L.lines == [r["long_table_line"] for r in DRAW] and len(S.lines) == 3 and D.lines == ["669"]
checks()
known = {"step A": known_l(L)}
part_l(L)
known["step C"], _ = step_c(L, S)
known["step D"], _ = step_d(L, D)
times()
write("known", ["Which of the things that the specification says are known beforehand hold, step by step. Each statement is set beside what the run found in the section of its step:\n",
                md(["Step", "Section", ""], [["Step A, part L: the sites, the two targeted introns, the molecules at each of the fifteen introns, and the joint failure", "7 and 8", "every statement holds" if known["step A"] else "**not every statement holds**"],
                                               ["Step C: the sites and the molecules of the three introns on the pairs of ISO1", "10", "every statement holds" if known["step C"] else "**not every statement holds**"],
                                               ["Step D: the joint intron on the pairs of ISO1", "11", "every statement holds" if known["step D"] else "**not every statement holds**"]])])
short(L, S, D, known)
print(f"tables written to {out}")
