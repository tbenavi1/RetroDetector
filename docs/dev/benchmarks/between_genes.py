#!/usr/bin/env python3
"""Molecules that count for introns of two genes, and which gene each fits better.

In the simulated samples that were examined, ``bwa mem`` with the workflow's options
wrote a second place of a read as a record, and ``retrodetector`` counts records. So
one pair can count for an intron of a gene and for an intron of its paralog. This
script counts, for an intron, the molecules that are shared with another gene, how
many of them fit which gene better, and whether the intron would keep its call under
two rules that take such molecules away. Its results are counts for an intron and for
a pair of genes. It does not give a molecule to a gene. ``paralog_places.py`` runs it
on simulated samples, where the origin of a molecule is known, and a run specification
runs it on a real sample, where nobody knows. **It describes. It changes no count and
no call of the package, and neither rule is in the package.**

Two steps.

    samtools view TX.bam | python between_genes.py distances \\
        --evidence tx.junction_evidence.tsv --out distances.tsv

reads the alignments that the evidence table was made from, in the same order, and
writes the edit distance (the ``NM`` tag) of every record that the table names. Record
numbers count every line that is neither a header nor blank, from 1, as
``retrodetector junction-evidence`` counts them. The step stops when a record is not
the one that the table gives for its number, by read name, flag, transcript, and first
base on the transcript, or has no ``NM`` tag. Two records of one read in another order
are told apart by that.

    python between_genes.py compare --evidence tx.junction_evidence.tsv \\
        --rows g.genome_evidence.tsv --introns g.genome_intron_support.tsv \\
        --distances distances.tsv --out compare/between_genes

**How a read fits a gene.** A read is one mate of a molecule. Its cost at a gene is the
smallest cost among its evidence rows at any junction of the gene, by two measures:

``edit``
    the edit distance of the record (``NM``).
``edit_and_clips``
    the edit distance plus the clipped bases of the record, soft and hard. ``bwa``
    writes a second place of a read as a record of the part that aligns there, and a
    part of 30 bases without a mismatch is no better a fit than 76 bases with one.

A lower cost is a better fit. Two mates are never compared with each other.

**The comparison is among the rows of the evidence table,** which are the records that
cross a junction. A record of a read that crosses none is not seen. So this is
competition among junction evidence, and it says nothing of where a read lies or of
where it came from.

**For an intron** (``.introns.tsv``, one row for each row of the intron table), of the
molecules that count for it (``supporting``), two things are counted apart.

*Shared molecules.* ``at_another_gene`` are those with a row at another gene, by either
mate. ``other_genes_counted`` is the number of such genes, all of them, and
``other_genes`` names up to five of them with the number of those molecules, separated
by commas.

*Competition within a mate.* ``compared`` are those of which one mate has a row at this
intron and a row at another gene. A molecule with one mate here and the other mate at
another gene is shared and not compared. The supporting molecules are divided:

``only_here``
    not compared: no mate with a row at this intron has a row at another gene. The
    molecule can still be at another gene by its other mate.
``here_better``, ``alike``, ``elsewhere_better``
    every mate that has a row at this intron and at another gene fits this gene
    better, equally, or worse than the best of the other genes.
``mates_disagree``
    two such mates say different things.

These four are given for each measure. The comparison is made after the genome stage:
only a molecule that counts for the intron is asked. It is asked against every row of
the same mate at another gene, whatever the stage said of that row.

Two rules, neither of them the package's. ``meets_without_elsewhere_better`` says
whether the intron would still have the minimum support without the molecules that fit
another gene better, so that a molecule that fits two genes alike counts for both.
``meets_on_here_best`` says whether it would with ``only_here`` and ``here_better``
alone, so that such a molecule counts for neither. A molecule whose mates disagree
counts under the first and not under the second. Both are "no" for an intron that the
stage does not call.

The table gives counts for an intron. It does not say for a molecule which gene wins,
and it names at most five other genes. An intron without a row in the intron table has
no row here, which stands for zero in every column.

**For two genes** (``.gene_pairs.tsv``): the molecules with a row at both, how many of
them count for an intron of each (``supporting_at_both``), the molecules of which no
mate has a row at both (``by_different_mates``), and for the others which gene fits
better by each measure. ``introns_called_a`` and ``introns_called_b`` are the introns
of each gene that the stage calls.

``--legacy NAME=TABLE`` (repeatable) sets the genes of a table of the legacy workflow
(``numspannedjunctions.tsv``, the gene in the first column) beside the genes that are
called here (``.legacy.tsv``). The legacy tables name a gene without the ``Dmel_`` that
the annotation of run 005 has, and ``--gene-prefix`` is taken off before comparing.
They are of another program on other transcripts, so this is a look at the size of the
lists and no measure of either.

The step stops when the tables are not of one run: when a row names a record without a
distance, or when the molecules of an intron counted here are not those of the intron
table.

Both steps name by their SHA-256 what they read and wrote, with the revision of the
code: ``distances`` beside its table (``distances.tsv`` gets ``distances.summary.json``),
and ``compare`` in its ``.summary.json``. So a table can be told from one of another
run.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "src"))

from retrodetector.junction_evidence import code_revision  # noqa: E402

# the order of the package: a molecule has the first of the categories of its rows
CATEGORIES = ("elsewhere", "parent_without_intron", "unclear", "not_aligned", "parent_with_intron")
NOT_COUNTED = "parent_with_intron"
MEASURES = ("edit", "edit_and_clips")
# the columns of an evidence table that say which record a row is of, in the order of
# the first four fields of a SAM line
RECORD = ("read_name", "flag", "transcript_id", "alignment_start")
CLASSES = ("here_better", "alike", "elsewhere_better", "mates_disagree")
PAIR_CLASSES = ("a_better", "alike", "b_better", "mates_disagree")
OTHER_GENES_SHOWN = 5


def columns_of(path: str, needed: tuple[str, ...]) -> list[dict[str, str]]:
    """The rows of a table that must have these columns."""
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [name for name in needed if name not in (reader.fieldnames or ())]
        if missing:
            raise SystemExit(f"{path}: no column {', '.join(missing)}")
        return list(reader)


def sha256_of(path) -> str:
    """The SHA-256 of a file, read in pieces."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for piece in iter(lambda: handle.read(1 << 20), b""):
            digest.update(piece)
    return digest.hexdigest()


def distances_summary(out) -> Path:
    """Where ``distances`` writes what it read and wrote: beside its table."""
    out = Path(out)
    return out.with_name(out.name.removesuffix(".tsv") + ".summary.json")


def distances(options) -> int:
    found = write_distances(sys.stdin, options.evidence, options.out)
    # what was read and what was written, by their digests, so that a later step can
    # tell that a table is the one of this run (the scored run on the lines of Tan et al.)
    summary = {
        "evidence": str(options.evidence),
        "evidence_table_sha256": sha256_of(options.evidence),
        "records": found,
        "distances_table_sha256": sha256_of(options.out),
        "code_revision": code_revision(),
    }
    with open(distances_summary(options.out), "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    print(f"{found} records of {options.evidence}", file=sys.stderr)
    return 0


def write_distances(lines, evidence, out_path) -> int:
    """The edit distance of every record that an evidence table names, from the lines
    of the alignments that the table was made from. Returns the number of records."""
    options = argparse.Namespace(evidence=str(evidence), out=str(out_path))
    # what the table says of a record: its read, flag, transcript, and first base there
    wanted: dict[int, tuple[str, ...]] = {}
    for row in columns_of(options.evidence, ("record_number", *RECORD)):
        number = int(row["record_number"])
        record = tuple(row[name] for name in RECORD)
        if wanted.setdefault(number, record) != record:
            raise SystemExit(f"{options.evidence}: record {number} is two records")
    found = 0
    number = 0
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    with open(options.out, "w") as out:
        out.write("record_number\tread_name\tedit_distance\n")
        for line in lines:
            if line.startswith("@") or not line.strip():
                continue
            number += 1
            # every line is read, also after the last record of the table: a program
            # that writes into a closed pipe ends with an error
            record = wanted.get(number)
            if record is None:
                continue
            fields = line.rstrip("\r\n").split("\t")
            name = record[0]
            if tuple(fields[:4]) != record:
                raise SystemExit(
                    f"record {number} is {' '.join(fields[:4])}, and {options.evidence} gives "
                    f"{' '.join(record)} (read, flag, transcript, first base). "
                    "These are not the alignments that the table was made from, in their order."
                )
            edit = next((tag[5:] for tag in fields[11:] if tag.startswith("NM:i:")), None)
            if edit is None:
                raise SystemExit(f"record {number} of {name} has no NM tag")
            out.write(f"{number}\t{name}\t{int(edit)}\n")
            found += 1
    if found != len(wanted):
        raise SystemExit(
            f"{len(wanted) - found} of the {len(wanted)} records of {options.evidence} were "
            f"not among the {number} records read"
        )
    return found


def verdict(here: int, other: int) -> str:
    return "here_better" if here < other else "alike" if here == other else "elsewhere_better"


def together(found: set[str]) -> str:
    """What the mates of a molecule say, when each has been asked."""
    return next(iter(found)) if len(found) == 1 else "mates_disagree"


def yes(flag: bool) -> str:
    return "yes" if flag else "no"


def compare(options) -> int:
    clipped: dict[int, int] = {}
    for row in columns_of(options.evidence, ("record_number", "left_clip", "right_clip")):
        clips = int(row["left_clip"]) + int(row["right_clip"])
        if clipped.setdefault(int(row["record_number"]), clips) != clips:
            raise SystemExit(f"{options.evidence}: record {row['record_number']} has two clips")
    edit: dict[int, tuple[str, int]] = {}
    for row in columns_of(options.distances, ("record_number", "read_name", "edit_distance")):
        edit[int(row["record_number"])] = (row["read_name"], int(row["edit_distance"]))

    # cost[measure][(molecule, mate)][gene]: the smallest cost of a read at a gene
    cost = {measure: defaultdict(dict) for measure in MEASURES}
    rank: dict[tuple, dict[tuple, int]] = defaultdict(dict)  # intron -> molecule -> category
    mates_at: dict[tuple, dict[tuple, set[str]]] = defaultdict(lambda: defaultdict(set))
    needed = ("record_number", "read_group", "read_name", "mate", "gene_id", "contig")
    needed += ("intron_start", "intron_end", "category")
    rows = columns_of(options.rows, needed)
    for row in rows:
        number = int(row["record_number"])
        if number not in edit or number not in clipped:
            raise SystemExit(
                f"{options.rows}: record {number} is not in {options.distances} or not in "
                f"{options.evidence}. The tables are not of one run."
            )
        name, distance = edit[number]
        if name != row["read_name"]:
            raise SystemExit(f"record {number} is of {row['read_name']} and of {name}")
        if row["category"] not in CATEGORIES:
            raise SystemExit(f"{options.rows}: a category {row['category']!r}")
        molecule = (row["read_group"], row["read_name"])
        intron = (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
        here = rank[intron]
        here[molecule] = min(here.get(molecule, len(CATEGORIES)), CATEGORIES.index(row["category"]))
        mates_at[intron][molecule].add(row["mate"])
        read = (molecule, row["mate"])
        for measure, value in zip(MEASURES, (distance, distance + clipped[number]), strict=True):
            at = cost[measure][read]
            at[row["gene_id"]] = min(value, at.get(row["gene_id"], value))

    minimum = options.min_support
    out = Path(str(options.out) + ".introns.tsv")
    out.parent.mkdir(parents=True, exist_ok=True)
    intron_columns = ["gene_id", "contig", "intron_start", "intron_end", "junction_informative"]
    intron_columns += ["molecules", "supporting", "called", "at_another_gene", "compared"]
    intron_columns += ["only_here"]
    for measure in MEASURES:
        intron_columns += [f"{name}_by_{measure}" for name in CLASSES]
        intron_columns += [f"meets_without_elsewhere_better_by_{measure}"]
        intron_columns += [f"meets_on_here_best_by_{measure}"]
    intron_columns += ["other_genes_counted", "other_genes"]
    totals: Counter = Counter()
    called_of: dict[str, int] = Counter()
    kept_of = {(kind, measure): Counter() for kind in ("without", "best") for measure in MEASURES}
    before_of: set[str] = set()
    genes_of_molecule: dict[tuple, set[str]] = defaultdict(set)
    supports: dict[tuple, set[str]] = defaultdict(set)  # molecule -> genes it counts for
    for read, at in cost["edit"].items():
        genes_of_molecule[read[0]].update(at)
    seen = set()
    shared, compared, genes_shared, genes_compared = set(), set(), set(), set()
    needed = ("gene_id", "contig", "intron_start", "intron_end", "junction_informative")
    needed += ("molecules", "supporting_molecules", "meets_min_support", "met_min_support_before")
    with open(out, "w") as handle:
        handle.write("\t".join(intron_columns) + "\n")
        for row in columns_of(options.introns, needed):
            intron = (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
            if intron in seen:
                raise SystemExit(f"{options.introns}: {' '.join(intron)} is there twice")
            seen.add(intron)
            here = rank.get(intron, {})
            supporting = [m for m, index in here.items() if CATEGORIES[index] != NOT_COUNTED]
            if (len(here), len(supporting)) != (
                int(row["molecules"]),
                int(row["supporting_molecules"]),
            ):
                raise SystemExit(
                    f"{' '.join(intron)}: {len(here)} molecules and {len(supporting)} that "
                    f"count in {options.rows}, and {row['molecules']} and "
                    f"{row['supporting_molecules']} in {options.introns}. "
                    "The tables are not of one run."
                )
            called = row["meets_min_support"] == "yes"
            informative = row["junction_informative"] != "no"
            if called != (len(supporting) >= minimum and informative):
                raise SystemExit(
                    f"{' '.join(intron)}: meets_min_support is {row['meets_min_support']} "
                    f"with {len(supporting)} molecules and junction_informative "
                    f"{row['junction_informative']}. Give the --min-support of the run. A run "
                    "that counts uninformative junctions is not read by this script."
                )
            gene = row["gene_id"]
            for molecule in supporting:
                supports[molecule].add(gene)
            others: Counter = Counter()
            counts: Counter = Counter()
            for molecule in supporting:
                elsewhere = genes_of_molecule[molecule] - {gene}
                others.update(elsewhere)
                if elsewhere:
                    counts["at_another_gene"] += 1
                    shared.add(molecule)
                said = {measure: set() for measure in MEASURES}
                for mate in mates_at[intron][molecule]:
                    for measure in MEASURES:
                        at = cost[measure][(molecule, mate)]
                        rest = [value for other, value in at.items() if other != gene]
                        if rest:
                            said[measure].add(verdict(at[gene], min(rest)))
                if not said[MEASURES[0]]:
                    counts["only_here"] += 1
                    continue
                compared.add(molecule)
                for measure in MEASURES:
                    counts[f"{together(said[measure])}_by_{measure}"] += 1
            in_a_mate = len(supporting) - counts["only_here"]
            values = [*intron, row["junction_informative"], len(here), len(supporting)]
            values += [yes(called), counts["at_another_gene"], in_a_mate, counts["only_here"]]
            totals["introns"] += 1
            totals["introns_called"] += called
            if called and counts["at_another_gene"]:
                totals["introns_called_with_a_molecule_at_another_gene"] += 1
                genes_shared.add(gene)
            if called and in_a_mate:
                totals["introns_called_with_a_molecule_compared_within_a_mate"] += 1
                genes_compared.add(gene)
            called_of[gene] += called
            if row["met_min_support_before"] == "yes":
                before_of.add(gene)
            for measure in MEASURES:
                values += [counts[f"{name}_by_{measure}"] for name in CLASSES]
                without = len(supporting) - counts[f"elsewhere_better_by_{measure}"]
                best = counts["only_here"] + counts[f"here_better_by_{measure}"]
                meets = (called and without >= minimum, called and best >= minimum)
                values += [yes(meets[0]), yes(meets[1])]
                kept_of[("without", measure)][gene] += meets[0]
                kept_of[("best", measure)][gene] += meets[1]
                totals[f"introns_called_that_meet_without_elsewhere_better_by_{measure}"] += meets[
                    0
                ]
                totals[f"introns_called_that_meet_on_here_best_by_{measure}"] += meets[1]
            shown = sorted(others.items(), key=lambda item: (-item[1], item[0]))
            # how many other genes there are, before the list is cut to those shown
            values.append(len(others))
            values.append(
                ",".join(f"{name}:{count}" for name, count in shown[:OTHER_GENES_SHOWN]) or "."
            )
            handle.write("\t".join(map(str, values)) + "\n")
    missing = set(rank) - seen
    if missing:
        raise SystemExit(
            f"{len(missing)} introns of {options.rows} are not in {options.introns}, "
            f"first {' '.join(sorted(missing)[0])}. The tables are not of one run."
        )

    # two genes
    at_both: dict[tuple[str, str], set[tuple]] = defaultdict(set)
    for molecule, genes in genes_of_molecule.items():
        ordered = sorted(genes)
        for first, a in enumerate(ordered):
            for b in ordered[first + 1 :]:
                at_both[(a, b)].add(molecule)
    reads_of: dict[tuple, list[str]] = defaultdict(list)
    for molecule, mate in cost["edit"]:
        reads_of[molecule].append(mate)
    pair_columns = ["gene_a", "gene_b", "molecules_at_both", "supporting_at_both"]
    pair_columns += ["by_different_mates"]
    for measure in MEASURES:
        pair_columns += [f"{name}_by_{measure}" for name in PAIR_CLASSES]
    pair_columns += ["introns_called_a", "introns_called_b"]
    names = {"here_better": "a_better", "elsewhere_better": "b_better"}
    with open(str(options.out) + ".gene_pairs.tsv", "w") as handle:
        handle.write("\t".join(pair_columns) + "\n")
        for (a, b), molecules in sorted(at_both.items()):
            counts = Counter()
            for molecule in molecules:
                counts["supporting"] += {a, b} <= supports[molecule]
                said = {measure: set() for measure in MEASURES}
                for mate in reads_of[molecule]:
                    for measure in MEASURES:
                        at = cost[measure][(molecule, mate)]
                        if a in at and b in at:
                            found = verdict(at[a], at[b])
                            said[measure].add(names.get(found, found))
                if not said[MEASURES[0]]:
                    counts["by_different_mates"] += 1
                    continue
                for measure in MEASURES:
                    counts[f"{together(said[measure])}_by_{measure}"] += 1
            values = [a, b, len(molecules), counts["supporting"], counts["by_different_mates"]]
            for measure in MEASURES:
                values += [counts[f"{name}_by_{measure}"] for name in PAIR_CLASSES]
            values += [called_of[a], called_of[b]]
            handle.write("\t".join(map(str, values)) + "\n")
            totals["gene_pairs"] += 1
            totals["gene_pairs_with_both_called"] += called_of[a] > 0 and called_of[b] > 0
            totals["gene_pairs_with_min_support_at_both"] += counts["supporting"] >= minimum

    genes_called = {gene for gene, count in called_of.items() if count}
    summary = {
        "rows_table": str(options.rows),
        "introns_table": str(options.introns),
        "min_support": minimum,
        "evidence_rows": len(rows),
        "molecules": len(genes_of_molecule),
        "molecules_at_two_or_more_genes": sum(len(g) > 1 for g in genes_of_molecule.values()),
        "molecules_counting_for_two_or_more_genes": sum(len(g) > 1 for g in supports.values()),
        "introns": totals["introns"],
        "introns_called": totals["introns_called"],
        "genes_called": len(genes_called),
        "genes_called_before_the_genome_stage": len(before_of),
        # shared: a supporting molecule has a row at another gene, by either mate
        "supporting_molecules_at_another_gene": len(shared),
        "introns_called_with_a_molecule_at_another_gene": totals[
            "introns_called_with_a_molecule_at_another_gene"
        ],
        "genes_called_with_a_molecule_at_another_gene": len(genes_shared),
        # compared: one mate has a row at the intron and a row at another gene
        "supporting_molecules_compared_within_a_mate": len(compared),
        "introns_called_with_a_molecule_compared_within_a_mate": totals[
            "introns_called_with_a_molecule_compared_within_a_mate"
        ],
        "genes_called_with_a_molecule_compared_within_a_mate": len(genes_compared),
    }
    for measure in MEASURES:
        for name in ("meet_without_elsewhere_better", "meet_on_here_best"):
            key = f"introns_called_that_{name}_by_{measure}"
            summary[key] = totals[key]
        summary[f"genes_called_that_keep_an_intron_without_elsewhere_better_by_{measure}"] = sum(
            kept_of[("without", measure)][gene] > 0 for gene in genes_called
        )
        summary[f"genes_called_that_keep_an_intron_on_here_best_by_{measure}"] = sum(
            kept_of[("best", measure)][gene] > 0 for gene in genes_called
        )
    for name in (
        "gene_pairs",
        "gene_pairs_with_both_called",
        "gene_pairs_with_min_support_at_both",
    ):
        summary[name] = totals[name]

    if options.legacy:
        prefix = options.gene_prefix

        def short(gene: str) -> str:
            return gene[len(prefix) :] if prefix and gene.startswith(prefix) else gene

        with_support = {short(intron[0]) for intron in rank}
        called_here = {short(gene) for gene in genes_called}
        before_here = {short(gene) for gene in before_of}
        legacy_columns = ("list", "genes", "with_a_row_here", "called_before_the_genome_stage")
        legacy_columns += ("called_here", "called_here_and_not_in_the_list")
        with open(str(options.out) + ".legacy.tsv", "w") as handle:
            handle.write("\t".join(legacy_columns) + "\n")
            for item in options.legacy:
                name, _, path = item.partition("=")
                if not path:
                    raise SystemExit(f"--legacy takes NAME=TABLE, not {item!r}")
                with open(path) as listed:
                    genes = {line.split("\t", 1)[0].strip() for line in listed if line.strip()}
                values = [name, len(genes), len(genes & with_support), len(genes & before_here)]
                values += [len(genes & called_here), len(called_here - genes)]
                handle.write("\t".join(map(str, values)) + "\n")
    # the four tables that were read and the table of introns that was written, by
    # their digests, and the code that counted
    summary["evidence_table_sha256"] = sha256_of(options.evidence)
    summary["rows_table_sha256"] = sha256_of(options.rows)
    summary["intron_support_table_sha256"] = sha256_of(options.introns)
    summary["distances_table_sha256"] = sha256_of(options.distances)
    summary["introns_table_sha256"] = sha256_of(str(options.out) + ".introns.tsv")
    summary["code_revision"] = code_revision()
    with open(str(options.out) + ".summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    print(
        f"{summary['introns_called']} introns called in {summary['genes_called']} genes. "
        f"{summary['introns_called_with_a_molecule_at_another_gene']} of the introns have a "
        "supporting molecule with a row at another gene.",
        file=sys.stderr,
    )
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    steps = parser.add_subparsers(dest="step", required=True)
    first = steps.add_parser("distances", help="the edit distance of the records of a table")
    first.add_argument("--evidence", required=True)
    first.add_argument("--out", required=True)
    second = steps.add_parser("compare", help="the molecules of two genes")
    second.add_argument("--evidence", required=True)
    second.add_argument("--rows", required=True)
    second.add_argument("--introns", required=True)
    second.add_argument("--distances", required=True)
    second.add_argument("--min-support", type=int, default=10)
    second.add_argument("--legacy", action="append", default=[])
    second.add_argument("--gene-prefix", default="Dmel_")
    second.add_argument("--out", required=True)
    options = parser.parse_args()
    return distances(options) if options.step == "distances" else compare(options)


if __name__ == "__main__":
    sys.exit(main())
