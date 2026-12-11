"""Command-line entry point for RetroDetector."""

from __future__ import annotations

import argparse
import signal
import sys
from collections.abc import Sequence
from pathlib import Path

from . import __version__
from .annotation import CANONICAL_SPLICE_SITES, prepare_annotation
from .errors import RetroDetectorError
from .genome_evidence import write_genome_evidence
from .junction_evidence import write_junction_evidence
from .simulate import Scenario, write_simulation


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="retrodetector",
        description="Detect retrocopies from whole-genome sequencing reads.",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)

    prepare = commands.add_parser(
        "prepare-annotation",
        help="build spliced transcripts and exon-junction tables from a genome and annotation",
        description=(
            "Read a genome FASTA and a GTF or GFF3 annotation for any organism, and write a "
            "FASTA of spliced multi-exon transcripts plus transcript and junction tables."
        ),
    )
    prepare.add_argument(
        "-g", "--genome", required=True, type=Path, help="genome FASTA (plain or gzip-compressed)"
    )
    prepare.add_argument(
        "-a",
        "--annotation",
        required=True,
        type=Path,
        help="GTF or GFF3 annotation for the same assembly (plain or gzip-compressed)",
    )
    prepare.add_argument(
        "-o",
        "--outdir",
        required=True,
        type=Path,
        help="directory in which the run directory <prefix>/ is created",
    )
    prepare.add_argument(
        "--prefix",
        default="annotation",
        help=(
            "name of the run directory and start of every file name in it (default: "
            "annotation). The run directory must not hold anything yet"
        ),
    )
    prepare.add_argument(
        "--format",
        choices=("auto", "gtf", "gff3"),
        default="auto",
        help="annotation format (default: detect from the file contents)",
    )
    prepare.add_argument(
        "--legacy-tables",
        action="store_true",
        help="also write the headerless tables read by the legacy Snakemake workflow",
    )
    prepare.add_argument(
        "--include-gene-level-pseudogenes",
        action="store_true",
        help=(
            "also put into the reference the pseudogenes whose exons are attached to the "
            "gene, with no transcript in the annotation (RefSeq writes non-transcribed "
            "pseudogenes this way). By default they are listed in the transcript table only"
        ),
    )

    evidence = commands.add_parser(
        "junction-evidence",
        help="find reads that align across exon junctions of spliced transcripts",
        description=(
            "Read alignments of genomic DNA reads to the spliced transcripts written by "
            "prepare-annotation, and write one evidence row for every alignment that crosses "
            "an exon junction without its intron, plus the number of distinct molecules "
            "supporting each junction. Example: samtools view -h reads.bam | retrodetector "
            "junction-evidence --junctions ref/dmel/dmel.junctions.tsv --outdir out --prefix s1"
        ),
    )
    evidence.add_argument(
        "-j",
        "--junctions",
        required=True,
        type=Path,
        help="junction table from prepare-annotation (<prefix>/<prefix>.junctions.tsv)",
    )
    evidence.add_argument(
        "-s",
        "--sam",
        default="-",
        help="alignments to the spliced transcripts as SAM text (default: standard input)",
    )
    evidence.add_argument(
        "-o",
        "--outdir",
        required=True,
        type=Path,
        help="directory in which the run directory <prefix>/ is created",
    )
    evidence.add_argument(
        "--prefix",
        required=True,
        help=(
            "name of the run directory and start of every file name in it. The run "
            "directory must not hold anything yet"
        ),
    )
    evidence.add_argument(
        "--sample",
        default="",
        help="the name of the sample, for the summary, which genome-evidence carries on",
    )
    evidence.add_argument(
        "--junction-overhang",
        type=int,
        default=10,
        help="reference bases an alignment must cover on each side of a junction (default: 10)",
    )
    evidence.add_argument(
        "--max-insertions",
        type=int,
        default=10,
        help="most inserted read bases allowed within the overhang window (default: 10)",
    )
    evidence.add_argument(
        "--min-support",
        type=int,
        default=10,
        help="distinct molecules for a junction to count as supported (default: 10)",
    )
    evidence.add_argument(
        "--count-uninformative-junctions",
        action="store_true",
        help=(
            "let a junction meet the minimum support even when its annotated intron is no "
            "longer than --max-insertions. By default such junctions are reported with "
            "their evidence and are not called, because a read that still holds the "
            "intron passes the same test"
        ),
    )

    genome = commands.add_parser(
        "genome-evidence",
        help="say for each supporting read whether its genome alignment holds the intron",
        description=(
            "Read the evidence table of junction-evidence and the alignments of the same "
            "reads to the genome. For every evidence row, look up the two read bases at "
            "the junction in the genome alignment and say what they show: a copy elsewhere, "
            "the parent gene without the intron, or the parent gene with the intron. A read "
            "that holds the intron does not count as support. Example: samtools view "
            "genome.bam | retrodetector genome-evidence --junctions ref/dmel/dmel.junctions.tsv "
            "--evidence out/s1/s1.junction_evidence.tsv --outdir out --prefix s1.genome"
        ),
    )
    genome.add_argument(
        "-j",
        "--junctions",
        required=True,
        type=Path,
        help="junction table from prepare-annotation, with the place of each intron",
    )
    genome.add_argument(
        "-e",
        "--evidence",
        required=True,
        type=Path,
        help="evidence table from junction-evidence (<prefix>.junction_evidence.tsv)",
    )
    genome.add_argument(
        "-s",
        "--sam",
        default="-",
        help=(
            "alignments of the same reads to the genome as SAM text (default: standard "
            "input). Records of other reads are passed over"
        ),
    )
    genome.add_argument(
        "-o",
        "--outdir",
        required=True,
        type=Path,
        help="directory in which the run directory <prefix>/ is created",
    )
    genome.add_argument(
        "--prefix",
        required=True,
        help=(
            "name of the run directory and start of every file name in it. The run "
            "directory must not hold anything yet"
        ),
    )
    genome.add_argument(
        "--probe",
        type=int,
        default=50,
        help=(
            "read bases out from the junction, on each side, at which a read is looked "
            "up in its genome alignment (default: 50)"
        ),
    )
    genome.add_argument(
        "--slack",
        type=int,
        default=10,
        help=(
            "genome bases by which the two read bases may be further apart or closer than "
            "in the read and still run straight on, and by which a jump may differ from the "
            "length of the intron (default: 10)"
        ),
    )
    genome.add_argument(
        "--min-support",
        type=int,
        default=10,
        help="distinct molecules for a junction to count as supported (default: 10)",
    )
    genome.add_argument(
        "--count-uninformative-junctions",
        action="store_true",
        help="as for junction-evidence: let a junction with a very short intron meet the minimum",
    )
    genome.add_argument(
        "--sample",
        default=None,
        help=(
            "the name of the sample, for the summary. Left out, it is the one that "
            "junction-evidence was given. Two different names are an error"
        ),
    )
    genome.add_argument(
        "--unverified-junction-table",
        action="store_true",
        help=(
            "take a junction table that is not the file the evidence was made with, by the "
            "digest in the summary of junction-evidence. For a table derived from that "
            "one. The summary of this run then says that the table was not verified"
        ),
    )
    genome.add_argument(
        "--max-insertions",
        type=int,
        default=None,
        help=(
            "the --max-insertions that junction-evidence was run with. It says whether an "
            "intron of a gene is too short to be informative (default: read from the "
            "summary beside the evidence table, and 10 when that is not there)"
        ),
    )

    simulate = commands.add_parser(
        "simulate",
        help="write a simulated genome, sample, and reads with known retrocopies",
        description=(
            "Build a reference genome with annotated genes, a diploid sample carrying a "
            "panel of retrocopy events and negative controls, and long and short reads, "
            "together with a truth manifest. The same options always give the same files."
        ),
    )
    simulate.add_argument(
        "-o", "--outdir", required=True, type=Path, help="new directory for the simulation"
    )
    defaults = Scenario()
    simulate.add_argument("--seed", type=int, default=defaults.seed, help="random seed")
    simulate.add_argument("--contigs", type=int, default=defaults.contigs)
    simulate.add_argument("--contig-length", type=int, default=defaults.contig_length)
    simulate.add_argument("--genes", type=int, default=defaults.genes)
    simulate.add_argument(
        "--long-depth", type=float, default=defaults.long_depth, help="long-read depth"
    )
    simulate.add_argument("--long-error-rate", type=float, default=defaults.long_error_rate)
    simulate.add_argument(
        "--short-depth", type=float, default=defaults.short_depth, help="short-read depth"
    )
    simulate.add_argument("--short-error-rate", type=float, default=defaults.short_error_rate)
    simulate.add_argument(
        "--cdna-fraction",
        type=float,
        default=defaults.cdna_fraction,
        help="extra reads from spliced transcripts, as a fraction of the genomic reads",
    )
    simulate.add_argument(
        "--diverged-copies",
        type=float,
        nargs="+",
        default=[],
        metavar="IDENTITY",
        help=(
            "add one full-length copy per value, in the reference and on both haplotypes, "
            "with that share of its bases unchanged, for example 0.95 0.9 0.85 0.8"
        ),
    )
    simulate.add_argument(
        "--diverged-indels",
        type=float,
        default=0.0,
        metavar="SHARE",
        help=(
            "share of the changes in a diverged copy that are insertions or deletions "
            "of one to three bases, each counted once (default: 0, substitutions only)"
        ),
    )
    simulate.add_argument(
        "--paralog",
        action="append",
        default=[],
        metavar="LABEL:IDENTITY",
        help=(
            "add a second gene to the reference with the exons of another gene at that "
            "identity and introns of its own. LABEL is an event of the panel, whose parent "
            "gene gets the paralog, or 'none' for a gene without an event, for example "
            "nonref_hom_full:0.95. May be given more than once"
        ),
    )
    simulate.add_argument(
        "--paralog-intron-shift",
        type=int,
        default=0,
        metavar="BASES",
        help=(
            "transcript bases by which every intron of a paralog lies after the place of "
            "the intron in the gene it was made from (default: 0)"
        ),
    )
    return parser


def _exit_on_terminate(signal_number, frame) -> None:
    # Unwind normally, so that the staging directory of a run in progress is removed.
    raise SystemExit(128 + signal_number)


def main(argv: Sequence[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)
    try:
        previous = signal.signal(signal.SIGTERM, _exit_on_terminate)
    except ValueError:  # not in the main thread
        previous = None
    try:
        return _run(args)
    finally:
        if previous is not None:
            signal.signal(signal.SIGTERM, previous)


def _run(args: argparse.Namespace) -> int:
    if args.command == "prepare-annotation":
        try:
            summary = prepare_annotation(
                genome=args.genome,
                annotation=args.annotation,
                outdir=args.outdir,
                prefix=args.prefix,
                annotation_format=args.format,
                legacy_tables=args.legacy_tables,
                gene_level_pseudogenes=args.include_gene_level_pseudogenes,
            )
        except (RetroDetectorError, OSError) as error:
            print(f"retrodetector: error: {error}", file=sys.stderr)
            return 2
        print(
            f"Wrote {summary.multi_exon_transcripts} multi-exon transcripts and "
            f"{summary.junctions} junctions from {summary.genes} genes to "
            f"{args.outdir / args.prefix}. "
            f"Single-exon transcripts (no junction signal): {summary.single_exon_transcripts}.",
            file=sys.stderr,
        )
        if summary.gene_level_pseudogene_models:
            multi_exon = summary.gene_level_pseudogene_models_multi_exon
            print(
                f"Pseudogenes with exons and no transcript in the annotation: "
                f"{summary.gene_level_pseudogene_models}, of which {multi_exon} have more "
                "than one exon. They are listed in the transcript table. "
                + (
                    "The multi-exon ones are in the reference, because of "
                    "--include-gene-level-pseudogenes."
                    if summary.gene_level_pseudogenes_in_reference
                    else "They are not in the reference. Use --include-gene-level-pseudogenes "
                    "to add the multi-exon ones."
                ),
                file=sys.stderr,
            )
        for reason, count in summary.skipped.items():
            print(f"Left out {count}: {reason}", file=sys.stderr)
        if summary.transcripts_left_out:
            models = summary.transcripts + summary.transcripts_left_out
            print(
                f"Transcripts left out: {summary.transcripts_left_out} of {models} "
                f"({100 * summary.transcripts_left_out / models:.1f}%).",
                file=sys.stderr,
            )
        if summary.distinct_introns:
            canonical = sum(summary.splice_sites[site] for site in CANONICAL_SPLICE_SITES)
            percent = 100 * canonical / summary.distinct_introns
            print(
                f"Distinct introns: {summary.distinct_introns}. With GT-AG, GC-AG, or AT-AC "
                f"ends: {percent:.1f}%. Introns of 10 bp or shorter: "
                f"{summary.introns_10bp_or_shorter}.",
                file=sys.stderr,
            )
            if summary.distinct_introns >= 20 and percent < 80:
                print(
                    "Warning: few introns have standard splice-site ends. The genome and the "
                    "annotation may come from different assemblies.",
                    file=sys.stderr,
                )
        if summary.legacy_incompatible_identifiers:
            print(
                f"Warning: {summary.legacy_incompatible_identifiers} transcripts have a ':' in "
                "the transcript ID or a '-' in the gene ID. The legacy workflow scripts split "
                "identifiers on those characters and will mishandle them.",
                file=sys.stderr,
            )
        return 0
    if args.command == "simulate":
        paralogs = []
        for item in args.paralog:
            label, _, identity = item.rpartition(":")
            try:
                paralogs.append((label, float(identity)))
            except ValueError:
                label = ""
            if not label:
                print(
                    f"retrodetector: error: --paralog {item}: give LABEL:IDENTITY, for "
                    "example nonref_hom_full:0.95",
                    file=sys.stderr,
                )
                return 2
        paralogs = tuple(paralogs)
        scenario = Scenario(
            seed=args.seed,
            contigs=args.contigs,
            contig_length=args.contig_length,
            genes=args.genes,
            long_depth=args.long_depth,
            long_error_rate=args.long_error_rate,
            short_depth=args.short_depth,
            short_error_rate=args.short_error_rate,
            cdna_fraction=args.cdna_fraction,
            diverged_copies=tuple(args.diverged_copies),
            diverged_indels=args.diverged_indels,
            paralogs=paralogs,
            paralog_intron_shift=args.paralog_intron_shift,
        )
        try:
            simulation = write_simulation(scenario, args.outdir)
        except (RetroDetectorError, OSError) as error:
            print(f"retrodetector: error: {error}", file=sys.stderr)
            return 2
        print(
            f"Wrote a simulation with {len(simulation.transcripts)} genes and "
            f"{len(simulation.events)} events to {args.outdir}.",
            file=sys.stderr,
        )
        return 0
    if args.command == "genome-evidence":
        try:
            stream = sys.stdin if args.sam == "-" else open(args.sam)
            try:
                found = write_genome_evidence(
                    stream,
                    junction_table=args.junctions,
                    evidence_table=args.evidence,
                    outdir=args.outdir,
                    prefix=args.prefix,
                    probe=args.probe,
                    slack=args.slack,
                    min_support=args.min_support,
                    count_uninformative=args.count_uninformative_junctions,
                    max_insertions=args.max_insertions,
                    unverified_junction_table=args.unverified_junction_table,
                    sample=args.sample,
                )
            finally:
                if stream is not sys.stdin:
                    stream.close()
        except (RetroDetectorError, OSError) as error:
            print(f"retrodetector: error: {error}", file=sys.stderr)
            return 2
        with_intron = found.molecule_junctions_by_category.get("parent_with_intron", 0)
        print(
            f"Looked up {found.evidence_rows} evidence rows of {found.molecules} molecules in "
            f"{found.genome_records_used} genome alignment records. {with_intron} pairs of a "
            "molecule and a junction hold the intron at the parent gene and do not count. "
            f"Junctions with at least {found.min_support} supporting molecules: "
            f"{found.junctions_meeting_min_support}, of "
            f"{found.junctions_meeting_min_support_before} before. "
            f"{found.junctions_meeting_min_support_on_resolved_molecules} of them meet it with "
            "the molecules that are shown to lack the intron there.",
            file=sys.stderr,
        )
        if found.molecules_with_a_genome_record < found.molecules:
            print(
                f"Warning: {found.molecules - found.molecules_with_a_genome_record} of "
                f"{found.molecules} molecules have no genome alignment record that could be "
                "used. Their rows are not_aligned and count as support.",
                file=sys.stderr,
            )
        return 0
    if args.command == "junction-evidence":
        try:
            stream = sys.stdin if args.sam == "-" else open(args.sam)
            try:
                summary = write_junction_evidence(
                    stream,
                    junction_table=args.junctions,
                    outdir=args.outdir,
                    prefix=args.prefix,
                    junction_overhang=args.junction_overhang,
                    max_insertions=args.max_insertions,
                    min_support=args.min_support,
                    count_uninformative=args.count_uninformative_junctions,
                    sample=args.sample,
                )
            finally:
                if stream is not sys.stdin:
                    stream.close()
        except (RetroDetectorError, OSError) as error:
            print(f"retrodetector: error: {error}", file=sys.stderr)
            return 2
        print(
            f"Read {summary.alignment_records} alignment records. "
            f"{summary.supporting_records} records from {summary.supporting_molecules} "
            f"molecules cross a junction. Junctions with at least {summary.min_support} "
            f"supporting molecules: {summary.junctions_meeting_min_support}, in "
            f"{summary.genes_meeting_min_support} genes.",
            file=sys.stderr,
        )
        if summary.uninformative_junctions_in_junction_table:
            print(
                f"{summary.uninformative_junctions_in_junction_table} of "
                f"{summary.junctions_in_junction_table} junctions have an annotated intron of "
                f"at most {summary.max_insertions} bases, the insertion allowance. A read that "
                "still holds such an intron passes the evidence test, so these junctions are "
                + (
                    "uninformative. They are counted because of --count-uninformative-junctions. "
                    if summary.count_uninformative_junctions
                    else "reported and not called. "
                )
                + f"With support: {summary.uninformative_junctions_with_support}. Reaching "
                f"the minimum support: {summary.uninformative_junctions_reaching_min_support}.",
                file=sys.stderr,
            )
        if summary.junctions_with_unknown_intron_length:
            print(
                f"Warning: the junction table gives no intron length for "
                f"{summary.junctions_with_unknown_intron_length} junctions. They are treated "
                "as informative. A table from 'retrodetector prepare-annotation' has the "
                "intron_length column.",
                file=sys.stderr,
            )
        return 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
