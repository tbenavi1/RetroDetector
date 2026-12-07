"""Command-line entry point for RetroDetector."""

from __future__ import annotations

import argparse
import sys
from collections.abc import Sequence
from pathlib import Path

from . import __version__
from .annotation import CANONICAL_SPLICE_SITES, AnnotationError, prepare_annotation
from .simulate import Scenario, SimulationError, write_simulation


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
    prepare.add_argument("-o", "--outdir", required=True, type=Path, help="output directory")
    prepare.add_argument(
        "--prefix", default="annotation", help="prefix for output file names (default: annotation)"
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
        "--force",
        action="store_true",
        help="replace an existing output set that has the same prefix",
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
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)
    if args.command == "simulate":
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
        )
        try:
            simulation = write_simulation(scenario, args.outdir)
        except (SimulationError, OSError) as error:
            print(f"retrodetector: error: {error}", file=sys.stderr)
            return 2
        print(
            f"Wrote a simulation with {len(simulation.transcripts)} genes and "
            f"{len(simulation.events)} events to {args.outdir}.",
            file=sys.stderr,
        )
        return 0
    if args.command == "prepare-annotation":
        try:
            summary = prepare_annotation(
                genome=args.genome,
                annotation=args.annotation,
                outdir=args.outdir,
                prefix=args.prefix,
                annotation_format=args.format,
                legacy_tables=args.legacy_tables,
                overwrite=args.force,
            )
        except (AnnotationError, OSError) as error:
            print(f"retrodetector: error: {error}", file=sys.stderr)
            return 2
        print(
            f"Wrote {summary.multi_exon_transcripts} multi-exon transcripts and "
            f"{summary.junctions} junctions from {summary.genes} genes to {args.outdir}. "
            f"Single-exon transcripts (no junction signal): {summary.single_exon_transcripts}.",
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
    return 2


if __name__ == "__main__":
    sys.exit(main())
