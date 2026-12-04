"""Tests for annotation preparation from a genome FASTA plus GTF or GFF3."""

from __future__ import annotations

import gzip
import json
import random
import runpy
from pathlib import Path
from types import SimpleNamespace

import pytest

from retrodetector.annotation import (
    AnnotationError,
    Transcript,
    build_transcripts,
    detect_format,
    parse_gff3,
    parse_gtf,
    prepare_annotation,
)
from retrodetector.cli import main

LEGACY_SCRIPT = Path(__file__).resolve().parents[1] / "workflow/scripts/process_transcriptome.py"
COMPLEMENT = str.maketrans("ACGT", "TGCA")

# gene, transcript, contig, strand, exons (1-based, inclusive, ascending)
MODELS = [
    ("geneA", "txA1", "chr1", "+", [(11, 20), (31, 40), (51, 55)]),
    ("geneA", "txA2", "chr1", "+", [(11, 20), (51, 60)]),
    ("geneB", "txB1", "chr1", "-", [(101, 110), (121, 135)]),
    ("geneC", "txC1", "chr2", "-", [(5, 9), (20, 29), (40, 44), (60, 80)]),
    ("geneD", "txD1", "chr2", "+", [(100, 150)]),
]


def revcomp(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def make_genome(seed: int = 1, lengths=(("chr1", 200), ("chr2", 180))) -> dict[str, str]:
    rng = random.Random(seed)
    return {name: "".join(rng.choice("ACGT") for _ in range(n)) for name, n in lengths}


def write_fasta(path: Path, genome: dict[str, str], width: int = 37) -> Path:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt") as handle:
        for name, sequence in genome.items():
            handle.write(f">{name} some description\n")
            for offset in range(0, len(sequence), width):
                handle.write(sequence[offset : offset + width] + "\n")
    return path


def gtf_text(models=MODELS) -> str:
    lines = ["#!genome-build test"]
    for gene, transcript, contig, strand, exons in models:
        attributes = f'gene_id "{gene}"; transcript_id "{transcript}"; gene_name "{gene}_name";'
        lines.append(
            f"{contig}\ttest\ttranscript\t{exons[0][0]}\t{exons[-1][1]}\t.\t{strand}\t.\t{attributes}"
        )
        for start, end in exons:
            lines.append(f"{contig}\ttest\texon\t{start}\t{end}\t.\t{strand}\t.\t{attributes}")
            lines.append(f"{contig}\ttest\tCDS\t{start}\t{end}\t.\t{strand}\t0\t{attributes}")
    return "\n".join(lines) + "\n"


def gff3_text(models=MODELS) -> str:
    lines = ["##gff-version 3"]
    genes_written = set()
    for gene, transcript, contig, strand, exons in models:
        if gene not in genes_written:
            genes_written.add(gene)
            lines.append(f"{contig}\ttest\tgene\t1\t2\t.\t{strand}\t.\tID={gene};Name={gene}_name")
        lines.append(
            f"{contig}\ttest\tmRNA\t{exons[0][0]}\t{exons[-1][1]}\t.\t{strand}\t.\t"
            f"ID={transcript};Parent={gene}"
        )
        for number, (start, end) in enumerate(exons, start=1):
            lines.append(
                f"{contig}\ttest\texon\t{start}\t{end}\t.\t{strand}\t.\t"
                f"ID={transcript}.e{number};Parent={transcript}"
            )
    return "\n".join(lines) + "\n##FASTA\n>ignored\nACGT\n"


def read_table(path: Path) -> list[dict[str, str]]:
    header, *rows = path.read_text().splitlines()
    names = header.split("\t")
    return [dict(zip(names, row.split("\t"), strict=True)) for row in rows]


def read_fasta_records(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    name = ""
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            records[name] = ""
        else:
            records[name] += line
    return records


@pytest.fixture
def genome() -> dict[str, str]:
    return make_genome()


def run(tmp_path: Path, genome, annotation_text: str, suffix: str = ".gtf", **kwargs):
    tmp_path.mkdir(parents=True, exist_ok=True)
    genome_path = write_fasta(tmp_path / "genome.fa", genome)
    annotation = tmp_path / f"annotation{suffix}"
    annotation.write_text(annotation_text)
    outdir = tmp_path / "out"
    summary = prepare_annotation(genome_path, annotation, outdir, **kwargs)
    return summary, outdir


def test_junctions_follow_transcript_orientation():
    forward = Transcript("t", "g", "", "c", "+", ((11, 20), (31, 40), (51, 55)))
    assert [(j.position, j.intron_start, j.intron_end) for j in forward.junctions] == [
        (10, 21, 30),
        (20, 41, 50),
    ]
    reverse = Transcript("t", "g", "", "c", "-", ((11, 20), (31, 45), (60, 61)))
    assert [(j.index, j.position, j.intron_start, j.intron_end) for j in reverse.junctions] == [
        (1, 2, 46, 59),
        (2, 17, 21, 30),
    ]
    assert reverse.length == 27
    assert [j.intron_length for j in reverse.junctions] == [14, 10]


def test_spliced_sequences_match_the_genome(tmp_path, genome):
    summary, outdir = run(tmp_path, genome, gtf_text())
    sequences = read_fasta_records(outdir / "annotation.multiexon.fa")
    assert set(sequences) == {"txA1", "txA2", "txB1", "txC1"}  # single-exon txD1 is left out
    for _gene, transcript, contig, strand, exons in MODELS[:4]:
        expected = "".join(genome[contig][start - 1 : end] for start, end in exons)
        if strand == "-":
            expected = revcomp(expected)
        assert sequences[transcript] == expected
    assert summary.transcripts == 5
    assert summary.multi_exon_transcripts == 4
    assert summary.single_exon_transcripts == 1
    assert summary.junctions == 2 + 1 + 1 + 3
    assert summary.genes == 4


def test_junction_positions_round_trip_to_the_genome(tmp_path):
    """The bases on each side of every junction are the bases flanking its intron."""
    rng = random.Random(7)
    genome = make_genome(seed=7, lengths=(("c1", 5000), ("c2", 3000)))
    models = []
    for number in range(60):
        contig = rng.choice(list(genome))
        position = rng.randint(1, 200)
        exons = []
        for _ in range(rng.randint(2, 8)):
            end = position + rng.randint(0, 120)
            exons.append((position, end))
            position = end + rng.randint(2, 300)
        if exons[-1][1] > len(genome[contig]):
            continue
        models.append((f"g{number}", f"t{number}", contig, rng.choice("+-"), exons))
    _summary, outdir = run(tmp_path, genome, gtf_text(models))
    sequences = read_fasta_records(outdir / "annotation.multiexon.fa")
    junctions = read_table(outdir / "annotation.junctions.tsv")
    assert len(junctions) == sum(len(model[4]) - 1 for model in models)
    for row in junctions:
        spliced = sequences[row["transcript_id"]]
        contig = genome[row["contig"]]
        position = int(row["junction_position"])
        before_intron = contig[int(row["intron_start"]) - 2]
        after_intron = contig[int(row["intron_end"])]
        if row["strand"] == "+":
            assert (spliced[position - 1], spliced[position]) == (before_intron, after_intron)
        else:
            assert (spliced[position - 1], spliced[position]) == (
                revcomp(after_intron),
                revcomp(before_intron),
            )
        assert int(row["intron_length"]) == int(row["intron_end"]) - int(row["intron_start"]) + 1


def test_gtf_and_gff3_give_identical_tables(tmp_path, genome):
    _, from_gtf = run(tmp_path / "a", genome, gtf_text(), ".gtf")
    _, from_gff3 = run(tmp_path / "b", genome, gff3_text(), ".gff3")
    for name in (
        "annotation.multiexon.fa",
        "annotation.transcripts.tsv",
        "annotation.junctions.tsv",
    ):
        assert (from_gtf / name).read_text() == (from_gff3 / name).read_text()
    assert read_table(from_gff3 / "annotation.transcripts.tsv")[0]["gene_name"] == "geneA_name"


def test_format_detection(tmp_path):
    gtf = tmp_path / "a.txt"
    gtf.write_text(gtf_text())
    gff3 = tmp_path / "b.txt.gz"
    with gzip.open(gff3, "wt") as handle:
        handle.write(gff3_text())
    assert detect_format(gtf) == "gtf"
    assert detect_format(gff3) == "gff3"
    empty = tmp_path / "empty.gtf"
    empty.write_text("# nothing here\n")
    with pytest.raises(AnnotationError, match="no feature lines"):
        detect_format(empty)


def test_gff3_exon_shared_by_two_transcripts(tmp_path):
    text = (
        "##gff-version 3\n"
        "c\t.\tgene\t1\t50\t.\t+\t.\tID=g1\n"
        "c\t.\tmRNA\t1\t50\t.\t+\t.\tID=t1;Parent=g1\n"
        "c\t.\tmRNA\t1\t50\t.\t+\t.\tID=t2;Parent=g1\n"
        "c\t.\texon\t1\t10\t.\t+\t.\tID=e1;Parent=t1,t2\n"
        "c\t.\texon\t21\t30\t.\t+\t.\tID=e2;Parent=t1\n"
        "c\t.\texon\t41\t50\t.\t+\t.\tID=e3;Parent=t2\n"
        "c\t.\texon\t60\t70\t.\t+\t.\tID=orphan\n"
    )
    path = tmp_path / "a.gff3"
    path.write_text(text)
    transcripts, skipped, _ = build_transcripts(parse_gff3(path))
    assert {t.transcript_id: t.exons for t in transcripts} == {
        "t1": ((1, 10), (21, 30)),
        "t2": ((1, 10), (41, 50)),
    }
    assert {t.gene_id for t in transcripts} == {"g1"}
    assert skipped == [("exon at c:60-70", "exon has no Parent")]


def test_gzip_inputs(tmp_path, genome):
    genome_path = write_fasta(tmp_path / "genome.fa.gz", genome)
    annotation = tmp_path / "annotation.gtf.gz"
    with gzip.open(annotation, "wt") as handle:
        handle.write(gtf_text())
    summary = prepare_annotation(genome_path, annotation, tmp_path / "out")
    assert summary.annotation_format == "gtf"
    assert summary.multi_exon_transcripts == 4


def test_unusable_transcripts_are_reported_with_reasons(tmp_path, genome):
    models = MODELS + [
        ("geneE", "txE1", "chrMissing", "+", [(1, 5), (10, 20)]),
        ("geneF", "txF1", "chr1", "+", [(150, 160), (190, 250)]),  # past the 200 bp contig
        ("geneG", "txG1", "chr1", "+", [(10, 30), (25, 40)]),  # overlapping exons
        ("geneH", "txH1", "chr1", ".", [(10, 30), (50, 60)]),
    ]
    text = gtf_text(models)
    # one transcript with exons on both strands, and one claimed by two genes
    text += 'chr1\tt\texon\t1\t5\t.\t+\t.\tgene_id "geneI"; transcript_id "txI1";\n'
    text += 'chr1\tt\texon\t9\t12\t.\t-\t.\tgene_id "geneI"; transcript_id "txI1";\n'
    text += 'chr1\tt\texon\t1\t5\t.\t+\t.\tgene_id "geneJ"; transcript_id "txJ1";\n'
    text += 'chr1\tt\texon\t9\t12\t.\t+\t.\tgene_id "geneK"; transcript_id "txJ1";\n'
    summary, outdir = run(tmp_path, genome, text)
    skipped = {
        row["record"]: row["reason"] for row in read_table(outdir / "annotation.skipped.tsv")
    }
    assert skipped == {
        "txE1": "contig is not in the genome FASTA",
        "txF1": "exon extends past contig end",
        "txG1": "overlapping exons",
        "txH1": "strand is not + or -",
        "txI1": "exons are on both strands",
        "txJ1": "transcript is assigned to more than one gene",
    }
    assert summary.transcripts == 5
    assert sum(summary.skipped.values()) == 6
    written = json.loads((outdir / "annotation.summary.json").read_text())
    assert written["skipped"] == summary.skipped


def test_abutting_exons_are_merged_and_duplicates_ignored(tmp_path, genome):
    models = [("g", "t", "chr1", "+", [(11, 20), (21, 30), (41, 50), (41, 50)])]
    summary, outdir = run(tmp_path, genome, gtf_text(models))
    (row,) = read_table(outdir / "annotation.transcripts.tsv")
    assert (row["exon_starts"], row["exon_ends"], row["n_exons"]) == ("11,41", "30,50", "2")
    assert summary.transcripts_with_merged_abutting_exons == 1
    assert summary.junctions == 1


def test_mismatched_contig_names_fail_without_leaving_files(tmp_path, genome):
    renamed = {f"NC_{name}": sequence for name, sequence in genome.items()}
    with pytest.raises(AnnotationError, match="contig names match"):
        run(tmp_path, renamed, gtf_text())
    assert list((tmp_path / "out").iterdir()) == []
    short = {name: sequence[:50] for name, sequence in genome.items()}
    with pytest.raises(AnnotationError, match="5 left out: exon extends past contig end") as error:
        run(tmp_path / "short", short, gtf_text())
    assert "contig names" not in str(error.value)


def test_malformed_annotation_lines_are_errors(tmp_path, genome):
    with pytest.raises(AnnotationError, match="line 2.*gene_id or transcript_id"):
        run(tmp_path / "a", genome, '#c\nchr1\tt\texon\t1\t5\t.\t+\t.\tgene_id "g";\n')
    with pytest.raises(AnnotationError, match="9 tab-separated"):
        run(tmp_path / "b", genome, "chr1 t exon 1 5 . + . gene_id g;\n")
    with pytest.raises(AnnotationError, match="integers"):
        path = tmp_path / "c.gtf"
        path.write_text('chr1\tt\texon\tone\t5\t.\t+\t.\tgene_id "g"; transcript_id "t";\n')
        parse_gtf(path)
    with pytest.raises(AnnotationError, match="no exon features"):
        run(
            tmp_path / "d", genome, 'chr1\tt\tCDS\t1\t5\t.\t+\t.\tgene_id "g"; transcript_id "t";\n'
        )


def test_gtf_attribute_styles(tmp_path):
    path = tmp_path / "a.gtf"
    path.write_text(
        'c\tt\texon\t1\t5\t.\t+\t.\tgene_id "g 1"; transcript_id "t1"; exon_number 1; '
        'tag "a"; tag "b";\n'
        "c\tt\texon\t9\t12\t.\t+\t.\tgene_id g2; transcript_id t2\n"
    )
    raw = parse_gtf(path)
    assert raw.genes == {"t1": {"g 1"}, "t2": {"g2"}}
    transcripts, skipped, _ = build_transcripts(raw)
    assert [t.transcript_id for t in transcripts] == ["t2"]
    assert skipped == [("t1", "gene ID contains whitespace")]


def ncbi_fasta(models, sequences) -> str:
    """Annotated transcript FASTA in the NCBI rna_from_genomic style read by the legacy parser."""
    lines = []
    for gene, transcript, _contig, strand, exons in models:
        location = ",".join(f"{start}..{end}" for start, end in exons)
        if len(exons) > 1:
            location = f"join({location})"
        if strand == "-":
            location = f"complement({location})"
        lines.append(
            f">{transcript} [gene={gene}] [locus_tag=Dmel_{gene}] "
            f"[db_xref=FLYBASE:FBtr0,GeneID:1] [product=some product] "
            f"[location={location}] [gbkey=mRNA]"
        )
        lines.append(sequences.get(transcript, "ACGT"))
    return "\n".join(lines) + "\n"


def test_legacy_tables_match_the_legacy_parser(tmp_path):
    """The new tables equal those of process_transcriptome.py on an NCBI-style input."""
    rng = random.Random(11)
    genome = make_genome(seed=11, lengths=(("NC_000001.1", 4000), ("NC_000002.1", 2500)))
    models = []
    for number in range(40):
        contig = rng.choice(list(genome))
        position = rng.randint(1, 300)
        exons = []
        for _ in range(rng.randint(1, 6)):
            end = position + rng.randint(1, 90)
            exons.append((position, end))
            position = end + rng.randint(2, 250)
        if exons[-1][1] > len(genome[contig]):
            continue
        models.append(
            (
                f"CG{number}",
                f"lcl|{contig}_mrna_NM_{number}.1_{number}",
                contig,
                rng.choice("+-"),
                exons,
            )
        )
    _summary, outdir = run(tmp_path, genome, gtf_text(models), legacy_tables=True)
    sequences = read_fasta_records(outdir / "annotation.multiexon.fa")

    legacy_input = tmp_path / "legacy.fna.gz"
    with gzip.open(legacy_input, "wt") as handle:
        handle.write(ncbi_fasta(models, sequences))
    legacy_names = ("multiexon", "coords", "junctions", "introns", "intronlengths")
    legacy_outputs = [tmp_path / f"legacy.{name}" for name in legacy_names]
    job = SimpleNamespace(input=[legacy_input], output=legacy_outputs)
    runpy.run_path(str(LEGACY_SCRIPT), init_globals={"snakemake": job})

    assert any(len(model[4]) > 1 for model in models)
    for name, legacy_output in zip(legacy_names[1:], legacy_outputs[1:], strict=True):
        new = (outdir / f"annotation.legacy.{name}.tsv").read_text().splitlines()
        assert sorted(new) == sorted(legacy_output.read_text().splitlines()), name
    assert read_fasta_records(legacy_outputs[0]) == sequences


def test_command_line(tmp_path, genome, capsys):
    genome_path = write_fasta(tmp_path / "genome.fa", genome)
    annotation = tmp_path / "annotation.gff3"
    annotation.write_text(gff3_text())
    outdir = tmp_path / "out"
    arguments = [
        "prepare-annotation",
        "-g",
        str(genome_path),
        "-a",
        str(annotation),
        "-o",
        str(outdir),
        "--prefix",
        "fly",
        "--legacy-tables",
    ]
    assert main(arguments) == 0
    assert "4 multi-exon transcripts and 7 junctions from 4 genes" in capsys.readouterr().err
    assert sorted(path.name for path in outdir.iterdir()) == [
        "fly.junctions.tsv",
        "fly.legacy.coords.tsv",
        "fly.legacy.intronlengths.tsv",
        "fly.legacy.introns.tsv",
        "fly.legacy.junctions.tsv",
        "fly.multiexon.fa",
        "fly.skipped.tsv",
        "fly.summary.json",
        "fly.transcripts.tsv",
    ]
    assert (
        main(
            [
                "prepare-annotation",
                "-g",
                str(tmp_path / "missing.fa"),
                "-a",
                str(annotation),
                "-o",
                str(outdir),
            ]
        )
        == 2
    )
    assert "error" in capsys.readouterr().err
