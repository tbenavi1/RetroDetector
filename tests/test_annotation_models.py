"""What the annotation says about each model, and which models enter the reference.

RefSeq GFF3 files describe a non-transcribed pseudogene with exons attached to the gene
itself and no transcript feature. The GTF of the same release has only a gene line for
it. HPC run 002 found 311 such models in the NCBI fly GFF3, which made the two formats
give different references. They are now listed in the transcript table and left out of
the reference unless asked for.
"""

from __future__ import annotations

import json
import random
from pathlib import Path

import pytest

from retrodetector.annotation import parse_gff3, parse_gtf, prepare_annotation
from retrodetector.cli import main


def genome(tmp_path: Path) -> Path:
    rng = random.Random(3)
    path = tmp_path / "genome.fa"
    path.write_text(">chr1\n" + "".join(rng.choice("ACGT") for _ in range(1200)) + "\n")
    return path


def read_table(path: Path) -> list[dict[str, str]]:
    header, *rows = path.read_text().splitlines()
    return [dict(zip(header.split("\t"), row.split("\t"), strict=True)) for row in rows]


def fasta_names(path: Path) -> list[str]:
    return [line[1:].split()[0] for line in path.read_text().splitlines() if line.startswith(">")]


# name: (exons, description)
MODELS = {
    "coding": ([(11, 60), (101, 160)], "a protein-coding gene with an mRNA"),
    "transcribed_pseudo": ([(201, 250), (301, 340)], "a pseudogene with a transcript"),
    "silent_pseudo": ([(401, 450), (501, 540), (601, 640)], "a pseudogene with exons only"),
    "silent_pseudo_one_exon": ([(701, 760)], "the same with one exon"),
    "bare": ([(801, 850), (901, 950)], "exons on a gene that is not a pseudogene"),
}


def exon_lines(parent: str, exons, extra: str = "") -> list[str]:
    return [
        f"chr1\tRefSeq\texon\t{start}\t{end}\t.\t+\t.\tID=exon-{parent}-{n};Parent={parent}{extra}"
        for n, (start, end) in enumerate(exons, 1)
    ]


def refseq_gff3() -> str:
    """The same five models as RefSeq writes them."""
    lines = ["##gff-version 3"]
    lines.append("chr1\tRefSeq\tgene\t11\t160\t.\t+\t.\tID=gene-coding;gene_biotype=protein_coding")
    lines.append("chr1\tRefSeq\tmRNA\t11\t160\t.\t+\t.\tID=rna-coding;Parent=gene-coding")
    lines += exon_lines("rna-coding", MODELS["coding"][0])
    lines.append(
        "chr1\tRefSeq\tpseudogene\t201\t340\t.\t+\t.\t"
        "ID=gene-transcribed_pseudo;gene_biotype=transcribed_pseudogene;pseudo=true"
    )
    lines.append(
        "chr1\tRefSeq\ttranscript\t201\t340\t.\t+\t.\t"
        "ID=rna-transcribed_pseudo;Parent=gene-transcribed_pseudo;pseudo=true"
    )
    lines += exon_lines("rna-transcribed_pseudo", MODELS["transcribed_pseudo"][0], ";pseudo=true")
    for name in ("silent_pseudo", "silent_pseudo_one_exon"):
        exons = MODELS[name][0]
        lines.append(
            f"chr1\tRefSeq\tpseudogene\t{exons[0][0]}\t{exons[-1][1]}\t.\t+\t.\t"
            f"ID=gene-{name};gene_biotype=pseudogene;pseudo=true"
        )
        lines += exon_lines(f"gene-{name}", exons, ";pseudo=true")
    lines.append("chr1\tRefSeq\tgene\t801\t950\t.\t+\t.\tID=gene-bare;gene_biotype=lncRNA")
    lines += exon_lines("gene-bare", MODELS["bare"][0])
    return "\n".join(lines) + "\n"


def refseq_gtf() -> str:
    """The GTF of the same release: a gene line and nothing else for the silent pseudogenes."""
    lines = []

    def gene(name: str, biotype: str, pseudo: bool = False) -> None:
        exons = MODELS[name][0]
        extra = ' pseudo "true";' if pseudo else ""
        lines.append(
            f"chr1\tRefSeq\tgene\t{exons[0][0]}\t{exons[-1][1]}\t.\t+\t.\t"
            f'gene_id "gene-{name}"; transcript_id ""; gene_biotype "{biotype}";{extra}'
        )

    def transcript(name: str, biotype: str, kind: str, pseudo: bool = False) -> None:
        extra = ' pseudo "true";' if pseudo else ""
        for start, end in MODELS[name][0]:
            lines.append(
                f"chr1\tRefSeq\texon\t{start}\t{end}\t.\t+\t.\t"
                f'gene_id "gene-{name}"; transcript_id "rna-{name}"; gene_biotype "{biotype}"; '
                f'transcript_biotype "{kind}";{extra}'
            )

    gene("coding", "protein_coding")
    transcript("coding", "protein_coding", "mRNA")
    gene("transcribed_pseudo", "transcribed_pseudogene", pseudo=True)
    transcript("transcribed_pseudo", "transcribed_pseudogene", "transcript", pseudo=True)
    gene("silent_pseudo", "pseudogene", pseudo=True)
    gene("silent_pseudo_one_exon", "pseudogene", pseudo=True)
    return "\n".join(lines) + "\n"


def prepare(tmp_path: Path, text: str, suffix: str, name: str, **options):
    annotation = tmp_path / f"{name}{suffix}"
    annotation.write_text(text)
    summary = prepare_annotation(genome(tmp_path), annotation, tmp_path / name, **options)
    return summary, tmp_path / name / "annotation"


def test_every_model_is_listed_with_what_the_annotation_says(tmp_path):
    summary, out = prepare(tmp_path, refseq_gff3(), ".gff3", "gff3")
    rows = {row["transcript_id"]: row for row in read_table(out / "annotation.transcripts.tsv")}
    described = {
        name: tuple(
            row[c] for c in ("gene_type", "transcript_type", "model", "pseudogene", "reference")
        )
        for name, row in rows.items()
    }
    assert described == {
        "rna-coding": ("protein_coding", "mRNA", "transcript", "no", "yes"),
        # a pseudogene with its own transcript stays a candidate, and stays recognizable
        "rna-transcribed_pseudo": (
            "transcribed_pseudogene",
            "transcript",
            "transcript",
            "yes",
            "yes",
        ),
        # exons on the gene, no transcript: the transcript type is not known
        "gene-silent_pseudo": ("pseudogene", "", "gene_exons", "yes", "gene_level_pseudogene"),
        "gene-silent_pseudo_one_exon": ("pseudogene", "", "gene_exons", "yes", "single_exon"),
        # the rule is about pseudogenes. Other gene-level models are kept as before.
        "gene-bare": ("lncRNA", "", "gene_exons", "no", "yes"),
    }
    assert rows["gene-silent_pseudo"]["gene_id"] == "gene-silent_pseudo"
    assert (rows["gene-silent_pseudo"]["exon_starts"], rows["gene-silent_pseudo"]["n_exons"]) == (
        "401,501,601",
        "3",
    )
    # the reference: spliced FASTA and junction table
    assert fasta_names(out / "annotation.multiexon.fa") == [
        "rna-coding",
        "rna-transcribed_pseudo",
        "gene-bare",
    ]
    junctions = read_table(out / "annotation.junctions.tsv")
    assert {row["transcript_id"] for row in junctions} == {
        "rna-coding",
        "rna-transcribed_pseudo",
        "gene-bare",
    }
    assert summary.transcripts == 5
    assert summary.multi_exon_transcripts == 3 and summary.single_exon_transcripts == 1
    assert summary.junctions == len(junctions) == 3 and summary.distinct_introns == 3
    assert summary.gene_level_models == 3
    assert summary.gene_level_pseudogene_models == 2
    assert summary.gene_level_pseudogene_models_multi_exon == 1
    assert summary.gene_level_pseudogenes_in_reference is False
    assert summary.transcripts_left_out == 0  # nothing is left out of the catalog


def test_gene_level_pseudogenes_enter_the_reference_on_request(tmp_path):
    summary, out = prepare(
        tmp_path, refseq_gff3(), ".gff3", "with", gene_level_pseudogenes=True, legacy_tables=True
    )
    rows = {row["transcript_id"]: row for row in read_table(out / "annotation.transcripts.tsv")}
    assert rows["gene-silent_pseudo"]["reference"] == "yes"
    assert rows["gene-silent_pseudo_one_exon"]["reference"] == "single_exon"
    assert "gene-silent_pseudo" in fasta_names(out / "annotation.multiexon.fa")
    assert summary.multi_exon_transcripts == 4 and summary.junctions == 5
    assert summary.gene_level_pseudogenes_in_reference is True
    assert "gene-silent_pseudo" in (out / "annotation.legacy.junctions.tsv").read_text()
    # by default the legacy tables follow the reference too
    _, without = prepare(tmp_path, refseq_gff3(), ".gff3", "without", legacy_tables=True)
    assert "gene-silent_pseudo" not in (without / "annotation.legacy.junctions.tsv").read_text()
    assert "gene-silent_pseudo" not in (without / "annotation.legacy.coords.tsv").read_text()


def test_the_two_formats_of_one_release_give_the_same_reference(tmp_path):
    """The format-specific group is reported apart, and the rest matches."""
    from_gff3, gff3 = prepare(
        tmp_path,
        refseq_gff3().replace(
            # leave out the one model that only this made-up GFF3 has
            "\n".join(refseq_gff3().splitlines()[-3:]) + "\n",
            "",
        ),
        ".gff3",
        "gff3",
    )
    from_gtf, gtf = prepare(tmp_path, refseq_gtf(), ".gtf", "gtf")
    for name in ("annotation.multiexon.fa", "annotation.junctions.tsv"):
        assert (gff3 / name).read_text() == (gtf / name).read_text()
    gff3_rows = {
        row["transcript_id"]: row for row in read_table(gff3 / "annotation.transcripts.tsv")
    }
    gtf_rows = {row["transcript_id"]: row for row in read_table(gtf / "annotation.transcripts.tsv")}
    # matched models agree on every column
    assert set(gtf_rows) <= set(gff3_rows)
    for name, row in gtf_rows.items():
        assert gff3_rows[name] == row, name
    # the group that only the GFF3 has is exactly the gene-level pseudogenes
    only_gff3 = set(gff3_rows) - set(gtf_rows)
    assert only_gff3 == {"gene-silent_pseudo", "gene-silent_pseudo_one_exon"}
    assert {gff3_rows[name]["model"] for name in only_gff3} == {"gene_exons"}
    assert (
        from_gff3.gene_level_pseudogene_models == 2 and from_gtf.gene_level_pseudogene_models == 0
    )
    assert from_gff3.distinct_introns == from_gtf.distinct_introns == 2


def test_other_ways_of_writing_types(tmp_path):
    ensembl = (
        "##gff-version 3\n"
        "1\tensembl\tpseudogene\t201\t340\t.\t+\t.\tID=gene:FBgn1;biotype=pseudogene\n"
        "1\tensembl\tpseudogenic_transcript\t201\t340\t.\t+\t.\t"
        "ID=transcript:FBtr1;Parent=gene:FBgn1;biotype=pseudogene\n"
        "1\tensembl\texon\t201\t250\t.\t+\t.\tParent=transcript:FBtr1\n"
        "1\tensembl\texon\t301\t340\t.\t+\t.\tParent=transcript:FBtr1\n"
        "1\tensembl\tncRNA_gene\t401\t540\t.\t+\t.\tID=gene:FBgn2\n"
        "1\tensembl\tlnc_RNA\t401\t540\t.\t+\t.\tID=transcript:FBtr2;Parent=gene:FBgn2\n"
        "1\tensembl\texon\t401\t450\t.\t+\t.\tParent=transcript:FBtr2\n"
        "1\tensembl\texon\t501\t540\t.\t+\t.\tParent=transcript:FBtr2\n"
    )
    path = tmp_path / "ensembl.gff3"
    path.write_text(ensembl)
    raw = parse_gff3(path)
    assert raw.gene_types == {"gene:FBgn1": "pseudogene", "gene:FBgn2": "ncRNA_gene"}
    assert raw.transcript_types == {"transcript:FBtr1": "pseudogene", "transcript:FBtr2": "lnc_RNA"}
    assert raw.pseudogenes == {"gene:FBgn1"} and raw.gene_level == set()

    gencode = (
        'chr1\tHAVANA\texon\t201\t250\t.\t+\t.\tgene_id "ENSG1"; transcript_id "ENST1"; '
        'gene_type "processed_pseudogene"; transcript_type "processed_pseudogene";\n'
        'chr1\tHAVANA\texon\t401\t450\t.\t+\t.\tgene_id "ENSG2"; transcript_id "ENST2"; '
        'gene_type "protein_coding"; transcript_type "retained_intron";\n'
    )
    path = tmp_path / "gencode.gtf"
    path.write_text(gencode)
    raw = parse_gtf(path)
    assert raw.gene_types == {"ENSG1": "processed_pseudogene", "ENSG2": "protein_coding"}
    assert raw.transcript_types == {"ENST1": "processed_pseudogene", "ENST2": "retained_intron"}
    assert raw.pseudogenes == {"ENSG1"} and raw.gene_level == set()


def gtf_row(kind: str, start: int, end: int, attributes: str) -> str:
    return f"chr1\tX\t{kind}\t{start}\t{end}\t.\t+\t.\t{attributes}\n"


def test_a_transcript_feature_without_a_gene_is_still_a_transcript(tmp_path):
    """The feature type of the exons' parent decides, not whether it has a gene above it."""
    text = (
        "##gff-version 3\n"
        "chr1\tX\ttranscript\t201\t340\t.\t+\t.\tID=lone;pseudo=true\n"
        + "\n".join(exon_lines("lone", [(201, 250), (301, 340)]))
        + "\nchr1\tX\tmRNA\t401\t540\t.\t+\t.\tID=lone_mrna\n"
        + "\n".join(exon_lines("lone_mrna", [(401, 450), (501, 540)]))
        + "\nchr1\tX\tncRNA_gene\t601\t740\t.\t+\t.\tID=gene_only\n"
        + "\n".join(exon_lines("gene_only", [(601, 650), (701, 740)]))
        + "\n"
    )
    summary, out = prepare(tmp_path, text, ".gff3", "lone")
    rows = {row["transcript_id"]: row for row in read_table(out / "annotation.transcripts.tsv")}
    described = {
        name: tuple(
            row[c] for c in ("gene_type", "transcript_type", "model", "pseudogene", "reference")
        )
        for name, row in rows.items()
    }
    assert described == {
        # an explicit transcript of a pseudogene stays in the reference
        "lone": ("", "transcript", "transcript", "yes", "yes"),
        "lone_mrna": ("", "mRNA", "transcript", "no", "yes"),
        # exons on a gene of any kind are a model without a transcript
        "gene_only": ("ncRNA_gene", "", "gene_exons", "no", "yes"),
    }
    assert summary.junctions == 3
    assert summary.gene_level_models == 1 and summary.gene_level_pseudogene_models == 0
    assert fasta_names(out / "annotation.multiexon.fa") == ["lone", "lone_mrna", "gene_only"]


@pytest.mark.parametrize("include", [False, True])
def test_a_named_kind_of_pseudogene_is_a_gene(tmp_path, include):
    """Sequence Ontology names kinds of pseudogene, such as duplicated_pseudogene."""
    text = (
        "##gff-version 3\n"
        "chr1\tX\tduplicated_pseudogene\t201\t340\t.\t+\t.\tID=dup\n"
        + "\n".join(exon_lines("dup", [(201, 250), (301, 340)]))
        # a model that is always in the reference, so that the default run has output
        + "\nchr1\tX\tmRNA\t401\t540\t.\t+\t.\tID=other\n"
        + "\n".join(exon_lines("other", [(401, 450), (501, 540)]))
        + "\n"
    )
    summary, out = prepare(tmp_path, text, ".gff3", "dup", gene_level_pseudogenes=include)
    rows = {row["transcript_id"]: row for row in read_table(out / "annotation.transcripts.tsv")}
    row = rows["dup"]
    assert (row["gene_type"], row["transcript_type"]) == ("duplicated_pseudogene", "")
    assert (row["model"], row["pseudogene"]) == ("gene_exons", "yes")
    assert row["reference"] == ("yes" if include else "gene_level_pseudogene")
    assert ("dup" in fasta_names(out / "annotation.multiexon.fa")) is include
    assert summary.junctions == (2 if include else 1)
    assert summary.gene_level_pseudogene_models_multi_exon == 1


def test_a_plain_biotype_describes_the_feature_that_states_it(tmp_path):
    # GFF3: a transcript with no gene above it says nothing about a gene
    path = tmp_path / "lone.gff3"
    path.write_text(
        "##gff-version 3\n"
        "chr1\tX\tmRNA\t201\t340\t.\t+\t.\tID=lone;biotype=protein_coding\n"
        + "\n".join(exon_lines("lone", [(201, 250), (301, 340)]))
        + "\n"
    )
    raw = parse_gff3(path)
    assert raw.gene_types == {"lone": ""}
    assert raw.transcript_types == {"lone": "protein_coding"}
    # GTF: on the gene row it is the gene type, and on the transcript row the transcript type
    path = tmp_path / "plain.gtf"
    path.write_text(
        gtf_row("gene", 201, 340, 'gene_id "G1"; biotype "transcribed_pseudogene";')
        + gtf_row(
            "transcript",
            201,
            340,
            'gene_id "G1"; transcript_id "T1"; biotype "processed_transcript";',
        )
        # on an exon row it is not clear which feature it describes, so it is not used
        + gtf_row("exon", 201, 250, 'gene_id "G1"; transcript_id "T1"; biotype "ignored";')
        + gtf_row("exon", 301, 340, 'gene_id "G1"; transcript_id "T1";')
        # the qualified attribute comes first
        + gtf_row("gene", 401, 540, 'gene_id "G2"; biotype "plain"; gene_biotype "qualified";')
        + gtf_row("exon", 401, 450, 'gene_id "G2"; transcript_id "T2";')
    )
    raw = parse_gtf(path)
    assert raw.gene_types == {"G1": "transcribed_pseudogene", "G2": "qualified"}
    assert raw.transcript_types == {"T1": "processed_transcript"}
    assert raw.pseudogenes == {"G1"}


@pytest.mark.parametrize("declarations_first", [True, False])
def test_gtf_types_are_read_from_the_gene_and_transcript_rows(tmp_path, declarations_first):
    """GENCODE-style files repeat the types on every row. Others state them once."""
    declarations = gtf_row(
        "gene", 201, 340, 'gene_id "G1"; gene_type "transcribed_pseudogene";'
    ) + gtf_row(
        "transcript",
        201,
        340,
        'gene_id "G1"; transcript_id "T1"; transcript_type "transcribed_pseudogene";',
    )
    exons = gtf_row("exon", 201, 250, 'gene_id "G1"; transcript_id "T1";') + gtf_row(
        "exon", 301, 340, 'gene_id "G1"; transcript_id "T1";'
    )
    text = declarations + exons if declarations_first else exons + declarations
    summary, out = prepare(tmp_path, text, ".gtf", "rows")
    (row,) = read_table(out / "annotation.transcripts.tsv")
    assert (row["gene_type"], row["transcript_type"]) == ("transcribed_pseudogene",) * 2
    assert (row["model"], row["pseudogene"], row["reference"]) == ("transcript", "yes", "yes")
    assert summary.junctions == 1


def test_the_row_that_declares_a_feature_decides_its_type(tmp_path):
    path = tmp_path / "mixed.gtf"
    path.write_text(
        gtf_row("exon", 201, 250, 'gene_id "G1"; transcript_id "T1"; gene_type "from_exon";')
        + gtf_row(
            "exon", 301, 340, 'gene_id "G1"; transcript_id "T1"; transcript_type "exon_says";'
        )
        + gtf_row("gene", 201, 340, 'gene_id "G1"; transcript_id ""; gene_type "from_gene";')
        # a gene that is declared and has no exons is not a model
        + gtf_row("gene", 401, 440, 'gene_id "G2"; transcript_id ""; pseudo "true";')
    )
    raw = parse_gtf(path)
    assert raw.gene_types == {"G1": "from_gene"}
    assert raw.transcript_types == {"T1": "exon_says"}
    assert list(raw.exons) == ["T1"]


@pytest.mark.parametrize("include", [False, True])
def test_the_command_line_says_what_happened_to_them(tmp_path, capsys, include):
    annotation = tmp_path / "a.gff3"
    annotation.write_text(refseq_gff3())
    arguments = [
        "prepare-annotation",
        "--genome",
        str(genome(tmp_path)),
        "--annotation",
        str(annotation),
        "--outdir",
        str(tmp_path / "out"),
    ]
    assert main(arguments + (["--include-gene-level-pseudogenes"] if include else [])) == 0
    message = capsys.readouterr().err
    assert (
        "Pseudogenes with exons and no transcript in the annotation: 2, of which 1 have" in message
    )
    if include:
        assert "are in the reference, because of --include-gene-level-pseudogenes" in message
    else:
        assert "They are not in the reference. Use --include-gene-level-pseudogenes" in message
    written = json.loads((tmp_path / "out/annotation/annotation.summary.json").read_text())
    assert written["gene_level_pseudogenes_in_reference"] is include
    assert written["multi_exon_transcripts"] == (4 if include else 3)
