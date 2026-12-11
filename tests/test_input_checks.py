"""What ties a run of the genome stage to its inputs: the junction table, the reference
of the genome alignments, the reads, and their read groups.

The cases are those of the dev code review of 11 December 2026. Each of them changed
the result without an error before.
"""

import hashlib
import json
import subprocess
import sys

import pytest

from retrodetector.genome_evidence import GenomeEvidenceError, write_genome_evidence
from retrodetector.junction_evidence import write_junction_evidence

# one gene with one intron of 100 bases, after base 60 of its transcript
HEAD = (
    "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
    "intron_start\tintron_end\tintron_length\tleft_exon_length\tright_exon_length\n"
)
JUNCTIONS = HEAD + "g\tt\t1\t60\tchr1\t+\t101\t200\t100\t60\t60\n"
SQ = "@SQ\tSN:chr1\tLN:100000\n"


def record(name, flag, reference, position, cigar, group=None) -> str:
    line = f"{name}\t{flag}\t{reference}\t{position}\t60\t{cigar}\t*\t0\t0\t*\t*"
    return line + (f"\tRG:Z:{group}\n" if group else "\n")


def of_the_gene(count: int = 10, contig: str = "chr1", group=None):
    """Reads of the gene itself: on the transcript across the junction, and in the
    genome through the intron. None of them supports a copy."""
    names = [f"r{number}" for number in range(count)]
    return (
        [record(name, 0, "t", 1, "120M", group) for name in names],
        [record(name, 0, contig, 41, "120M", group) for name in names],
    )


def stages(tmp_path, transcript, genome, junctions=JUNCTIONS, overhang=10, **options):
    tmp_path.mkdir(exist_ok=True)
    table = tmp_path / "junctions.tsv"
    table.write_text(junctions)
    write_junction_evidence(transcript, table, tmp_path, "tx", junction_overhang=overhang)
    evidence = tmp_path / "tx/tx.junction_evidence.tsv"
    summary = write_genome_evidence(genome, table, evidence, tmp_path, "g", **options)
    return summary, table, evidence


def test_the_control_gives_no_support(tmp_path):
    transcript, genome = of_the_gene()
    summary, _table, _evidence = stages(tmp_path, transcript, [SQ, *genome])
    assert summary.molecule_junctions_by_category["parent_with_intron"] == 10
    assert summary.junctions_meeting_min_support == 0
    assert summary.reference_check == "contigs_and_lengths_in_the_header"
    assert summary.genome_header_sequences == 1
    assert summary.junction_table_check == "same_as_the_evidence"


def test_a_reference_with_other_names_is_an_error(tmp_path):
    """The genome under the name 1, and the junction table under chr1: every read of
    the gene was "elsewhere", and resolved."""
    transcript, genome = of_the_gene(contig="1")
    with pytest.raises(GenomeEvidenceError, match="has no such sequence") as error:
        stages(tmp_path, transcript, ["@SQ\tSN:1\tLN:100000\n", *genome])
    assert "'chr1'" in str(error.value) and "for example '1'" in str(error.value)
    assert not (tmp_path / "g").exists()


def test_a_reference_that_is_too_short_for_the_intron_is_an_error(tmp_path):
    transcript, genome = of_the_gene()
    # the records lie within the 150 bases, and the intron does not
    within = [line.replace("\tchr1\t41\t", "\tchr1\t1\t") for line in genome]
    with pytest.raises(GenomeEvidenceError, match="ends at base 200 of chr1, which has 150"):
        stages(tmp_path, transcript, ["@SQ\tSN:chr1\tLN:150\n", *within])
    # A header that does not give a usable length cannot say whether the intron fits,
    # and is no verified reference.
    for number, length in enumerate(("", "\tLN:x", "\tLN:0")):
        summary, _table, _evidence = stages(
            tmp_path / f"b{number}", transcript, [f"@SQ\tSN:chr1{length}\n", *genome]
        )
        assert summary.reference_check == "not_verified_incomplete_header", length


def test_alignments_without_a_header_are_taken_and_said_to_be_unverified(tmp_path):
    transcript, genome = of_the_gene()
    summary, _table, _evidence = stages(tmp_path, transcript, genome)
    assert summary.reference_check == "not_verified_no_header"
    assert summary.genome_header_sequences == 0
    written = json.loads((tmp_path / "g/g.genome_evidence.summary.json").read_text())
    assert written["reference_check"] == "not_verified_no_header"


def test_another_junction_table_with_the_same_junctions_is_an_error(tmp_path):
    """The same gene, transcript, junction, and intron length, with the intron at
    another place: no row can tell, and ten reads of the gene were ten supports."""
    transcript, genome = of_the_gene()
    _summary, table, evidence = stages(tmp_path, transcript, [SQ, *genome])
    moved = tmp_path / "moved.tsv"
    moved.write_text(JUNCTIONS.replace("\t101\t200\t", "\t401\t500\t"))
    with pytest.raises(GenomeEvidenceError, match="is not the junction table that the evidence"):
        write_genome_evidence([SQ, *genome], moved, evidence, tmp_path, "moved")
    assert not (tmp_path / "moved").exists()
    # allowed by name, it is taken, and the summary says what it is
    taken = write_genome_evidence(
        [SQ, *genome], moved, evidence, tmp_path, "taken", unverified_junction_table=True
    )
    assert taken.junction_table_check == "not_verified_another_table"
    assert taken.junctions_meeting_min_support == 1
    # without the summary of the evidence stage nothing can be compared
    (tmp_path / "tx/tx.junction_evidence.summary.json").unlink()
    alone = write_genome_evidence([SQ, *genome], table, evidence, tmp_path, "alone")
    assert (alone.junction_table_check, alone.junction_overhang) == ("not_verified", None)


def test_the_summaries_name_their_inputs(tmp_path):
    transcript, genome = of_the_gene()
    summary, table, evidence = stages(tmp_path, transcript, [SQ, *genome], overhang=25)
    digest = hashlib.sha256(table.read_bytes()).hexdigest()
    of_evidence = json.loads((tmp_path / "tx/tx.junction_evidence.summary.json").read_text())
    assert of_evidence["junction_table_sha256"] == digest
    assert summary.junction_table_sha256 == digest
    assert summary.evidence_table_sha256 == hashlib.sha256(evidence.read_bytes()).hexdigest()
    # the window of the evidence stage is carried, so that a later check can see it
    assert summary.junction_overhang == 25
    written = json.loads((tmp_path / "g/g.genome_evidence.summary.json").read_text())
    assert written["junction_overhang"] == 25 and written["junction_table_sha256"] == digest


@pytest.mark.parametrize("order", [("120M", "121M"), ("121M", "120M")])
def test_two_lengths_for_one_read_are_an_error_in_either_order(tmp_path, order):
    """A primary and a secondary record under one read group, name, and mate, with two
    read lengths: the last one decided which genome records were used, so that the
    intron passed in one order of the records and not in the other."""
    transcript, genome = [], []
    for number in range(10):
        name = f"r{number}"
        for cigar in order:
            transcript.append(record(name, 0 if cigar == "120M" else 256, "t", 1, cigar))
        genome.append(record(name, 0, "chr1", 41, "120M"))
    first, second = (cigar[:-1] for cigar in order)
    with pytest.raises(GenomeEvidenceError, match="has rows with a read length of") as error:
        stages(tmp_path, transcript, [SQ, *genome])
    message = str(error.value)
    assert f"a read length of {first} and of {second}" in message
    assert "read group '', read 'r0', mate 0" in message
    assert not (tmp_path / "g").exists()


def test_hard_clipped_bases_count_for_the_length(tmp_path):
    # the same read with and without its clipped bases written out is one length
    transcript = [record("r", 0, "t", 1, "120M30S"), record("r", 2048, "t", 1, "120M30H")]
    genome = [record("r", 0, "chr1", 41, "150M")]
    summary, _table, _evidence = stages(tmp_path, transcript, [SQ, *genome])
    assert summary.genome_records_used == 1 and summary.genome_records_of_another_length == 0


def test_a_read_group_without_any_genome_record_is_an_error(tmp_path):
    """Every genome record of group A is missing, and one record of group B is there:
    the ten reads of A were ten supports that are "not aligned"."""
    of_a, _genome = of_the_gene(group="A")
    of_b, genome_b = of_the_gene(count=1, group="B")
    with pytest.raises(GenomeEvidenceError, match="no record of any read of read group") as error:
        stages(tmp_path, [*of_a, *of_b], [SQ, *genome_b])
    assert "'A'" in str(error.value) and "10 reads" in str(error.value)
    assert not (tmp_path / "g").exists()


def test_the_reads_of_each_read_group_are_counted(tmp_path):
    of_a, genome_a = of_the_gene(group="A")
    of_b, genome_b = of_the_gene(count=2, group="B")
    # of A: seven reads with a record, one with an unmapped record only, two with none
    genome = [*genome_a[:7], record("r7", 4, "*", 0, "*", "A"), *genome_b]
    summary, _table, _evidence = stages(tmp_path, [*of_a, *of_b], [SQ, *genome])
    assert summary.reads_by_read_group == {
        "A": {
            "reads": 10,
            "with_a_genome_record_used": 7,
            "with_unmapped_records_only": 1,
            "without_a_genome_record": 2,
        },
        "B": {
            "reads": 2,
            "with_a_genome_record_used": 2,
            "with_unmapped_records_only": 0,
            "without_a_genome_record": 0,
        },
    }
    # a read that is not aligned, or has no record, still counts as not aligned
    assert summary.molecule_junctions_by_category["not_aligned"] == 3
    # one unmapped record is enough for a group to be there
    only = [record("r0", 4, "*", 0, "*", "A"), *genome_b]
    summary, _table, _evidence = stages(tmp_path / "b", [*of_a, *of_b], [SQ, *only])
    assert summary.reads_by_read_group["A"]["without_a_genome_record"] == 9


def test_the_command_takes_a_derived_table_only_when_told(tmp_path):
    transcript, genome = of_the_gene()
    _summary, table, evidence = stages(tmp_path, transcript, [SQ, *genome])
    derived = tmp_path / "derived.tsv"
    derived.write_text(JUNCTIONS + JUNCTIONS.splitlines(True)[1])
    sam = tmp_path / "genome.sam"
    sam.write_text("".join([SQ, *genome]))
    command = [sys.executable, "-m", "retrodetector", "genome-evidence", "--junctions", derived]
    command += ["--evidence", evidence, "--sam", sam, "--outdir", tmp_path, "--prefix", "cli"]
    done = subprocess.run(list(map(str, command)), capture_output=True, text=True)
    assert done.returncode == 2 and "--unverified-junction-table" in done.stderr
    done = subprocess.run(
        [*map(str, command), "--unverified-junction-table"], capture_output=True, text=True
    )
    assert done.returncode == 0, done.stderr
    written = json.loads((tmp_path / "cli/cli.genome_evidence.summary.json").read_text())
    assert written["junction_table_check"] == "not_verified_another_table"


def test_a_record_must_lie_on_a_sequence_of_the_header(tmp_path):
    """The header has chr1, and the records are on 1: the introns are in the header, so
    the header alone passed, and every read of the gene was "elsewhere"."""
    transcript, genome = of_the_gene(contig="1")
    with pytest.raises(GenomeEvidenceError, match="lies on '1', and the header") as error:
        stages(tmp_path, transcript, ["@SQ\tSN:chr1\tLN:5000\n", *genome])
    assert "read 'r0'" in str(error.value)
    assert not (tmp_path / "g").exists()
    # a record that runs past the end of its sequence
    transcript, genome = of_the_gene()
    with pytest.raises(GenomeEvidenceError, match="covers bases 41 to 160 of chr1, which has 155"):
        stages(tmp_path / "b", transcript, ["@SQ\tSN:chr1\tLN:155\n", *genome[:1]])


def test_a_sequence_twice_in_the_header_is_an_error(tmp_path):
    transcript, genome = of_the_gene()
    with pytest.raises(GenomeEvidenceError, match="names the sequence 'chr1' twice"):
        stages(tmp_path, transcript, [SQ, SQ, *genome])


def test_a_read_on_another_chromosome_of_the_header_is_elsewhere(tmp_path):
    """A copy on another chromosome is a hit that must stay: the checks of the header
    take nothing from a read that lies on a sequence that the header has."""
    names = [f"r{number}" for number in range(10)]
    transcript = [record(name, 0, "t", 1, "120M") for name in names]
    genome = [record(name, 0, "chr2", 801, "120M") for name in names]
    header = [SQ, "@SQ\tSN:chr2\tLN:2000\n"]
    summary, _table, _evidence = stages(tmp_path, transcript, [*header, *genome])
    assert summary.reference_check == "contigs_and_lengths_in_the_header"
    assert summary.molecule_junctions_by_category["elsewhere"] == 10
    assert summary.junctions_meeting_min_support == 1


def summaries(tmp_path):
    of_evidence = json.loads((tmp_path / "tx/tx.junction_evidence.summary.json").read_text())
    of_genome = json.loads((tmp_path / "g/g.genome_evidence.summary.json").read_text())
    return of_evidence, of_genome


def test_each_stage_writes_the_digest_of_what_it_wrote(tmp_path):
    transcript, genome = of_the_gene()
    summary, _table, evidence = stages(tmp_path, transcript, [SQ, *genome])
    of_evidence, of_genome = summaries(tmp_path)

    def digest(path) -> str:
        return hashlib.sha256(path.read_bytes()).hexdigest()

    assert of_evidence["evidence_table_sha256"] == digest(evidence)
    assert of_evidence["support_table_sha256"] == digest(tmp_path / "tx/tx.junction_support.tsv")
    assert of_evidence["evidence_rows"] == 10
    assert summary.evidence_table_check == "same_as_its_summary"
    for key, name in (
        ("rows_table_sha256", "genome_evidence"),
        ("support_table_sha256", "genome_support"),
        ("intron_support_table_sha256", "genome_intron_support"),
    ):
        assert of_genome[key] == digest(tmp_path / f"g/g.{name}.tsv"), key


def test_an_evidence_table_that_is_not_the_one_of_its_summary_is_an_error(tmp_path):
    """The cases of the review of pull request 46: a table cut short, a table of the
    same size with one name changed, and the table of another run under the summary of
    this one."""
    transcript, genome = of_the_gene()
    _summary, table, evidence = stages(tmp_path, transcript, [SQ, *genome])
    whole = evidence.read_text()
    lines = whole.splitlines(True)

    def again(text: str, prefix: str):
        evidence.write_text(text)
        return write_genome_evidence([SQ, *genome], table, evidence, tmp_path, prefix)

    with pytest.raises(GenomeEvidenceError, match="it has 9 rows") as error:
        again("".join(lines[:-1]), "short")
    assert "the summary gives 10 rows" in str(error.value)
    # the tenth read under the name of the ninth: as many rows, and nine molecules
    assert "\tr9\t" in lines[-1]
    with pytest.raises(GenomeEvidenceError, match="is not the table that .* describes"):
        again("".join([*lines[:-1], lines[-1].replace("\tr9\t", "\tr8\t")]), "renamed")
    # the evidence of a run with a window of 25, under the summary of the window of 10
    other, _table, wider = stages(tmp_path / "wider", transcript, [SQ, *genome], overhang=25)
    assert other.junction_overhang == 25
    with pytest.raises(GenomeEvidenceError, match="is not the table that .* describes"):
        again(wider.read_text(), "exchanged")
    for prefix in ("short", "renamed", "exchanged"):
        assert not (tmp_path / prefix).exists()
    # the table as it was written is taken again
    assert again(whole, "whole").evidence_table_check == "same_as_its_summary"
    # a table under a name of its own, with no summary beside it, is not verified
    derived = tmp_path / "derived.junction_evidence.tsv"
    derived.write_text("".join(lines[:-1]))
    taken = write_genome_evidence([SQ, *genome], table, derived, tmp_path, "derived")
    assert taken.evidence_table_check == "not_verified"
    assert taken.junction_table_check == "not_verified"
    # a table without any row is a table: its summary says so, and it is verified
    nothing, _table, _evidence = stages(
        tmp_path / "empty", [record("r", 0, "t", 1, "30M")], [SQ, record("r", 0, "chr1", 41, "30M")]
    )
    assert (nothing.evidence_rows, nothing.evidence_table_check) == (0, "same_as_its_summary")


def test_the_sample_and_the_revision_are_carried(tmp_path, monkeypatch):
    monkeypatch.setenv("RETRODETECTOR_REVISION", "abc123")
    transcript, genome = of_the_gene()
    table = tmp_path / "junctions.tsv"
    table.write_text(JUNCTIONS)
    write_junction_evidence(transcript, table, tmp_path, "tx", sample="line_306")
    evidence = tmp_path / "tx/tx.junction_evidence.tsv"
    summary = write_genome_evidence([SQ, *genome], table, evidence, tmp_path, "g")
    of_evidence, of_genome = summaries(tmp_path)
    assert (of_evidence["sample"], of_evidence["code_revision"]) == ("line_306", "abc123")
    assert (summary.sample, summary.code_revision) == ("line_306", "abc123")
    assert (of_genome["sample"], of_genome["code_revision"]) == ("line_306", "abc123")
    same = write_genome_evidence(
        [SQ, *genome], table, evidence, tmp_path, "same", sample="line_306"
    )
    assert same.sample == "line_306"
    with pytest.raises(GenomeEvidenceError, match="given as 'line_307'.*made for 'line_306'"):
        write_genome_evidence([SQ, *genome], table, evidence, tmp_path, "other", sample="line_307")
    # what the evidence stage said is kept beside what this stage says, and not merged
    assert (summary.evidence_sample, summary.evidence_code_revision) == ("line_306", "abc123")
    monkeypatch.setenv("RETRODETECTOR_REVISION", "def456")
    later = write_genome_evidence([SQ, *genome], table, evidence, tmp_path, "later")
    assert (later.code_revision, later.evidence_code_revision) == ("def456", "abc123")
    # evidence that was made for no named sample, named at this stage only
    write_junction_evidence(transcript, table, tmp_path, "unnamed")
    unnamed = write_genome_evidence(
        [SQ, *genome],
        table,
        tmp_path / "unnamed/unnamed.junction_evidence.tsv",
        tmp_path,
        "named_late",
        sample="line_306",
    )
    assert (unnamed.sample, unnamed.evidence_sample) == ("line_306", "")
    # and evidence without a summary says nothing of either
    alone = tmp_path / "alone.junction_evidence.tsv"
    alone.write_text(evidence.read_text())
    nothing = write_genome_evidence([SQ, *genome], table, alone, tmp_path, "alone")
    assert (nothing.evidence_sample, nothing.evidence_code_revision) == (None, None)
    # without the variable, the revision is that of the checkout that the tests run from
    monkeypatch.delenv("RETRODETECTOR_REVISION")
    from retrodetector.junction_evidence import code_revision

    found = code_revision()
    assert found == "" or len(found.removesuffix("+changes")) == 40
