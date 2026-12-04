"""Small serial regressions for the scripts used by the workflow rules."""

import gzip
import io
import os
from pathlib import Path
import runpy
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch


SCRIPTS = Path(__file__).resolve().parents[1] / "workflow" / "scripts"


def sam(name, ref, pos, cigar, flag=0, mate="*", pnext=0, tlen=0, tags=()):
    fields = [name, flag, ref, pos, 60, cigar, mate, pnext, tlen, "*", "*", *tags]
    return "\t".join(map(str, fields)) + "\n"


class EvidenceTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def file(self, name, contents=""):
        path = self.root / name
        path.write_text(contents)
        return path

    def run_rule(self, script, inputs, outputs, **kwargs):
        job = SimpleNamespace(input=inputs, output=outputs, **kwargs)
        runpy.run_path(str(SCRIPTS / script), init_globals={"snakemake": job})

    def run_filter(self, script, args, records):
        path = str(SCRIPTS / script)
        with patch.object(sys, "argv", [path, *map(str, args)]), patch.object(sys, "stdin", io.StringIO(records)):
            runpy.run_path(path)

    def test_long_junction_needs_both_full_overhangs(self):
        junctions = self.file("junctions", "gene\ttx\t20\n")
        outputs = [self.root / name for name in ("alignments", "details", "evidence", "flanks")]
        records = (sam("exact", "tx", 11, "20M") + sam("short_right", "tx", 11, "19M")
                   + sam("short_left", "tx", 12, "20M"))
        self.run_filter("find_retrogene_alignments_long.py", [10, 0, junctions, *outputs], records)
        self.assertEqual(outputs[2].read_text(), "gene\ttx\t20\texact\n")

    def test_short_fragment_respects_parent_read_names_and_mate_order(self):
        junctions = self.file("junctions", "gene\ttx\t100\n")
        introns = self.file("introns", "gene\ttx\t100\t800\n")
        parent = self.file("parent", "gene\ttx\tparent_fragment\n")
        evidence = self.root / "evidence"
        args = [10, 0, 30, 215, 485, junctions, introns, parent, self.root / "alignments", evidence]

        def pair(name, reverse_order):
            left = sam(name, "tx", 1, "50M", 99, "=", 251, 300, ["MC:Z:50M"])
            right = sam(name, "tx", 251, "50M", 147, "=", 1, -300, ["MC:Z:50M"])
            return right + left if reverse_order else left + right

        records = pair("parent_fragment", False) + pair("left_first", False) + pair("right_first", True)
        self.run_filter("find_retrogene_alignments_short.py", args, records)
        self.assertEqual(evidence.read_text().splitlines(), [
            "gene\ttx\t100\tleft_first\tnon-overlapping\t1100",
            "gene\ttx\t100\tright_first\tnon-overlapping\t1100",
        ])

    def test_short_summary_applies_configured_threshold_to_distinct_names(self):
        junctions = self.file("junctions", "gene\ttx\t100\t200\n")
        evidence = self.file("evidence", "gene tx 100 a overlapping .\n" * 2
                             + "gene tx 200 a overlapping .\ngene tx 200 b overlapping .\n")
        outputs = [self.root / str(i) for i in range(6)]
        params = SimpleNamespace(read_support=2, junction_strong_short_read_support_threshold=1,
                                 short_read_strong_spanning_alignment_expected_genomic_insertion_size_threshold=1000)
        self.run_rule("summarize_spanned_junctions_short.py", [junctions, evidence], outputs, params=params)
        self.assertEqual(outputs[1].read_text(), "gene\ttx\t2\t1\n")

    def test_anchor_uses_named_alignment_score(self):
        transcript = self.file("tx", "gene\t" + sam("r", "tx", 1, "20M"))
        genome = self.file("genome", "".join("gene\t" + sam("r", "chr", 100, "20M", tags=tags)
                           for tags in (["AS:i:42", "NM:i:2"], ["NM:i:1", "AS:i:43"], ["NM:i:0", "ms:i:12"])))
        output = self.root / "anchors"
        self.run_rule("analyze_anchors.py", [transcript, genome], [output])
        self.assertEqual([row.split("\t")[11] for row in output.read_text().splitlines()], ["42", "43"])

    def test_nested_interval_preserves_cluster_extent(self):
        intervals = [(1, 5000), (2, 10), (4900, 5010), (6011, 6020)]
        records = "".join(f"gene tx r{i} 1 20 tx 1 20 chr {start} {end} 10 forward\n"
                          for i, (start, end) in enumerate(intervals))
        output = self.root / "clusters"
        self.run_rule("cluster_anchors.py", [self.file("intervals", records)], [output])
        self.assertEqual([row.split("\t")[2:4] for row in output.read_text().splitlines()],
                         [["chr:1-5010", "30"], ["chr:6011-6020", "10"]])

    def test_final_transcript_length_is_recorded_at_end_of_file(self):
        transcriptome = self.root / "tx.gz"
        with gzip.open(transcriptome, "wt") as handle:
            handle.write(">unused\nNNN\n>last\nNNN\nNN\n")
        inputs = [self.file("coords", "gene last chr1 1 15\n"), transcriptome,
                  self.file("candidates", "gene last:1-5 chr2:1-5 forward r\n")]
        outputs = [self.root / name for name in ("final", "duplicate", "low")]
        wildcards = SimpleNamespace(ref="ref", sample="sample", junction_overhang=10, max_insertions=0)
        # The rule currently looks up its consensus and needle files relative to its working directory.
        consensus = self.root / "results/retrogenes/ref/sample/long/consensus"
        consensus.mkdir(parents=True)
        prefix = "ref.sample.junctover10.insertthresh0.totalsupport1.retrogene.gene.chr2.1-5"
        (consensus / (prefix + ".consensus.fasta")).write_text(">call\nNNNNN\n")
        (consensus / (prefix + ".needle")).write_text("\n" * 23 + "# Identity: 5/5 (100.0%)\n")
        previous = Path.cwd()
        try:
            os.chdir(self.root)
            self.run_rule("final_results.py", inputs, outputs, params=SimpleNamespace(read_support=1),
                          config={}, wildcards=wildcards)
        finally:
            os.chdir(previous)
        self.assertEqual(outputs[0].read_text().split()[5:], ["5", "100.0", "100.0", "1"])

    def test_movement_with_no_interchromosomal_counts(self):
        same_chrom = self.file("calls", "gene 2L:1-10 2R:7-16\n")
        output = self.root / "movement"
        self.run_rule("chrom_movement.py", [same_chrom], [output])
        self.assertEqual(output.read_text().count("0 (NA)"), 4)


if __name__ == "__main__":
    unittest.main()
