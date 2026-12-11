This section was written on 10 December 2026 after job 41689442 had ended and before steps F, G, and H were submitted. At that time `panel/` in the run directory was empty, and I had seen no result of this project beside the panel. The job script of steps F to H writes the SHA-256 of this text, as it stood, into its log before the first comparison (`provenance/run-logs/panel.freeze-record.sha256`). **[ran]**

Steps 0 to D had all passed (section 3). **[ran]**

**The commit** (`logs/commit.txt`, as written by step E at 2026-12-10T16:59:52-07:00): **[ran]**

```
f0255b45516376c279d43e4085a55defdcf254f9
```

**The rule, the script, and the panel** (`logs/rule.sha256`): **[ran]**

```
92520782a03357ada52b97a3fc8234c3d3ba26ac6203c15de32654418601c128  /scratch/rranallo-benavidez/retrodetector-work/run007/RetroDetector/docs/dev/truth-sets/bai_panel_match.py
938bffbdfc1e3aadfbe9b59aefd202197b6bd70a7435d061c575bac126a31d89  /scratch/rranallo-benavidez/retrodetector-work/run007/RetroDetector/docs/dev/truth-sets/bai-panel-matching.md
9da285ca0ae37e9c032ad00f9fc47a1b8716ef71e20c281299f04ebeb692eb0c  /scratch/rranallo-benavidez/retrodetector-work/run007/RetroDetector/docs/dev/truth-sets/bai-panel-curation/SHA256SUMS
```

- The script `bai_panel_match.py`: `92520782a03357ada52b97a3fc8234c3d3ba26ac6203c15de32654418601c128`. **[ran]**
- The rule `bai-panel-matching.md`: `938bffbdfc1e3aadfbe9b59aefd202197b6bd70a7435d061c575bac126a31d89`. **[ran]**
- The panel's `SHA256SUMS`: `9da285ca0ae37e9c032ad00f9fc47a1b8716ef71e20c281299f04ebeb692eb0c`, which is the digest that the specification names. The job checked it and printed `the digest of the panel's SHA256SUMS is the one that the specification names`. **[ran]**
- **The version of the rule is 1** (`RULE_VERSION = 1` in the script, and "version 1" in the rule). The tolerance is 10 bases (`TOLERANCE = 10`). **[read]**
- The first paragraph of `bai-panel-matching.md` at this commit still gives its status as "version 1, proposed, to be approved and then frozen". The notes for this run, of 10 December 2026, say that the rule is fixed as version 1 and that everything they refer to is merged into `dev`, and pull request 30, which holds the rule, is merged as this commit. I went by the notes. **[read]**

**The tables that are set beside the panel, and the inputs of the three comparisons** (`logs/compared.sha256`): **[ran]**

```
75b8d2d30ba0b82b285011dbe2cbb375655c00f11c26d0c9ff8b1dc0dcc4e508  rows/k11_w3.ref.junctions.tsv
2f77a939bf063681fcd201debde8607f4d04d26054d179363476068518e96929  rows/k13_w5.ref.junctions.tsv
0b88984e17d74b1bcc4b03bba20c47e2cac847e194e0f8b3ee40f783c0ebbdca  rows/k11_w3.ref.per_junction.tsv
da0d4fb7ced504f29836a9473e3a779966d7479814e6c0c3400f7aacb98cc925  rows/k13_w5.ref.per_junction.tsv
8a0bf6e0c0ce4ed945c68f258008108bc46d378c41982c6bb931edcf3b32d45e  places/k11_w3.ref.places.tsv
efc0f49d372752e0e6ea49ceb9107bea0798b5ad25fdabd26b8894315de9b8a9  places/k13_w5.ref.places.tsv
04fb83fb1bc4ee18932aadf491adadb3804526f30e798827b0a2955d0385a2a6  alleles/k11_w3/ref.at_iso1.alleles.tsv
369dcc4fa42aaf944b882cec35951eafb6205960e7a6bbdd60c6a6d19c4a9985  alleles/k11_w3/ref.at_a4.alleles.tsv
7ebd14cae1bd855eab23d2786b9c3b27b30afdfac1ae89f1f0d9f2974fa02cf5  alleles/k11_w3/ref.at_a4old.alleles.tsv
aa16733c2303298acc5fed2fbd77faaa482f9f255e1e1e27046644f047ad77f2  alleles/k13_w5/ref.at_iso1.alleles.tsv
266ea2f2ab87a7496b0032942666b3b2720d1fbce7b6b5fad4f7a113366cb6a0  alleles/k13_w5/ref.at_a4.alleles.tsv
e2f84b21145166cec6a95f76d5b396ae987017fc0913c89375c50a1bd9ad98b4  alleles/k13_w5/ref.at_a4old.alleles.tsv
cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1  /scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv
0edcd690d6a08259f162f2102668e0e525e650b7964f72b2c80ffaf58dc5aabd  /scratch/rranallo-benavidez/retrodetector-work/run003/work/replay/ont_run001/ont_run001.junction_support.tsv
4cd03d5ebe08e2aa2dac8d51bc597617fb5c84e74a54aef55d2e3ab42f79982a  /scratch/rranallo-benavidez/retrodetector-work/run003/work/legacy.junctions.tsv
39682980353f7f49a5622caa950221fed5b1726c57e5bb13855362c3ad98a04b  /scratch/rranallo-benavidez/retrodetector-work/run007/RetroDetector/docs/dev/run-reports/001/result-files/retrogenes/ncbi_dmel/A4xISO1_F1/long/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.retrogenes.final.results.tsv
```

**What is scored, with its revision and settings.**

1. **The assembly truth method.** `assembly_junctions.py` and `locus_alleles.py` at commit `f0255b45516376c279d43e4085a55defdcf254f9`, with their defaults, on the alignments of the transcripts to Release 6 that run 004 kept (`run004/work/aln/k11_w3.ref.bam` and `k13_w5.ref.bam`, verified in step A). From `rows/k11_w3.ref.summary.json`: `short_exon` 22, `short_terminal_exon` 20, `flank` 30, `max_gap` 10, `min_aligned` 20, `max_shift` 10, `min_flank_identity` 0.6. The summary of `k13_w5` has the same seven values. The places tables were made with `flank=500 margin=150 min_flank=300`, as their first line says. **[ran]**
2. **The detector.** The support table that run 003 made from the alignments of run 001 with `retrodetector junction-evidence`. Run report 003, section 2 ("Code, environment, and inputs"): "Commit: `e1df1d6d6d3020bc7096a7832330765f943e1287` of `dev`", and "Python 3.12.16, `retrodetector 0.2.0.dev0`". Section 6 ("Step B: replay on the run 001 alignments"): "`junction-evidence` printed: `Read 16783462 alignment records. 532079 records from 60986 molecules cross a junction. Junctions with at least 10 supporting molecules: 1501, in 462 genes.`" The settings are in `summaries/ont_run001.junction_evidence.summary.json` of that report: `"junction_overhang": 10`, `"max_insertions": 10`, `"min_support": 10`, `"count_uninformative_junctions": false`. The alignments are those of run 001: minimap2 2.24 with `-x map-ont --sam-hit-only -P` for the transcripts (run report 001, section 11). **[read]**
3. **The legacy workflow.** The final table of run 001. Run report 001, section 2 ("Code, environment, and commands"): "Checkout: `https://github.com/tbenavi1/RetroDetector` at commit `4785bbe0e83d36586e4322ad0135c8acb5015ddf`, detached." Section 1 ("Summary"): "The legacy workflow completed: 62 of 62 jobs, Snakemake exit status 0, no failed or retried job. No tracked file was modified, and `config/config.yaml` was used as shipped." Section 8: "1,501 of those pairs have at least 10 distinct supporting reads, the `read_support` value." `config/config.yaml` at that commit has `read_support: 10`, `junction_overhang: 10`, and `max_insertions: 10`, and the name of the table carries them as `junctover10.insertthresh10.totalsupport10`. **[read]**

**The endpoints and denominators,** copied from the freeze record of `docs/dev/truth-sets/bai-panel-matching.md` at this commit: **[read]**

| What | Fixed as |
|---|---|
| Rule and script | Version 1. Their SHA-256 digests are taken from the approved commit and written into the report of run 007 before the first comparison, with the digest of the panel's `SHA256SUMS`. |
| Truth method, what is scored | `assembly_junctions.py` and `locus_alleles.py` at the commit of run 007, with their defaults (short exons 22 and 20), on the alignments of run 004 to Release 6. |
| Truth method, endpoint | **Primary:** `found_by_a_junction` among the 65 verified entries. **Secondary:** `place_of_the_parent` among the same 65. |
| The two seed settings | Both are reported in full, side by side, `k11_w3` first. **The headline is `k11_w3`**, the only setting that got a full run under the rules of run 004. No setting is chosen from this comparison. Every entry for which the two settings differ is listed. |
| Detector, what is scored | The support table that run 003 made from the alignments of run 001 with `retrodetector junction-evidence`, at the commit and settings that run report 003 records (minimum of 10 molecules). The report of run 007 quotes them. |
| Detector, endpoint | `parent_detected` among the 65 verified entries, with the number that the junction table could not assess. An upper bound, labeled so. |
| Legacy workflow, what is scored | The final table of run 001, at the commit and settings of run report 001. |
| Legacy workflow, endpoint | `call_at_the_retrogene_of_the_parent` among the 65 verified entries. |
| Denominators | The 65 verified entries for every headline. Beside each: the 62 of the strict reading, and the 13 ambiguous entries apart. The 19 entries that are not assessable are in no denominator. |
| Later results | The genome evidence stage (run 006) is scored later, as a separately versioned result with its own revision. It is not part of the first comparison. |

**How the two seed settings are reported.** Both in full, `k11_w3` first and as the headline, and `k13_w5` beside it. Every entry for which the two differ in `found_by_a_junction` or in `place_at_the_retrogene` is listed. No setting is chosen from the comparison. **[read]** (the specification and the rule)

**What this run will not do after the comparison.** Each of the comparisons of steps F, G, and H is run once. Whatever the numbers are, they are reported as they come out, with this record. No comparison is run again with other inputs, no file of the panel and no line of `bai_panel_match.py` is changed, and no single entry is looked at by hand. The numbers for the detector are development-panel recovery and support no held-out claim. **[read]** (the specification)
