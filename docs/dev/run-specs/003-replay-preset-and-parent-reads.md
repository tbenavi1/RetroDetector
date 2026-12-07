# Run specification 003: replay on the run 001 alignments, the transcriptome preset, and a look at the reads

For: the HPC implementation agent
Written by: Claude, 6 December 2026
Plan reference: `docs/dev/PLAN.md`, Phase 3 (the parent-read defect) and Phase 5, item 2

## Purpose

Run 001 left the alignments of the public fly HiFi sample on cluster storage. This run reuses them to answer four questions.

1. **Parity.** Does `retrodetector junction-evidence` give the same junction evidence as the legacy script on the full run 001 alignments? A first check on the 532,079 records that the legacy script kept gave identical rows. That check cannot show a record that the legacy script rejects and the new command accepts. The full BAM can.
2. **The parent-read defect in real data.** In run 001, 952 of the 1,501 called junctions belong to genes whose best read cluster is only at the parent gene. For 598 of those 952, the supporting alignments reach a median of 15 bases or fewer past the junction. Do those reads still hold the intron? This step looks at the reads themselves, in their genome alignments.
3. **The transcriptome preset.** The original workflow maps every long-read technology to the transcripts with `minimap2 -x map-ont`. The workflow now uses the preset of the technology, so `map-hifi` for this sample. In simulation, `map-hifi` removed the defect completely. What does it do on real reads, to the suspect junctions and to the others?
4. **Cost.** Wall time and peak memory of `junction-evidence` on 16.8 million records.

This run does not measure accuracy. The groups in question 2 come from the legacy workflow's own clustering, which is a label and not a truth set.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error and report it. Do not patch and continue.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. Do not commit BAM, SAM, or FASTQ files, or the evidence tables. They stay on cluster storage. List their paths and sizes.
4. Do not change or delete anything under the run 001 checkout, `/scratch/rranallo-benavidez/retrodetector-work/RetroDetector`. Read from it only. Write everything for this run under a new directory, for example `/scratch/rranallo-benavidez/retrodetector-work/run003`.

## Code revision

- Repository: `https://github.com/tbenavi1/RetroDetector`, branch `dev`.
- Use a commit of `dev` that contains this specification and the `junction-evidence` command with the `junction_informative` column (pull requests 5 and 9). **Do not start before both are merged.** Record the exact commit.
- Install with `python -m pip install -e .` in a fresh environment with Python 3.10 or later. The scripts in `docs/dev/run-specs/003/` need nothing beyond the standard library.
- minimap2 2.24 and samtools 1.16.1, the versions pinned in `workflow/envs/` and used in run 001. Record what you use.

## Inputs, all from run 001

Paths are under `/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/`. Run report 001, section 10, lists their sizes, and `provenance/counts/merged_bams.sha256` has the checksums of the BAMs. Verify those checksums before you start.

| Name below | Path |
|---|---|
| `TX_BAM` | `results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam` |
| `GENOME_BAM` | `results/BAMS/ncbi_dmel/A4xISO1_F1/genome/long/ncbi_dmel.A4xISO1_F1.genome.long.sorted.bam` |
| `READS` | `Downloads/SRR10238607.fastq.gz` |
| `TX_FASTA` | `results/Transcriptome/ncbi_dmel/ncbi_dmel.multiexontranscriptome.fna.gz` |
| `LEGACY_JUNCTIONS` | `results/Transcriptome/ncbi_dmel/ncbi_dmel.transcriptome.junctions.tsv` |
| `LEGACY_INTRONS` | `results/Transcriptome/ncbi_dmel/ncbi_dmel.transcriptome.introns.tsv` |
| `LEGACY_SPANNED` | `results/Spanned/ncbi_dmel/A4xISO1_F1/long/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.longreads.spannedjunctions.tsv` |
| `SAME`, `DIFF` | `results/AS/ncbi_dmel/A4xISO1_F1/*.genome.best.AS.same` and `*.genome.best.AS.diff` |

`S` below is `docs/dev/run-specs/003` in the checkout.

## Steps

Run every `junction-evidence` and `minimap2` command under `/usr/bin/time -v`, and record wall time and maximum resident set size.

Use Bash, and start every job script with these lines:

```sh
set -euo pipefail
mkdir -p replay compare reach introns presets
```

Most steps are pipelines. With `pipefail`, a failed `samtools` or `minimap2` stops the script instead of handing a shortened stream to the next command. The scripts in `$S` also check their input and stop with an error when it is incomplete, but do not rely on that alone. If you wrap a command differently, check the exit status of every command in each pipeline.

### A. Junction table for the legacy reference

```sh
python $S/legacy_junction_table.py $LEGACY_JUNCTIONS $LEGACY_INTRONS > legacy.junctions.tsv
```

Expected on standard error: `27191 transcripts, 149545 junctions`. I ran this on the run 001 tables and got that.

### B. Replay on the run 001 alignments (map-ont, minimap2 2.24)

```sh
samtools view -h $TX_BAM | retrodetector junction-evidence \
    --junctions legacy.junctions.tsv --outdir replay --prefix ont_run001
python $S/compare_with_legacy.py $LEGACY_SPANNED \
    replay/ont_run001/ont_run001.junction_evidence.tsv compare/ont_run001
```

Expected: `"identical": true`, 673,272 rows on each side, 3,196 junctions with support, and 1,501 junctions with at least 10 reads. If the two differ, do not go on to interpret the rest. Report the counts and the two example files.

Two things to check and report:

- The command line prints how many junctions are uninformative. I expect 0, because the smallest intron in this table is 11 bases or longer.
- The BAM is sorted by coordinate, and the legacy script read the unsorted SAM. The comparison ignores order, so this should not matter. Say so if it does.

### C. Reach of the supporting alignments

```sh
samtools view $TX_BAM | python $S/junction_reach.py \
    replay/ont_run001/ont_run001.junction_evidence.tsv \
    replay/ont_run001/ont_run001.junction_support.tsv \
    reach/ont_run001 --same $SAME --diff $DIFF
```

The SAM records on standard input must be the same records, in the same order, as in step B. The script stops if they are not.

Expected, from my run on the legacy script's subset of the records:

| Group | Called junctions | Median reach of 15 or less | Still called when only reach over 15 counts |
|---|---:|---:|---:|
| `parent_only` | 952 | 598 | 354 |
| `distant` | 542 | 14 | 530 |
| `none` | 7 | 0 | 7 |

Report the table you get. Keep `reach/ont_run001.junctions.tsv` for the report.

### D. Look at the reads: do they hold the intron?

```sh
TABLES="legacy.junctions.tsv replay/ont_run001/ont_run001.junction_evidence.tsv replay/ont_run001/ont_run001.junction_support.tsv"
python $S/intron_in_reads.py names $TABLES introns/ont_run001
samtools view -N introns/ont_run001.read_names.txt $GENOME_BAM | \
    python $S/intron_in_reads.py classify $TABLES introns/ont_run001 \
    --reach reach/ont_run001.junctions.tsv
```

For each called junction, up to 200 supporting reads are looked up in the genome alignments. `names` writes the list of reads. `classify` reads that list, never writes it, and sorts each read into one of six classes. The script's own text defines them. In short:

| Class | The genome alignments of the read show |
|---|---|
| `intron_present` | sequence of the intron, aligned, at the parent gene |
| `intron_deleted` | the parent gene with the intron missing |
| `conflicting` | both of the above, in one alignment or in two |
| `unclear` | an overlap with the intron that fits none of these |
| `mapped_elsewhere` | alignments, none of them over the intron |
| `no_genome_alignment` | nothing. The read has no mapped record in the genome BAM. |

`introns/ont_run001.summary.json` then holds the table to report, under `junctions_by_group_reach_and_majority`: for each group and for a median reach of 15 or less or of more, the number of junctions whose reads are mostly in each class, with `none` for junctions without a majority. "Mostly" means more than half of the reads examined. Every called junction is in exactly one cell. Copy that table into the report as it is, with all seven columns.

Also report `chosen_reads` and `chosen_reads_with_a_mapped_genome_record` from the same file. If more than a few percent of the chosen reads have no mapped genome record, say so before interpreting anything, because those reads say nothing.

What I expect, and what each outcome would and would not mean:

- **`parent_only` with short reach: mostly `intron_present`.** Report that as: "these reads have genome alignments containing sequence from the annotated parent intron, consistent with the proposed artifact." It is not proof for each read. The class does not require the alignment to reach an end of the intron, and the script does not check that the read bases supporting the junction in the transcript alignment are the same bases that lie at the parent gene in the genome alignment. The 20 reads below are where that can be seen directly.
- **`parent_only` with long reach** (about 350 junctions): I do not know. `intron_deleted` would point to reads that lack the intron at the parent gene, for example an intron that is present in one parental strain and absent in the other. `mapped_elsewhere` would point to a copy that the legacy clustering put at the parent. `intron_present` would be consistent with a second artifact that reach does not catch. Give 10 examples of each class that occurs, with gene, transcript, junction, intron coordinates, and the counts.
- **`distant`: mostly `mapped_elsewhere`.** That is what junctions of copies elsewhere in the genome should look like. It shows where the reads aligned. It does not by itself show that a copy exists there.
- **`conflicting`, `unclear`, `none`, and `no_genome_alignment`** support no conclusion about the intron. Report their counts and do not fold them into another class.

Also look at 20 individual reads by hand: 10 from `parent_only` junctions with short reach and 10 from `distant` junctions. For each, give the read name, its transcriptome CIGAR string at the junction, and its genome alignment over the intron (position and CIGAR string, shortened if long). For the 10 `parent_only` reads, also work out which read bases cross the junction in the transcript alignment, and say whether the genome alignment places those same read bases at the parent gene, across an end of the intron. Count clipped bases at the start of each alignment, and mind the strand, when you compare read positions. This is for a human reader to see one example of each kind, and it is the only place in this run where the two alignments of a read are tied together base by base.

### E. Map again with each preset, with mismatches marked

The run 001 alignments have no read sequences (`SEQ` is `*` on secondary records, and `-P` makes every record secondary) and do not mark mismatches. Map the reads to the same transcript FASTA twice more, with `--eqx`, which writes `=` and `X` in the CIGAR string. Nothing else differs from the workflow's command.

```sh
for preset in map-ont map-hifi; do
    minimap2 -x $preset -d tx.$preset.mmi $TX_FASTA
    minimap2 -x $preset --eqx --sam-hit-only -P -t $THREADS -a tx.$preset.mmi $READS \
        | samtools view -F 4 -b -o tx.$preset.eqx.bam -
done
```

Do not sort these BAMs. Steps C and D need the records in the order `junction-evidence` saw them, and an unsorted BAM keeps the order of minimap2's output. Then, for each preset, with prefix `ont_eqx` or `hifi_eqx`:

1. `samtools view -h tx.$preset.eqx.bam | retrodetector junction-evidence --junctions legacy.junctions.tsv --outdir replay --prefix <prefix>`
2. Step C with that evidence table and `samtools view tx.$preset.eqx.bam`, writing `reach/<prefix>`. Keep `--same` and `--diff` from run 001 for both, so that the groups mean the same thing.
3. Step D with that evidence table, the same `GENOME_BAM`, `--reach reach/<prefix>.junctions.tsv`, and the output prefix `introns/<prefix>`.

Then compare the two presets:

```sh
python $S/compare_presets.py reach/ont_eqx.junctions.tsv reach/hifi_eqx.junctions.tsv \
    presets/ont_vs_hifi --names ont_eqx hifi_eqx --final $FINAL
```

`FINAL` is `results/retrogenes/ncbi_dmel/A4xISO1_F1/long/*.retrogenes.final.results.tsv` of run 001. This comparison is a measurement and has no pass or fail. The two presets are expected to differ.

Checks and comparisons to report:

- **Control.** `ont_eqx` against `ont_run001`: `python $S/compare_with_legacy.py $LEGACY_SPANNED replay/ont_eqx/ont_eqx.junction_evidence.tsv compare/ont_eqx`. `--eqx` changes how the CIGAR string is written and should not change which alignments are found. Expected: identical. If not, report how many rows differ and stop interpreting the `--eqx` runs against run 001.
- **Preset.** Report `presets/ont_vs_hifi.json` as it is. It holds, for each preset, the junctions with support, the called junctions, and the genes with a called junction. By group, it holds how many junctions called with `map-ont` are still called with `map-hifi`, and how many are called with `map-hifi` only. It also holds how many of the 96 genes of the run 001 final table have a called junction with each preset. Beside it, report the reach table of step C and the intron table of step D for `hifi_eqx`.
- **What was lost and gained.** `presets/ont_vs_hifi.lost.tsv` and `.gained.tsv` list the junctions called with only one preset. For the `distant` junctions that `map-hifi` loses, give 10 examples with their molecule counts under both presets. These are the possible cost of the change.
- **Mismatches.** From `reach/ont_eqx.junctions.tsv`: for called junctions with a median reach of 15 or less, the distribution of `median_mismatches` and `median_indel_bases`, by group. In simulation, the short stretch past the junction was gapped. I want to know whether a limit on edits in that stretch would separate the two groups in real reads.

`map-ont` took 47 minutes on 31 threads in run 001, while sharing the node. Expect about the same for each mapping here.

### F. Loading a human-sized junction table

`junction-evidence` reads the whole junction table into memory before it reads any alignment. The fly table has 149,545 rows. GENCODE v50 has 4,441,212. Measure the loading step alone on the GENCODE table that run 002 left on scratch:

```sh
/usr/bin/time -v python -c "
from retrodetector.junction_evidence import load_junctions
table = load_junctions('/scratch/rranallo-benavidez/retrodetector-work/run002/work/out/E/E.junctions.tsv')
print(len(table), sum(len(t.junctions) for t in table.values()))
"
```

Expected output: `617543 4441212`. Report the wall time and the maximum resident set size. On a made-up table of the same size I measured 0.93 GiB and 13 seconds, after a change that brought it down from 1.68 GiB. The real table can differ somewhat.

### G. The same dry run as run 001, with the flag it lacked

Run report 001 found that the repeat dry run of specification 001 planned all 62 jobs again because the command had no `--use-conda`. That specification is now corrected. Nothing to run here. This item only records that the correction came from your report.

## Known limits of this run

- The groups `parent_only` and `distant` are the legacy workflow's own output on `map-ont` alignments. They are labels for comparison, not truth.
- `intron_in_reads.py` calls a read `intron_present` when it holds the intron at the parent gene. A read long enough to hold both a nearby copy and the parent gene is counted the same way, or as `conflicting`. These reads are 24 kb, so this can happen for copies within about that distance of the parent. Look at such cases one by one before drawing conclusions from them.
- `GENOME_BAM` holds mapped records only. A read without one is counted as `no_genome_alignment`, apart from `mapped_elsewhere`, and says nothing.
- `mapped_elsewhere` is a statement about alignments. A read can align away from the parent for reasons other than a copy, for example a paralog.
- `intron_present` is also a statement about alignments: some genome alignment of the read contains intron sequence at the parent gene. Step D does not tie that alignment to the read bases that support the junction, except for the 10 reads examined by hand.
- One sample, one technology, one aligner version.

## Deliverables

Open a pull request against `dev` from a branch named `hpc/003-replay-preset-and-parent-reads` that adds `docs/dev/run-reports/003/` containing:

1. `003-report.md` with:
   - the commit, tool versions, and the checksum check of the inputs
   - the exact commands, the Slurm scripts, and every deviation from this specification
   - wall time and peak memory of each `junction-evidence`, `minimap2`, and analysis step
   - the results of steps A to F, including the tables asked for above
   - the 20 reads of step D
   - anything surprising
2. The three `junction_evidence.summary.json` files: `ont_run001`, `ont_eqx`, and `hifi_eqx`.
3. The two comparisons with the legacy output, `compare/ont_run001.json` and `compare/ont_eqx.json`. Both are expected to say `"identical": true`. There is no such file for `hifi_eqx`, because a different preset is expected to differ from the legacy output.
4. The preset comparison: `presets/ont_vs_hifi.json`, `.lost.tsv`, and `.gained.tsv`.
5. The three `reach/*.summary.json` and three `introns/*.summary.json` files, and the `*.junctions.tsv` files beside them. Each should be well under 1 MB. Skip any file over 5 MB and report its size, line count, and checksum.
6. The paths and sizes of the files left on cluster storage.

The pull request must not change any tracked file outside `docs/dev/run-reports/003/`.
