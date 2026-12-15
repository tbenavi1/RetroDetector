# Run specification 018: the sequences of the lost molecules at the 13 frozen sites

For: the HPC implementation agent
Written by: Claude, 15 December 2026
Plan reference: `docs/dev/PLAN.md`, Section 3 (the junction check counts reference span), run reports 015, 016, and 017, and the reviews of pull requests 62 and 66 (12 and 13 December 2026)

**Status: a draft for the review of its design. It is not to be run.** Second version, of 15 December 2026, after the first review of the design: the bases of a read now come from a ninth input, the signatures of run 016 are kept apart from what the window shows, and the six open points are settled as the review agent decided them. The script, its tests on made-up reads, and the command blocks of the steps are not written yet. They follow in the same pull request, so that the script is built on definitions that stand. Nothing of a sequence has been opened.

## Purpose

Runs 015 to 017 counted, on the long reads of run 001, what a stricter rule at the junction takes away: a record must then have a stretch without a gap of five bases on each side of the junction (`gapless_5`). At many introns nearly all molecules are lost with one and the same break: an inserted or a missing stretch of one to three bases within five bases of the junction. Run 017 counted those molecules once each and applied a draw, and the review agent froze 13 sites from it.

**The counts cannot say what such a break is.** A recurrent interruption can be a boundary that lies a few bases from the annotated one, a copy with a difference of its own, a place where the aligner could have written the gap elsewhere, or an error of reading. This run looks, for the first time, at the bases: for a fixed sample of the lost molecules at each of the 13 sites it sets the read beside the transcript and the genome at the junction, and says what each break is consistent with.

**The run describes and decides nothing.** It measures no accuracy, changes no call, and chooses no rule. The 13 sites are an exploratory selection in six strata, with quotas that the review agent set, so nothing here is a frequency among all sites. The list of sites, the sample of molecules, the windows, and the classes are fixed before a sequence is opened, and they stay as they are whatever the sequences show.

## What is fixed beforehand

### The sample, and the 13 sites

The long reads of A4xISO1_F1 (`SRR10238607`), as run 001 aligned them to the transcripts. **The pairs of ISO1 are no part of this run.**

The 13 sites are the lines of `docs/dev/run-specs/018/frozen_draw.tsv`, which is the frozen draw of run 017 as the review agent accepted it on 13 December 2026 (SHA-256 `352963ef1fad976d907f06fd7927a86bcb4a63b194c038c923e01ddac3a1fca0`): the 13 taken lines of `long/shared.draw.tsv` of run report 017, in the order in which they were taken. Each site has its own rule to start from. All end at `gapless_5`. "Nominated" is `aligned_5_and_boundary_aligned`.

| Site | Stratum | Gene | Intron | From | Count from | Count to | Lost | Top break of run 016 | Lost with it | Retained slots |
|---:|---|---|---|---|---:|---:|---:|---|---:|---:|
| 1 | cluster | `CG46509` | `NC_004354.4:22173001-22173073` | `gapless_1` | 61 | 0 | 61 | left I3, run 2 | 61 | 0 |
| 2 | insertion | `CG8331` | `NT_033778.4:14170723-14172289` | `gapless_1` | 229 | 8 | 221 | right I1, run 2 | 221 | 3 |
| 3 | insertion | `CG4766` | `NC_004354.4:5998823-5998946` | `gapless_1` | 133 | 0 | 133 | right I1, run 3 | 133 | 0 |
| 4 | insertion | `CG4021` | `NT_033778.4:21774168-21774250` | `gapless_1` | 102 | 2 | 100 | right I1, run 2 | 99 | 2 |
| 5 | deletion | `CG17632` | `NT_033778.4:23529627-23537148` | `gapless_1` | 97 | 2 | 95 | left D1, run 1 | 95 | 2 |
| 6 | deletion | `CG7589` | `NT_037436.4:17473447-17473691` | `gapless_1` | 166 | 0 | 166 | right D3, run 1 | 166 | 0 |
| 7 | deletion | `CG33556` | `NT_037436.4:7095401-7111063` | `gapless_1` | 71 | 0 | 71 | left D1, run 1 | 71 | 0 |
| 8 | junction | `CG7900` | `NT_033777.3:8101814-8104845` | nominated | 94 | 0 | 94 | junction I1, run 0 | 94 | 0 |
| 9 | junction | `CG32443` | `NT_037436.4:21306199-21315305` | nominated | 201 | 1 | 200 | junction I1, run 0 | 199 | 1 |
| 10 | lower_share | `CG46275` | `NC_004354.4:20198132-20198198` | `gapless_1` | 32 | 1 | 31 | left I2, run 2 | 14 | 1 |
| 11 | lower_share | `CG5887` | `NT_033777.3:12446315-12446375` | `gapless_1` | 11 | 0 | 11 | left I1, run 2 | 9 | 0 |
| 12 | retained | `CG10327` | `NT_033778.4:23860516-23860570` | `gapless_1` | 157 | 146 | 11 | left D1, run 1 | 10 | 3 |
| 13 | retained | `CG32602` | `NC_004354.4:14281416-14281530` | `gapless_1` | 160 | 82 | 78 | left I1, run 2 | 78 | 3 |

The 11 sites that start at `gapless_1` lose 978 molecules, and the two that start at the nominated condition lose 294. No two of the 13 share a lost molecule (run 017).

### The pools of a site

A molecule is a read group and a read name. The counts are those of `docs/dev/benchmarks/aligned_at_junction.py` and `shared_loss.py`, from the records table of run 015 and the two tables of the genome stage of run 009, as run 017 read them (`--gapless 1 3 5`, the default allowances, and ten molecules for a call).

- **`lost`:** the molecules that count at the intron under the rule of the site to start from and not under `gapless_5`.
- **`retained`:** the molecules that count there under `gapless_5`.

**The first step makes both pools for every site and ends the job unless the three counts of each site are those of the table above,** unless the `lost` pools of the 13 sites share no molecule, and unless the molecules of each `lost` pool that have the top signature of the site (see "The signatures of run 016") are as many as the frozen draw says (`with_top`, which is 78 of 78 at site 13). Nothing is sampled from a pool that is not the pool of run 017.

### The sampling

For each site and pool, the molecules are ranked by the ascending SHA-256 of the UTF-8 bytes of a compact JSON array (no spaces between its elements, every field a string with the exact value of the table):

```text
["RetroDetector/run018/v1","long",from,to,gene_id,contig,intron_start,intron_end,pool,read_group,read_name]
```

Equal digests are ordered by read group and then by read name. The long reads have one read group, the empty one, so that field is the empty string. **A fixed example, with a made-up read name:** the array

```text
["RetroDetector/run018/v1","long","gapless_1","gapless_5","CG46509","NC_004354.4","22173001","22173073","lost","","made-up-read-1"]
```

has the SHA-256 `fe9fb1bb7f8f44b50b7802411244bf1b6ffc4048c53fc9929d6d4b3d61f50712`. The script is tested against it.

- **Ten `lost` molecules of each site,** the first ten of its ranking, without replacement: 130 in all. The smallest pool has 11.
- **Up to three `retained` molecules of each site,** the first three of its ranking, for comparison: 15 slots over seven sites, as the table above has them.

**A molecule that is drawn is kept, whatever its records turn out to be.** Evidence that is missing for it is recorded as missing, and no other molecule is drawn in its place. A molecule that holds more than one slot is reported as such. The recipe is fixed here, before anything is opened, and the script has it as constants.

Each drawn molecule gets a slot name that says nothing of the read: the site, the pool, and the rank, as in `S03-L07` and `S12-R02`. **The digests of the ranking are written into no returned table,** since a digest of a read name can be made again from the public reads. Slots and distinct molecules are counted apart: 145 slots at the 13 sites, and as many molecules as hold them.

### The linked second comparison: `CG32708`

Site 1 stands for a cluster of 21 introns. Across the 21 introns there were 61 distinct lost molecules in eight overlapping sets. Fourteen introns lost the same 61. No molecule was lost at all 21 (run 017). A 22nd intron about 13 Mb away on the same contig, `CG32708` at `NC_004354.4:9086319-9086396`, loses 823 molecules from `gapless_1` to `gapless_5`, and all 61 of site 1 are among them.

**The first step checks this on the pools themselves before anything is sampled:** every one of the 61 lost molecules of site 1 is among the 823 of `CG32708`, which leaves 762. The pool `exclusive` is those 762: lost at `CG32708` and not at site 1. Run 017 counted 762 molecules of `CG32708` that are lost at no other intron that `gapless_1` calls, and the step ends unless the two numbers agree.

- **The ten `lost` molecules of site 1 are looked at a second time, at their records at `CG32708`.** They are the same ten molecules, keep their slot names, and are counted once.
- **Ten molecules of the pool `exclusive`** (lost at `CG32708` and not at site 1) are drawn with the same recipe, with the gene and the intron of `CG32708` and `exclusive` as the pool, as slots `X-01` to `X-10`. Only these ten slots are new.

**This comparison is apart from the 13 sites and enters none of their totals.** Its step runs after the tables of the 13 sites are written and their checksums are recorded, and its tables are files of their own. The tables of the 13 sites are made the same, byte for byte, when that step is left out, and a test shows it.

### Where the bases of a read come from

**The alignments to the transcripts cannot supply them.** Run 001 mapped with minimap2 2.24 with `-P` and without `-Y`, and its file of alignments to the transcripts has no primary record: of the 532,079 records that support a junction in run 006, 531,461 are secondary and 618 supplementary (read, from run reports 001 and 006). A secondary record of that mapping has no bases (inferred by the review agent from the output code of minimap2), and a CIGAR string alone gives no mismatch and no inserted base.

**So the placements come from the alignments to the transcripts, and the bases from one other file, and from nowhere else:** `genome/supporting.sam` of run 006, the records of the genome for the reads of the evidence table. It has a primary record for 60,985 of the 60,986 read names, and no primary record with a hard clip (ran, run report 006). **It is read for the bases of the drawn molecules alone, after the draw. Nothing of its placements is used.**

For a drawn molecule:

- **The donor** is its primary record in that file, by read group and read name. It must be the only primary record of that name, and its bases must be the whole read: the bases of the record are as many as its CIGAR string asks for, with no hard clip.
- **The read as it was sequenced** is the bases of the donor, turned back when the donor lies on the reverse strand of the genome (flag 16).
- **For a record on a transcript,** the read is turned as that record lies (flag 16 of that record), and the CIGAR string of that record is laid over it from its first base, with soft and hard clips both counted as bases of the read. The CIGAR string must ask for exactly as many bases as the read has.
- **Where a record on a transcript has bases of its own,** they must be the bases that this gives for it.
- **A molecule without a donor has no bases.** Its slot is kept, its records are described as far as a CIGAR string goes, and everything that needs a base is `unavailable` for it. No other molecule is drawn.
- **A contradiction ends the job:** a second primary record, a length that does not fit, a hard clip on the donor, or bases on a transcript record that differ.

The report says how many slots had a donor and how many had none. Nothing is mapped again.

### The window, and what is public

For a record at a junction of a transcript, the window is the 15 transcript bases before the junction and the 15 after it, in the orientation of the transcript. Offsets are counted from the junction: -15 to -1 on the left, and +1 to +15 on the right.

**The strand and the ends of the exons are established from the reference files, and checked.** The table of junctions of run 001 has no strand. The header of each transcript in the FASTA file of run 001 has its location on the genome, and the strand and the exons are read from it. For every transcript of a site the script checks that the bases of the transcript on both sides of the junction are the bases of the two exons in the genome, in the order of the transcript, and that the intron between them is the intron of the site. It ends the job where that does not hold. **Where an exon beside the junction is shorter than 15 bases,** another junction lies inside the window. The script says so for the site and gives its offset, and a gap that could be that junction is `indeterminate`.

**Public, and in one returned table, `reference_windows.tsv`,** once for each site and each transcript that carries its intron: the accession and version of the transcript, the position of the junction, the 30 bases of the window, the strand of the gene, the accession and version of the contig, and, in the orientation of the transcript, the first 15 and the last 15 bases of the intron in the genome with their coordinates. These are reference sequences, in columns that are named for them, and the script checks each value against the reference file before it writes it. **They are the only stretches of bases in the folder of the report.** The check of the folder for stretches of bases leaves out those columns of that one table and nothing else, and it reads the logs of the job too.

**Private, on project storage, and opened by nobody but the script:** the bases of a read, the read names, the digests of the ranking, and the table that says which read holds which slot. No returned table has a base of a read, an inserted stretch as bases, a read name, or a key from which a read could be found.

### The signatures of run 016, kept as run 016 has them

**What made a molecule be lost is said by the signatures of run 016, and by nothing that this run adds.** A row of the records table has, for a flank of five: read bases inserted between the two bases that meet at the junction (`junction`, at a run of zero), and each side whose stretch without a gap is shorter than five, with what ends it (an insertion or a deletion), its length in full, and the length of the stretch (`breaks_of` in `aligned_at_junction.py`). A row can have up to three.

- **The signatures of a molecule at a site** are those of all its rows that count there under the rule of the site to start from. A molecule is counted once for a signature, and it can have several, so the counts of the signatures of a pool can add up to more than the pool. At site 13 all 78 lost molecules have the top signature and 43 of them have another one as well (run 016).
- **The top signature of a site** is the one of the frozen draw.
- **A retained molecule** has a row that passes `gapless_5`, which has no signature. Its other rows at the site that fail are reported apart.

The complete pools are counted by signature from the records table, which needs no base.

### What the window shows, as context

Every record of a drawn molecule at the intron of its slot, on every transcript that carries the intron, is walked along its CIGAR string in the window. Recorded, by offset:

- a **mismatch,** at its offset, where the bases of the read are available,
- an **insertion,** between two offsets, with its length,
- a **deletion,** with its first and last offset, and a **skip** (`N`) the same way, kept apart from a deletion,
- an **end** of the alignment inside the window, with the number of bases clipped there and whether they are clipped softly or hard.

A gap that reaches beyond the window keeps the full length of its CIGAR operation, and its end outside the window is marked as cut off. **A gap six bases from the junction is in the window and explains no loss at a flank of five.** What the window shows is context for the signatures, and is counted in no statistic of a site.

### What a break is compatible with

For each signature of a record, the gap that it names is examined. **A gap is moved only across exact matches, with the read and the reference left as they are and every other edit of the record held where it is.** The range of places that this gives is the gap's range, and the gap **can lie at the junction** when the junction is in that range, or, for the signature `junction`, when it is there already.

- **An insertion that can lie at the junction** is written as it would stand there, which can turn its bases around their own repeat, and is then set beside each end of the intron in the orientation of the transcript: the last bases of the intron, which a boundary further into the intron on that side would leave before the exon, and the first bases of the intron. `intron_end`, `intron_start`, both, or neither.
- **A deletion that can lie at the junction** is compatible with a boundary inside an exon only where one of its equal placements takes away exactly the last bases of the exon before the junction, or exactly the first bases of the exon after it. A deletion that takes bases of both exons is not.
- **Repeats are recorded apart, also for a gap that is compatible with a boundary.** A run of one base counts from three bases, and a repeat of a unit of two or three bases counts from two whole copies, in the transcript, before the gap is applied.
- **The compatible sides are all recorded.** Where both hold, both are written.

Each signature of a record gets the first class that holds. **A class names what the bases are compatible with. It is no finding of what happened.**

| Class | When | Other readings that it does not rule out |
|---|---|---|
| `compatible_with_a_boundary_inside_the_intron` | an insertion that can lie at the junction, whose bases there are bases of an end of the intron | a copy that kept those bases for another reason, and chance for one or two bases |
| `compatible_with_a_boundary_inside_an_exon` | a deletion with a placement that takes away exactly the end of one exon at the junction | a deletion of the copy's own, and an error of reading |
| `in_a_repeat_only` | a gap that is compatible with no boundary and that lengthens or shortens a run or a repeat | a true difference of the copy inside the repeat |
| `another_gap` | any other insertion or deletion | |
| `indeterminate` | bases or context are missing that could change the class: no donor, a gap cut off by the end of the alignment or of the window, or another junction inside the window | |

**Coverage is recorded by itself, for each side:** whether the alignment covers the whole 15 bases. A gap that is followed by a clip was still seen and has its class. A side is said to have no gap only where the whole side was assessed.

### One line for a slot

A slot is one line, with its records linked to it in a table of their own.

- **A record is identified** by its number in the alignments and checked against the evidence table by its read group, read name, flag, transcript, and first base. The gene and the intron of a record are those that the genome stage of run 009 joined to it, and no other.
- **Alignments and evidence rows are counted apart:** one alignment can have rows at several junctions.
- **Where the records of a slot disagree,** the slot is `mixed`, and each record keeps its own values.
- **Beyond the site:** how many alignments and rows the molecule has, at how many introns of the gene of the site, and at how many other genes, and the categories that the genome stage of run 009 gave its rows at the site.
- **As context, and apart:** the other alignments that the aligner names in a tag of its records (`SA`). Mentions of one place are counted once. Each is said to match a record that is in the alignments or to match none, by transcript, strand, and first base, since the CIGAR string of a tag is shortened by the aligner. A place that a tag names is no placement and is counted in nothing else.

### The summaries, and the one statistic of a site

- **For each site:** its ten lost slots by signature and by class, its retained slots apart, and the complete pools by signature beside the sample.
- **Nine of ten, defined here and before anything is opened.** For a site, count the lost slots that have the top signature of the frozen draw and whose records with that signature, as far as they can be assessed, all have one and the same class. **The denominator is always ten.** A slot whose records with the top signature have different classes (`conflicting`), a slot without the top signature, and a slot that is `indeterminate` there or has no donor stay in the ten and are shown apart. The site "has one class at nine of ten" when nine or ten slots agree on one class. Other signatures of the same slots are shown and enter no statistic.
- **For `CG32708`:** the ten slots of site 1 at both places side by side, and the ten `exclusive` slots, in tables of their own.

**The tables of step E are the primary assessment.** Their classes, their denominators, and their checksums are recorded before step F is computed, and no written assessment is added to them.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error, stop, and report it. Do not patch and continue. **The job is run once.**
2. Label every statement in the report as ran, read, inferred, or proposed.
3. **The list of sites, the sampling recipe, the window, and the classes are those written here.** Choose nothing from what a table of this run shows, and draw no molecule again.
4. **Look no gene up:** not in a list of known retrogenes, not in FlyBase, not in the literature, and not on the web. Nothing is compared with the panel of Bai et al., and nobody opens `docs/dev/truth-sets/bai-panel-curation/` for this run.
5. This run has nothing to do with the lines of Tan et al. and reads no file of them.
6. **What is committed:** tables of counts, of offsets, and of classes by slot, and the public reference fields of `reference_windows.tsv`. No read name, no base of a read, no inserted stretch as bases, no digest of the ranking, no table that says which read holds which slot, and no SAM or BAM file.
7. **What stays on project storage, opened by nobody:** the table of slots with read names, and the table of windows with read bases. The script writes them, the later steps read them, and the report gives their sizes, line counts, and checksums.
8. Read only from the checkout and from the files that "Inputs" names. Write under a new directory.
9. Run every step under Slurm, in one job, with the inventory of the files at its end inside the job. The paths of the tools and the administrative steps that are allowed outside the job are named in this specification when its commands are written.
10. Say of no site what its break is. The report gives the classes and what each does not rule out.

## Inputs

All on project storage, under `R18` = `/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/run018-inputs`, by the checksums of `docs/dev/run-reports/018-inputs/manifest.tsv`. The job checks each before anything is read.

| What | Path under `R18` | SHA-256 |
|---|---|---|
| The long reads aligned to the transcripts, run 001 | `run001/results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam` | `f7393ad535a7488c7ea5c1953cd96d22656c4605135c374cb97d17c2c022bc04` |
| The junction evidence table of run 006 | `run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv` | `3f36a76f3e7f015497bc0a12198e1e9566d7aaeed0dec8a480c63b707acd5eaa` |
| The rows of the genome stage of run 009 | `run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv` | `1411a6b6f5599948fa864ed52dc792cad58ce14cc1149275836a0f43e3a4abb0` |
| Its table of support by intron | `run009/work/genome/cli.w10/cli.w10.genome_intron_support.tsv` | `ccca42cec00c0932627c685b45b4ea5cd58b4b7a422f37d0755a872e12092605` |
| The long-read records table of run 015 | `run015/work/long/records.tsv` | `d1d3973e332725a00687663a02f9799ba6d85d533f0ac1ff485e60f21289e5d6` |
| The transcripts of run 001 | `run001/results/Transcriptome/ncbi_dmel/ncbi_dmel.multiexontranscriptome.fna.gz` | `b53fef2541e6199554297ded96c95dfbd539d65feb3b604e4f038788782890f6` |
| Their table of junctions | `run001/results/Transcriptome/ncbi_dmel/ncbi_dmel.transcriptome.junctions.tsv` | `ba8283ab98ee66c522007e3f3b6fdd845f22ba2212ac38103cefb4634bf92143` |
| The genome of run 001 | `run001/results/Genome/ncbi_dmel/ncbi_dmel.genome.fna.gz` | `9d83881f6614b68d3e9b3e18b41eb51003da29c995e242a7a881e9233ae105b2` |
| The genome records of the reads of the evidence table, run 006, **for the bases of the drawn molecules alone** | `run006/work/genome/supporting.sam` | `d60c3f20da9d762a556f764c2354ec6e4f8c75a4b045e73a2f4a41e2b642fe92` |

**Not read:** the alignments of the long reads to the genome, and the source reads. What the genome stage found for a molecule comes from the rows of run 009, and no placement on the genome is analyzed anew.

## Steps

The command blocks come with the script. Their order is fixed here:

- **A. The inputs,** by their checksums.
- **B. The pools.** Both pools of every site and of `CG32708` from the three tables, with the checks against the frozen draw and run 017: the three counts of each site, the top signature of each `lost` pool, no molecule in two `lost` pools of the 13, and the 61 of site 1 among the 823 of `CG32708`. No read name is written.
- **C. The sampling.** The rankings, the slots, and the private table of slots.
- **D. The records and the bases.** The records of the drawn molecules are taken from the alignments to the transcripts by their record numbers, each checked against the evidence table by its read group, read name, flag, transcript, and first base. The bases of each drawn molecule are taken from its donor. The private tables are written.
- **E. The tables of the 13 sites,** which are the primary assessment, and the record of their checksums.
- **F. The tables of `CG32708`,** after step E. Step E gives the same tables when step F is left out.
- **G. The inventory** of every file of the run, with its size, line count, and checksum.

## What the report says, and in what order

1. That the pools are those of run 017, with the three counts of each site.
2. For each of the 13 sites: the public reference fields, the ten lost molecules by class and signature, the retained molecules of its slots, and the complete pools by signature beside the sample.
3. Slots and distinct molecules, molecules that hold more than one slot, how many slots had a donor for their bases, and evidence that was missing.
4. What the molecules have beyond their site, and the context from tags, apart.
5. Then, and marked as apart: `CG32708`.
6. Wall time, peak memory, deviations, and anything surprising.

**No interpretation beyond the classes and what each does not rule out.**

## The design decisions, as the review agent settled them on 15 December 2026

1. **Read bases stay private.** Offsets, lengths, equal placements, and the relation to reference sequence are returned, and no inserted stretch as bases.
2. **"Can lie at the junction" is a test of compatibility,** with the rules for moving a gap, for insertions, and for deletions as written above, and with repeats and coverage recorded apart.
3. **The tables of step E are the primary assessment.** No written assessment is added.
4. **Reference context and the categories of run 009.** No placement on the genome is analyzed anew. The ninth input supplies bases alone.
5. **One line for a slot,** with its records linked, `mixed` where they disagree, and the mentions of tags apart.
6. **Ten lost molecules of a site and up to three retained,** with no retained slot at the six sites whose count under `gapless_5` is zero.

**Before the run is approved,** the script is tested on made-up fixtures for the donor of the bases, the sets of signatures, and the statistic of nine of ten, and for sites on the reverse strand, short exons beside the junction, several gaps, repeats, clips, and missing bases.

## Known limits

- An exploratory selection of 13 sites in strata with quotas. Nothing is a frequency.
- One sample of long reads. Nobody knows where these reads came from, and the run does not find out.
- A window of 15 bases on each side. A difference further from the junction is not seen.
- A class is what the bases are consistent with. It rules out none of the other readings that the table names.
- Ten molecules of a site, drawn by a fixed hash. The complete pool is set beside them by signature alone, which needs no base.
- The bases of a read come from its primary record on the genome. A molecule without one has no bases here, and the source reads are not opened for it.

## Deliverables

To be listed by file when the script is written. In outline: `docs/dev/run-reports/018/` with the report, the provenance, the tables of the 13 sites, the tables of `CG32708` apart, the public reference fields, the checksums of the folder, and the inventory of what stays on project storage.
