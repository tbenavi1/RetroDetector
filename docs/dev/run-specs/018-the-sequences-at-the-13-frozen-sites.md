# Run specification 018: the sequences of the lost molecules at the 13 frozen sites

For: the HPC implementation agent
Written by: Claude, 15 December 2026
Plan reference: `docs/dev/PLAN.md`, Section 3 (the junction check counts reference span), run reports 015, 016, and 017, and the reviews of pull requests 62 and 66 (12 and 13 December 2026)

**Status: a draft for the review of its design. It is not to be run.** The definitions below are complete. The script, its tests on made-up reads, and the command blocks of the steps are not written yet, and they follow in the same pull request once the review agent has agreed to the design, so that the script is built on definitions that stand. Nothing of a sequence has been opened.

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

**The first step makes both pools for every site and ends the job unless the three counts of each site are those of the table above.** Nothing is sampled from a pool that is not the pool of run 017.

### The sampling

For each site and pool, the molecules are ranked by the ascending SHA-256 of the UTF-8 bytes of a compact JSON array (no spaces between its elements, every field a string with the exact value of the table):

```text
["RetroDetector/run018/v1","long",from,to,gene_id,contig,intron_start,intron_end,pool,read_group,read_name]
```

Equal digests are ordered by read group and then by read name.

- **Ten `lost` molecules of each site,** the first ten of its ranking, without replacement: 130 in all. The smallest pool has 11.
- **Up to three `retained` molecules of each site,** the first three of its ranking, for comparison: 15 slots over seven sites, as the table above has them.

**A molecule that is drawn is kept, whatever its records turn out to be.** Evidence that is missing for it is recorded as missing, and no other molecule is drawn in its place. A molecule that holds more than one slot is reported as such. The recipe is fixed here, before anything is opened, and the script has it as constants.

Each drawn molecule gets a slot name that says nothing of the read: the site, the pool, and the rank, as in `S03-L07` and `S12-R02`.

### The linked second comparison: `CG32708`

Site 1 stands for a cluster of 21 introns that lost the same 61 molecules. A 22nd intron about 13 Mb away on the same contig, `CG32708` at `NC_004354.4:9086319-9086396`, loses 823 molecules from `gapless_1` to `gapless_5`: all 61 of site 1, and 762 that are lost at no other intron (run 017).

- **The ten `lost` molecules of site 1 are looked at a second time, at their records at `CG32708`.** They are the same ten molecules and get no new slot. They are counted once.
- **Ten molecules of the pool `exclusive`** (lost at `CG32708` and not at site 1) are drawn with the same recipe, with the gene and the intron of `CG32708` and `exclusive` as the pool, as slots `X-01` to `X-10`.

**This comparison is apart from the 13 sites and enters none of their totals.** Its step runs after the tables of the 13 sites are written and their checksums are recorded, and its tables are files of their own.

### The window, and what is public

For a record at a junction of a transcript, the window is the 15 transcript bases before the junction and the 15 after it, in the orientation of the transcript. Offsets are counted from the junction: -15 to -1 on the left, and +1 to +15 on the right.

**Public, and in the returned tables,** once for each site and each transcript that carries its intron: the accession and version of the transcript, the position of the junction, the 30 bases of the window, the strand of the gene, the accession and version of the contig, and, in the orientation of the transcript, the first 15 and the last 15 bases of the intron in the genome with their coordinates. These are reference sequences. They are the only stretches of bases in the folder of the report, in columns that are named for them, and the check of the folder for stretches of bases leaves out those columns and no others.

**Private, on project storage, and opened by nobody but the script:** the bases of a read in the window, the read names, and the table that says which read holds which slot.

### What is recorded of a record

Every record of a drawn molecule at the intron of its slot, on every transcript that carries the intron, is walked along its CIGAR string in the window. Recorded, by offset:

- a **mismatch,** at its offset,
- an **insertion,** between two offsets, with its length,
- a **deletion,** with its first and last offset,
- an **end** of the alignment inside the window, with the number of bases clipped there and whether they are clipped softly or hard.

**No base of a read is written into a returned table.** What the inserted bases are is said by their relation to public sequence, which the script works out from the private bases:

- **Where the gap could lie.** An inserted or a missing stretch can often be written at several places without any change to the read, when the bases beside it repeat. The script gives the range of offsets over which each gap can be moved, and whether that range reaches the junction.
- **For an insertion that can lie at the junction:** whether the inserted bases are the last bases of the intron, the first bases of the intron, both, or neither. Where they are intron bases, the two bases with which the intron would then begin or end are given from the genome, since they are public.
- **For a deletion that can lie at the junction:** the two bases with which the intron would begin or end if the boundary lay inside the exon by the length of the deletion.
- **Repeats:** whether the gap lengthens or shortens a run of one base of three or more in the transcript, or a repeat of a unit of two or three bases, with the length of the run.

### The class of a break

Of the gaps of a record in the window, the one nearest the junction on each side is its break on that side, as the records table of run 015 has it. Each break gets the first class that holds. **A class names what the bases are consistent with. It is no finding of what happened.**

| Class | When | Other readings that it does not rule out |
|---|---|---|
| `as_a_boundary_inside_the_intron` | an insertion that can lie at the junction, whose bases are the bases of the intron next to that boundary | a copy that kept those bases for another reason, and chance for one or two bases |
| `as_a_boundary_inside_the_exon` | a deletion that can lie at the junction | a deletion of the copy's own, and an error of reading |
| `in_a_repeat` | a gap that cannot lie at the junction and that lengthens or shortens a run or a repeat | a true difference of the copy inside the repeat |
| `another_gap` | any other insertion or deletion in the window | |
| `no_gap` | the side has no gap in the window | |
| `not_covered` | the alignment ends inside the window on that side | |

A record has the class of each of its two sides and the signature of its nearest break (the side, insertion or deletion, its length, and the stretch without a gap between it and the junction), which is what the top break of run 016 is written in. A molecule with records on several transcripts of the gene is one line, with its records listed, and with `mixed` where they differ.

### What is recorded of a molecule beyond the site

- its records in the records table of run 015: how many, at how many introns of the gene of the site, and at how many other genes,
- the categories that the genome stage of run 009 gave its rows at the site,
- **as context, and apart:** the other alignments that the aligner names in a tag of its records (`SA`), how many they are, and how many lie on a transcript of another gene. A place that a tag names is no placement and is counted in nothing else.

### The summaries

- **For each site:** the ten sampled lost molecules by class and by signature, the retained molecules of its slots the same way, and whether nine or more of the ten have one class and one signature.
- **The complete pools beside the sample.** The signature needs no base, so it is counted for every molecule of the `lost` and the `retained` pool of each site from the records table. The ten are then set beside all: how many of the pool have the signature of the top break, and how many of the ten.
- **For `CG32708`:** the ten molecules of site 1 at both places side by side, and the ten `exclusive` molecules, in tables of their own.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error, stop, and report it. Do not patch and continue. **The job is run once.**
2. Label every statement in the report as ran, read, inferred, or proposed.
3. **The list of sites, the sampling recipe, the window, and the classes are those written here.** Choose nothing from what a table of this run shows, and draw no molecule again.
4. **Look no gene up:** not in a list of known retrogenes, not in FlyBase, not in the literature, and not on the web. Nothing is compared with the panel of Bai et al., and nobody opens `docs/dev/truth-sets/bai-panel-curation/` for this run.
5. This run has nothing to do with the lines of Tan et al. and reads no file of them.
6. **What is committed:** tables of counts, of offsets, and of classes by slot, and the public reference fields above. No read name, no base of a read, no table that says which read holds which slot, and no SAM or BAM file.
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

**Not read:** the alignments of the long reads to the genome, the genome records of run 006, and the source reads. What the genome stage found for a molecule comes from the rows of run 009.

## Steps

The command blocks come with the script. Their order is fixed here:

- **A. The inputs,** by their checksums.
- **B. The pools.** Both pools of every site and of `CG32708` from the three tables, with the check against the counts of the frozen draw and of run 017. No read name is written.
- **C. The sampling.** The rankings, the slots, and the private table of slots.
- **D. The windows.** The records of the drawn molecules are taken from the alignments by their record numbers, each checked against the evidence table by its read, flag, transcript, and first base, as run 015 checked them. The private table of windows is written.
- **E. The tables of the 13 sites,** and the record of their checksums.
- **F. The tables of `CG32708`,** after step E.
- **G. The inventory** of every file of the run, with its size, line count, and checksum.

## What the report says, and in what order

1. That the pools are those of run 017, with the three counts of each site.
2. For each of the 13 sites: the public reference fields, the ten lost molecules by class and signature, the retained molecules of its slots, and the complete pools by signature beside the sample.
3. Molecules that hold more than one slot, and evidence that was missing.
4. What the molecules have beyond their site, and the context from tags, apart.
5. Then, and marked as apart: `CG32708`.
6. Wall time, peak memory, deviations, and anything surprising.

**No interpretation beyond the classes and what each does not rule out.**

## Open points of the design, for the review agent

1. **Read bases in returned tables.** As written, none is returned, and an inserted stretch is described by its relation to public sequence. The alternative is to return the inserted bases of an insertion of up to three bases. It would make the tables easier to read and would put read bases in the repository.
2. **The classes and their order,** and whether "can lie at the junction" is the right test for the first two.
3. **Whether the classes of the script are the assessment,** or whether the review agent and I each record a written assessment of each site from the returned tables before the tables of `CG32708` are opened.
4. **The genome side.** As written, the alignments to the genome are not read, and what the genome stage found comes from the rows of run 009.
5. **A molecule with records on several transcripts of a gene** is one line with its records listed.
6. **The retained molecules:** up to three for a site, and none drawn at a site whose count under `gapless_5` is zero.

## Known limits

- An exploratory selection of 13 sites in strata with quotas. Nothing is a frequency.
- One sample of long reads. Nobody knows where these reads came from, and the run does not find out.
- A window of 15 bases on each side. A difference further from the junction is not seen.
- A class is what the bases are consistent with. It rules out none of the other readings that the table names.
- Ten molecules of a site, drawn by a fixed hash. The complete pool is set beside them by signature alone, which needs no base.

## Deliverables

To be listed by file when the script is written. In outline: `docs/dev/run-reports/018/` with the report, the provenance, the tables of the 13 sites, the tables of `CG32708` apart, the public reference fields, the checksums of the folder, and the inventory of what stays on project storage.
