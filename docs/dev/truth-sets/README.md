# Truth sets

Scripts for building truth tables without reads. Status: developed on simulated genomes, and run on four fly assemblies in runs 004 and 005 (`docs/dev/run-reports/`). No truth table is frozen yet.

The design of the first truth set, with the changes of the review agent's review, is in [`DESIGN.md`](DESIGN.md). Rhyker confirmed it on 8 December 2026.

A truth set for human is proposed in [`human-truth-design-note.md`](human-truth-design-note.md), version 0 of 15 December 2026. It is a note for review, and nothing of it is decided.

## `assembly_junctions.py`

Reports where an assembly holds each annotated junction, with and without its intron.

```
minimap2 -a -x splice -k 9 -w 3 --eqx -P ASSEMBLY.fa TRANSCRIPTS.fa \
    | python docs/dev/truth-sets/assembly_junctions.py JUNCTIONS.tsv OUT_PREFIX
```

- `TRANSCRIPTS.fa` and `JUNCTIONS.tsv` are the spliced FASTA and the junction table of `retrodetector prepare-annotation`.
- Add `--annotated-assembly` when the assembly is the one the annotation belongs to. The script then says which alignments lie at the gene itself.
- The output columns, the rules, and the meaning of each state are in the docstring of the script.

Three files are written:

- `OUT_PREFIX.junctions.tsv` has one row per junction and place: a contig, a strand, and the two positions on either side of the junction. When several alignments show the same one, the row that is kept does not depend on the order of the records.
- `OUT_PREFIX.per_junction.tsv` has one row for every junction of the junction table, with whether it is informative, the number of places found in each state, the lengths of its two exons, and whether it is set aside. A junction with no place without its intron is **not** thereby known to have none. The search can miss a copy, and an assembly can lack it.
- `OUT_PREFIX.summary.json` has the settings and counts.

A retrocopy shows up as an alignment whose junctions are all `no_intron`. The parent gene, and a duplicate that kept its introns, show up as `intron_like`. An intron that is deleted at the parent gene is a single `no_intron` junction in an alignment that is otherwise `intron_like`. A row in the state `other_gap` says that the alignment cannot tell. A junction whose annotated intron is no longer than the allowed gap is `uninformative` in every output, because a small gap cannot show that such an intron is missing.

### Junctions next to a short exon

An aligner cannot place an exon of a few bases by itself. At the gene itself it often lays the bases beside a neighboring exon, and one junction of the short exon then shows no gap, as if the gene had lost an intron. In run 004 this was 530 of the 651 junctions that did not come out right on the annotated assembly.

A junction next to a short exon is therefore **set aside**. Each of its two exons is asked by its kind. An internal exon, with a junction on both sides, is short below `--short-exon` bases (22). A terminal exon, the first or last of its transcript, is short below `--short-terminal-exon` bases (20). Nothing is removed:

- Its rows are written with the state that the alignment shows, and `set_aside` is `short_adjacent_exon`. `left_exon_short` and `right_exon_short` say which exon is short, and whether it is `internal` or `terminal` (the first or last exon of the transcript).
- The counts of an alignment, the table per junction, and the summary give every number for all rows and again for the rows that are not set aside.
- In `locus_alleles.py`, only rows that are not set aside make a place and give it its ends and its strand. A row that is set aside and overlaps such a place is named with it (`members_set_aside`) and changes nothing about it. Rows that are set aside and overlap no such place make places among themselves, with `short_adjacent_exon` in `set_aside`. Count the places where that column is a dot.

Whether a junction is set aside follows from the annotation alone. It is the same junction in every assembly, and it does not depend on whether a row is right. A copy of a gene with a short exon is found through its other junctions. A copy of a gene whose every junction lies at a short exon cannot be told from the error, and is not counted.

**Where the two lengths come from.** Run 004 set nothing aside. It found the problem, and its report counts the 664 junctions next to an exon of fewer than 20 bases after the fact, so its places still hold the evidence of those junctions. Run 005 was the first to set junctions aside, with 20 bases for every exon. It also counted the control on the fly annotation by exon length (`docs/dev/run-reports/005/control/`). Among the junctions whose shorter exon has 20 or 21 bases, those at an internal exon were not right 28 times in 228, and those at a terminal exon never in 90. At 22 and 23 bases, 2 of 123 were not right. `docs/dev/benchmarks/short_exon_rules.py` counts a rule as this script applies it, with each exon asked by its kind, from the tables of run 005 (`docs/dev/benchmarks/short_exon_rules/`, with the checksums of its inputs). With `-k 11 -w 3`:

| Internal, terminal | Set aside | Of them not right | Still counted, not right | Still counted, any row without the intron at the gene |
|---|---|---|---|---|
| 20, 20 (run 005) | 664 | 530 | 121 | 35 |
| 22, 22 | 982 | 558 | 93 | 23 |
| 22, 20 (the rule now) | 892 | 558 | 93 | 23 |
| 24, 20 | 969 | 560 | 91 | 23 |

With `-k 13 -w 5` the same rules set aside the same junctions and leave 109, 81, 81, and 79 that are not right. So 22 and 20 leaves what 22 for every exon leaves, and keeps 90 junctions that were all right. The review agent recommended this rule on 10 December 2026, and Rhyker decided it the same day.

What this is, and no more: one annotation on one reference with one aligner, and both seed settings share that reference. The rule was chosen from this control and from nothing else. The Bai et al. panel had no part in it. On a constructed design the outcome moved with the length of the exon between about 16 and 28 bases, and with the bases at the ends of the introns (`docs/dev/benchmarks/short_exons/by_length.tsv`, 40 genomes a line, in random sequence), so another annotation or another aligner may need other lengths. Both are options, and the two exon lengths are on every row, so another rule needs no new alignment.

**Command lines of before keep their meaning.** Until 10 December 2026 there was `--short-exon` alone, for every exon. The summary names both lengths as they were used.

| Given | Internal | Terminal |
|---|---|---|
| Neither option | 22 | 20 |
| Only `--short-exon N` | N | N |
| Only `--short-terminal-exon T` | 22 | T |
| Both | N | T |

So `--short-exon 20` is the rule of run 005, and `--short-exon 0` sets nothing aside. A summary of an earlier run names one length, and it is read as that length for every exon.

**To make an earlier run again, use its revision:** `bcfa2d1` for run 004 and `1c97213` for run 005. The recipe of run 005 names no length and takes the default of the checkout, so followed word for word on this revision it would use 22 and 20, and not the 20 and 20 it was made with.

Use a junction table of the current `prepare-annotation`, which holds the two exon lengths. With an older table the script takes the length of a transcript from its SAM records, and a junction whose last exon it cannot measure is `unknown` in `set_aside` and counted apart.

### Settings

All of these are trial settings, chosen on simulated genomes.

| Setting | Value | Why |
|---|---|---|
| `-P` | on | Keeps every chain. Without it minimap2 drops alignments that score much less than the best one, and a diverged copy scores much less than the parent gene. |
| `-k 9 -w 3` | | The default seeds of the splice preset (`-k 15 -w 5`) miss diverged copies. See the table below. `-k 11 -w 3` finds as many on these seeds. |
| `--flank` | 30 | Transcript bases looked at on each side of the junction. |
| `--min-aligned` | 20 | With 30, most junctions of diverged copies with insertions and deletions are lost. With 10, no more are found than with 20. Each of the two exons at the junction must also be aligned by the same share of its flank bases, so that an alignment that leaves a short exon out does not show its junctions. |
| `--max-gap` | 10 | With 3, a few junctions next to a deletion are lost. 0 is unusable. |
| `--min-flank-identity` | 0.6 | Keeps out an alignment that runs on past the end of a copy. With 0.5, such a stretch was reported as one more junction of a truncated copy in 2 of 50 seeds. With 0.7, junctions of copies at 80% and 75% are lost. |
| `--max-shift` | 10 | An aligner can place an intron a few bases beside the annotated junction, or split it in two. Without this rule such an intron was reported as missing at the gene itself. |

Junctions of diverged copies found, of those the simulation holds, in the reference and both haplotypes of seeds 11 to 15, by the seeds of the alignment and the share of the changes that are insertions or deletions:

| Seeds | Indel share | 99% | 95% | 90% | 85% | 80% | 75% |
|---|---|---|---|---|---|---|---|
| `-k 15 -w 5` (default) | 0 | 42 of 42 | 42 of 42 | 27 of 30 | 54 of 63 | 27 of 54 | 45 of 54 |
| `-k 11 -w 3` | 0 | 42 of 42 | 42 of 42 | 30 of 30 | 63 of 63 | 54 of 54 | 54 of 54 |
| `-k 9 -w 3` | 0 | 42 of 42 | 42 of 42 | 30 of 30 | 63 of 63 | 54 of 54 | 54 of 54 |
| `-k 15 -w 5` (default) | 0.2 | 42 of 42 | 42 of 42 | 30 of 30 | 63 of 63 | 54 of 54 | 36 of 54 |
| `-k 11 -w 3` | 0.2 | 42 of 42 | 42 of 42 | 30 of 30 | 63 of 63 | 54 of 54 | 54 of 54 |
| `-k 9 -w 3` | 0.2 | 42 of 42 | 42 of 42 | 30 of 30 | 63 of 63 | 54 of 54 | 54 of 54 |
| `-k 15 -w 5` (default) | 0.4 | 42 of 42 | 42 of 42 | 30 of 30 | 63 of 63 | 51 of 54 | 42 of 54 |
| `-k 11 -w 3` | 0.4 | 42 of 42 | 42 of 42 | 30 of 30 | 63 of 63 | 54 of 54 | 54 of 54 |
| `-k 9 -w 3` | 0.4 | 42 of 42 | 42 of 42 | 30 of 30 | 63 of 63 | 54 of 54 | 54 of 54 |

At every one of these settings all 306 junctions of exact copies and all 1,289 junctions with their intron were found, and no row was wrong or unresolved. A copy is counted once per assembly it is in, so each count is a multiple of three. At an indel share of 0.2, one junction of the copy at 80% is found 4 bases to the side of where the simulation holds it, in each assembly, and is counted here.

### Seeds that were not used to choose the settings

`-k 9 -w 3` with the default thresholds, summed over the three shares of insertions and deletions. "Found" is within 3 bases. Rows and expected junctions are matched one to one.

| Seeds | Role | 99% to 85% | 80% | 75% | Found 4 to 10 bases aside | Exact copies | With intron | Wrong rows | Unresolved rows |
|---|---|---|---|---|---|---|---|---|---|
| 21 to 70 | Run while the script was being changed | 6,126 of 6,129 | 1,647 of 1,665 | 1,440 of 1,521 | 9 | 7,152 of 7,152 | 37,230 of 37,233 | 0 | 0 |
| 71 to 80 | Held out, run once after the last change | 1,197 of 1,197 | 330 of 333 | 294 of 315 | 0 | 1,470 of 1,470 | 7,485 of 7,485 | 0 | 0 |

Every held-out miss is at 80% or 75%. What the later seeds and the two reviews showed is described in section 9 of the design, with the results of two earlier versions on the seeds that were held out for them.

The tables per seed are in `docs/dev/benchmarks/truth_alignment_settings/`, written by the script next to that directory: `junctions.tsv` (seeds 11 to 15, every setting), `later_seeds.tsv`, and `held_out_seeds.tsv`.

### What the simulation does not tell us

- **Repeats and gene families.** The simulated genome is random sequence. On a real genome, `-k 9 -w 3 -P` will produce many more chains, and some will be paralogs. Time, memory, and the number of wrong rows have to be measured on the real assemblies.
- **Real splice sites.** The simulated introns start with GT and end with AG, and nothing else about them resembles a splice site. How often an aligner places a real intron beside the annotated junction is not known.
- **Short exons and tiny introns.** The simulated exons are 80 to 400 bases long and the introns 60 to 1,500. The rules for a short exon and for an intron no longer than the allowed gap are tested on constructed alignments, and the one for a short exon also on a constructed gene with a real aligner.
- **Position.** In a diverged copy the aligner can place a junction a few bases to the side, since an insertion or deletion next to it can be written on either side. The comparison counts a junction found 4 to 10 bases aside in a column of its own.

## `locus_alleles.py`

Says what another assembly holds at each place where one assembly has junctions without their introns. This is what tells an empty site from a place that was only not found, and an intron lost at the gene from a copy elsewhere.

```
python docs/dev/truth-sets/locus_alleles.py places A.junctions.tsv A.fa A

minimap2 -a --eqx -x asm20 -s 100 -P A.fa A.flanks.fa > A.flanks.on_A.sam
minimap2 -a --eqx -x asm20 -s 100 -P B.fa A.flanks.fa > A.flanks.on_B.sam

python docs/dev/truth-sets/locus_alleles.py compare A.places.tsv A_at_B \
    --own-sam A.flanks.on_A.sam --other-sam A.flanks.on_B.sam \
    --source-assembly A.fa --other-assembly B.fa \
    --other-junctions B.junctions.tsv \
    --other-places B.places.tsv --annotation JUNCTIONS.tsv
```

- `A.junctions.tsv` and `B.junctions.tsv` are the tables of `assembly_junctions.py` for the two assemblies, made with the same annotation and settings.
- `--other-places` is the places table of assembly B, and `--annotation` the junction table of `prepare-annotation`, given when B is the annotated assembly.
- Step 1 refuses a table of `assembly_junctions.py` that was made before the rule for short exons, and step 2 a places table from before it, since both lack its columns. Run the junction script again on the alignments, and then both steps.
- The states, the reasons, and every threshold are in the docstring of the script.

A state is given when the evidence agrees: the number of bases between the flanks (`size_fits` lists the states it fits, and it can fit two), whether the place's sequence lies between them in B (`shared_sequence`), and what `assembly_junctions.py` found in B for the junctions of the place, where the place would lie there.

| State | What assembly B holds between the flanks |
|---|---|
| `occupied` | As many bases as A, the place's sequence, and its junctions without their introns: the place is there too. |
| `empty` | Fewer bases by about the length of the place, no word of its sequence, no row of the junction script for it, and no gap. And B is A with one stretch left out, which is the place however it is laid (`one_stretch_left_out`, `left_out_in_source`, `left_out_could_start`): nothing where A has it. Where A has the same sequence twice side by side and B once, the place is `unresolved`, since either copy can be the missing one. |
| `with_introns` | More bases by the annotated introns, the place's sequence, and its junctions with their introns: the same exons with their introns. With `--annotation`, `at_annotated_gene` says whether one of those introns lies exactly where it is annotated, which is the gene itself. |
| `unresolved` | Both flanks are placed, and the evidence does not agree. The reason says how. |
| `unknown` | A flank is missing, cannot be placed, or can be placed more than once, or an N lies between the flanks. |

A place that is `unknown` or `unresolved` in B is **not** thereby absent from B. Only `empty` says that, and only for the one site.

The table also holds what was asked of the junction rows of B and what was found, so that a later step uses the same evidence and does not work it out a second time: `other_counted_start` and `other_counted_end` (the stretch of B in which a row counts for the place: where the place would lie, with the slack), `other_member_strands` (the strand each junction was asked for), and `other_rows` (the rows that were counted, in every state, each as `transcript:junction|state|left_position|right_position|strand`). `at_annotated_gene` is `yes` when one row or more has the annotated intron exactly. It says nothing about the other rows, which is why they are listed one by one.

Assembly B is asked about the junctions of a place that are not set aside, each on the strand that this junction has in A. A row of a junction next to a short exon does not say that B holds the place or the gene, though any row between the flanks keeps the site from being called `empty`. The summary gives the states for all places (`states`) and for those that are not set aside (`states_not_set_aside`).

A flank lies "once" among the alignments that minimap2 writes. `-P` makes it write every chain. A second copy that is shorter than about 250 bases, or below about 85% identity, is still not written, and the place is then judged as if the flank lay once.

Places of one assembly looked up in another, over the six pairs of the simulated reference and haplotypes and two shares of insertions and deletions:

| Seeds | Role | Stated, and right in state and place | Stated and wrong | Unresolved | Unknown |
|---|---|---|---|---|---|
| 11 to 15, 21 to 40, and 61 to 100 | Used while the script was written and changed | 5,754 | 0 | 0 | 3,286 |
| 101 to 110 | Held out, run once after the last change | 977 | 0 | 0 | 423 |

"Right in place" means that the stretch of B that the script names is where the simulation put the event in B, or where the copy would be, on the same strand. The 423 unknown places have a flank at the end of a contig (108), a flank that could not be placed (64), or a flank that does not lie once (251). Most simulated events lie a few hundred bases after a gene, so a flank often covers the last exon of a gene that has a copy elsewhere. The simulated contigs are short and crowded, and the two haplotypes differ by the events only. So neither the share of unknown places nor the absence of wrong ones carries over to a real genome. Gaps, a deletion beside a copy, a copy that differs between the assemblies, the parent gene next to a copy, two copies side by side, and other sequence in place of a copy are covered by constructed tests, not by the simulation. The tables per seed are in `docs/dev/benchmarks/locus_matching/`.

## The Bai et al. panel, as curated

[`bai-panel-curation/`](bai-panel-curation/) is the curation of the 97 candidate retrogenes of Bai and others (2007), as a fresh agent froze it on 9 December 2026 (local time) by [`bai-panel-curation-protocol.md`](bai-panel-curation-protocol.md). The curator saw no file and no result of this project. Start with `report.md`. The table with one line for each entry is `entries.tsv`.

**The folder is kept byte for byte.** It was copied from the curator's folder on the cluster (`/scratch/rranallo-benavidez/bai-panel/bai-panel-curation/`), all 213 files of it, with nothing added, changed, or left out. The curator's scripts in it are not held to the checks of this repository. The SHA-256 of its `SHA256SUMS` is `9da285ca0ae37e9c032ad00f9fc47a1b8716ef71e20c281299f04ebeb692eb0c`, which is the digest the curator gave Rhyker. `tests/test_bai_panel_curation.py` fails when the list, a listed file, or the set of files differs. To check by hand:

```
cd docs/dev/truth-sets/bai-panel-curation
sha256sum SHA256SUMS
sha256sum -c SHA256SUMS
```

**Its result.** Of 97 entries, 65 are `verified`, 13 `ambiguous`, none `intron_present`, and 19 `not_assessable`. These are the curator's numbers, recounted from `entries.tsv`.

**One decision, taken outside the folder.** Four parental symbols of the published table (`Rpl37a`, `Robl`, `Genel(2)01810`, and `Cr1`, entries 17, 37, 47, and 82) are in no FlyBase list as written. The curator took each gene from the CG identifier in Additional data file 2 of the same paper, recorded that as a judgment in `judgments.tsv`, and left the decision to Rhyker. Rhyker accepted the curator's resolution on 10 December 2026. The table is as the curator wrote it, so nothing in the folder changed with this decision.

**The curation check.** The review agent checked the curation on 10 December 2026, at commit `bd8c2e4`, and accepts it as version one of an external panel of candidates. It verified the digest above against the curator's folder on the cluster, all 212 listed files, and the checksum of the protocol. It recounted the outcomes and the junction counts of every entry, and it read the cases below. It kept its check apart from every call of the detector.

**How version one is to be reported.** These points come from the curation check, and they bind the comparison that is still to come.

- The 97 entries are published candidates for functional retrogenes, and some are tandem relatives of each other. Recovery on this panel measures that population.
- Three denominators are kept apart: all 97 entries, the 78 with joined junction evidence (parent clear for 74, placement unique for 69), and the 65 that are `verified`. 23 of the 65 rest on a single joined junction.
- Entry 36 stays `verified`, by the frozen definition: one junction that passes its control is joined at the retrogene. Its second junction shows an intron of 57 bases there. The comparison flags it as mixed junction evidence. It supports no claim that every parental junction was lost.
- The four parents that were resolved from the paper's second data file agree with that file because they were taken from it, so the agreement confirms nothing by itself. Read strictly, the panel would be 62 `verified`, 13 `ambiguous`, and 22 `not_assessable`.
- `not_assessable` is a limit of the evidence, and it is reported apart from a biological negative. That holds for the entries without a spanned junction (1, 24, 26, 29, 55, 57, 58, 77), those without an alignment at the retrogene (37, 43, 45, 49, 73), entry 42 with an alignment off target, entry 53 without its control, and the published pairs that are not reproduced (48, 51, 62, 88), with entry 51 at a coverage of 0.6882 against 0.70.
- Entry 31 stays `ambiguous` for its placement. That says the place is not unique. It says nothing about the history of the two genes.

**What has not happened yet.** The panel has been compared with no result of this project: not with a table of run 004 or 005, and not with a call. The rule for the comparison is written (next section) and waits for its review. The comparison is run specification 007, for the cluster agent.

**How the panel is used** (Rhyker, 10 December 2026, supported by the review agent the same day). Three things are kept apart.

- **Frozen before the first comparison, for every use:** the curated labels, which are this folder, and the rule for matching an entry to a place or to a call.
- **The assembly truth method** (`assembly_junctions.py` and `locus_alleles.py`): the panel has no part in choosing its settings. The lengths below which an exon counts as short and the seed settings are chosen without it. Its places are compared with the panel by a fixed script, and the revision and the settings are recorded with the result.
- **The detector:** it is scored on the panel first as it stands, as a baseline, and that first result is kept. After that it may be developed against the panel, and what a score shows may be fixed. Each score records the revision and the settings of the detector and is labeled "development-panel recovery". Recovery is reported among the 65 verified entries, beside the status of all 97.

A claim of held-out accuracy is reserved for data that had no part in choosing the detector or the matching rule. The whole panel is development data. The review agent advised against putting a part of it aside: 65 verified entries would leave about 13 in a fifth, all found the same way, toward coding retrogenes. If an estimate within the panel is ever needed, whole families of a parent are set aside before anyone scores it. This replaces, for the detector, the clause of the third decision of 8 December in `DESIGN.md` that kept the panel out of every choice.

**If the protocol is revised,** the revision is a named second protocol and a second curation in a folder of its own. No outcome in this folder is edited, and the protocol file keeps its bytes, with its header that still reads "draft". The review agent's proposals for a version two, none of them applied here:

- Allow the second data file of the same paper for a name that FlyBase does not hold, when it gives one gene for the published pair and that gene agrees with the current gene and chromosome.
- Choose the protein pair by a rule that prefers a pair with a junction to look at, fixed before the genome is consulted and applied to the stated parent and to its rivals alike. Entries 26, 29, and 55 each have such a pair.
- Name a second protein-to-genome aligner beforehand for every entry without an alignment at the retrogene, run the control at the parent with it as well, and say how two aligners that disagree are reported.

## `bai_panel_match.py`: a result beside the panel

**Status of the rule: version 1, frozen on 10 December 2026.** Run 007 froze it at `dev` commit `f0255b4` and wrote a freeze record before the first comparison, at 17:01:15 Phoenix time (`docs/dev/run-reports/007/007-report.md`, step E). The file `bai-panel-matching.md` is kept byte for byte as it was frozen, so its own first lines still say "proposed". Its SHA-256 is `938bffbdfc1e3aadfbe9b59aefd202197b6bd70a7435d061c575bac126a31d89`, and that of `bai_panel_match.py` is `92520782a03357ada52b97a3fc8234c3d3ba26ac6203c15de32654418601c128`. A change of what matches is a new version in a new file, and a result says which version it was scored by.

[`bai-panel-matching.md`](bai-panel-matching.md) is the rule, and the script is that rule. It reads the panel from `bai-panel-curation/` after checking it against its checksums, and it matches **by places on Release 6**: a junction of any annotation is the panel's junction when its intron has the same contig, first base, and last base. For the truth method, only a transcript of the curated parent gene can make a junction found, and a row counts only on the strand of the retrogene. It has no option that changes what matches, and its one tolerance, 10 bases between where the panel has a junction and where a row has it, is a constant and a design choice. Two junctions of the panel lie over a longer stretch of the retrogene, one of them an intron that the retrogene kept, and are never counted as found.

| Mode | What is compared | What it says for an entry |
|---|---|---|
| `rows` | The rows, the table per junction, and the places of the two scripts above, on `ref` | Whether a junction that the panel shows joined was found joined at the retrogene, on its strand (the stronger measure). Whether a place that counts lies at the retrogene and names the parent gene (the weaker one). What the other assemblies hold there |
| `support` | A support table of `retrodetector junction-evidence` or `genome-evidence` | Whether a junction of the parent that the panel shows joined was called. A positive is an upper bound on what belongs to this retrogene, and no localization. A negative says that no such junction met the minimum in these reads, and nothing about the genotype of the sample |
| `calls` | The final table of the legacy workflow | Whether a call lies at the retrogene, and whether its transcript lies at the parent |

```
python bai_panel_match.py rows ROWS.junctions.tsv ROWS.per_junction.tsv JUNCTION_TABLE OUT_PREFIX \
    [--places PLACES.tsv] [--alleles NAME=ALLELES.tsv ...]
python bai_panel_match.py support SUPPORT.tsv JUNCTION_TABLE OUT_PREFIX
python bai_panel_match.py calls FINAL_RESULTS.tsv OUT_PREFIX
```

Each mode writes a line for each of the 97 entries, a line for each of the 200 junctions (but for `calls`), and a summary with the version of the rule, the checksums of its inputs, and the digest of the panel. What a support table measures is read from its columns: a table that does not tell resolved support gets a dot there, and not a no. Every count is given for each outcome of the panel apart, and again for the 62 verified entries of the strict reading. The entries that are not assessable are in no share. It refuses to write over a comparison that exists.

## The PCR-confirmed retrocopies of Tan et al. 2016

`tan-2016/` holds the held-out test for short reads: ten retrocopies that PCR confirmed, each in one line of the DGRP, the paired runs of those nine lines, the junctions that each assay spans (`assay_junctions.py`), and the rule for scoring them (`tan-2016/scoring-rule.md`, proposed and not frozen). Nothing of RetroDetector is run on those lines before the rule is frozen. **The test was run once on 13 December 2026, with the rule frozen beforehand at version 1. Its result is in `tan-2016-result.md`:** seven of the eight events that could be assessed were found. The folder `tan-2016/` is as it was scored, and what this paragraph says of an open rule describes the time before.

## Still to come

- The three linked tables of the design (junction, locus allele, and evidence) for more than two assemblies, with one ID for a locus across assemblies.
- An independent search of the joined exon ends, as a check on this one.
- The places of the fly assemblies again, with the rule of 22 and 20 bases, from the alignments of run 004, and the first comparison with the panel: run specification 007 (`docs/dev/run-specs/`), once the matching rule is reviewed.
