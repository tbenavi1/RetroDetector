# How the retrocopies of Tan et al. 2016 are scored

**Status: version 0, proposed by Claude on 10 December 2026, revised the same day after its first review and twice on 11 December after the reviews of the paralog benchmark. Not frozen.**

Rhyker decided on 10 December 2026, after the review agent's recommendation, that these data are the held-out test for short reads:

1. The nine lines are scored in one run, with the rule frozen beforehand. The pool of 250-base pairs is a separate and later question.
2. Ten distinct molecules stays the primary cutoff. A secondary table at five and at two is fixed beforehand.
3. The scoring rule and the list of runs are written and reviewed before anyone looks at a result.

This document is that rule. The events, the runs, and the junctions are in the tables beside it (`README.md`).

## The order of things

1. **Now:** this rule and the tables are reviewed. They can still change.
2. **A preflight on the cluster** downloads the runs, checks them against the archive's checksums, and measures the lengths of the mates and the depth of each line. It maps nothing to the transcripts and runs no step of RetroDetector on these reads.
3. **The detector counts for an intron**, as this rule does, and the scoring script exists and is reviewed (see "Open before the freeze").
4. **The freeze record** is written, with the commit of the code, the checksums of this folder, and the settings below. From then on nothing of the rule changes. The scoring script is given the checksums of `assay_events.tsv` and of the lines table of the preflight from that record (`--events-sha256` and `--lines-sha256`) and scores nothing when a file has another.
5. **One run** on all nine lines, scored once by a fixed script.

**Until the freeze record exists, nobody runs RetroDetector, or any mapping to spliced transcripts, on a read of these nine lines.** That includes a pilot on one line. A change of this rule before the freeze may rest on simulations, on the fly sample of runs 001 to 007, and on the panel of Bai et al. It may not rest on these lines.

## Three things that are kept apart

- **An event** is a retrocopy and the one line in which PCR confirmed it. There are ten (`events.tsv`), and all ten stay in the denominator.
- **A candidate intron** of an event is an annotated intron between the two primers of its assay, in a transcript of the parent gene (`candidate_introns` in `assay_events.tsv`). Table S4 gives expected sizes of bands and no sequence, so a candidate is where the assay can speak, and not yet what it established.
- **An eligible intron** is a candidate that may decide the primary result (`eligible_introns`, with `eligibility` and its reason). An event is eligible when a transcript of the parent gene gives the product that Table S4 gives for the retrocopy, within two bases, and all transcripts that do so have the same introns between the primers. Then the annotation and the table agree on what the copy holds there.

By this, eight events are eligible, with nine introns. Two are not:

- **T01, CG17604 in line 303.** The annotated transcript gives a product of 425 bases, and Table S4 gives 272 for the retrocopy. The parental product agrees (545). So the copy differs from the annotated transcript between the primers, and neither of its two candidate junctions is established. It is `not_assessable` in the primary result until sequence of the copy across an exact junction is found, with its source and its line written down. The published assemblies of the paper are the place to look, and nobody has yet.
- **T10, the chimera of CG4799 and CG11924 in line 427.** Its primers lie in two genes, so the assay shows the fusion and no junction of either gene. It is `not_assessable` in the primary result. Its two genes appear in the weaker table. Evidence in one of the genes cannot establish the fusion, which would need the breakpoint.

## Which reads

- **Used:** the paired Illumina runs of `runs.tsv` that say `yes`, all runs of a line together.
- **SRR018591 of line 380** is used if the preflight shows all of the following, and is left out otherwise. The files have the archive's checksums. There are two files of mates with the same number of records. The names of the records agree in order, after a `/1` or `/2` at their end is taken off. Every mate of the first file has one length and every mate of the second file has one length, and these are the lengths of `expected_mate_lengths` in `runs.tsv`, 75 and 73. Table S1 of the paper lists the run as single reads of 148 bases. The archives list it as paired, with both mates for all 10,046,350 spots and 148 bases a spot (read, from the ENA table and from NCBI's run information). The review agent reports from NCBI's run record that the first mate has 75 bases and the second 73. The decision is written into the freeze record with what was measured.
- **Not used:** the 454 runs, the single reads of 36 bases of DPGP, the mate-pair library of line 437, and the pool of six lines. Each is another question.
- Every run is its own read group, so that a molecule is a line, a read group, and a read name, and the two mates of a pair are one molecule.

## Reference, annotation, and mapping

- Release 6 with its NCBI annotation, as run 005 prepared it. The checksums of the junction table and of the spliced transcripts are in `README.md`.
- The pairs are mapped as the workflow maps short reads: `bwa mem` to the spliced transcripts with the workflow's options, and to the genome with the defaults. Both mappings of every run get the read group of the run (`-R`) and batches of a fixed size (`-K 100000000`), so that the alignments do not depend on the number of threads, as in run specification 010 on development data (review agent, 11 December 2026). The versions and the exact commands are recorded before the freeze and are those of the freeze record.
- **Which places of a read count.** The primary analysis counts placements that the aligner writes as SAM records. A place that `bwa` gives only in an `XA` tag is not counted. With the workflow's options no such place was seen in any simulated sample. The likely reason is `-X 10.0`, `bwa`'s mask level: a second place goes into an `XA` tag only when it overlaps a better one by more than that share of the shorter of the two (read, in `bwa`'s source, and ran, on simulated pairs). Other filters of `bwa` still apply, so this is not taken for granted: run specification 010 audits the tags on the real pairs of ISO1 before the freeze, and the freeze record gives what it found. The policy is not changed after the run.
- `retrodetector junction-evidence` with its defaults (10 bases on each side of a junction, at most 10 inserted bases there). The genome stage carries that window from the summary of the evidence stage, and the scoring script refuses a run with another one, or with a junction table that is not the file the evidence was made with, or with genome alignments that were given without their header (`samtools view -h`). Every line is run with one junction table, and the freeze record gives its checksum to the script (`--junctions-sha256`). Both stages of a line are run with `--sample` and the name of the line, and with one revision of the code, which the freeze record names (`--revision`). The script refuses a run that does not say its revision, and a run whose two stages are of two revisions or whose evidence was made for no named sample: the genome stage keeps what the evidence stage said beside its own values. `RETRODETECTOR_REVISION` is taken as it is, so the launcher of the scored run checks the checkout before it sets it, and does not copy the expected value into it. The read groups of the evidence of a line must be among the runs that the preflight's lines table gives for the line. A run without any read in the evidence is no error there, so that all runs were processed is checked before, against the freeze record, by the specification of the scored run. The script refuses a line whose table of introns is not the one that the summary of its run says it wrote, by its digest, whose evidence table was not the one that the evidence stage wrote, or whose summary is of another sample. The freeze record also gives the checksums of the reference and of the transcripts, which the specification of the scored run checks on the two FASTA files before indexing, with any index or alignment that is used again bound to those files in the manifest of the run (review agent, 11 December 2026): a header with the right names and lengths does not say that the assembly is the same.
- `retrodetector genome-evidence` with `--probe 10`. The probe was chosen without these data: on simulated pairs of 150, 76, and 45 bases the stage left out no pair of a copy at a probe of 5, 10, 20, or 50, and at a probe of 0 it left out 32%, 28%, and 14% of them as the stage then was (`docs/dev/benchmarks/short_read_genome_evidence/`). Since 11 December 2026 a probe of 0 leaves out nothing: read bases nearer to the junction than five bases show nothing of the intron, also when the stage goes up to three bases further out for a read base that is not aligned. Ten is twice the smallest distance at which the stage can leave out a read and lost nothing, and a mate of 45 bases still has room for it. The simulation had no pair of an intact gene that passed the junction stage, so it does not show how well this probe removes such pairs, and these ten positives cannot show it either. That is why the count before the stage is reported beside the count after it.

## The count

A junction of the detector belongs to an intron of an event when it is a junction of a transcript of the event's parent gene and its intron has the same contig, first base, and last base on Release 6.

**One molecule has one category at one intron.** For a line, a parent gene, an intron, a read group, and a read name, all rows of the evidence are taken together: both mates, and every transcript of the parent gene that has the intron. The category of the molecule is the first of its rows' categories in the order of the package: `elsewhere`, `parent_without_intron`, `unclear`, `not_aligned`, `parent_with_intron`. So a molecule that is `elsewhere` in one row and `parent_with_intron` in another counts, as it does in the package for one transcript. A molecule is left out only when every one of its rows at the intron is `parent_with_intron`.

Three counts are reported for every candidate intron:

- `before`: the molecules of `junction-evidence`.
- `supporting`: of those, the molecules whose category is not `parent_with_intron`. **This is the count of the primary result.** It is the detector as proposed, with direct molecules only.
- `resolved`: of those, the molecules in `elsewhere` or `parent_without_intron`. The simulation says that few short pairs are resolved, so this count is reported and decides nothing.

## What the endpoint is, and what it is not

**The primary result is a threshold of direct support.** An event meets it when at least ten distinct molecules of the line span the same eligible junction of the parent, named beforehand, and are left by the genome stage. That stage leaves out a molecule only when its genome alignment holds the intron at the gene. So the ten can include molecules of which nothing is known: those that have no genome alignment, and those whose alignment is unclear at the junction. The molecules that are shown to lack the intron (resolved support) are reported beside the count for every candidate intron, and do not decide the result.

**The result establishes neither where a copy lies nor that the parent is the only gene.** It says nothing of an insertion site. And with the workflow's options a molecule can count for an intron of a gene and for an intron of its paralog: on simulated pairs a parent's close paralog is called with it (`docs/dev/benchmarks/paralog_places/`). The package has no rule for competing genes, and this rule adds none. So the result says nothing about which genes of a line have copies.

**Shared support is reported beside the result, and decides nothing.** `docs/dev/benchmarks/between_genes.py` gives, for every intron of the line that has a row in the intron table, counts of its supporting molecules: those with a row at another gene by either mate, those of which one mate has a row at the intron and at another gene, how many of these fit this gene better, both alike, or another gene better by each of its two measures, up to five other genes by name, and whether the intron would still have ten molecules under each of its two rules. These are counts for an intron among the records that cross a junction. They do not name a winning gene for a molecule. A candidate intron without a row in the intron table has no row there either, and is reported with zero in every one of these columns. The script and its measures are fixed in the freeze record with everything else.

## The result of an event

At a cutoff C, an event is

- `not_assessable`: it has no eligible intron, or its line has no usable run.
- `found`: one of its eligible introns has C or more supporting molecules.
- `below_the_cutoff`: the most that an eligible intron has is between 1 and C - 1.
- `zero`: no eligible intron has a supporting molecule.

Low depth is no reason for `not_assessable`. It is reported beside the result.

**Primary result:** C = 10. The number of events that are `found`, out of ten, and out of those that are assessable, which is eight if every line has a usable run. Both denominators are reported. The result of every event is listed with the three counts of each of its candidate introns, eligible or not, and with the depth and the lengths of the mates of its line.

**Secondary table, fixed here:** the same at C = 5 and at C = 2.

**A weaker table, reported apart and never added to the above:** for each parent gene, the most supporting molecules at an intron of the gene that the package can call, which is one that is not too short to judge (`junction_informative` is not `no`), and whether that reaches 10, 5, or 2. An intron that is too short to judge decides nothing there and is counted in columns of its own. A junction outside the assay is weak evidence for this copy, since a copy can be partial and the same gene can have copies in other places. For T10 the two genes are listed apart. The candidate introns of T01 appear here and in the listing above, and not in the primary result.

## What the result can and cannot say

- It is the recovery of published positives that PCR supports: so many of ten, with the result of each.
- The labels come from candidates that were found in sequencing data of the same lines, so the ten are not a sample of all retrocopies.
- A line and gene that are not in the list are not known to lack a copy. Nothing here gives specificity, and nothing is scored for a pair that is not listed.
- With the paired reads that are certain, six of the nine lines have about 16x to 19x. With SRR018591, line 380 has 27.1x, and five lines are in that band. A result at the cutoff of ten measures the depth as much as the detector, which is why the counts below it are published.
- An insertion site is not scored. The sites of Table S6 are another question, and one of its coordinates is not usable as printed (`3L:230088887`).

## Open before the freeze

Each of these is settled before the freeze, without these lines.

1. **The detector counts for an intron.** `genome-evidence` now writes one row for each intron of a gene (`genome_intron_support.tsv`), with the identity of a molecule and the order of categories of this rule, in the pull request that follows the preflight. The scoring script (`score.py`) reads that table and counts nothing itself, so that the score is the detector's own count. Until both pull requests are reviewed and merged, this point is open.
2. **Transcripts that share an intron, and competing paralogs, off these lines.** Two transcripts that share an intron are measured on simulated pairs (`docs/dev/benchmarks/shared_introns/`): with the workflow's `bwa` options, which this rule names, the other place of a read is a supplementary record and nothing is divided. With `bwa`'s defaults it is only in an `XA` tag and calls for a junction are lost, while the row for the intron keeps them. A close paralog is simulated (`docs/dev/benchmarks/paralog_places/`): with the workflow's options it is called along with the parent. The review agent's answer (11 December 2026): the narrower endpoint above can stand without a finished rule for competing genes if it is frozen as such, with shared support reported apart and no claim of unique identification, and two proposed rules are measured on known origins in that benchmark first. Whether the endpoint stays the narrower one is decided at the freeze.
3. **Pairs that span a junction by no mate.** The package does not count them. The review agent advised to report them apart: the cutoff of ten stays a cutoff of direct molecules, and such pairs add nothing to it. If the detector reports them at the freeze, this rule gets a column for them. Their absence alone need not delay a run that is said to be of direct support only. Whether the first publication needs them is Rhyker's decision.
4. **T01.** Somebody looks for sequence of the copy across an exact junction, in the published assemblies. Until then it is not assessable.
5. **Places that are only in a tag.** The review agent measured on the archived short-read run of ISO1 that the legacy workflow's calls depend strongly on the places it rebuilt from tags: 99 genes pass with them and 56 without. That shows how much the policy matters and not which policy is right. The controls of known origin are measured (`docs/dev/benchmarks/paralog_places/`). The check on real pairs is run specification 010 (`docs/dev/run-specs/010-the-short-read-stages-on-the-pairs-of-iso1.md`): it counts the records with an `XA` tag, the places that only a tag has, and the places of `SA` tags with and without a record, in the archived alignment and in a new one of the same pairs, each grouped by read and each checked against a direct count of its tagged records, and it runs the whole path of this rule on the new one. If a place is only in a tag there, it runs the stages a second time with those places and reports the introns that cross ten molecules. It touches no read of these nine lines.
6. **The specification of the scored run** is not written yet. Run specification 010 runs its path first on the pairs of ISO1, which are development data, so that the one run is not the first time the path meets real pairs. The scoring script is `score.py`, in review, and it has run on made-up tables only. It scores nothing unless every input is whole: the ten events and the nine lines each once, every usable line with a support table that has its columns and whose counts add up, with as many rows as the summary of its run says were written, and every run of `genome-evidence` made alike and as this rule says (a probe of 10, the other defaults, and the insertion allowance of 10 read from the summary of the evidence stage). An eligible intron that a table calls too short to judge ends the scoring, since all nine are 62 to 311 bases long. The preflight is run specification 008 (`docs/dev/run-specs/008-preflight-of-the-tan-2016-reads.md`).
7. **Read bases at the junction.** The evidence stage counts a record that covers the ten transcript bases on each side of a junction, whether or not a read base is aligned to any of them. Run 009 counted 235,448 of 673,272 rows of long reads with none on one side, and the review agent held the freeze for this (11 December 2026). On simulated pairs of known origin (`docs/dev/benchmarks/anchored_support/`), with mates of 150, 76, and 45 bases, the package calls junctions that no copy holds wherever the annotation has a form of the gene with a few bases more at a junction or a short exon more: 351, 279, and 92 in ten samples each. Asking for five aligned bases on each side and for a read base at each of the two bases that meet at the junction leaves 9, 7, and 1 of the 258, 201, and 76 of those calls that are at an added or a longer exon, for 2 of 338, 0 of 313, and 0 of 239 right calls. Run specification 012 counts the same conditions on the pairs of ISO1, which are development data, and on the long reads of run 001. **Open:** whether the detector gets such a condition before the freeze, and which one, or whether this rule keeps the count as it is and calls its endpoint reference-span support, as the review agent put it. Until that is decided, "direct" in this rule means what the package counts now, which is a record that covers the window. Nothing of this is decided from the nine lines.

## What the first review changed (10 December 2026)

`Claude outputs/RetroDetector PR31 second review and PR33 review 2026-12-10.md`.

- SRR018591 is accepted with mates of 75 and 73 bases if the preflight confirms them. The first version asked for one length in both files, which would have turned down the run as the archives describe it.
- Candidate introns and eligible introns are two things. T01 is not eligible, and eight events are.
- One molecule has one category at an intron, by the order of the package.
- A place that is only in an `XA` tag is no evidence, and that policy is frozen with the mapping.
- The primary count stays the supporting molecules after `genome-evidence` at a probe of 10, on the review agent's advice, with the three counts side by side.
- The losses at a probe of 0 are given as measured. They were losses of the stage as it was until 11 December 2026.
