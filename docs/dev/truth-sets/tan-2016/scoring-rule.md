# How the retrocopies of Tan et al. 2016 are scored

**Status: version 1, written on 13 December 2026 for the freeze. It is frozen when `freeze-record.md` says so, and until then it is a draft that the review agent can still change.** Version 0 was proposed by Claude on 10 December 2026 and revised until 11 December. Version 1 closes its open points: it names the count that decides, with two other counts of the same reads beside it ("The count"), and it settles each point of "Open before the freeze", which is now "What was open, and how it is settled".

Rhyker decided on 10 December 2026, after the review agent's recommendation, that these data are the held-out test for short reads:

1. The nine lines are scored in one run, with the rule frozen beforehand. The pool of 250-base pairs is a separate and later question.
2. Ten distinct molecules stays the primary cutoff. A secondary table at five and at two is fixed beforehand.
3. The scoring rule and the list of runs are written and reviewed before anyone looks at a result.

This document is that rule. The events, the runs, and the junctions are in the tables beside it (`README.md`).

## The order of things

1. **Now:** this rule and the tables are reviewed. They can still change.
2. **A preflight on the cluster** downloads the runs, checks them against the archive's checksums, and measures the lengths of the mates and the depth of each line. It maps nothing to the transcripts and runs no step of RetroDetector on these reads.
3. **The detector counts for an intron**, as this rule does, and the scoring script exists and is reviewed.
4. **The freeze record** (`freeze-record.md`) is written, with the commit of the code, the checksums of this folder, and the settings below, and is signed in a pull request of its own after the scoring script and the specification of the run are reviewed. From then on nothing of the rule changes. The scoring script is given the checksums of `assay_events.tsv` and of the lines table of the preflight, the checksum of the junction table, and the revision of the code (`--events-sha256`, `--lines-sha256`, `--junctions-sha256`, and `--revision`). It asks for all four, and scores nothing when one does not hold.
5. **One run** on all nine lines (run specification 019), after a rehearsal of its steps on development data in the same jobs, scored once by a fixed script.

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

Three counts of the package are reported for every candidate intron:

- `before`: the molecules of `junction-evidence`.
- `supporting`: of those, the molecules whose category is not `parent_with_intron`. This is what the package counts, and what it calls an intron by. Below it is the count `as_now`.
- `resolved`: of those, the molecules in `elsewhere` or `parent_without_intron`. The simulation says that few short pairs are resolved, so this count is reported and decides nothing.

**The package counts a record that covers the window, whether or not a read base is aligned at the junction.** A record with a deletion over the junction covers the ten transcript bases on each side and counts. An assay that names a junction is not answered by such a record. So the supporting molecules are counted under three conditions, each applied **to a row, before the molecules of an intron are counted again** (`docs/dev/benchmarks/aligned_at_junction.py`). A row is one record at one junction:

- **`as_now`, reference-span support:** every row. The count of the package.
- **`aligned_5_and_boundary_aligned`, boundary-aligned support:** the record has a read base aligned to each of the two transcript bases that meet at the junction, and at least five read bases aligned on each side among the ten bases of the window. Read bases inserted between the two bases are allowed, up to the allowance of the evidence stage, and gaps elsewhere in the window are allowed.
- **`gapless_5`:** the two bases that meet at the junction lie in one stretch of the alignment without an insertion, a deletion, or a skip, with five transcript bases of that stretch on each side. A substitution is no gap.

**A molecule counts for an intron under a condition when one row of it passes the whole condition and is not `parent_with_intron`:** a row of either mate, at any transcript of the gene that has the intron. The rows of the genome stage that are `unclear` or `not_aligned` count, as they do for the package. Two rows that each pass a part of the condition do not make a molecule count. Molecules are then counted once by read group and read name within the line, the gene, and the intron. A row that passes `gapless_5` passes the second condition, and every row passes the first, so the three counts of an intron never rise from the first to the third.

**The primary result is that of `aligned_5_and_boundary_aligned`.** The other two are reported beside it, at the same cutoffs, and are never added to it or to each other: `as_now` as the comparison with the package as it is, and `gapless_5` as the stricter comparison. The freeze record names the primary condition, and the scoring script has it in one place (`PRIMARY_CONDITION`). The two conditions beside the package's count are counted by a script after the genome stage, from the same alignments and the same rows. They are not in the package, and the package is not changed for this run.

`before` and `resolved`, and the shared support below, are counts of the package's molecules. `resolved` can be more than the molecules of an intron under the primary condition, and is no part of them.

## What the endpoint is, and what it is not

**The primary result is a threshold of boundary-aligned support.** An event meets it when at least ten distinct molecules of the line have a record with read bases at both bases of the same eligible junction of the parent, named beforehand, and five aligned bases on each side, and are left by the genome stage. Ten molecules at one intron: molecules of two eligible introns of an event are not added. The genome stage leaves out a molecule only when its genome alignment holds the intron at the gene. So the ten can include molecules of which nothing is known: those that have no genome alignment, and those whose alignment is unclear at the junction. The molecules that are shown to lack the intron (resolved support) are reported beside the count for every candidate intron, and do not decide the result.

**The result establishes neither where a copy lies nor that the parent is the only gene.** It says nothing of an insertion site. And with the workflow's options a molecule can count for an intron of a gene and for an intron of its paralog: on simulated pairs a parent's close paralog is called with it (`docs/dev/benchmarks/paralog_places/`). The package has no rule for competing genes, and this rule adds none. So the result says nothing about which genes of a line have copies.

**Shared support is reported beside the result, and decides nothing.** `docs/dev/benchmarks/between_genes.py` gives, for every intron of the line that has a row in the intron table, counts of its supporting molecules as the package counts them (`as_now`): those with a row at another gene by either mate, those of which one mate has a row at the intron and at another gene, how many of these fit this gene better, both alike, or another gene better by each of its two measures, how many other genes there are, and whether the intron would still have ten molecules under each of its two rules. The scoring script checks that table like the others and copies the rows of the candidate introns. The names of the other genes, and the tables of every gene of a line, stay on project storage and are not published with the result, so that a later analysis of other genes can start blind. These are counts for an intron among the records that cross a junction. They do not name a winning gene for a molecule. A candidate intron without a row in the intron table has no row there either, and is reported with zero in every one of these columns. The script and its measures are fixed in the freeze record with everything else.

## The result of an event

Under a condition and at a cutoff C, an event is

- `not_assessable`: it has no eligible intron, or its line has no usable run.
- `found`: one of its eligible introns has C or more supporting molecules under the condition.
- `below_the_cutoff`: the most that an eligible intron has under the condition is between 1 and C - 1.
- `zero`: no eligible intron has a supporting molecule under the condition.

Each condition takes its own most over the eligible introns of an event. Low depth is no reason for `not_assessable`, and never changes which events are eligible. It is reported beside the result.

**Primary result:** `aligned_5_and_boundary_aligned` at C = 10. The number of events that are `found`, out of ten, and out of those that are assessable: eight, with nine eligible introns, since the preflight found a usable run for every line. Both denominators are reported. T01 and T10 are `not_assessable` in this analysis. The result of every event is listed with the counts of each of its candidate introns, eligible or not, and with the depth and the lengths of the mates of its line.

**Secondary table, fixed here:** the primary condition at C = 5 and at C = 2, and the two other conditions at 10, 5, and 2. Nine results for an event, of which one is primary.

**A weaker table, reported apart and never added to the above:** for each parent gene, the most supporting molecules at an intron of the gene that the package can call, which is one that is not too short to judge (`junction_informative` is not `no`), and whether that reaches 10, 5, or 2. An intron that is too short to judge decides nothing there and is counted in columns of its own. A junction outside the assay is weak evidence for this copy, since a copy can be partial and the same gene can have copies in other places. For T10 the two genes are listed apart. The candidate introns of T01 appear here and in the listing above, and not in the primary result.

## What the result can and cannot say

- It is the recovery of support at introns that were listed beforehand, for published positives that PCR supports: so many of ten, with the result of each.
- **It does not establish the exact sequence of a copy.** Where the annotation has another form of a gene with a boundary a few bases away, the primary condition can still count reads of a copy at the shifted boundary: on simulated pairs of 150, 76, and 45 bases it calls 540 of 992, 527 of 976, and 307 of 800 such introns of an identical copy, where `gapless_5` calls 1, 1, and 0 (`docs/dev/benchmarks/anchored_support/`). A paralog can supply support as well. So a `found` says that the line has ten molecules with read bases at the listed junction, and not that the copy holds exactly that junction, that the parent is the only gene, or where the copy lies. It gives no specificity and no sensitivity for a population.
- The labels come from candidates that were found in sequencing data of the same lines, so the ten are not a sample of all retrocopies.
- A line and gene that are not in the list are not known to lack a copy. Nothing here gives specificity, and nothing is scored for a pair that is not listed.
- With the paired reads that are certain, six of the nine lines have about 16x to 19x. With SRR018591, line 380 has 27.1x, and five lines are in that band. A result at the cutoff of ten measures the depth as much as the detector, which is why the counts below it are published.
- An insertion site is not scored. The sites of Table S6 are another question, and one of its coordinates is not usable as printed (`3L:230088887`).

## What was open, and how it is settled

Each point of version 0 is settled here, without these lines.

1. **The detector counts for an intron.** Done: `genome-evidence` writes one row for each intron of a gene (`genome_intron_support.tsv`), with the identity of a molecule and the order of categories of this rule. The scoring script (`score.py`) reads that table and counts nothing itself.
2. **Transcripts that share an intron, and competing paralogs.** Measured on simulated pairs (`docs/dev/benchmarks/shared_introns/` and `docs/dev/benchmarks/paralog_places/`, with two proposed rules for competing genes on known origins). **The endpoint stays the narrower one:** support at a listed intron of the parent, with shared support reported apart and no claim that the parent is the only gene. The package has no rule for competing genes, and this rule adds none.
3. **Pairs that span a junction by no mate** are not counted and not reported in this analysis. The run is of molecules with a record at the junction only.
4. **T01** stays `not_assessable` in this analysis, and so does T10. Nobody has looked for sequence of the copy of T01 across an exact junction. That search, and any later change of what T01 is, belongs to a separate analysis, which is named as such and does not change the result of this one.
5. **Places that are only in a tag** are not counted. Run 010 audited the tags on the real pairs of ISO1 with the options of this rule: no record had an `XA` tag in the archived alignment or in the new one, no place was only in a tag, and every place of an `SA` tag had a record (`docs/dev/run-reports/010/`). The policy stands, and is not changed after the run.
6. **The specification of the scored run** is run specification 019 (`docs/dev/run-specs/019-the-scored-run-on-the-lines-of-tan-2016.md`). Run 010 ran its path on the pairs of ISO1 first. The specification verifies the 24 files, the three reference files, and the files of the freeze before anything else, counts every read of every run into both mappings, rehearses every step of a line on development data in the same jobs, and scores once, after all nine lines.
7. **Read bases at the junction.** Settled in "The count": three counts of the same reads, with `aligned_5_and_boundary_aligned` as the primary one (proposed by Claude and supported by the review agent on 13 December 2026, and decided by Rhyker with the freeze). What led there, all on development data and simulations: run 009 counted 235,448 of 673,272 rows of long reads with no aligned base on one side of the junction. On simulated pairs of known origin (`docs/dev/benchmarks/anchored_support/`) the package calls junctions that no copy holds wherever the annotation has a form of the gene with a few bases more at a junction or a short exon more (351, 279, and 92 in ten samples each, with mates of 150, 76, and 45 bases), and the condition leaves 9, 7, and 1 of the 258, 201, and 76 of those calls that are at an added or a longer exon, for 2 of 338, 0 of 313, and 0 of 239 right calls. On the real pairs of ISO1 the three conditions call 184, 173, and 162 introns (run report 015). No condition was chosen from the nine lines.

## What the first review changed (10 December 2026)

`Claude outputs/RetroDetector PR31 second review and PR33 review 2026-12-10.md`.

- SRR018591 is accepted with mates of 75 and 73 bases if the preflight confirms them. The first version asked for one length in both files, which would have turned down the run as the archives describe it.
- Candidate introns and eligible introns are two things. T01 is not eligible, and eight events are.
- One molecule has one category at an intron, by the order of the package.
- A place that is only in an `XA` tag is no evidence, and that policy is frozen with the mapping.
- The primary count stays the supporting molecules after `genome-evidence` at a probe of 10, on the review agent's advice, with the three counts side by side.
- The losses at a probe of 0 are given as measured. They were losses of the stage as it was until 11 December 2026.
