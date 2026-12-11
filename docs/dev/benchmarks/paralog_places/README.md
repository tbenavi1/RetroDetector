# A copy whose parent gene has a close paralog, and the places that bwa names only in a tag

`calls_150.tsv`, `calls_76.tsv`, and `calls_45.tsv` are made by `docs/dev/benchmarks/paralog_places.py`, whose first lines explain the columns. Five simulated samples for each read length and each identity of the paralogs (99%, 95%, and 90%), mapped twice, each mapping counted twice, and each count set beside what two proposed rules for competing genes would make of it. `tag_places.py`, beside the script, writes a record for every place that bwa names only in an `XA` tag, so that the same stages can count with and without those places. `between_genes.py` compares the molecules that count for introns of two genes.

**The tables were made again on 11 December 2026 after their first review**, which found that the first version counted every called intron of a parent as right, compared molecules before the genome stage, compared two mates with each other, and drew conclusions that its own totals did not carry. They were made in my own environment and not on the cluster. Run specification 010 asks the cluster to make them again.

## Why

The rule for the held-out data of Tan et al. names the workflow's options for `bwa mem` and counts placements that are written as records. The review agent asked that places which are only in a tag be tested on data of known origin before that rule is frozen, with correct recoveries, calls for the wrong parent, and crossings of ten molecules counted.

Each sample has five copies that the reference lacks. The parent gene of each has a paralog in the reference: a gene with the same exons at the given identity and with introns of its own. **No paralog has a copy, so every call for an intron of a paralog is a call for the wrong parent.** Three more genes have a paralog and no copy.

## What is counted as right

**An intron is eligible when the copy retains it and ten pairs span it by one mate, with ten bases of the copy on each side, by the simulator.** The set is made for each sample before anything is tallied. A right call is a called intron of that set. A call at an intron that the copy retains with fewer than ten such pairs, and a call at an intron of the parent that the copy does not hold, are counted apart.

In all 45 samples and all arms, **both of those are zero**: every called intron of a parent is eligible. So "right" below is eligible introns that are called, of the eligible ones.

## As the package counts

| Pairs of | Identity of the paralog | Workflow's options, records | bwa's defaults, records | bwa's defaults, records and tags |
|---|---|---|---|---|
| 150 | 99% | 69 of 69 right, **69 wrong** | 66 of 69 right, 0 wrong | 69 of 69 right, **69 wrong** |
| 150 | 95% | 69 right, **67 wrong** | 69 right, 0 wrong | 69 right, **13 wrong** |
| 150 | 90% | 69 right, **39 wrong** | 69 right, 0 wrong | 69 right, 0 wrong |
| 76 | 99% | 56 of 56 right, **56 wrong** | 43 of 56 right, 0 wrong | 56 of 56 right, **56 wrong** |
| 76 | 95% | 56 right, **46 wrong** | 56 right, 0 wrong | 56 right, **17 wrong** |
| 76 | 90% | 56 right, **17 wrong** | 56 right, 0 wrong | 56 right, **1 wrong** |
| 45 | 99% | 46 of 46 right, **46 wrong** | 28 of 46 right, **1 wrong** | 46 of 46 right, **43 wrong** |
| 45 | 95% | 46 right, **27 wrong** | 44 of 46 right, 0 wrong | 46 right, **10 wrong** |
| 45 | 90% | 46 right, **7 wrong** | 46 right, 0 wrong | 46 right, **1 wrong** |

With the workflow's options, counting the tags as well changes nothing: bwa writes no `XA` tag with them in any of these samples, no intron and no pair of a molecule and an intron differs between the two counts, and the column is left out. The likely reason is in the options. `-X 10.0` is bwa's mask level: a second place of a read goes into an `XA` tag only when it overlaps a better place by more than that share of the shorter of the two, and no overlap is ten times a length (read, in bwa's source, and ran: with bwa's defaults and `-X 10.0` alone, a sample with 4,071 tagged records had none). **This holds for the samples examined.** The mask level acts on how overlapping places are handled, and bwa's other filters on what it writes still apply, so real pairs are audited and not assumed (run specification 010).

- **With the workflow's options the paralog is called along with the parent.** At 99% identity every eligible intron of the parent has the intron of the same number in the paralog called too. At 90% it is still 39 of 69 with pairs of 150 bases, and 7 of 46 with pairs of 45. **Every wrong call has its partner called:** each called intron of a paralog stands beside a called intron of its gene with the same number, in every arm, with one exception (the one wrong call of bwa's defaults with records, at 45 bases and 99%).
- **The molecules at a paralog are the parent's own.** Of the molecules that count for an intron of a paralog, all are pairs of the copy of its gene that span the junction of the same number there, by the simulator, in every row of the table above but two: 470 of 473 at 76 bases and 90%, and 259 of 262 at 45 bases and 90%.
- **With bwa's defaults and records alone, the wrong parent is called once in all of these samples,** and the right parent loses calls where the paralog is close: 3 of 69, 13 of 56, and 18 of 46 at 99% identity, and 2 of 46 at 95% with pairs of 45 bases. bwa then gives each pair one place, and gives some of them to the paralog.
- **Neither gene is called when neither has a copy.** The three genes without a copy and their paralogs have no call in any arm.
- **A place of an `SA` tag always had a record,** and no place was named by two tags.

## Records and tags, intron by intron (bwa's defaults)

Equal totals do not show the same introns, so the two counts of one mapping are compared intron by intron, and by the pairs of a molecule and an intron that count.

| Pairs of | Identity | Parents' introns called with both, with the tags only | Paralogs' introns called with the tags only | Molecule and intron of a parent: both, tags only | Of a paralog: both, tags only |
|---|---|---|---|---|---|
| 150 | 99% | 66, 3 | 69 | 1,194, 31 | 31, 1,194 |
| 150 | 95% | 69, 0 | 13 | 1,223, 2 | 2, 294 |
| 150 | 90% | 69, 0 | 0 | 1,225, 0 | 0, 2 |
| 76 | 99% | 43, 13 | 56 | 857, 139 | 139, 857 |
| 76 | 95% | 56, 0 | 17 | 993, 3 | 3, 394 |
| 76 | 90% | 56, 0 | 1 | 996, 0 | 0, 36 |
| 45 | 99% | 28, 18 | 42 (and 1 with both) | 633, 205 | 205, 585 |
| 45 | 95% | 44, 2 | 10 | 817, 21 | 21, 269 |
| 45 | 90% | 46, 0 | 1 | 838, 0 | 0, 36 |

As the package counts, nothing is called with the records and not with the tags, and no pair of a molecule and an intron is lost. (Under one of the two rules below a tag can take a call away, since the place that it adds can be a better fit at another gene. The table has those rows.) **Counting the tags brings back right calls where bwa had given pairs of the copy to the paralog:** 3, 13, and 18 at 99% identity, and 2 at 95% with pairs of 45 bases. **It brings the wrong parent in every one of those four rows and in four more:** 69, 56, and 42 calls at 99%, 13, 17, and 10 at 95%, and 1 each at 90% with pairs of 76 and of 45 bases. Eight of the nine rows gain wrong calls, and four gain right ones.

## How the molecules at a paralog fit (workflow's options, records)

For a molecule that counts for an intron of a paralog, after the genome stage, each mate with a row there is compared with its own rows at the other gene, by the edit distance of its records. No two mates are compared with each other, and in these samples no molecule had two mates that disagreed.

| Pairs of | Identity | Molecules that count at a paralog | Fit their own gene better | Fit both alike | Fit the paralog better | No row of the same mate at the gene |
|---|---|---:|---:|---:|---:|---:|
| 150 | 99% | 1,225 | 960 | 265 | 0 | 0 |
| 150 | 95% | 1,190 | 1,186 | 4 | 0 | 0 |
| 150 | 90% | 864 | 864 | 0 | 0 | 0 |
| 76 | 99% | 996 | 454 | 541 | 1 | 0 |
| 76 | 95% | 900 | 870 | 29 | 1 | 0 |
| 76 | 90% | 473 | 470 | 0 | 0 | 3 |
| 45 | 99% | 836 | 299 | 537 | 0 | 0 |
| 45 | 95% | 611 | 534 | 76 | 1 | 0 |
| 45 | 90% | 262 | 256 | 3 | 0 | 3 |

**At 99% identity with mates of 76 and of 45 bases, more molecules fit both genes alike than fit their own better** (541 against 454, and 537 against 299). With pairs of 150 bases most fit their own gene better (960 of 1,225). At 95% and 90% nearly all do, and not all: 29 and 76 ties at 95% with the shorter mates, and 3 at 90% with mates of 45.

The second measure adds the clipped bases to the edit distance, since a clipped base costs nothing in the `NM` tag and a short piece without a mismatch is no better a fit than a whole read with one. Here it moves at most two molecules in a row. These paralogs differ by substitutions spread evenly, so bwa seldom clips a read at one of them. Real families need not be like that, which is why both measures are kept.

## Two proposed rules, on these known origins

The package has no rule for competing genes. `between_genes.py` says what a call would be under two, and this table counts that where the right answer is known (workflow's options, records, the measure with clipped bases). **Ties count for both:** a molecule is taken away only from a gene that it fits worse than another. **Ties count for neither:** only the molecules that fit a gene better than every other count for it.

| Pairs of | Identity | As the package | Ties count for both | Ties count for neither |
|---|---|---|---|---|
| 150 | 99% | 69 of 69 right, 69 wrong | 69 right, **13 wrong** | **53** right, 0 wrong |
| 150 | 95% | 69 right, 67 wrong | 69 right, 0 wrong | 68 right, 0 wrong |
| 150 | 90% | 69 right, 39 wrong | 69 right, 0 wrong | 69 right, 0 wrong |
| 76 | 99% | 56 of 56 right, 56 wrong | 56 right, **24 wrong** | **19** right, 0 wrong |
| 76 | 95% | 56 right, 46 wrong | 56 right, 1 wrong | 54 right, 0 wrong |
| 76 | 90% | 56 right, 17 wrong | 56 right, 0 wrong | 56 right, 0 wrong |
| 45 | 99% | 46 of 46 right, 46 wrong | 46 right, **25 wrong** | **16** right, 0 wrong |
| 45 | 95% | 46 right, 27 wrong | 46 right, 1 wrong | 40 right, 0 wrong |
| 45 | 90% | 46 right, 7 wrong | 46 right, 0 wrong | 46 right, 0 wrong |

By the edit distance alone two cells differ: at 45 bases and 95%, ties for both gives 45 right, and at 45 bases and 90%, ties for neither gives 45 right.

- **At 95% and 90% identity either rule removes the wrong calls,** all but one in two rows under the first. The second costs 1, 2, and 6 right calls at 95%.
- **At 99% neither rule is good.** With ties counted for both, 13, 24, and 25 wrong calls stay. With ties counted for neither, 16 of 69, 37 of 56, and 30 of 46 right calls are lost, because the molecules that would decide are too few.
- So the data support a third answer for close paralogs, which is to say that the support is shared: two genes that share most of their molecules and are not told apart by them.

## What follows (proposed)

1. **Tag-only places stay uncounted.** With the workflow's options there were none in any sample here, and run specification 010 audits real pairs. With bwa's defaults they bring back a few right calls and bring the wrong parent with them, more often than not.
2. **The rule for Tan et al. keeps its endpoint and says what it is:** direct support at an intron of the parent that was named beforehand, with no claim that the parent is the only gene those molecules fit. Shared support is reported beside it by `between_genes.py` and decides nothing. That is the review agent's narrower endpoint.
3. **A rule for competing genes is needed before the tool lists parents,** and neither of the two rules here is it at 99% identity. What a list of parents should say of two genes that share their molecules is open.

## What this does not show

- **Simulated paralogs differ evenly along their exons, by substitutions only, and have introns at the same places.** A real family need not. A paralog with an intron a few bases on is in the simulator (`--paralog-intron-shift`) and not in these tables.
- **The paralog lies on a contig of its own.** That isolates the likeness of the sequences. A neighboring paralog, which a long read can cover together with the gene, is another condition and is not made yet (review agent, 11 December 2026).
- **No real reads.** Run specification 010 runs the path on the pairs of ISO1 and counts the tags there.
- **One genome with no repeats.** The only source of a second place here is the paralog.
- **Short reads only.** The long reads of run 001 were mapped with minimap2, which has no `XA` tag.
- **The two rules are computed beside the package and are not in it.** A molecule's fit is taken from the records that cross a junction, not from every record of the read.
