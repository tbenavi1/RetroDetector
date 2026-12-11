# A copy whose parent gene has a close paralog, and the places that bwa names only in a tag

`calls_150.tsv`, `calls_76.tsv`, and `calls_45.tsv` are made by `docs/dev/benchmarks/paralog_places.py`, whose first lines explain the columns. Five simulated samples for each read length and each identity of the paralogs (99%, 95%, and 90%), mapped twice, and each mapping counted twice. `tag_places.py`, beside the script, writes a record for every place that bwa names only in an `XA` tag, so that the same stages can count with and without those places.

## Why

The rule for the held-out data of Tan et al. names the workflow's options for `bwa mem` and counts placements that are written as records. The review agent asked that places which are only in a tag be tested on data of known origin before that rule is frozen, with correct recoveries, calls for the wrong parent, and crossings of ten molecules counted.

Each sample has five copies that the reference lacks. The parent gene of each has a paralog in the reference: a gene with the same exons at the given identity and with introns of its own. **No paralog has a copy, so every call for an intron of a paralog is a call for the wrong parent.** Three more genes have a paralog and no copy.

## What came out

Introns called, of the introns of the five parents with ten spanning pairs (right), and introns of their paralogs called (wrong). Totals over five samples.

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

With the workflow's options, counting the tags as well changes nothing, because bwa writes no `XA` tag with them in any of these samples. The column is left out.

- **With the workflow's options the paralog is called along with the parent.** bwa then writes the other place of a read as a supplementary record, and the package counts records. At 99% identity every intron of the parent that is called has the paralog's intron called too, with the same molecules. At 90% it is still 39 of 69 with pairs of 150 bases, and 7 of 46 with pairs of 45.
- **With bwa's defaults and records alone, the wrong parent is called once in all of these samples,** and the right parent loses calls only when the paralog is nearly the same: 3 of 69, 13 of 56, and 18 of 46 at 99% identity, and 2 of 46 at 95% with pairs of 45 bases. bwa then gives each pair one place, and at 99% it gives some of them to the paralog.
- **Counting the tags brings those calls back, and brings the wrong parent with them:** 69, 56, and 43 calls for the wrong parent at 99%, and 13, 17, and 10 at 95%.
- **Neither gene is called when neither has a copy.** The three genes without a copy and their paralogs have no call in any arm, and at most one molecule.
- **A place of an `SA` tag always had a record.** None was without one in any sample.

**Most molecules that count for both genes fit the parent better.** For a molecule that supports an intron of the paralog and the same intron of the parent, the smallest edit distance among its records at each says where it fits. With the workflow's options:

| Pairs of | Identity | Molecules at both | Fit the parent better | Fit both alike | Fit the paralog better |
|---|---|---:|---:|---:|---:|
| 150 | 99% | 1,225 | 960 | 265 | 0 |
| 150 | 95% | 1,190 | 1,186 | 4 | 0 |
| 150 | 90% | 864 | 864 | 0 | 0 |
| 76 | 99% | 996 | 454 | 541 | 1 |
| 76 | 95% | 900 | 870 | 29 | 1 |
| 76 | 90% | 470 | 470 | 0 | 0 |
| 45 | 99% | 836 | 299 | 537 | 0 |
| 45 | 95% | 611 | 534 | 76 | 1 |
| 45 | 90% | 259 | 256 | 3 | 0 |

So a rule that gives a molecule to the gene it fits best, and calls it ambiguous when it fits two alike, would take nearly all of these molecules from the paralog at 95% and 90%, and would leave a third to two thirds of them ambiguous at 99%. The package has no such rule. This table says that the information for one is in the records.

## What follows (proposed)

1. **Tag-only places should stay uncounted.** In this simulation they add nothing with the workflow's options, and with bwa's defaults they bring back calls for the right parent only where the paralog is 99% the same, at the price of calling the wrong parent as often.
2. **The larger finding is about records, and it touches the rule for Tan et al.** With the workflow's options, which that rule names, a parent's close paralog is called with it. The ten events of Tan et al. are scored at their own parent's introns, so their score is not changed by this. A statement about which genes have copies would be.
3. **A rule for competing genes is needed before the tool lists parents:** a molecule that supports introns of two genes goes to the one it fits better, and is reported as ambiguous when it fits both alike. It would be tested here first.

## What this does not show

- **Simulated paralogs differ evenly along their exons, by substitutions only, and have introns at the same places.** A real family need not. A paralog with an intron a few bases on is in the simulator (`--paralog-intron-shift`) and not in these tables.
- **No real reads.** Whether the workflow's options write `XA` tags on real data, as they do not here, is for the cluster: the review agent found that the legacy workflow's calls on ISO1 depend strongly on the places it rebuilds from tags.
- **One genome with no repeats.** The only source of a second place here is the paralog.
- **Short reads only.** The long reads of run 001 were mapped with minimap2, which has no `XA` tag.
